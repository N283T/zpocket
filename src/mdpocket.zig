//! MD trajectory pocket detection mode for zpocket.
//!
//! Processes MD trajectory frames (XTC/DCD) or a list of per-frame PDB files
//! and outputs results as JSON Lines (one object per frame). With --threads,
//! frames are processed in parallel and results are written in frame order.
//!
//! Usage:
//!   zpocket md [options] -t traj.xtc topology.pdb
//!   zpocket md [options] --list frames.txt

const std = @import("std");
const zpocket = @import("root.zig");
const cli = @import("cli.zig");
const types = @import("types.zig");
const csv_writer = @import("csv_writer.zig");
const traj_io = @import("zbiokit_traj");
// Raw XTC reader: coordinates stay in nm (scaled below), step/time as stored.
const xtc = traj_io.xdr;
const dcd = traj_io.dcd;
const thread_pool_mod = @import("thread_pool.zig");

// ===== Public types =====

pub const MdParams = struct {
    pipeline_params: types.PipelineParams = .{},
    output_path: ?[]const u8 = null,
    csv_path: ?[]const u8 = null,
    traj_path: ?[]const u8 = null,
    topology_path: ?[]const u8 = null,
    list_path: ?[]const u8 = null,
    stride: u32 = 1,
    start_frame: u32 = 0,
    end_frame: ?u32 = null,
    n_threads: u32 = 0, // 0 = auto-detect CPU count
};

// ===== Internal types =====

const TrajectoryFormat = enum { xtc_fmt, dcd_fmt };

const md_usage_text =
    \\Usage: zpocket md [options] -t <traj.xtc|traj.dcd> <topology.pdb>
    \\       zpocket md [options] --list <frames.txt>
    \\
    \\  Process MD trajectory frames and output pocket results as JSON Lines.
    \\
    \\Options:
    \\  -t <path>               Trajectory file (XTC or DCD)
    \\  --list <path>           File list of PDB frames (one per line, # comments)
    \\  -o, --output <path>     JSON Lines output file (default: stdout)
    \\  --csv <path>            CSV descriptor table output file
    \\  --threads <N>           Number of threads (default: auto-detect CPU count)
    \\  --stride <N>            Process every Nth frame (default: 1)
    \\  --start <N>             Start frame index (default: 0)
    \\  --end <N>               End frame index (inclusive)
    \\  -m, --min-radius <f64>  Min alpha sphere radius (default: 3.4)
    \\  -M, --max-radius <f64>  Max alpha sphere radius (default: 6.2)
    \\  -d, --distance <f64>    Clustering distance (default: 2.4)
    \\  -n, --min-spheres <u32> Min spheres per pocket (default: 15)
    \\  -h, --help              Show this help message
    \\
;

// ===== Entry point =====

/// Entry point for `zpocket md ...`. Parses MD-specific args and dispatches to
/// trajectory mode or PDB-list mode.
pub fn runMd(allocator: std.mem.Allocator, io: std.Io, raw_args: []const []const u8) !void {
    var params = MdParams{};
    var positional: std.ArrayListUnmanaged([]const u8) = .empty;
    defer positional.deinit(allocator);

    // Parse MD-specific arguments (raw_args excludes argv[0] and "md").
    var i: usize = 0;
    while (i < raw_args.len) : (i += 1) {
        const arg = raw_args[i];

        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            try printMdUsage(io);
            return;
        } else if (cli.eql(arg, "-t")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -t");
            params.traj_path = raw_args[i];
        } else if (cli.eql(arg, "--list")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --list");
            params.list_path = raw_args[i];
        } else if (cli.eql(arg, "-o") or cli.eql(arg, "--output")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -o/--output");
            params.output_path = raw_args[i];
        } else if (cli.eql(arg, "--csv")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --csv");
            params.csv_path = raw_args[i];
        } else if (cli.eql(arg, "--threads")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --threads");
            const v = cli.parseU32(raw_args[i], "--threads");
            if (v == 0) cli.fatal("--threads must be >= 1");
            params.n_threads = v;
        } else if (cli.eql(arg, "--stride")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --stride");
            const v = cli.parseU32(raw_args[i], "--stride");
            if (v == 0) cli.fatal("--stride must be >= 1");
            params.stride = v;
        } else if (cli.eql(arg, "--start")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --start");
            params.start_frame = cli.parseU32(raw_args[i], "--start");
        } else if (cli.eql(arg, "--end")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --end");
            params.end_frame = cli.parseU32(raw_args[i], "--end");
        } else if (cli.eql(arg, "-m") or cli.eql(arg, "--min-radius")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -m/--min-radius");
            params.pipeline_params.min_alpha_radius = cli.parseF64(raw_args[i], "-m/--min-radius");
        } else if (cli.eql(arg, "-M") or cli.eql(arg, "--max-radius")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -M/--max-radius");
            params.pipeline_params.max_alpha_radius = cli.parseF64(raw_args[i], "-M/--max-radius");
        } else if (cli.eql(arg, "-d") or cli.eql(arg, "--distance")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -d/--distance");
            params.pipeline_params.clustering_distance = cli.parseF64(raw_args[i], "-d/--distance");
        } else if (cli.eql(arg, "-n") or cli.eql(arg, "--min-spheres")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -n/--min-spheres");
            params.pipeline_params.min_spheres_per_pocket = cli.parseU32(raw_args[i], "-n/--min-spheres");
        } else if (arg.len > 0 and arg[0] == '-') {
            var msg_buf: [256]u8 = undefined;
            const msg = std.fmt.bufPrint(&msg_buf, "unknown option: {s}", .{arg}) catch "unknown option";
            cli.fatal(msg);
        } else {
            try positional.append(allocator, arg);
        }
    }

    // Validate pipeline parameters early.
    params.pipeline_params.validate() catch |err| {
        var buf: [256]u8 = undefined;
        const msg = std.fmt.bufPrint(&buf, "invalid parameters: {s} (check min-radius <= max-radius, positive counts)", .{@errorName(err)}) catch "invalid parameters";
        cli.fatal(msg);
    };

    // Validate mode: exactly one of -t or --list must be given.
    const has_traj = params.traj_path != null;
    const has_list = params.list_path != null;
    if (has_traj and has_list) cli.fatal("specify exactly one of -t or --list, not both");
    if (!has_traj and !has_list) cli.fatal("specify either -t <trajectory> or --list <framelist>");

    // Trajectory mode: topology is the first positional arg.
    if (has_traj) {
        if (positional.items.len == 0) cli.fatal("trajectory mode requires a topology PDB file as positional argument");
        if (positional.items.len > 1) cli.fatal("trajectory mode accepts only one positional argument (topology PDB)");
        params.topology_path = positional.items[0];
        try runTrajectoryMode(allocator, io, params);
    } else {
        // List mode: no positional args expected.
        if (positional.items.len > 0) cli.fatal("--list mode does not accept positional file arguments");
        try runListMode(allocator, io, params);
    }
}

// ===== Helper: frame filter =====

/// Return true if a frame at `frame_idx` should be processed given the params.
fn shouldProcessFrame(frame_idx: u32, params: MdParams) bool {
    // Must be at or after start.
    if (frame_idx < params.start_frame) return false;
    // Must be at or before end (if set).
    if (params.end_frame) |end| {
        if (frame_idx > end) return false;
    }
    // Must satisfy stride relative to start.
    const offset = frame_idx - params.start_frame;
    return offset % params.stride == 0;
}

// ===== Helper: trajectory format detection =====

/// Detect trajectory format from file extension.
/// Returns null for unrecognized extensions.
fn detectTrajectoryFormat(path: []const u8) ?TrajectoryFormat {
    if (std.mem.endsWith(u8, path, ".xtc") or std.mem.endsWith(u8, path, ".XTC"))
        return .xtc_fmt;
    if (std.mem.endsWith(u8, path, ".dcd") or std.mem.endsWith(u8, path, ".DCD"))
        return .dcd_fmt;
    return null;
}

// ===== Helper: coordinate update =====

/// Copy and scale coordinates from a flat f32 trajectory buffer into the
/// AtomData SoA arrays. `coords` is [x0,y0,z0, x1,y1,z1, ...], length = natoms*3.
/// `scale` converts trajectory units to Angstroms (XTC: 10.0, DCD: 1.0).
fn updateCoordinates(
    atoms_x: []f64,
    atoms_y: []f64,
    atoms_z: []f64,
    coords: []const f32,
    scale: f64,
) void {
    const n = atoms_x.len;
    for (0..n) |k| {
        atoms_x[k] = @as(f64, coords[k * 3]) * scale;
        atoms_y[k] = @as(f64, coords[k * 3 + 1]) * scale;
        atoms_z[k] = @as(f64, coords[k * 3 + 2]) * scale;
    }
}

// ===== Helper: common per-frame processing =====

/// FrameInfo holds the metadata from one trajectory frame.
const FrameInfo = struct {
    frame_idx: u32,
    step: i32,
    time: f32,
};

/// Process a single trajectory frame: detect pockets, write JSON line and CSV.
/// The caller has already updated atoms.x/y/z via updateCoordinates.
fn processTrajectoryFrame(
    allocator: std.mem.Allocator,
    atoms: types.AtomData,
    info: FrameInfo,
    pp: types.PipelineParams,
    w: *std.Io.Writer,
    csv_w_ptr: ?*std.Io.Writer,
) !void {
    var result = try zpocket.pipeline.detectPockets(allocator, atoms, atoms, pp);
    defer result.deinit();

    try zpocket.json_writer.writeMdLine(
        w,
        info.frame_idx,
        info.step,
        info.time,
        result.pockets,
        result.spheres,
    );

    if (csv_w_ptr) |cw| {
        try csv_writer.writeFrameRows(cw, info.frame_idx, result.pockets);
    }
}

// ===== Parallel processing types =====

/// Result of processing a single frame (used in parallel mode).
const FrameResult = struct {
    json_bytes: []const u8, // serialized JSON line (owned by result allocator)
    is_error: bool,
    elapsed_ns: u64,
    frame_idx: u32,
};

/// Clone AtomData arrays into a new allocator. The caller is responsible for
/// freeing via the returned AtomData's deinit() (which uses `alloc`).
fn cloneAtomData(alloc: std.mem.Allocator, src: types.AtomData) !types.AtomData {
    const n = src.atomCount();
    const x = try alloc.alloc(f64, n);
    errdefer alloc.free(x);
    const y = try alloc.alloc(f64, n);
    errdefer alloc.free(y);
    const z = try alloc.alloc(f64, n);
    errdefer alloc.free(z);
    const vdw_radius = try alloc.alloc(f64, n);
    errdefer alloc.free(vdw_radius);
    const bfactor = try alloc.alloc(f64, n);
    errdefer alloc.free(bfactor);
    const atom_name = try alloc.alloc(types.FixedString4, n);
    errdefer alloc.free(atom_name);
    const residue_name = try alloc.alloc(types.FixedString5, n);
    errdefer alloc.free(residue_name);
    const chain_id = try alloc.alloc(types.FixedString4, n);
    errdefer alloc.free(chain_id);
    const residue_num = try alloc.alloc(i32, n);
    errdefer alloc.free(residue_num);
    const element = try alloc.alloc(u8, n);
    errdefer alloc.free(element);
    const is_polar = try alloc.alloc(bool, n);
    errdefer alloc.free(is_polar);

    @memcpy(x, src.x);
    @memcpy(y, src.y);
    @memcpy(z, src.z);
    @memcpy(vdw_radius, src.vdw_radius);
    @memcpy(bfactor, src.bfactor);
    @memcpy(atom_name, src.atom_name);
    @memcpy(residue_name, src.residue_name);
    @memcpy(chain_id, src.chain_id);
    @memcpy(residue_num, src.residue_num);
    @memcpy(element, src.element);
    @memcpy(is_polar, src.is_polar);

    return types.AtomData{
        .x = x,
        .y = y,
        .z = z,
        .vdw_radius = vdw_radius,
        .bfactor = bfactor,
        .atom_name = atom_name,
        .residue_name = residue_name,
        .chain_id = chain_id,
        .residue_num = residue_num,
        .element = element,
        .is_polar = is_polar,
        .allocator = alloc,
    };
}

/// Process one PDB file to serialized JSON bytes (for parallel list mode).
/// `work_allocator` is used for temporary allocations; `result_allocator` owns
/// the returned bytes.
fn processListFrameToBytes(
    work_allocator: std.mem.Allocator,
    io: std.Io,
    result_allocator: std.mem.Allocator,
    path: []const u8,
    frame_idx: u32,
    pp: types.PipelineParams,
) ![]const u8 {
    const file_bytes = try std.Io.Dir.cwd().readFileAlloc(io, path, work_allocator, .limited(256 * 1024 * 1024));
    defer work_allocator.free(file_bytes);

    const format = cli.detectFormat(path);
    var atoms = switch (format) {
        .pdb => try zpocket.pdb_reader.parsePdbAtomData(work_allocator, file_bytes),
        .mmcif => try zpocket.mmcif_reader.parseMmcifAtomData(work_allocator, file_bytes),
        .json => try zpocket.json_reader.parseAtomData(work_allocator, file_bytes),
    };
    defer atoms.deinit();

    var result = try zpocket.pipeline.detectPockets(work_allocator, atoms, atoms, pp);
    defer result.deinit();

    var out: std.Io.Writer.Allocating = .init(result_allocator);
    errdefer out.deinit();

    try zpocket.json_writer.writeMdListLine(&out.writer, frame_idx, path, result.pockets, result.spheres);

    return try out.toOwnedSlice();
}

/// Serialize an MD error JSON line to bytes.
fn formatMdError(
    result_allocator: std.mem.Allocator,
    frame_idx: u32,
    file_path: []const u8,
    error_name: []const u8,
) []const u8 {
    var out: std.Io.Writer.Allocating = .init(result_allocator);
    zpocket.json_writer.writeMdError(&out.writer, frame_idx, file_path, error_name) catch {
        out.deinit();
        writeOomWarning();
        return "";
    };
    return out.toOwnedSlice() catch {
        out.deinit();
        writeOomWarning();
        return "";
    };
}

// ===== List mode parallel worker =====

/// Item for list-mode parallel processing: a pre-filtered (frame_idx, path) pair.
const ListItem = struct {
    frame_idx: u32,
    path: []const u8,
};

/// Shared context for parallel list-mode workers.
const ListWorkerContext = struct {
    items: []const ListItem,
    pipeline_params: types.PipelineParams,
    results: []FrameResult,
    result_allocator: std.mem.Allocator,
    io: std.Io,
};

/// Worker function for parallel list mode.
fn listWorker(ctx: ListWorkerContext, start: usize, end: usize) void {
    var arena = std.heap.ArenaAllocator.init(std.heap.page_allocator);
    defer arena.deinit();

    for (start..end) |idx| {
        defer _ = arena.reset(.retain_capacity);
        const timer = cli.Timer.startNow(ctx.io);
        const item = ctx.items[idx];

        const json_bytes = processListFrameToBytes(
            arena.allocator(),
            ctx.io,
            ctx.result_allocator,
            item.path,
            item.frame_idx,
            ctx.pipeline_params,
        ) catch |err| {
            const err_bytes = formatMdError(ctx.result_allocator, item.frame_idx, item.path, @errorName(err));
            ctx.results[idx] = .{
                .json_bytes = err_bytes,
                .is_error = true,
                .elapsed_ns = timer.read(ctx.io),
                .frame_idx = item.frame_idx,
            };
            continue;
        };

        ctx.results[idx] = .{
            .json_bytes = json_bytes,
            .is_error = false,
            .elapsed_ns = timer.read(ctx.io),
            .frame_idx = item.frame_idx,
        };
    }
}

// ===== Trajectory mode parallel worker =====

/// Pre-read trajectory frame data: coordinates + metadata.
const PreReadFrame = struct {
    coords: []f32, // flat [x0,y0,z0, ...], length = natoms*3
    info: FrameInfo,
};

/// Shared context for parallel trajectory workers.
const TrajWorkerContext = struct {
    frames: []const PreReadFrame,
    template_atoms: types.AtomData,
    scale: f64,
    pipeline_params: types.PipelineParams,
    results: []FrameResult,
    result_allocator: std.mem.Allocator,
    io: std.Io,
};

/// Process one trajectory frame to serialized JSON bytes (for parallel mode).
fn processTrajFrameToBytes(
    work_allocator: std.mem.Allocator,
    result_allocator: std.mem.Allocator,
    template_atoms: types.AtomData,
    coords: []const f32,
    scale: f64,
    info: FrameInfo,
    pp: types.PipelineParams,
) ![]const u8 {
    // Clone topology so we can mutate x/y/z without data races.
    var atoms = try cloneAtomData(work_allocator, template_atoms);
    defer atoms.deinit();

    updateCoordinates(atoms.x, atoms.y, atoms.z, coords, scale);

    var result = try zpocket.pipeline.detectPockets(work_allocator, atoms, atoms, pp);
    defer result.deinit();

    var out: std.Io.Writer.Allocating = .init(result_allocator);
    errdefer out.deinit();

    try zpocket.json_writer.writeMdLine(&out.writer, info.frame_idx, info.step, info.time, result.pockets, result.spheres);

    return try out.toOwnedSlice();
}

/// Serialize a trajectory frame error to JSON bytes.
fn formatTrajError(
    result_allocator: std.mem.Allocator,
    info: FrameInfo,
    error_name: []const u8,
) []const u8 {
    // For trajectory errors we use a minimal JSON line with frame info.
    var out: std.Io.Writer.Allocating = .init(result_allocator);
    var jw: std.json.Stringify = .{ .writer = &out.writer };
    jw.beginObject() catch return formatTrajErrorOom(&out, info);
    jw.objectField("frame") catch return formatTrajErrorOom(&out, info);
    jw.write(@as(u64, info.frame_idx)) catch return formatTrajErrorOom(&out, info);
    jw.objectField("error") catch return formatTrajErrorOom(&out, info);
    jw.write(error_name) catch return formatTrajErrorOom(&out, info);
    jw.endObject() catch return formatTrajErrorOom(&out, info);
    out.writer.writeByte('\n') catch return formatTrajErrorOom(&out, info);
    return out.toOwnedSlice() catch return formatTrajErrorOom(&out, info);
}

fn formatTrajErrorOom(out: *std.Io.Writer.Allocating, info: FrameInfo) []const u8 {
    _ = info;
    out.deinit();
    writeOomWarning();
    return "";
}

/// Thread-safe OOM warning using std.debug.print which writes to stderr without io.
fn writeOomWarning() void {
    std.debug.print("OOM: cannot format error JSON\n", .{});
}

/// Worker function for parallel trajectory mode.
fn trajWorker(ctx: TrajWorkerContext, start: usize, end: usize) void {
    var arena = std.heap.ArenaAllocator.init(std.heap.page_allocator);
    defer arena.deinit();

    for (start..end) |idx| {
        defer _ = arena.reset(.retain_capacity);
        const timer = cli.Timer.startNow(ctx.io);
        const frame = ctx.frames[idx];

        const json_bytes = processTrajFrameToBytes(
            arena.allocator(),
            ctx.result_allocator,
            ctx.template_atoms,
            frame.coords,
            ctx.scale,
            frame.info,
            ctx.pipeline_params,
        ) catch |err| {
            const err_bytes = formatTrajError(ctx.result_allocator, frame.info, @errorName(err));
            ctx.results[idx] = .{
                .json_bytes = err_bytes,
                .is_error = true,
                .elapsed_ns = timer.read(ctx.io),
                .frame_idx = frame.info.frame_idx,
            };
            continue;
        };

        ctx.results[idx] = .{
            .json_bytes = json_bytes,
            .is_error = false,
            .elapsed_ns = timer.read(ctx.io),
            .frame_idx = frame.info.frame_idx,
        };
    }
}

/// Print MD processing summary to stderr.
fn printMdSummary(count: usize, io: std.Io, timer: cli.Timer) void {
    const total_ns = timer.read(io);
    const total_s = @as(f64, @floatFromInt(total_ns)) / 1_000_000_000.0;
    cli.stderrPrint("Processed {d} frames ({d:.1}s)\n", .{ count, total_s });
}

// ===== Trajectory mode =====

/// DCD frame time as zpocket reports it: frame index times the raw DCD
/// timestep (DELTA, AKMA units), not converted to picoseconds.
fn dcdFrameTime(frame_idx: u32, delta: f32) f32 {
    return @as(f32, @floatFromInt(frame_idx)) * delta;
}

fn runTrajectoryMode(allocator: std.mem.Allocator, io: std.Io, params: MdParams) !void {
    const traj_path = params.traj_path.?;
    const topo_path = params.topology_path.?;

    // Detect trajectory format.
    const fmt = detectTrajectoryFormat(traj_path) orelse {
        var buf: [512]u8 = undefined;
        const msg = std.fmt.bufPrint(&buf, "unrecognized trajectory format for '{s}' (expected .xtc or .dcd)", .{traj_path}) catch "unrecognized trajectory format";
        cli.fatal(msg);
    };

    // Read topology PDB.
    cli.stderrPrint("Reading topology from {s}...\n", .{topo_path});
    const topo_bytes = std.Io.Dir.cwd().readFileAlloc(io, topo_path, allocator, .limited(256 * 1024 * 1024)) catch |err| {
        cli.stderrPrint("error: cannot read topology '{s}': {s}\n", .{ topo_path, @errorName(err) });
        return err;
    };
    defer allocator.free(topo_bytes);

    var atoms = zpocket.pdb_reader.parsePdbAtomData(allocator, topo_bytes) catch |err| {
        cli.stderrPrint("error: failed to parse topology PDB '{s}': {s}\n", .{ topo_path, @errorName(err) });
        return err;
    };
    defer atoms.deinit();

    // Determine scale factor based on format.
    const scale: f64 = switch (fmt) {
        .xtc_fmt => 10.0,
        .dcd_fmt => 1.0,
    };

    // Determine actual thread count.
    const actual_threads: u32 = if (params.n_threads == 0)
        @intCast(std.Thread.getCpuCount() catch 1)
    else
        params.n_threads;

    // Pre-read phase: read ALL frames into memory, filtering by stride/start/end.
    cli.stderrPrint("Pre-reading trajectory frames...\n", .{});
    var pre_read_frames: std.ArrayListUnmanaged(PreReadFrame) = .empty;
    defer {
        for (pre_read_frames.items) |f| allocator.free(f.coords);
        pre_read_frames.deinit(allocator);
    }

    switch (fmt) {
        .xtc_fmt => {
            var reader = xtc.XtcReader.open(io, allocator, traj_path) catch |err| {
                cli.stderrPrint("error: cannot open XTC '{s}': {s}\n", .{ traj_path, @errorName(err) });
                return err;
            };
            defer reader.close();

            const traj_natoms: usize = @intCast(reader.getNumAtoms());
            if (traj_natoms != atoms.atomCount()) {
                cli.stderrPrint(
                    "error: topology has {d} atoms but trajectory has {d}\n",
                    .{ atoms.atomCount(), traj_natoms },
                );
                return error.AtomCountMismatch;
            }

            var frame_idx: u32 = 0;
            while (true) {
                var frame = reader.readFrame() catch |err| {
                    if (err == xtc.XtcError.EndOfFile) break;
                    cli.stderrPrint("error: failed reading XTC frame {d}: {s}\n", .{ frame_idx, @errorName(err) });
                    break;
                };
                defer frame.deinit(allocator);

                if (!shouldProcessFrame(frame_idx, params)) {
                    frame_idx += 1;
                    continue;
                }

                // Copy coords so we can keep them after frame.deinit.
                const coords_copy = try allocator.dupe(f32, frame.coords);
                errdefer allocator.free(coords_copy);

                try pre_read_frames.append(allocator, .{
                    .coords = coords_copy,
                    .info = .{
                        .frame_idx = frame_idx,
                        .step = frame.step,
                        .time = frame.time,
                    },
                });

                frame_idx += 1;
            }
        },
        .dcd_fmt => {
            var reader = dcd.DcdReader.open(io, allocator, traj_path) catch |err| {
                cli.stderrPrint("error: cannot open DCD '{s}': {s}\n", .{ traj_path, @errorName(err) });
                return err;
            };
            defer reader.deinit();

            const traj_natoms: usize = reader.nAtoms();
            if (traj_natoms != atoms.atomCount()) {
                cli.stderrPrint(
                    "error: topology has {d} atoms but trajectory has {d}\n",
                    .{ atoms.atomCount(), traj_natoms },
                );
                return error.AtomCountMismatch;
            }

            var frame_idx: u32 = 0;
            while (true) {
                const frame = (reader.next() catch |err| {
                    cli.stderrPrint("error: failed reading DCD frame {d}: {s}\n", .{ frame_idx, @errorName(err) });
                    break;
                }) orelse break;

                if (!shouldProcessFrame(frame_idx, params)) {
                    frame_idx += 1;
                    continue;
                }

                // Interleave the SoA frame (Angstroms) into a flat x,y,z buffer.
                const coords_copy = try allocator.alloc(f32, traj_natoms * 3);
                errdefer allocator.free(coords_copy);
                for (0..traj_natoms) |k| {
                    coords_copy[k * 3] = frame.x[k];
                    coords_copy[k * 3 + 1] = frame.y[k];
                    coords_copy[k * 3 + 2] = frame.z[k];
                }

                try pre_read_frames.append(allocator, .{
                    .coords = coords_copy,
                    .info = .{
                        .frame_idx = frame_idx,
                        .step = frame.step,
                        .time = dcdFrameTime(frame_idx, reader.header.delta),
                    },
                });

                frame_idx += 1;
            }
        },
    }

    const n_frames = pre_read_frames.items.len;
    cli.stderrPrint("Read {d} frames for processing.\n", .{n_frames});

    if (n_frames == 0) {
        cli.stderrPrint("Processed 0 frames\n", .{});
        return;
    }

    // Sequential path: single thread or single frame.
    if (actual_threads == 1 or n_frames <= 1) {
        return runTrajectoryModeSequential(allocator, io, params, atoms, pre_read_frames.items, scale);
    }

    // Parallel processing phase.
    if (params.csv_path != null) {
        cli.stderrPrint("warning: --csv with parallel mode re-runs the pipeline for CSV output; consider --threads 1 for CSV\n", .{});
    }
    return runTrajectoryModeParallel(allocator, io, params, atoms, pre_read_frames.items, scale, actual_threads);
}

/// Sequential trajectory mode (original behavior, used for --threads 1 or single frame).
fn runTrajectoryModeSequential(
    allocator: std.mem.Allocator,
    io: std.Io,
    params: MdParams,
    atoms: types.AtomData,
    frames: []const PreReadFrame,
    scale: f64,
) !void {
    // We need a mutable copy of atoms since updateCoordinates mutates x/y/z.
    var mut_atoms = try cloneAtomData(allocator, atoms);
    defer mut_atoms.deinit();

    // Open output writer.
    const out_file: ?std.Io.File = if (params.output_path) |path|
        std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create output '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (out_file) |f| f.close(io);

    const raw_out = out_file orelse std.Io.File.stdout();
    var out_buf: [65536]u8 = undefined;
    var out_writer = raw_out.writer(io, &out_buf);
    const w = &out_writer.interface;

    // Open optional CSV writer.
    const csv_file: ?std.Io.File = if (params.csv_path) |path|
        std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create CSV '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (csv_file) |f| f.close(io);

    var csv_buf: [16384]u8 = undefined;
    var csv_writer_obj = if (csv_file) |cf| cf.writer(io, &csv_buf) else null;
    const csv_w_ptr: ?*std.Io.Writer = if (csv_writer_obj != null) &csv_writer_obj.?.interface else null;
    if (csv_w_ptr) |cw| try csv_writer.writeHeader(cw);

    const total_timer = cli.Timer.startNow(io);
    var processed_count: u32 = 0;

    for (frames) |frame| {
        const frame_timer = cli.Timer.startNow(io);
        cli.stderrPrint("[frame {d}] detecting pockets...", .{frame.info.frame_idx});

        updateCoordinates(mut_atoms.x, mut_atoms.y, mut_atoms.z, frame.coords, scale);

        processTrajectoryFrame(allocator, mut_atoms, frame.info, params.pipeline_params, w, csv_w_ptr) catch |err| {
            cli.stderrPrint(" pipeline error: {s}\n", .{@errorName(err)});
            continue;
        };

        const elapsed_ns = frame_timer.read(io);
        const elapsed_s = @as(f64, @floatFromInt(elapsed_ns)) / 1_000_000_000.0;
        cli.stderrPrint(" done ({d:.1}s)\n", .{elapsed_s});

        processed_count += 1;
    }

    // Flush outputs.
    try w.flush();
    if (csv_w_ptr) |cw| try cw.flush();

    printMdSummary(processed_count, io, total_timer);
}

/// Parallel trajectory mode: distribute pre-read frames across threads.
fn runTrajectoryModeParallel(
    allocator: std.mem.Allocator,
    io: std.Io,
    params: MdParams,
    atoms: types.AtomData,
    frames: []const PreReadFrame,
    scale: f64,
    actual_threads: u32,
) !void {
    const n_frames = frames.len;

    // Allocate results array.
    const results = try allocator.alloc(FrameResult, n_frames);
    defer {
        for (results) |r| {
            if (r.json_bytes.len > 0) allocator.free(r.json_bytes);
        }
        allocator.free(results);
    }

    for (results) |*r| {
        r.* = .{ .json_bytes = "", .is_error = true, .elapsed_ns = 0, .frame_idx = 0 };
    }

    const ctx = TrajWorkerContext{
        .frames = frames,
        .template_atoms = atoms,
        .scale = scale,
        .pipeline_params = params.pipeline_params,
        .results = results,
        .result_allocator = allocator,
        .io = io,
    };

    const total_timer = cli.Timer.startNow(io);
    cli.stderrPrint("Processing {d} frames with {d} threads...\n", .{ n_frames, actual_threads });

    var pool = try thread_pool_mod.ThreadPool(TrajWorkerContext, void).init(
        allocator,
        actual_threads,
        trajWorker,
        ctx,
        n_frames,
        1, // chunk_size: 1 frame per work unit
    );
    defer pool.deinit();

    try pool.run();

    // Open output writer and write results in frame order.
    const out_file: ?std.Io.File = if (params.output_path) |path|
        std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create output '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (out_file) |f| f.close(io);

    const raw_out = out_file orelse std.Io.File.stdout();
    var out_buf: [65536]u8 = undefined;
    var out_writer = raw_out.writer(io, &out_buf);
    const w = &out_writer.interface;

    // Open optional CSV writer — CSV is written sequentially after processing.
    const csv_file: ?std.Io.File = if (params.csv_path) |path|
        std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create CSV '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (csv_file) |f| f.close(io);

    var csv_buf: [16384]u8 = undefined;
    var csv_writer_obj = if (csv_file) |cf| cf.writer(io, &csv_buf) else null;
    const csv_w_ptr: ?*std.Io.Writer = if (csv_writer_obj != null) &csv_writer_obj.?.interface else null;
    if (csv_w_ptr) |cw| try csv_writer.writeHeader(cw);

    var processed_count: u32 = 0;
    for (results, 0..) |result, idx| {
        // Write JSON bytes in frame order.
        try w.writeAll(result.json_bytes);

        if (!result.is_error) {
            processed_count += 1;
            const elapsed_s = @as(f64, @floatFromInt(result.elapsed_ns)) / 1_000_000_000.0;
            cli.stderrPrint("[frame {d}] done ({d:.1}s)\n", .{ result.frame_idx, elapsed_s });

            // Write CSV rows if needed — requires re-parsing the pipeline results.
            // For parallel mode with CSV, we skip CSV per-frame (CSV only from sequential).
            // Note: CSV output with parallel mode is not supported in this path;
            // the JSON bytes already contain all pocket data.
            if (csv_w_ptr != null) {
                // Re-run pipeline to get pocket data for CSV. This is only done when
                // CSV is requested with parallel mode, which is a rare use case.
                var arena = std.heap.ArenaAllocator.init(std.heap.page_allocator);
                defer arena.deinit();
                const frame = frames[idx];
                var csv_atoms = cloneAtomData(arena.allocator(), atoms) catch |err| {
                    cli.stderrPrint("[frame {d}] CSV skipped: clone failed ({s})\n", .{ result.frame_idx, @errorName(err) });
                    continue;
                };
                defer csv_atoms.deinit();
                updateCoordinates(csv_atoms.x, csv_atoms.y, csv_atoms.z, frame.coords, scale);
                var csv_result = zpocket.pipeline.detectPockets(arena.allocator(), csv_atoms, csv_atoms, params.pipeline_params) catch |err| {
                    cli.stderrPrint("[frame {d}] CSV skipped: pipeline failed ({s})\n", .{ result.frame_idx, @errorName(err) });
                    continue;
                };
                defer csv_result.deinit();
                csv_writer.writeFrameRows(csv_w_ptr.?, result.frame_idx, csv_result.pockets) catch |err| {
                    cli.stderrPrint("[frame {d}] CSV write failed ({s})\n", .{ result.frame_idx, @errorName(err) });
                };
            }
        } else {
            cli.stderrPrint("[frame {d}] error\n", .{result.frame_idx});
        }
    }

    // Flush outputs.
    try w.flush();
    if (csv_w_ptr) |cw| try cw.flush();

    printMdSummary(processed_count, io, total_timer);
}

// ===== PDB list mode =====

fn runListMode(allocator: std.mem.Allocator, io: std.Io, params: MdParams) !void {
    const list_path = params.list_path.?;

    // Read and expand the file list.
    const content = std.Io.Dir.cwd().readFileAlloc(io, list_path, allocator, .limited(16 * 1024 * 1024)) catch |err| {
        cli.stderrPrint("error: cannot read list file '{s}': {s}\n", .{ list_path, @errorName(err) });
        return err;
    };
    defer allocator.free(content);

    var frame_paths: std.ArrayListUnmanaged([]const u8) = .empty;
    defer frame_paths.deinit(allocator);
    var owned_strings: std.ArrayListUnmanaged([]const u8) = .empty;
    defer {
        for (owned_strings.items) |s| allocator.free(s);
        owned_strings.deinit(allocator);
    }

    var lines = std.mem.splitScalar(u8, content, '\n');
    while (lines.next()) |raw_line| {
        const line = std.mem.trim(u8, raw_line, " \t\r");
        if (line.len == 0) continue;
        if (line[0] == '#') continue;

        const owned = try allocator.dupe(u8, line);
        errdefer allocator.free(owned);
        try owned_strings.append(allocator, owned);
        try frame_paths.append(allocator, owned);
    }

    if (frame_paths.items.len == 0) {
        cli.stderrPrint("error: no frame files found in list '{s}'\n", .{list_path});
        return error.EmptyFileList;
    }

    // Pre-filter: build list of (frame_idx, path) pairs that pass stride/start/end.
    var filtered_items: std.ArrayListUnmanaged(ListItem) = .empty;
    defer filtered_items.deinit(allocator);
    for (frame_paths.items, 0..) |path, raw_idx| {
        const frame_idx: u32 = @intCast(raw_idx);
        if (!shouldProcessFrame(frame_idx, params)) continue;
        try filtered_items.append(allocator, .{ .frame_idx = frame_idx, .path = path });
    }

    if (filtered_items.items.len == 0) {
        cli.stderrPrint("Processed 0 frames\n", .{});
        return;
    }

    // Determine actual thread count.
    const actual_threads: u32 = if (params.n_threads == 0)
        @intCast(std.Thread.getCpuCount() catch 1)
    else
        params.n_threads;

    // Sequential path: single thread or single item.
    if (actual_threads == 1 or filtered_items.items.len <= 1) {
        return runListModeSequential(allocator, io, params, filtered_items.items);
    }

    if (params.csv_path != null) {
        cli.stderrPrint("warning: --csv with parallel mode re-runs the pipeline for CSV output; consider --threads 1 for CSV\n", .{});
    }
    return runListModeParallel(allocator, io, params, filtered_items.items, actual_threads);
}

/// Sequential list mode (original behavior).
fn runListModeSequential(
    allocator: std.mem.Allocator,
    io: std.Io,
    params: MdParams,
    items: []const ListItem,
) !void {
    // Open output writer.
    const out_file: ?std.Io.File = if (params.output_path) |path|
        std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create output '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (out_file) |f| f.close(io);

    const raw_out = out_file orelse std.Io.File.stdout();
    var out_buf: [65536]u8 = undefined;
    var out_writer = raw_out.writer(io, &out_buf);
    const w = &out_writer.interface;

    // Open optional CSV writer.
    const csv_file: ?std.Io.File = if (params.csv_path) |path|
        std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create CSV '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (csv_file) |f| f.close(io);

    var csv_buf: [16384]u8 = undefined;
    var csv_writer_obj = if (csv_file) |cf| cf.writer(io, &csv_buf) else null;
    const csv_w_ptr: ?*std.Io.Writer = if (csv_writer_obj != null) &csv_writer_obj.?.interface else null;
    if (csv_w_ptr) |cw| try csv_writer.writeHeader(cw);

    const total_timer = cli.Timer.startNow(io);
    var success_count: usize = 0;

    for (items) |item| {
        const frame_timer = cli.Timer.startNow(io);
        cli.stderrPrint("[{d}/{d}] processing {s}...", .{ item.frame_idx + 1, items.len, item.path });

        processListFrame(allocator, io, item.path, item.frame_idx, params.pipeline_params, w, csv_w_ptr) catch |err| {
            zpocket.json_writer.writeMdError(w, item.frame_idx, item.path, @errorName(err)) catch |we| {
                cli.stderrPrint(" write error: {s}\n", .{@errorName(we)});
                continue;
            };
            cli.stderrPrint(" error: {s}\n", .{@errorName(err)});
            continue;
        };

        success_count += 1;
        const elapsed_ns = frame_timer.read(io);
        const elapsed_s = @as(f64, @floatFromInt(elapsed_ns)) / 1_000_000_000.0;
        cli.stderrPrint(" done ({d:.1}s)\n", .{elapsed_s});
    }

    // Flush outputs.
    try w.flush();
    if (csv_w_ptr) |cw| try cw.flush();

    printMdSummary(success_count, io, total_timer);

    if (success_count == 0) {
        return error.AllFilesFailed;
    }
}

/// Parallel list mode: distribute files across threads.
fn runListModeParallel(
    allocator: std.mem.Allocator,
    io: std.Io,
    params: MdParams,
    items: []const ListItem,
    actual_threads: u32,
) !void {
    const n_items = items.len;

    // Allocate results array.
    const results = try allocator.alloc(FrameResult, n_items);
    defer {
        for (results) |r| {
            if (r.json_bytes.len > 0) allocator.free(r.json_bytes);
        }
        allocator.free(results);
    }

    for (results) |*r| {
        r.* = .{ .json_bytes = "", .is_error = true, .elapsed_ns = 0, .frame_idx = 0 };
    }

    const ctx = ListWorkerContext{
        .items = items,
        .pipeline_params = params.pipeline_params,
        .results = results,
        .result_allocator = allocator,
        .io = io,
    };

    const total_timer = cli.Timer.startNow(io);
    cli.stderrPrint("Processing {d} frames with {d} threads...\n", .{ n_items, actual_threads });

    var pool = try thread_pool_mod.ThreadPool(ListWorkerContext, void).init(
        allocator,
        actual_threads,
        listWorker,
        ctx,
        n_items,
        1, // chunk_size: 1 file per work unit
    );
    defer pool.deinit();

    try pool.run();

    // Open output writer and write results in input order.
    const out_file: ?std.Io.File = if (params.output_path) |path|
        std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create output '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (out_file) |f| f.close(io);

    const raw_out = out_file orelse std.Io.File.stdout();
    var out_buf: [65536]u8 = undefined;
    var out_writer = raw_out.writer(io, &out_buf);
    const w = &out_writer.interface;

    // Open optional CSV writer — written sequentially after all frames complete.
    const csv_file: ?std.Io.File = if (params.csv_path) |path|
        std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create CSV '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (csv_file) |f| f.close(io);

    var csv_buf: [16384]u8 = undefined;
    var csv_writer_obj = if (csv_file) |cf| cf.writer(io, &csv_buf) else null;
    const csv_w_ptr: ?*std.Io.Writer = if (csv_writer_obj != null) &csv_writer_obj.?.interface else null;
    if (csv_w_ptr) |cw| try csv_writer.writeHeader(cw);

    var success_count: usize = 0;
    for (results, 0..) |result, idx| {
        try w.writeAll(result.json_bytes);

        if (!result.is_error) {
            success_count += 1;
            const elapsed_s = @as(f64, @floatFromInt(result.elapsed_ns)) / 1_000_000_000.0;
            cli.stderrPrint("[frame {d}] {s} done ({d:.1}s)\n", .{ result.frame_idx, items[idx].path, elapsed_s });

            // Write CSV rows if requested — re-run pipeline for CSV data.
            if (csv_w_ptr) |cw| {
                var arena = std.heap.ArenaAllocator.init(std.heap.page_allocator);
                defer arena.deinit();
                const item = items[idx];
                const file_bytes = std.Io.Dir.cwd().readFileAlloc(io, item.path, arena.allocator(), .limited(256 * 1024 * 1024)) catch |err| {
                    cli.stderrPrint("[frame {d}] CSV skipped: read failed ({s})\n", .{ result.frame_idx, @errorName(err) });
                    continue;
                };
                const format = cli.detectFormat(item.path);
                var csv_atoms = switch (format) {
                    .pdb => zpocket.pdb_reader.parsePdbAtomData(arena.allocator(), file_bytes) catch |err| {
                        cli.stderrPrint("[frame {d}] CSV skipped: parse failed ({s})\n", .{ result.frame_idx, @errorName(err) });
                        continue;
                    },
                    .mmcif => zpocket.mmcif_reader.parseMmcifAtomData(arena.allocator(), file_bytes) catch |err| {
                        cli.stderrPrint("[frame {d}] CSV skipped: parse failed ({s})\n", .{ result.frame_idx, @errorName(err) });
                        continue;
                    },
                    .json => zpocket.json_reader.parseAtomData(arena.allocator(), file_bytes) catch |err| {
                        cli.stderrPrint("[frame {d}] CSV skipped: parse failed ({s})\n", .{ result.frame_idx, @errorName(err) });
                        continue;
                    },
                };
                defer csv_atoms.deinit();
                var csv_result = zpocket.pipeline.detectPockets(arena.allocator(), csv_atoms, csv_atoms, params.pipeline_params) catch |err| {
                    cli.stderrPrint("[frame {d}] CSV skipped: pipeline failed ({s})\n", .{ result.frame_idx, @errorName(err) });
                    continue;
                };
                defer csv_result.deinit();
                csv_writer.writeFrameRows(cw, result.frame_idx, csv_result.pockets) catch |err| {
                    cli.stderrPrint("[frame {d}] CSV write failed ({s})\n", .{ result.frame_idx, @errorName(err) });
                };
            }
        } else {
            cli.stderrPrint("[frame {d}] {s} error\n", .{ result.frame_idx, items[idx].path });
        }
    }

    // Flush outputs.
    try w.flush();
    if (csv_w_ptr) |cw| try cw.flush();

    printMdSummary(success_count, io, total_timer);

    if (success_count == 0) {
        return error.AllFilesFailed;
    }
}

/// Process a single PDB file in list mode: read, parse, detect pockets, write JSON line.
fn processListFrame(
    allocator: std.mem.Allocator,
    io: std.Io,
    path: []const u8,
    frame_idx: u32,
    pp: types.PipelineParams,
    w: *std.Io.Writer,
    csv_w_ptr: ?*std.Io.Writer,
) !void {
    const file_bytes = try std.Io.Dir.cwd().readFileAlloc(io, path, allocator, .limited(256 * 1024 * 1024));
    defer allocator.free(file_bytes);

    const format = cli.detectFormat(path);
    var atoms = switch (format) {
        .pdb => try zpocket.pdb_reader.parsePdbAtomData(allocator, file_bytes),
        .mmcif => try zpocket.mmcif_reader.parseMmcifAtomData(allocator, file_bytes),
        .json => try zpocket.json_reader.parseAtomData(allocator, file_bytes),
    };
    defer atoms.deinit();

    var result = try zpocket.pipeline.detectPockets(allocator, atoms, atoms, pp);
    defer result.deinit();

    try zpocket.json_writer.writeMdListLine(w, frame_idx, path, result.pockets, result.spheres);

    if (csv_w_ptr) |cw| {
        try csv_writer.writeFrameRows(cw, frame_idx, result.pockets);
    }
}

// ===== Usage printer =====

fn printMdUsage(io: std.Io) !void {
    var buf: [2048]u8 = undefined;
    var w = std.Io.File.stdout().writerStreaming(io, &buf);
    try w.interface.writeAll(md_usage_text);
    try w.interface.flush();
}

// ===== Tests =====

test "detectTrajectoryFormat: recognizes XTC and DCD" {
    // XTC variants
    try std.testing.expectEqual(TrajectoryFormat.xtc_fmt, detectTrajectoryFormat("traj.xtc").?);
    try std.testing.expectEqual(TrajectoryFormat.xtc_fmt, detectTrajectoryFormat("traj.XTC").?);

    // DCD variants
    try std.testing.expectEqual(TrajectoryFormat.dcd_fmt, detectTrajectoryFormat("traj.dcd").?);
    try std.testing.expectEqual(TrajectoryFormat.dcd_fmt, detectTrajectoryFormat("traj.DCD").?);

    // Unknown extensions return null
    try std.testing.expect(detectTrajectoryFormat("protein.pdb") == null);
    try std.testing.expect(detectTrajectoryFormat("data.txt") == null);
    try std.testing.expect(detectTrajectoryFormat("trajectory") == null);
}

test "shouldProcessFrame: stride 1 start 0 no end" {
    const params = MdParams{ .stride = 1, .start_frame = 0, .end_frame = null };

    try std.testing.expect(shouldProcessFrame(0, params));
    try std.testing.expect(shouldProcessFrame(1, params));
    try std.testing.expect(shouldProcessFrame(100, params));
}

test "shouldProcessFrame: stride 3 start 2" {
    const params = MdParams{ .stride = 3, .start_frame = 2, .end_frame = null };

    // Frame 0 and 1 are before start
    try std.testing.expect(!shouldProcessFrame(0, params));
    try std.testing.expect(!shouldProcessFrame(1, params));

    // Frame 2: offset 0 from start, 0 % 3 == 0 → pass
    try std.testing.expect(shouldProcessFrame(2, params));

    // Frame 3: offset 1, 1 % 3 != 0 → fail
    try std.testing.expect(!shouldProcessFrame(3, params));

    // Frame 4: offset 2, 2 % 3 != 0 → fail
    try std.testing.expect(!shouldProcessFrame(4, params));

    // Frame 5: offset 3, 3 % 3 == 0 → pass
    try std.testing.expect(shouldProcessFrame(5, params));
}

test "shouldProcessFrame: end frame" {
    const params = MdParams{ .stride = 1, .start_frame = 0, .end_frame = 5 };

    try std.testing.expect(shouldProcessFrame(0, params));
    try std.testing.expect(shouldProcessFrame(5, params));
    try std.testing.expect(!shouldProcessFrame(6, params));
    try std.testing.expect(!shouldProcessFrame(100, params));
}

test "updateCoordinates: scales correctly" {
    // 2-atom test
    var xs = [_]f64{ 0.0, 0.0 };
    var ys = [_]f64{ 0.0, 0.0 };
    var zs = [_]f64{ 0.0, 0.0 };

    // Flat XTC-style coords: [x0, y0, z0, x1, y1, z1] in nm
    const coords_nm = [_]f32{ 1.0, 2.0, 3.0, -0.5, 0.5, 1.5 };

    // Scale 1.0 — identity (DCD mode)
    updateCoordinates(&xs, &ys, &zs, &coords_nm, 1.0);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), xs[0], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 2.0), ys[0], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 3.0), zs[0], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, -0.5), xs[1], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 0.5), ys[1], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 1.5), zs[1], 1e-10);

    // Scale 10.0 — nm to Angstroms (XTC mode)
    updateCoordinates(&xs, &ys, &zs, &coords_nm, 10.0);
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), xs[0], 1e-9);
    try std.testing.expectApproxEqAbs(@as(f64, 20.0), ys[0], 1e-9);
    try std.testing.expectApproxEqAbs(@as(f64, 30.0), zs[0], 1e-9);
    try std.testing.expectApproxEqAbs(@as(f64, -5.0), xs[1], 1e-9);
    try std.testing.expectApproxEqAbs(@as(f64, 5.0), ys[1], 1e-9);
    try std.testing.expectApproxEqAbs(@as(f64, 15.0), zs[1], 1e-9);
}

test "dcdFrameTime: frame index times raw DELTA" {
    try std.testing.expectEqual(@as(f32, 0.0), dcdFrameTime(0, 20.45483));
    try std.testing.expectEqual(@as(f32, 3.0) * @as(f32, 20.45483), dcdFrameTime(3, 20.45483));
}

test "read 1l2y.dcd header" {
    var reader = dcd.DcdReader.open(std.testing.io, std.testing.allocator, "test_data/1l2y.dcd") catch |err| {
        if (err == dcd.DcdError.FileNotFound) return; // Skip if not available
        return err;
    };
    defer reader.deinit();

    // 1l2y has 304 atoms and 38 frames (same as the XTC)
    try std.testing.expectEqual(@as(u32, 304), reader.nAtoms());
    try std.testing.expectEqual(@as(u32, 38), reader.nFrames());
}

test "read 1l2y.dcd first frame" {
    var reader = dcd.DcdReader.open(std.testing.io, std.testing.allocator, "test_data/1l2y.dcd") catch |err| {
        if (err == dcd.DcdError.FileNotFound) return;
        return err;
    };
    defer reader.deinit();

    const frame = (try reader.next()).?;
    try std.testing.expectEqual(@as(usize, 304), frame.nAtoms());

    // DCD coordinates are in Angstroms.
    // XTC coordinates for atom[0] are [-0.8901, 0.4127, -0.0555] in nm.
    const tolerance: f32 = 0.05; // Slightly looser tolerance for format conversion
    try std.testing.expectApproxEqAbs(@as(f32, -8.901), frame.x[0], tolerance);
    try std.testing.expectApproxEqAbs(@as(f32, 4.127), frame.y[0], tolerance);
    try std.testing.expectApproxEqAbs(@as(f32, -0.555), frame.z[0], tolerance);
}

test "read 1l2y.dcd all frames" {
    var reader = dcd.DcdReader.open(std.testing.io, std.testing.allocator, "test_data/1l2y.dcd") catch |err| {
        if (err == dcd.DcdError.FileNotFound) return;
        return err;
    };
    defer reader.deinit();

    var frame_count: usize = 0;
    while (try reader.next()) |frame| {
        frame_count += 1;
        try std.testing.expectEqual(@as(usize, 304), frame.nAtoms());
    }

    try std.testing.expectEqual(@as(usize, 38), frame_count);
}

test "read 1l2y.xtc in nanometers" {
    const allocator = std.testing.allocator;
    var reader = xtc.XtcReader.open(std.testing.io, allocator, "test_data/1l2y.xtc") catch |err| {
        if (err == xtc.XtcError.FileNotFound) return;
        return err;
    };
    defer reader.close();

    try std.testing.expectEqual(@as(i32, 304), reader.getNumAtoms());

    var frame_count: usize = 0;
    while (true) {
        var frame = reader.readFrame() catch |err| {
            if (err == xtc.XtcError.EndOfFile) break;
            return err;
        };
        defer frame.deinit(allocator);
        try std.testing.expectEqual(@as(usize, 304 * 3), frame.coords.len);
        if (frame_count == 0) {
            // Raw XTC coordinates are in nm; runTrajectoryMode scales by 10.
            try std.testing.expectApproxEqAbs(@as(f32, -0.8901), frame.coords[0], 1e-3);
            try std.testing.expectApproxEqAbs(@as(f32, 0.4127), frame.coords[1], 1e-3);
            try std.testing.expectApproxEqAbs(@as(f32, -0.0555), frame.coords[2], 1e-3);
        }
        frame_count += 1;
    }
    try std.testing.expectEqual(@as(usize, 38), frame_count);
}
