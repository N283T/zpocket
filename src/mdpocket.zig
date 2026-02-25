//! MD trajectory pocket detection mode for zpocket.
//!
//! Processes MD trajectory frames (XTC/DCD) or a list of per-frame PDB files
//! and outputs results as JSON Lines (one object per frame). A CSV summary of
//! descriptor values can optionally be written in parallel.
//!
//! Usage:
//!   zpocket md [options] -t traj.xtc topology.pdb
//!   zpocket md [options] --list frames.txt

const std = @import("std");
const zpocket = @import("root.zig");
const cli = @import("cli.zig");
const types = @import("types.zig");
const csv_writer = @import("csv_writer.zig");
const xtc = @import("xtc.zig");
const dcd = @import("dcd.zig");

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
pub fn runMd(allocator: std.mem.Allocator, raw_args: []const []const u8) !void {
    var params = MdParams{};
    var positional = std.ArrayListUnmanaged([]const u8){};
    defer positional.deinit(allocator);

    // Parse MD-specific arguments (raw_args excludes argv[0] and "md").
    var i: usize = 0;
    while (i < raw_args.len) : (i += 1) {
        const arg = raw_args[i];

        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            try printMdUsage();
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
        try runTrajectoryMode(allocator, params);
    } else {
        // List mode: no positional args expected.
        if (positional.items.len > 0) cli.fatal("--list mode does not accept positional file arguments");
        try runListMode(allocator, params);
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
    w: *std.io.Writer,
    csv_w_ptr: ?*std.io.Writer,
) !void {
    var result = try zpocket.pipeline.detectPockets(allocator, atoms, pp);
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

// ===== Trajectory mode =====

fn runTrajectoryMode(allocator: std.mem.Allocator, params: MdParams) !void {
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
    const topo_bytes = std.fs.cwd().readFileAlloc(allocator, topo_path, 256 * 1024 * 1024) catch |err| {
        cli.stderrPrint("error: cannot read topology '{s}': {s}\n", .{ topo_path, @errorName(err) });
        return err;
    };
    defer allocator.free(topo_bytes);

    var atoms = zpocket.pdb_reader.parsePdbAtomData(allocator, topo_bytes) catch |err| {
        cli.stderrPrint("error: failed to parse topology PDB '{s}': {s}\n", .{ topo_path, @errorName(err) });
        return err;
    };
    defer atoms.deinit();

    // Open output writer.
    const out_file: ?std.fs.File = if (params.output_path) |path|
        std.fs.cwd().createFile(path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create output '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (out_file) |f| f.close();

    const raw_out = out_file orelse std.fs.File.stdout();
    var out_buf: [65536]u8 = undefined;
    var out_writer = raw_out.writer(&out_buf);
    const w = &out_writer.interface;

    // Open optional CSV writer.
    const csv_file: ?std.fs.File = if (params.csv_path) |path|
        std.fs.cwd().createFile(path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create CSV '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (csv_file) |f| f.close();

    var csv_buf: [16384]u8 = undefined;
    var csv_writer_obj: std.fs.File.Writer = undefined;
    var csv_w_ptr: ?*std.io.Writer = null;
    if (csv_file) |cf| {
        csv_writer_obj = cf.writer(&csv_buf);
        csv_w_ptr = &csv_writer_obj.interface;
        try csv_writer.writeHeader(csv_w_ptr.?);
    }

    // Frame loop — dispatches to the correct reader type.
    var total_timer = std.time.Timer.start() catch null;
    var processed_count: u32 = 0;

    switch (fmt) {
        .xtc_fmt => {
            var reader = xtc.XtcReader.open(allocator, traj_path) catch |err| {
                cli.stderrPrint("error: cannot open XTC '{s}': {s}\n", .{ traj_path, @errorName(err) });
                return err;
            };
            defer reader.close();

            // Verify atom count.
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

                var frame_timer = std.time.Timer.start() catch null;
                cli.stderrPrint("[frame {d}] detecting pockets...", .{frame_idx});

                updateCoordinates(atoms.x, atoms.y, atoms.z, frame.coords, 10.0);

                const info = FrameInfo{
                    .frame_idx = frame_idx,
                    .step = frame.step,
                    .time = frame.time,
                };

                processTrajectoryFrame(allocator, atoms, info, params.pipeline_params, w, csv_w_ptr) catch |err| {
                    cli.stderrPrint(" pipeline error: {s}\n", .{@errorName(err)});
                    frame_idx += 1;
                    continue;
                };

                // Count pockets for progress (we already wrote the line; just read back from last result).
                // We can't re-read here, so we use a placeholder message format.
                if (frame_timer) |*ft| {
                    const elapsed_ns = ft.read();
                    const elapsed_s = @as(f64, @floatFromInt(elapsed_ns)) / 1_000_000_000.0;
                    cli.stderrPrint(" done ({d:.1}s)\n", .{elapsed_s});
                } else {
                    cli.stderrPrint(" done\n", .{});
                }

                processed_count += 1;
                frame_idx += 1;
            }
        },

        .dcd_fmt => {
            var reader = dcd.DcdReader.open(allocator, traj_path) catch |err| {
                cli.stderrPrint("error: cannot open DCD '{s}': {s}\n", .{ traj_path, @errorName(err) });
                return err;
            };
            defer reader.close();

            // Verify atom count.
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
                    if (err == dcd.DcdError.EndOfFile) break;
                    cli.stderrPrint("error: failed reading DCD frame {d}: {s}\n", .{ frame_idx, @errorName(err) });
                    break;
                };
                defer frame.deinit(allocator);

                if (!shouldProcessFrame(frame_idx, params)) {
                    frame_idx += 1;
                    continue;
                }

                var frame_timer = std.time.Timer.start() catch null;
                cli.stderrPrint("[frame {d}] detecting pockets...", .{frame_idx});

                // DCD coordinates are already in Angstroms; scale = 1.0.
                updateCoordinates(atoms.x, atoms.y, atoms.z, frame.coords, 1.0);

                const info = FrameInfo{
                    .frame_idx = frame_idx,
                    .step = frame.step,
                    .time = frame.time,
                };

                processTrajectoryFrame(allocator, atoms, info, params.pipeline_params, w, csv_w_ptr) catch |err| {
                    cli.stderrPrint(" pipeline error: {s}\n", .{@errorName(err)});
                    frame_idx += 1;
                    continue;
                };

                if (frame_timer) |*ft| {
                    const elapsed_ns = ft.read();
                    const elapsed_s = @as(f64, @floatFromInt(elapsed_ns)) / 1_000_000_000.0;
                    cli.stderrPrint(" done ({d:.1}s)\n", .{elapsed_s});
                } else {
                    cli.stderrPrint(" done\n", .{});
                }

                processed_count += 1;
                frame_idx += 1;
            }
        },
    }

    // Flush outputs.
    try w.flush();
    if (csv_w_ptr) |cw| try cw.flush();

    // Print summary.
    if (total_timer) |*t| {
        const total_ns = t.read();
        const total_s = @as(f64, @floatFromInt(total_ns)) / 1_000_000_000.0;
        cli.stderrPrint("Processed {d} frames ({d:.1}s)\n", .{ processed_count, total_s });
    } else {
        cli.stderrPrint("Processed {d} frames\n", .{processed_count});
    }
}

// ===== PDB list mode =====

fn runListMode(allocator: std.mem.Allocator, params: MdParams) !void {
    const list_path = params.list_path.?;

    // Read and expand the file list.
    const content = std.fs.cwd().readFileAlloc(allocator, list_path, 16 * 1024 * 1024) catch |err| {
        cli.stderrPrint("error: cannot read list file '{s}': {s}\n", .{ list_path, @errorName(err) });
        return err;
    };
    defer allocator.free(content);

    var frame_paths = std.ArrayListUnmanaged([]const u8){};
    defer frame_paths.deinit(allocator);
    var owned_strings = std.ArrayListUnmanaged([]const u8){};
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
        std.process.exit(1);
    }

    // Open output writer.
    const out_file: ?std.fs.File = if (params.output_path) |path|
        std.fs.cwd().createFile(path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create output '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (out_file) |f| f.close();

    const raw_out = out_file orelse std.fs.File.stdout();
    var out_buf: [65536]u8 = undefined;
    var out_writer = raw_out.writer(&out_buf);
    const w = &out_writer.interface;

    // Open optional CSV writer.
    const csv_file: ?std.fs.File = if (params.csv_path) |path|
        std.fs.cwd().createFile(path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create CSV '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (csv_file) |f| f.close();

    var csv_buf: [16384]u8 = undefined;
    var csv_writer_obj: std.fs.File.Writer = undefined;
    var csv_w_ptr: ?*std.io.Writer = null;
    if (csv_file) |cf| {
        csv_writer_obj = cf.writer(&csv_buf);
        csv_w_ptr = &csv_writer_obj.interface;
        try csv_writer.writeHeader(csv_w_ptr.?);
    }

    var total_timer = std.time.Timer.start() catch null;
    var success_count: usize = 0;
    const n_files = frame_paths.items.len;

    // Assign frame indices: only count files that pass the stride/start/end filter.
    // Walk all file slots and assign a monotonically increasing frame index.
    var raw_idx: u32 = 0;
    for (frame_paths.items, 0..) |path, slot_idx| {
        _ = slot_idx;

        // Each file in the list corresponds to one raw frame index.
        const frame_idx = raw_idx;
        raw_idx += 1;

        if (!shouldProcessFrame(frame_idx, params)) continue;

        var frame_timer = std.time.Timer.start() catch null;
        cli.stderrPrint("[{d}/{d}] processing {s}...", .{ frame_idx + 1, n_files, path });

        // Process a single PDB file.
        processListFrame(allocator, path, frame_idx, params.pipeline_params, w, csv_w_ptr) catch |err| {
            zpocket.json_writer.writeMdError(w, frame_idx, path, @errorName(err)) catch |we| {
                cli.stderrPrint(" write error: {s}\n", .{@errorName(we)});
                continue;
            };
            cli.stderrPrint(" error: {s}\n", .{@errorName(err)});
            continue;
        };

        success_count += 1;
        if (frame_timer) |*ft| {
            const elapsed_ns = ft.read();
            const elapsed_s = @as(f64, @floatFromInt(elapsed_ns)) / 1_000_000_000.0;
            cli.stderrPrint(" done ({d:.1}s)\n", .{elapsed_s});
        } else {
            cli.stderrPrint(" done\n", .{});
        }
    }

    // Flush outputs.
    try w.flush();
    if (csv_w_ptr) |cw| try cw.flush();

    // Print summary.
    if (total_timer) |*t| {
        const total_ns = t.read();
        const total_s = @as(f64, @floatFromInt(total_ns)) / 1_000_000_000.0;
        cli.stderrPrint("Processed {d} frames ({d:.1}s)\n", .{ success_count, total_s });
    } else {
        cli.stderrPrint("Processed {d} frames\n", .{success_count});
    }

    if (success_count == 0) {
        std.process.exit(1);
    }
}

/// Process a single PDB file in list mode: read, parse, detect pockets, write JSON line.
fn processListFrame(
    allocator: std.mem.Allocator,
    path: []const u8,
    frame_idx: u32,
    pp: types.PipelineParams,
    w: *std.io.Writer,
    csv_w_ptr: ?*std.io.Writer,
) !void {
    const file_bytes = try std.fs.cwd().readFileAlloc(allocator, path, 256 * 1024 * 1024);
    defer allocator.free(file_bytes);

    const format = cli.detectFormat(path);
    var atoms = switch (format) {
        .pdb => try zpocket.pdb_reader.parsePdbAtomData(allocator, file_bytes),
        .mmcif => try zpocket.mmcif_reader.parseMmcifAtomData(allocator, file_bytes),
        .json => try zpocket.json_reader.parseAtomData(allocator, file_bytes),
    };
    defer atoms.deinit();

    var result = try zpocket.pipeline.detectPockets(allocator, atoms, pp);
    defer result.deinit();

    try zpocket.json_writer.writeMdListLine(w, frame_idx, path, result.pockets, result.spheres);

    if (csv_w_ptr) |cw| {
        try csv_writer.writeFrameRows(cw, frame_idx, result.pockets);
    }
}

// ===== Usage printer =====

fn printMdUsage() !void {
    var buf: [2048]u8 = undefined;
    var w = std.fs.File.Writer.initStreaming(std.fs.File.stdout(), &buf);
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
