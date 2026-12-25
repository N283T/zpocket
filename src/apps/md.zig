//! MD trajectory pocket detection mode (`zpocket md`) built on
//! `zbiokit_commons.io.traj` (XTC, TRR, DCD, NetCDF, GRO) and
//! `zbiokit_commons.thread.{parallelForRange, OrderedEmitter}`.

const std = @import("std");
const commons = @import("zbiokit_commons");
const traj_io = commons.io.traj;
const thread = commons.thread;
const cli = @import("../cli.zig");
const params_mod = @import("../model/params.zig");
const sv = @import("../model/structure_view.zig");
const loader = @import("../io/loader.zig");
const json_io = @import("../io/json.zig");
const table_io = @import("../io/table.zig");
const pipeline = @import("pipeline.zig");

pub const MdParams = struct {
    pipeline_params: params_mod.PipelineParams = .{},
    output_path: ?[]const u8 = null,
    csv_path: ?[]const u8 = null,
    parquet_path: ?[]const u8 = null,
    traj_path: ?[]const u8 = null,
    topology_path: ?[]const u8 = null,
    list_path: ?[]const u8 = null,
    stride: u32 = 1,
    start_frame: u32 = 0,
    end_frame: ?u32 = null,
    n_threads: u32 = 0,
};

const TrajectoryFormat = enum { xtc, trr, dcd, nc };

const md_usage_text =
    \\Usage: zpocket md [options] -t <traj.xtc|.trr|.dcd|.nc> <topology.pdb|.cif|.bcif|.gro>
    \\       zpocket md [options] --list <frames.txt>
    \\
    \\  Process MD trajectory frames and output pocket results as JSON Lines,
    \\  with optional CSV / Snappy Parquet descriptor tables.
    \\
    \\Options:
    \\  -t <path>               Trajectory file (.xtc, .trr, .dcd, .nc, .ncdf)
    \\  --list <path>           File list of frame structure files (one per line)
    \\  -o, --output <path>     JSON Lines output file (default: stdout)
    \\  --csv <path>            CSV descriptor table output file
    \\  --parquet <path>        Snappy Parquet descriptor table output file
    \\  --method <name>         Detector engine (default: alpha_sphere)
    \\  --scorer <name>         Scoring model (default: auto; calibrated/zscore, geometric for kvfinder, sitemap for sitemap)
    \\  --threads <N>           Worker threads (default: auto CPU count)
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

pub fn detectTrajectoryFormat(path: []const u8) ?TrajectoryFormat {
    if (std.ascii.endsWithIgnoreCase(path, ".xtc")) return .xtc;
    if (std.ascii.endsWithIgnoreCase(path, ".trr")) return .trr;
    if (std.ascii.endsWithIgnoreCase(path, ".dcd")) return .dcd;
    if (std.ascii.endsWithIgnoreCase(path, ".nc") or std.ascii.endsWithIgnoreCase(path, ".ncdf")) return .nc;
    return null;
}

fn shouldProcessFrame(frame_idx: u32, p: MdParams) bool {
    if (frame_idx < p.start_frame) return false;
    if (p.end_frame) |ef| if (frame_idx > ef) return false;
    return (frame_idx - p.start_frame) % p.stride == 0;
}

pub fn runMd(allocator: std.mem.Allocator, io: std.Io, raw_args: []const []const u8) !void {
    var mp = MdParams{};
    var scorer_explicit = false;
    var positional: std.ArrayList([]const u8) = .empty;
    defer positional.deinit(allocator);

    var i: usize = 0;
    while (i < raw_args.len) : (i += 1) {
        const arg = raw_args[i];
        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            var buf: [2048]u8 = undefined;
            var w = std.Io.File.stdout().writerStreaming(io, &buf);
            try w.interface.writeAll(md_usage_text);
            try w.interface.flush();
            return;
        } else if (cli.eql(arg, "-t")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -t");
            mp.traj_path = raw_args[i];
        } else if (cli.eql(arg, "--list")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --list");
            mp.list_path = raw_args[i];
        } else if (cli.eql(arg, "-o") or cli.eql(arg, "--output")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -o/--output");
            mp.output_path = raw_args[i];
        } else if (cli.eql(arg, "--csv")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --csv");
            mp.csv_path = raw_args[i];
        } else if (cli.eql(arg, "--parquet")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --parquet");
            mp.parquet_path = raw_args[i];
        } else if (cli.eql(arg, "--method")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --method");
            mp.pipeline_params.detector = cli.parseDetector(raw_args[i]);
            if (!scorer_explicit) mp.pipeline_params.scorer = cli.defaultScorerForDetector(mp.pipeline_params.detector);
        } else if (cli.eql(arg, "--scorer")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --scorer");
            if (cli.isAutoScorer(raw_args[i])) {
                scorer_explicit = false;
                mp.pipeline_params.scorer = cli.defaultScorerForDetector(mp.pipeline_params.detector);
            } else {
                mp.pipeline_params.scorer = cli.parseScorer(raw_args[i]);
                scorer_explicit = true;
            }
        } else if (cli.eql(arg, "--threads")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --threads");
            mp.n_threads = cli.parseU32(raw_args[i], "--threads");
            if (mp.n_threads == 0) cli.fatal("--threads must be >= 1");
        } else if (cli.eql(arg, "--stride")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --stride");
            mp.stride = cli.parseU32(raw_args[i], "--stride");
            if (mp.stride == 0) cli.fatal("--stride must be >= 1");
        } else if (cli.eql(arg, "--start")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --start");
            mp.start_frame = cli.parseU32(raw_args[i], "--start");
        } else if (cli.eql(arg, "--end")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --end");
            mp.end_frame = cli.parseU32(raw_args[i], "--end");
        } else if (cli.eql(arg, "-m") or cli.eql(arg, "--min-radius")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -m/--min-radius");
            mp.pipeline_params.alpha_sphere.min_alpha_radius = cli.parseF64(raw_args[i], "-m/--min-radius");
        } else if (cli.eql(arg, "-M") or cli.eql(arg, "--max-radius")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -M/--max-radius");
            mp.pipeline_params.alpha_sphere.max_alpha_radius = cli.parseF64(raw_args[i], "-M/--max-radius");
        } else if (cli.eql(arg, "-d") or cli.eql(arg, "--distance")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -d/--distance");
            mp.pipeline_params.alpha_sphere.clustering_distance = cli.parseF64(raw_args[i], "-d/--distance");
        } else if (cli.eql(arg, "-n") or cli.eql(arg, "--min-spheres")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -n/--min-spheres");
            mp.pipeline_params.alpha_sphere.min_spheres_per_pocket = cli.parseU32(raw_args[i], "-n/--min-spheres");
        } else if (arg.len > 0 and arg[0] == '-') {
            cli.fatal("unknown option in md subcommand");
        } else {
            try positional.append(allocator, arg);
        }
    }

    if (!scorer_explicit) {
        mp.pipeline_params.scorer = cli.defaultScorerForDetector(mp.pipeline_params.detector);
    }
    mp.pipeline_params.validate() catch cli.fatal("invalid pipeline parameters");

    if (mp.list_path != null and mp.traj_path != null) {
        cli.fatal("cannot combine -t and --list");
    }
    if (mp.list_path) |lp| {
        try runFrameListMode(allocator, io, lp, mp);
    } else if (mp.traj_path) |tp| {
        if (positional.items.len == 0) cli.fatal("missing topology file for -t trajectory mode");
        mp.topology_path = positional.items[0];
        try runTrajectoryMode(allocator, io, tp, mp.topology_path.?, mp);
    } else {
        cli.fatal("md requires either -t <trajectory> <topology> or --list <frames.txt>");
    }
}

const PreReadFrame = struct {
    frame_idx: u32,
    step: i32,
    time_ps: f32,
    x: []f64,
    y: []f64,
    z: []f64,

    fn deinit(self: *PreReadFrame, allocator: std.mem.Allocator) void {
        allocator.free(self.x);
        allocator.free(self.y);
        allocator.free(self.z);
    }
};

fn copyFrameF64(allocator: std.mem.Allocator, f: *const traj_io.types.Frame, frame_idx: u32) !PreReadFrame {
    const n = f.nAtoms();
    const xs = try allocator.alloc(f64, n);
    errdefer allocator.free(xs);
    const ys = try allocator.alloc(f64, n);
    errdefer allocator.free(ys);
    const zs = try allocator.alloc(f64, n);
    errdefer allocator.free(zs);
    for (0..n) |k| {
        xs[k] = @floatCast(f.x[k]);
        ys[k] = @floatCast(f.y[k]);
        zs[k] = @floatCast(f.z[k]);
    }
    return .{
        .frame_idx = frame_idx,
        .step = f.step,
        .time_ps = f.time,
        .x = xs,
        .y = ys,
        .z = zs,
    };
}

fn readFrames(
    allocator: std.mem.Allocator,
    io: std.Io,
    traj_path: []const u8,
    fmt: TrajectoryFormat,
    expected_atoms: usize,
    mp: MdParams,
) ![]PreReadFrame {
    var frames: std.ArrayList(PreReadFrame) = .empty;
    errdefer {
        for (frames.items) |*f| f.deinit(allocator);
        frames.deinit(allocator);
    }

    switch (fmt) {
        .xtc => {
            var reader = try traj_io.xtc.XtcReader.open(io, allocator, traj_path);
            defer reader.deinit();
            if (reader.frame.nAtoms() != expected_atoms) return error.AtomCountMismatch;
            var fi: u32 = 0;
            while (try reader.next()) |frame| {
                if (shouldProcessFrame(fi, mp)) try frames.append(allocator, try copyFrameF64(allocator, frame, fi));
                fi += 1;
            }
        },
        .trr => {
            var reader = try traj_io.trr.TrrReader.open(io, allocator, traj_path);
            defer reader.deinit();
            if (reader.frame.nAtoms() != expected_atoms) return error.AtomCountMismatch;
            var fi: u32 = 0;
            while (try reader.next()) |frame| {
                if (shouldProcessFrame(fi, mp)) try frames.append(allocator, try copyFrameF64(allocator, frame, fi));
                fi += 1;
            }
        },
        .dcd => {
            var reader = try traj_io.dcd.DcdReader.open(io, allocator, traj_path);
            defer reader.deinit();
            if (reader.nAtoms() != expected_atoms) return error.AtomCountMismatch;
            var fi: u32 = 0;
            while (try reader.next()) |frame| {
                if (shouldProcessFrame(fi, mp)) try frames.append(allocator, try copyFrameF64(allocator, frame, fi));
                fi += 1;
            }
        },
        .nc => {
            var reader = try traj_io.nc.NcReader.open(io, allocator, traj_path);
            defer reader.deinit();
            if (reader.frame.nAtoms() != expected_atoms) return error.AtomCountMismatch;
            var fi: u32 = 0;
            while (try reader.next()) |frame| {
                if (shouldProcessFrame(fi, mp)) try frames.append(allocator, try copyFrameF64(allocator, frame, fi));
                fi += 1;
            }
        },
    }

    return frames.toOwnedSlice(allocator);
}

fn runTrajectoryMode(
    allocator: std.mem.Allocator,
    io: std.Io,
    traj_path: []const u8,
    topo_path: []const u8,
    mp: MdParams,
) !void {
    const fmt = detectTrajectoryFormat(traj_path) orelse cli.fatal("unrecognized trajectory format (expected .xtc, .trr, .dcd, or .nc)");

    var topo = try loader.loadFile(allocator, io, topo_path, .{});
    defer topo.deinit();
    const base_view = topo.detectionView();

    const frames = try readFrames(allocator, io, traj_path, fmt, base_view.atomCount(), mp);
    defer {
        for (frames) |*f| f.deinit(allocator);
        allocator.free(frames);
    }

    var out_file: ?std.Io.File = null;
    defer if (out_file) |f| f.close(io);
    if (mp.output_path) |path| out_file = try std.Io.Dir.cwd().createFile(io, path, .{});
    var out_buf: [65536]u8 = undefined;
    var fw = if (out_file) |f| f.writerStreaming(io, &out_buf) else undefined;
    var sw = if (out_file == null) std.Io.File.stdout().writerStreaming(io, &out_buf) else undefined;
    const out_iface: *std.Io.Writer = if (out_file != null) &fw.interface else &sw.interface;

    var emitter = thread.OrderedEmitter.init(allocator, io, out_iface);
    defer emitter.deinit();

    const want_table = mp.csv_path != null or mp.parquet_path != null;
    const per_frame_rows = try allocator.alloc([]table_io.PocketRow, if (want_table) frames.len else 0);
    defer {
        for (per_frame_rows) |rs| if (rs.len > 0) allocator.free(rs);
        allocator.free(per_frame_rows);
    }
    @memset(per_frame_rows, &.{});

    const Ctx = struct {
        allocator: std.mem.Allocator,
        io: std.Io,
        entry_id: []const u8,
        base_view: sv.StructureView,
        frames: []const PreReadFrame,
        params: params_mod.PipelineParams,
        emitter: *thread.OrderedEmitter,
        per_frame_rows: [][]table_io.PocketRow,
        want_table: bool,

        fn work(c: @This(), start: usize, end: usize) void {
            for (start..end) |k| {
                const fr = c.frames[k];
                var timer = cli.Timer.start(c.io);
                var frame_view = c.base_view;
                frame_view.x = fr.x;
                frame_view.y = fr.y;
                frame_view.z = fr.z;

                var p = c.params;
                p.n_threads = 1;

                var line_aw: std.Io.Writer.Allocating = .init(c.allocator);
                defer line_aw.deinit();

                if (pipeline.detectPockets(c.allocator, frame_view, frame_view, p)) |*res_ptr| {
                    var res = res_ptr.*;
                    defer res.deinit();
                    json_io.writeMdLine(&line_aw.writer, fr.frame_idx, fr.step, fr.time_ps, &res, timer.elapsedMs()) catch {};
                    c.emitter.emit(k, line_aw.written()) catch {};
                    if (c.want_table and res.pockets.len > 0) {
                        if (c.allocator.alloc(table_io.PocketRow, res.pockets.len)) |rows| {
                            for (res.pockets, rows) |pk, *dst| {
                                dst.* = table_io.rowFromPocket(c.entry_id, @intCast(fr.frame_idx), pk, res.scorer.name());
                            }
                            c.per_frame_rows[k] = rows;
                        } else |_| {}
                    }
                } else |err| {
                    json_io.writeMdError(&line_aw.writer, fr.frame_idx, @errorName(err)) catch {};
                    c.emitter.emit(k, line_aw.written()) catch {};
                }
            }
        }
    };

    try thread.parallelForRange(
        allocator,
        frames.len,
        .{ .n_threads = mp.n_threads, .chunk_size = 1 },
        Ctx{
            .allocator = allocator,
            .io = io,
            .entry_id = topo.entry_id,
            .base_view = base_view,
            .frames = frames,
            .params = mp.pipeline_params,
            .emitter = &emitter,
            .per_frame_rows = per_frame_rows,
            .want_table = want_table,
        },
        Ctx.work,
    );

    try out_iface.flush();
    if (want_table) try writeTables(allocator, io, mp, per_frame_rows);
}

fn runFrameListMode(allocator: std.mem.Allocator, io: std.Io, list_path: []const u8, mp: MdParams) !void {
    const bytes = try std.Io.Dir.cwd().readFileAlloc(io, list_path, allocator, .limited(64 * 1024 * 1024));
    defer allocator.free(bytes);

    var selected: std.ArrayList(struct { frame_idx: u32, path: []u8 }) = .empty;
    defer {
        for (selected.items) |it| allocator.free(it.path);
        selected.deinit(allocator);
    }

    var fi: u32 = 0;
    var lines = std.mem.splitScalar(u8, bytes, '\n');
    while (lines.next()) |raw| {
        const line = std.mem.trim(u8, raw, " \t\r");
        if (line.len == 0 or line[0] == '#') continue;
        if (shouldProcessFrame(fi, mp)) {
            try selected.append(allocator, .{ .frame_idx = fi, .path = try allocator.dupe(u8, line) });
        }
        fi += 1;
    }

    var out_file: ?std.Io.File = null;
    defer if (out_file) |f| f.close(io);
    if (mp.output_path) |path| out_file = try std.Io.Dir.cwd().createFile(io, path, .{});
    var out_buf: [65536]u8 = undefined;
    var fw = if (out_file) |f| f.writerStreaming(io, &out_buf) else undefined;
    var sw = if (out_file == null) std.Io.File.stdout().writerStreaming(io, &out_buf) else undefined;
    const out_iface: *std.Io.Writer = if (out_file != null) &fw.interface else &sw.interface;

    var emitter = thread.OrderedEmitter.init(allocator, io, out_iface);
    defer emitter.deinit();

    const want_table = mp.csv_path != null or mp.parquet_path != null;
    const per_frame_rows = try allocator.alloc([]table_io.PocketRow, if (want_table) selected.items.len else 0);
    defer {
        for (per_frame_rows) |rs| if (rs.len > 0) allocator.free(rs);
        allocator.free(per_frame_rows);
    }
    @memset(per_frame_rows, &.{});

    const Item = @TypeOf(selected.items[0]);
    const Ctx = struct {
        allocator: std.mem.Allocator,
        io: std.Io,
        items: []const Item,
        params: params_mod.PipelineParams,
        emitter: *thread.OrderedEmitter,
        per_frame_rows: [][]table_io.PocketRow,
        want_table: bool,

        fn work(c: @This(), start: usize, end: usize) void {
            for (start..end) |k| {
                const it = c.items[k];
                var timer = cli.Timer.start(c.io);
                var line_aw: std.Io.Writer.Allocating = .init(c.allocator);
                defer line_aw.deinit();

                var loaded = loader.loadFile(c.allocator, c.io, it.path, .{}) catch |err| {
                    json_io.writeMdError(&line_aw.writer, it.frame_idx, @errorName(err)) catch {};
                    c.emitter.emit(k, line_aw.written()) catch {};
                    continue;
                };
                defer loaded.deinit();

                var p = c.params;
                p.n_threads = 1;
                if (pipeline.detectPockets(c.allocator, loaded.detectionView(), loaded.sasaView(), p)) |*res_ptr| {
                    var res = res_ptr.*;
                    defer res.deinit();
                    json_io.writeMdListLine(&line_aw.writer, it.frame_idx, it.path, &res, timer.elapsedMs()) catch {};
                    c.emitter.emit(k, line_aw.written()) catch {};
                    if (c.want_table and res.pockets.len > 0) {
                        if (c.allocator.alloc(table_io.PocketRow, res.pockets.len)) |rows| {
                            for (res.pockets, rows) |pk, *dst| {
                                dst.* = table_io.rowFromPocket(it.path, @intCast(it.frame_idx), pk, res.scorer.name());
                            }
                            c.per_frame_rows[k] = rows;
                        } else |_| {}
                    }
                } else |err| {
                    json_io.writeMdError(&line_aw.writer, it.frame_idx, @errorName(err)) catch {};
                    c.emitter.emit(k, line_aw.written()) catch {};
                }
            }
        }
    };

    try thread.parallelForRange(
        allocator,
        selected.items.len,
        .{ .n_threads = mp.n_threads, .chunk_size = 1 },
        Ctx{
            .allocator = allocator,
            .io = io,
            .items = selected.items,
            .params = mp.pipeline_params,
            .emitter = &emitter,
            .per_frame_rows = per_frame_rows,
            .want_table = want_table,
        },
        Ctx.work,
    );

    try out_iface.flush();
    if (want_table) try writeTables(allocator, io, mp, per_frame_rows);
}

fn writeTables(
    allocator: std.mem.Allocator,
    io: std.Io,
    mp: MdParams,
    per_frame_rows: []const []table_io.PocketRow,
) !void {
    var all_rows: std.ArrayList(table_io.PocketRow) = .empty;
    defer all_rows.deinit(allocator);
    for (per_frame_rows) |rs| try all_rows.appendSlice(allocator, rs);

    if (mp.csv_path) |cp| {
        const f = try std.Io.Dir.cwd().createFile(io, cp, .{});
        defer f.close(io);
        var buf: [65536]u8 = undefined;
        var fw = f.writerStreaming(io, &buf);
        try table_io.writeCsvHeader(&fw.interface);
        for (all_rows.items) |row| try table_io.writeCsvRow(&fw.interface, row);
        try fw.interface.flush();
    }
    if (mp.parquet_path) |pp| {
        const f = try std.Io.Dir.cwd().createFile(io, pp, .{});
        defer f.close(io);
        var buf: [65536]u8 = undefined;
        var fw = f.writerStreaming(io, &buf);
        try table_io.writeParquet(allocator, &fw.interface, all_rows.items);
        try fw.interface.flush();
    }
}

test "detectTrajectoryFormat supports XTC, TRR, DCD, NetCDF" {
    try std.testing.expectEqual(TrajectoryFormat.xtc, detectTrajectoryFormat("traj.xtc").?);
    try std.testing.expectEqual(TrajectoryFormat.trr, detectTrajectoryFormat("traj.trr").?);
    try std.testing.expectEqual(TrajectoryFormat.dcd, detectTrajectoryFormat("traj.dcd").?);
    try std.testing.expectEqual(TrajectoryFormat.nc, detectTrajectoryFormat("traj.nc").?);
    try std.testing.expectEqual(TrajectoryFormat.nc, detectTrajectoryFormat("traj.ncdf").?);
    try std.testing.expectEqual(@as(?TrajectoryFormat, null), detectTrajectoryFormat("traj.pdb"));
}

test "md trajectory readers open test_data/1l2y.xtc and 1l2y.dcd" {
    const alloc = std.testing.allocator;
    {
        var xr = traj_io.xtc.XtcReader.open(std.testing.io, alloc, "test_data/1l2y.xtc") catch return error.SkipZigTest;
        defer xr.deinit();
        const f = (try xr.next()).?;
        try std.testing.expect(f.nAtoms() > 0);
    }
    {
        var dr = traj_io.dcd.DcdReader.open(std.testing.io, alloc, "test_data/1l2y.dcd") catch return error.SkipZigTest;
        defer dr.deinit();
        const f = (try dr.next()).?;
        try std.testing.expect(f.nAtoms() > 0);
    }
}
