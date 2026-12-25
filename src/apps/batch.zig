//! Parallel batch pocket detection built on `zbiokit_commons.thread.{runBatch, OrderedEmitter}`.
//!
//! Supports PDB, mmCIF, BinaryCIF (+ `.gz`/`.zst`/`.lz4`), LPT file-size scheduling,
//! fault-tolerant JSON Lines output, and optional Snappy-compressed Apache Parquet / CSV tables.

const std = @import("std");
const commons = @import("zbiokit_commons");
const thread = commons.thread;
const cli = @import("../cli.zig");
const params_mod = @import("../model/params.zig");
const loader = @import("../io/loader.zig");
const json_io = @import("../io/json.zig");
const table_io = @import("../io/table.zig");
const pipeline = @import("pipeline.zig");

pub const BatchParams = struct {
    pipeline_params: params_mod.PipelineParams = .{},
    output_path: ?[]const u8 = null,
    parquet_path: ?[]const u8 = null,
    csv_path: ?[]const u8 = null,
    n_threads: u32 = 0,
};

const batch_usage_text =
    \\Usage: zpocket batch [options] <file1> [file2 ...]
    \\       zpocket batch [options] --list <filelist.txt>
    \\       zpocket batch [options] --dir <directory>
    \\
    \\  Process multiple structures (.pdb/.cif/.mmcif/.bcif + .gz/.zst/.lz4)
    \\  with LPT multi-threaded scheduling and deterministic input-ordered output.
    \\
    \\Options:
    \\  --list <path>           File containing input paths (one per line, # comments)
    \\  --dir <path>            Process all structure files in directory (sorted)
    \\  -o, --output <path>     JSON Lines output file (default: stdout)
    \\  --parquet <path>        Write flat Snappy Parquet summary table
    \\  --csv <path>            Write flat CSV summary table
    \\  --method <name>         Detector engine (default: alpha_sphere)
    \\  --scorer <name>         Scoring model (default: auto; calibrated/zscore, geometric for kvfinder, sitemap for sitemap)
    \\  --threads <N>           Worker threads (default: auto CPU count)
    \\  -m, --min-radius <f64>  Min alpha sphere radius (default: 3.4)
    \\  -M, --max-radius <f64>  Max alpha sphere radius (default: 6.2)
    \\  -d, --distance <f64>    Clustering distance (default: 2.4)
    \\  -n, --min-spheres <u32> Min spheres per pocket (default: 15)
    \\  --volume exact|mc       Pocket volume method (default: exact)
    \\  -h, --help              Show this help message
    \\
;

const BatchItemResult = struct {
    allocator: std.mem.Allocator,
    entry_id: []u8,
    jsonl_line: []u8,
    rows: []table_io.PocketRow,

    fn deinit(self: *BatchItemResult) void {
        self.allocator.free(self.entry_id);
        self.allocator.free(self.jsonl_line);
        self.allocator.free(self.rows);
    }
};

pub fn runBatch(allocator: std.mem.Allocator, io: std.Io, raw_args: []const []const u8) !void {
    var bp = BatchParams{};
    var scorer_explicit = false;
    var list_path: ?[]const u8 = null;
    var dir_path: ?[]const u8 = null;
    var positional: std.ArrayList([]const u8) = .empty;
    defer positional.deinit(allocator);

    var i: usize = 0;
    while (i < raw_args.len) : (i += 1) {
        const arg = raw_args[i];
        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            var buf: [2048]u8 = undefined;
            var w = std.Io.File.stdout().writerStreaming(io, &buf);
            try w.interface.writeAll(batch_usage_text);
            try w.interface.flush();
            return;
        } else if (cli.eql(arg, "--list")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --list");
            list_path = raw_args[i];
        } else if (cli.eql(arg, "--dir")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --dir");
            dir_path = raw_args[i];
        } else if (cli.eql(arg, "-o") or cli.eql(arg, "--output")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -o/--output");
            bp.output_path = raw_args[i];
        } else if (cli.eql(arg, "--parquet")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --parquet");
            bp.parquet_path = raw_args[i];
        } else if (cli.eql(arg, "--csv")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --csv");
            bp.csv_path = raw_args[i];
        } else if (cli.eql(arg, "--method")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --method");
            bp.pipeline_params.detector = cli.parseDetector(raw_args[i]);
            if (!scorer_explicit) bp.pipeline_params.scorer = cli.defaultScorerForDetector(bp.pipeline_params.detector);
        } else if (cli.eql(arg, "--scorer")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --scorer");
            if (cli.isAutoScorer(raw_args[i])) {
                scorer_explicit = false;
                bp.pipeline_params.scorer = cli.defaultScorerForDetector(bp.pipeline_params.detector);
            } else {
                bp.pipeline_params.scorer = cli.parseScorer(raw_args[i]);
                scorer_explicit = true;
            }
        } else if (cli.eql(arg, "--threads")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --threads");
            bp.n_threads = cli.parseU32(raw_args[i], "--threads");
            if (bp.n_threads == 0) cli.fatal("--threads must be >= 1");
        } else if (cli.eql(arg, "-m") or cli.eql(arg, "--min-radius")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -m/--min-radius");
            bp.pipeline_params.alpha_sphere.min_alpha_radius = cli.parseF64(raw_args[i], "-m/--min-radius");
        } else if (cli.eql(arg, "-M") or cli.eql(arg, "--max-radius")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -M/--max-radius");
            bp.pipeline_params.alpha_sphere.max_alpha_radius = cli.parseF64(raw_args[i], "-M/--max-radius");
        } else if (cli.eql(arg, "-d") or cli.eql(arg, "--distance")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -d/--distance");
            bp.pipeline_params.alpha_sphere.clustering_distance = cli.parseF64(raw_args[i], "-d/--distance");
        } else if (cli.eql(arg, "-n") or cli.eql(arg, "--min-spheres")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -n/--min-spheres");
            bp.pipeline_params.alpha_sphere.min_spheres_per_pocket = cli.parseU32(raw_args[i], "-n/--min-spheres");
        } else if (cli.eql(arg, "--volume")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --volume");
            if (cli.eql(raw_args[i], "exact")) {
                bp.pipeline_params.alpha_sphere.volume_method = .exact;
            } else if (cli.eql(raw_args[i], "mc")) {
                bp.pipeline_params.alpha_sphere.volume_method = .monte_carlo;
            } else cli.fatal("--volume must be 'exact' or 'mc'");
        } else if (arg.len > 0 and arg[0] == '-') {
            cli.fatal("unknown option in batch subcommand");
        } else {
            try positional.append(allocator, arg);
        }
    }

    if (!scorer_explicit) {
        bp.pipeline_params.scorer = cli.defaultScorerForDetector(bp.pipeline_params.detector);
    }
    bp.pipeline_params.validate() catch cli.fatal("invalid pipeline parameters");

    var file_list: std.ArrayList([]u8) = .empty;
    defer {
        for (file_list.items) |p| allocator.free(p);
        file_list.deinit(allocator);
    }

    for (positional.items) |p| try file_list.append(allocator, try allocator.dupe(u8, p));
    if (list_path) |lp| try readFileList(allocator, io, lp, &file_list);
    if (dir_path) |dp| try scanDirectory(allocator, io, dp, &file_list);

    if (file_list.items.len == 0) cli.fatal("no input files specified for batch");

    // Collect file sizes for LPT scheduling (largest structures start first).
    const weights = try allocator.alloc(u64, file_list.items.len);
    defer allocator.free(weights);
    for (file_list.items, weights) |path, *w| {
        const st = std.Io.Dir.cwd().statFile(io, path, .{}) catch {
            w.* = 1;
            continue;
        };
        w.* = st.size;
    }

    // Prepare JSONL output stream.
    var out_file: ?std.Io.File = null;
    defer if (out_file) |f| f.close(io);
    if (bp.output_path) |path| {
        out_file = try std.Io.Dir.cwd().createFile(io, path, .{});
    }
    var out_buf: [65536]u8 = undefined;
    var file_writer = if (out_file) |f| f.writerStreaming(io, &out_buf) else undefined;
    var stdout_writer = if (out_file == null) std.Io.File.stdout().writerStreaming(io, &out_buf) else undefined;
    const out_iface: *std.Io.Writer = if (out_file != null) &file_writer.interface else &stdout_writer.interface;

    var emitter = thread.OrderedEmitter.init(allocator, io, out_iface);
    defer emitter.deinit();

    const want_table = bp.parquet_path != null or bp.csv_path != null;
    const Ctx = struct {
        allocator: std.mem.Allocator,
        io: std.Io,
        params: params_mod.PipelineParams,
        emitter: *thread.OrderedEmitter,
        want_table: bool,

        fn work(c: @This(), idx: usize, path: []u8) anyerror!BatchItemResult {
            var timer = cli.Timer.start(c.io);
            var line_aw: std.Io.Writer.Allocating = .init(c.allocator);
            defer line_aw.deinit();

            var loaded = loader.loadFile(c.allocator, c.io, path, .{}) catch |err| {
                try json_io.writeBatchError(&line_aw.writer, path, @errorName(err));
                try c.emitter.emit(idx, line_aw.written());
                return err;
            };
            defer loaded.deinit();

            var per_file_params = c.params;
            per_file_params.n_threads = 1; // outer batch parallelism
            var res = pipeline.detectPockets(c.allocator, loaded.detectionView(), loaded.sasaView(), per_file_params) catch |err| {
                try json_io.writeBatchError(&line_aw.writer, path, @errorName(err));
                try c.emitter.emit(idx, line_aw.written());
                return err;
            };
            defer res.deinit();

            const elapsed_ms = timer.elapsedMs();
            try json_io.writeBatchLine(&line_aw.writer, path, &res, elapsed_ms);
            try c.emitter.emit(idx, line_aw.written());

            const entry_id = try c.allocator.dupe(u8, loaded.entry_id);
            errdefer c.allocator.free(entry_id);
            var rows: []table_io.PocketRow = &.{};
            if (c.want_table and res.pockets.len > 0) {
                rows = try c.allocator.alloc(table_io.PocketRow, res.pockets.len);
                for (res.pockets, rows) |p, *dst| {
                    dst.* = table_io.rowFromPocket(entry_id, 0, p, res.scorer.name());
                }
            }
            return .{
                .allocator = c.allocator,
                .entry_id = entry_id,
                .jsonl_line = try c.allocator.alloc(u8, 0),
                .rows = rows,
            };
        }
    };

    var outcome = try thread.runBatch(
        []u8,
        BatchItemResult,
        allocator,
        file_list.items,
        weights,
        .{ .n_threads = bp.n_threads },
        Ctx{
            .allocator = allocator,
            .io = io,
            .params = bp.pipeline_params,
            .emitter = &emitter,
            .want_table = want_table,
        },
        Ctx.work,
    );
    defer {
        for (outcome.results) |*mr| {
            if (mr.*) |*r| r.deinit();
        }
        outcome.deinit();
    }

    try out_iface.flush();

    if (want_table) {
        var all_rows: std.ArrayList(table_io.PocketRow) = .empty;
        defer all_rows.deinit(allocator);
        for (outcome.results) |mr| {
            if (mr) |r| try all_rows.appendSlice(allocator, r.rows);
        }
        if (bp.csv_path) |cp| {
            const f = try std.Io.Dir.cwd().createFile(io, cp, .{});
            defer f.close(io);
            var cbuf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &cbuf);
            try table_io.writeCsvHeader(&fw.interface);
            for (all_rows.items) |row| try table_io.writeCsvRow(&fw.interface, row);
            try fw.interface.flush();
        }
        if (bp.parquet_path) |pp| {
            const f = try std.Io.Dir.cwd().createFile(io, pp, .{});
            defer f.close(io);
            var pbuf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &pbuf);
            try table_io.writeParquet(allocator, &fw.interface, all_rows.items);
            try fw.interface.flush();
        }
    }

    cli.stderrPrint("batch complete: {d} succeeded, {d} failed\n", .{ outcome.succeeded, outcome.failed });
}

fn readFileList(allocator: std.mem.Allocator, io: std.Io, path: []const u8, out: *std.ArrayList([]u8)) !void {
    const bytes = try std.Io.Dir.cwd().readFileAlloc(io, path, allocator, .limited(64 * 1024 * 1024));
    defer allocator.free(bytes);
    var lines = std.mem.splitScalar(u8, bytes, '\n');
    while (lines.next()) |raw| {
        const line = std.mem.trim(u8, raw, " \t\r");
        if (line.len == 0 or line[0] == '#') continue;
        try out.append(allocator, try allocator.dupe(u8, line));
    }
}

fn isStructureFile(name: []const u8) bool {
    const base = commons.io.compress.stripExtension(name);
    return std.ascii.endsWithIgnoreCase(base, ".pdb") or
        std.ascii.endsWithIgnoreCase(base, ".ent") or
        std.ascii.endsWithIgnoreCase(base, ".cif") or
        std.ascii.endsWithIgnoreCase(base, ".mmcif") or
        std.ascii.endsWithIgnoreCase(base, ".bcif");
}

fn scanDirectory(allocator: std.mem.Allocator, io: std.Io, dir_path: []const u8, out: *std.ArrayList([]u8)) !void {
    var dir = try std.Io.Dir.cwd().openDir(io, dir_path, .{ .iterate = true });
    defer dir.close(io);
    var names: std.ArrayList([]u8) = .empty;
    defer {
        for (names.items) |n| allocator.free(n);
        names.deinit(allocator);
    }
    var it = dir.iterate();
    while (try it.next(io)) |entry| {
        if (entry.kind != .file) continue;
        if (!isStructureFile(entry.name)) continue;
        try names.append(allocator, try allocator.dupe(u8, entry.name));
    }
    std.mem.sort([]u8, names.items, {}, struct {
        fn lt(_: void, a: []u8, b: []u8) bool {
            return std.mem.order(u8, a, b) == .lt;
        }
    }.lt);
    for (names.items) |name| {
        const full = try std.fs.path.join(allocator, &.{ dir_path, name });
        try out.append(allocator, full);
    }
}
