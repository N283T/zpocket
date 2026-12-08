//! Batch processing mode for zpocket.
//!
//! Processes multiple PDB/mmCIF/JSON files and outputs results as JSON Lines
//! (one JSON object per line). Supports parallel processing via `--threads`.
//! Fault-tolerant: a single file failure emits an error JSON line and
//! processing continues.
//!
//! Usage:
//!   zpocket batch [options] <file1.pdb> [file2.pdb ...]
//!   zpocket batch [options] --list <filelist.txt>
//!   zpocket batch [options] --dir <directory>

const std = @import("std");
const zpocket = @import("root.zig");
const cli = @import("cli.zig");
const types = @import("types.zig");
const thread_pool_mod = @import("thread_pool.zig");

pub const BatchParams = struct {
    pipeline_params: types.PipelineParams = .{},
    output_path: ?[]const u8 = null, // null = stdout
    n_threads: u32 = 0, // 0 = auto-detect CPU count
};

const batch_usage_text =
    \\Usage: zpocket batch [options] <file1.pdb> [file2.pdb ...]
    \\       zpocket batch [options] --list <filelist.txt>
    \\       zpocket batch [options] --dir <directory>
    \\
    \\  Process multiple structures and output results as JSON Lines.
    \\
    \\Options:
    \\  --list <path>           Read file paths from a text file (one per line, # comments)
    \\  --dir <path>            Process all PDB/mmCIF files in directory (non-recursive)
    \\  -o, --output <path>     Output file (default: stdout)
    \\  --threads <N>           Number of threads (default: auto-detect CPU count)
    \\  -m, --min-radius <f64>  Min alpha sphere radius (default: 3.4)
    \\  -M, --max-radius <f64>  Max alpha sphere radius (default: 6.2)
    \\  -d, --distance <f64>    Clustering distance (default: 2.4)
    \\  -n, --min-spheres <u32> Min spheres per pocket (default: 15)
    \\  -h, --help              Show this help message
    \\
;

/// Entry point for `zpocket batch ...`. Parses batch-specific args and runs the batch loop.
pub fn runBatch(allocator: std.mem.Allocator, io: std.Io, raw_args: []const []const u8) !void {
    var params = BatchParams{};
    var list_path: ?[]const u8 = null;
    var dir_path: ?[]const u8 = null;
    var positional: std.ArrayListUnmanaged([]const u8) = .empty;
    defer positional.deinit(allocator);

    // Parse batch-specific arguments (raw_args excludes argv[0] and "batch").
    var i: usize = 0;
    while (i < raw_args.len) : (i += 1) {
        const arg = raw_args[i];

        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            try printBatchUsage(io);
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
            params.output_path = raw_args[i];
        } else if (cli.eql(arg, "--threads")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --threads");
            const v = cli.parseU32(raw_args[i], "--threads");
            if (v == 0) cli.fatal("--threads must be >= 1");
            params.n_threads = v;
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

    // Build file list from the various input sources.
    var file_paths: std.ArrayListUnmanaged([]const u8) = .empty;
    defer file_paths.deinit(allocator);

    // Track which entries are owned allocations so we can free them.
    var owned_strings: std.ArrayListUnmanaged([]const u8) = .empty;
    defer {
        for (owned_strings.items) |s| allocator.free(s);
        owned_strings.deinit(allocator);
    }

    // Add positional args (borrowed, not owned).
    for (positional.items) |p| {
        try file_paths.append(allocator, p);
    }

    // Expand --list file.
    if (list_path) |lp| {
        try expandFileList(allocator, io, lp, &file_paths, &owned_strings);
    }

    // Expand --dir.
    if (dir_path) |dp| {
        try expandDirectory(allocator, io, dp, &file_paths, &owned_strings);
    }

    if (file_paths.items.len == 0) {
        cli.fatal("no input files specified");
    }

    // Run batch processing.
    try processBatch(allocator, io, file_paths.items, params);
}

// ===== Parallel Processing Types =====

/// Result of processing a single file (used in parallel mode).
const FileResult = struct {
    json_bytes: []const u8, // serialized JSON line (owned by result allocator)
    is_error: bool,
    elapsed_ns: u64,
    path: []const u8, // borrowed from file_paths
};

/// Shared context for parallel batch workers.
const BatchContext = struct {
    file_paths: []const []const u8,
    pipeline_params: types.PipelineParams,
    results: []FileResult,
    result_allocator: std.mem.Allocator,
    io: std.Io,
};

/// Process a single file and return serialized JSON bytes.
///
/// `work_allocator` is used for temporary allocations (file I/O, parsing, pipeline).
/// `result_allocator` owns the returned bytes (must outlive `work_allocator`).
fn processOneFileToBytes(
    work_allocator: std.mem.Allocator,
    io: std.Io,
    result_allocator: std.mem.Allocator,
    path: []const u8,
    params: types.PipelineParams,
) ![]const u8 {
    // Read the input file.
    const file_bytes = try std.Io.Dir.cwd().readFileAlloc(io, path, work_allocator, .limited(256 * 1024 * 1024));
    defer work_allocator.free(file_bytes);

    // Parse atom data.
    const format = cli.detectFormat(path);
    var atoms = switch (format) {
        .pdb => try zpocket.pdb_reader.parsePdbAtomData(work_allocator, file_bytes),
        .mmcif => try zpocket.mmcif_reader.parseMmcifAtomData(work_allocator, file_bytes),
        .json => try zpocket.json_reader.parseAtomData(work_allocator, file_bytes),
    };
    defer atoms.deinit();
    var sasa_atoms_owned = try cli.parseSasaAtoms(work_allocator, format, file_bytes);
    defer if (sasa_atoms_owned) |*sa| sa.deinit();
    const sasa_atoms = if (sasa_atoms_owned) |sa| sa else atoms;

    // Run the pocket-detection pipeline.
    var result = try zpocket.pipeline.detectPockets(work_allocator, atoms, sasa_atoms, params);
    defer result.deinit();

    // Serialize to JSON bytes using result_allocator so bytes outlive the arena.
    var out: std.Io.Writer.Allocating = .init(result_allocator);
    errdefer out.deinit();

    try zpocket.json_writer.writeBatchLine(&out.writer, path, result.pockets, result.spheres);

    return try out.toOwnedSlice();
}

/// Serialize a batch error JSON line to bytes.
fn formatBatchError(
    result_allocator: std.mem.Allocator,
    path: []const u8,
    error_name: []const u8,
) []const u8 {
    var out: std.Io.Writer.Allocating = .init(result_allocator);
    zpocket.json_writer.writeBatchError(&out.writer, path, error_name) catch {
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

/// Thread-safe OOM warning using std.debug.print which writes to stderr without io.
fn writeOomWarning() void {
    std.debug.print("OOM: cannot format error JSON\n", .{});
}

/// Worker function for parallel batch processing.
/// Processes files in [start..end) range, storing results in ctx.results.
fn batchWorker(ctx: BatchContext, start: usize, end: usize) void {
    // Per-worker arena for temporary allocations (file reading, parsing, pipeline).
    var arena = std.heap.ArenaAllocator.init(std.heap.page_allocator);
    defer arena.deinit();

    for (start..end) |idx| {
        defer _ = arena.reset(.retain_capacity);
        const timer = cli.Timer.startNow(ctx.io);
        const path = ctx.file_paths[idx];

        // Process file and capture JSON output as bytes.
        const json_bytes = processOneFileToBytes(
            arena.allocator(),
            ctx.io,
            ctx.result_allocator,
            path,
            ctx.pipeline_params,
        ) catch |err| {
            // Write error result.
            const err_bytes = formatBatchError(ctx.result_allocator, path, @errorName(err));
            ctx.results[idx] = .{
                .json_bytes = err_bytes,
                .is_error = true,
                .elapsed_ns = timer.read(ctx.io),
                .path = path,
            };
            continue;
        };

        ctx.results[idx] = .{
            .json_bytes = json_bytes,
            .is_error = false,
            .elapsed_ns = timer.read(ctx.io),
            .path = path,
        };
    }
}

/// Process a list of files, writing JSON Lines output.
/// Uses sequential processing for --threads 1, parallel otherwise.
fn processBatch(
    allocator: std.mem.Allocator,
    io: std.Io,
    file_paths: []const []const u8,
    params: BatchParams,
) !void {
    // Determine actual thread count.
    const actual_threads: u32 = if (params.n_threads == 0)
        @intCast(std.Thread.getCpuCount() catch 1)
    else
        params.n_threads;

    // Use sequential path for single thread or single file.
    if (actual_threads == 1 or file_paths.len <= 1) {
        return processBatchSequential(allocator, io, file_paths, params);
    }

    return processBatchParallel(allocator, io, file_paths, params, actual_threads);
}

/// Sequential batch processing (original behavior).
fn processBatchSequential(
    allocator: std.mem.Allocator,
    io: std.Io,
    file_paths: []const []const u8,
    params: BatchParams,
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

    const raw_file = out_file orelse std.Io.File.stdout();
    var out_buf: [65536]u8 = undefined;
    var writer = raw_file.writer(io, &out_buf);
    const w = &writer.interface;

    var success_count: usize = 0;
    const timer = cli.Timer.startNow(io);

    for (file_paths, 0..) |path, idx| {
        // Per-file timer.
        const file_timer = cli.Timer.startNow(io);

        cli.stderrPrint("[{d}/{d}] processing {s}...", .{ idx + 1, file_paths.len, path });

        // Process single file with error recovery.
        processOneFile(allocator, io, path, params.pipeline_params, w) catch |err| {
            // Write error JSON line and continue.
            zpocket.json_writer.writeBatchError(w, path, @errorName(err)) catch |write_err| {
                cli.stderrPrint(" write error: {s}\n", .{@errorName(write_err)});
                return write_err;
            };
            cli.stderrPrint(" error: {s}\n", .{@errorName(err)});
            continue;
        };

        success_count += 1;
        const elapsed_ns = file_timer.read(io);
        const elapsed_s = @as(f64, @floatFromInt(elapsed_ns)) / 1_000_000_000.0;
        cli.stderrPrint(" done ({d:.1}s)\n", .{elapsed_s});
    }

    // Flush output.
    try w.flush();

    // Print summary.
    printSummary(success_count, file_paths.len, io, timer);

    // Exit code: 1 if all files failed, 0 otherwise.
    if (success_count == 0) {
        std.process.exit(1);
    }
}

/// Parallel batch processing using thread pool.
fn processBatchParallel(
    allocator: std.mem.Allocator,
    io: std.Io,
    file_paths: []const []const u8,
    params: BatchParams,
    actual_threads: u32,
) !void {
    // Allocate results array indexed by file position.
    const results = try allocator.alloc(FileResult, file_paths.len);
    defer {
        for (results) |r| {
            if (r.json_bytes.len > 0) allocator.free(r.json_bytes);
        }
        allocator.free(results);
    }

    // Initialize results (safety: ensure no dangling pointers on partial completion).
    for (results) |*r| {
        r.* = .{
            .json_bytes = "",
            .is_error = true,
            .elapsed_ns = 0,
            .path = "",
        };
    }

    const ctx = BatchContext{
        .file_paths = file_paths,
        .pipeline_params = params.pipeline_params,
        .results = results,
        .result_allocator = allocator,
        .io = io,
    };

    const timer = cli.Timer.startNow(io);

    cli.stderrPrint("Processing {d} files with {d} threads...\n", .{ file_paths.len, actual_threads });

    // Run parallel processing via thread pool (chunk_size = 1 file per work unit).
    var pool = try thread_pool_mod.ThreadPool(BatchContext, void).init(
        allocator,
        actual_threads,
        batchWorker,
        ctx,
        file_paths.len,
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

    const raw_file = out_file orelse std.Io.File.stdout();
    var out_buf: [65536]u8 = undefined;
    var writer = raw_file.writer(io, &out_buf);
    const w = &writer.interface;

    var success_count: usize = 0;
    for (results, 0..) |result, idx| {
        // Write JSON bytes in input order.
        try w.writeAll(result.json_bytes);

        // Progress reporting to stderr.
        if (!result.is_error) {
            success_count += 1;
            const elapsed_s = @as(f64, @floatFromInt(result.elapsed_ns)) / 1_000_000_000.0;
            cli.stderrPrint("[{d}/{d}] {s} done ({d:.1}s)\n", .{ idx + 1, file_paths.len, result.path, elapsed_s });
        } else {
            cli.stderrPrint("[{d}/{d}] {s} error\n", .{ idx + 1, file_paths.len, result.path });
        }
    }

    // Flush output.
    try w.flush();

    // Print summary.
    printSummary(success_count, file_paths.len, io, timer);

    // Exit code: 1 if all files failed, 0 otherwise.
    if (success_count == 0) {
        std.process.exit(1);
    }
}

/// Print batch processing summary to stderr.
fn printSummary(success_count: usize, total: usize, io: std.Io, timer: cli.Timer) void {
    const total_ns = timer.read(io);
    const total_s = @as(f64, @floatFromInt(total_ns)) / 1_000_000_000.0;
    cli.stderrPrint("Processed {d}/{d} files successfully ({d:.1}s)\n", .{
        success_count,
        total,
        total_s,
    });
}

/// Process a single file: read, parse, detect pockets, write JSON line.
fn processOneFile(
    allocator: std.mem.Allocator,
    io: std.Io,
    path: []const u8,
    params: types.PipelineParams,
    writer: *std.Io.Writer,
) !void {
    // Read the input file.
    const file_bytes = try std.Io.Dir.cwd().readFileAlloc(io, path, allocator, .limited(256 * 1024 * 1024));
    defer allocator.free(file_bytes);

    // Parse atom data.
    const format = cli.detectFormat(path);
    var atoms = switch (format) {
        .pdb => try zpocket.pdb_reader.parsePdbAtomData(allocator, file_bytes),
        .mmcif => try zpocket.mmcif_reader.parseMmcifAtomData(allocator, file_bytes),
        .json => try zpocket.json_reader.parseAtomData(allocator, file_bytes),
    };
    defer atoms.deinit();
    var sasa_atoms_owned = try cli.parseSasaAtoms(allocator, format, file_bytes);
    defer if (sasa_atoms_owned) |*sa| sa.deinit();
    const sasa_atoms = if (sasa_atoms_owned) |sa| sa else atoms;

    // Run the pocket-detection pipeline.
    var result = try zpocket.pipeline.detectPockets(allocator, atoms, sasa_atoms, params);
    defer result.deinit();

    // Write one JSON Lines record.
    try zpocket.json_writer.writeBatchLine(writer, path, result.pockets, result.spheres);
}

/// Read file paths from a text file. Skips empty lines and # comments.
fn expandFileList(
    allocator: std.mem.Allocator,
    io: std.Io,
    list_path: []const u8,
    file_paths: *std.ArrayListUnmanaged([]const u8),
    owned_strings: *std.ArrayListUnmanaged([]const u8),
) !void {
    const content = std.Io.Dir.cwd().readFileAlloc(io, list_path, allocator, .limited(16 * 1024 * 1024)) catch |err| {
        cli.stderrPrint("error: cannot read list file '{s}': {s}\n", .{ list_path, @errorName(err) });
        return err;
    };
    defer allocator.free(content);

    var lines = std.mem.splitScalar(u8, content, '\n');
    while (lines.next()) |raw_line| {
        const line = std.mem.trim(u8, raw_line, " \t\r");
        if (line.len == 0) continue;
        if (line[0] == '#') continue;

        const owned = try allocator.dupe(u8, line);
        errdefer allocator.free(owned);
        try owned_strings.append(allocator, owned);
        try file_paths.append(allocator, owned);
    }
}

/// Expand a directory to all files with known structural biology extensions.
fn expandDirectory(
    allocator: std.mem.Allocator,
    io: std.Io,
    dir_path: []const u8,
    file_paths: *std.ArrayListUnmanaged([]const u8),
    owned_strings: *std.ArrayListUnmanaged([]const u8),
) !void {
    var dir = std.Io.Dir.cwd().openDir(io, dir_path, .{ .iterate = true }) catch |err| {
        cli.stderrPrint("error: cannot open directory '{s}': {s}\n", .{ dir_path, @errorName(err) });
        return err;
    };
    defer dir.close(io);

    // Strip trailing slashes for clean path construction.
    const clean_dir = std.mem.trimEnd(u8, dir_path, "/");

    // Track how many entries we add so we can sort just those.
    const start_len = file_paths.items.len;

    var iter = dir.iterate();
    while (try iter.next(io)) |entry| {
        // Only regular files; symlinks and subdirectories are skipped.
        if (entry.kind != .file) continue;
        if (!hasKnownExtension(entry.name)) continue;

        // Build full path: dir_path + "/" + filename
        const full_path = try std.fmt.allocPrint(allocator, "{s}/{s}", .{ clean_dir, entry.name });
        errdefer allocator.free(full_path);
        try owned_strings.append(allocator, full_path);
        try file_paths.append(allocator, full_path);
    }

    // Sort newly added entries for deterministic output order.
    if (file_paths.items.len > start_len) {
        std.mem.sort([]const u8, file_paths.items[start_len..], {}, struct {
            fn lessThan(_: void, a: []const u8, b: []const u8) bool {
                return std.mem.order(u8, a, b) == .lt;
            }
        }.lessThan);
    }
}

/// Check if a filename has a known structural biology extension.
/// Derived from cli.detectFormat to keep the extension lists in sync.
fn hasKnownExtension(name: []const u8) bool {
    return cli.detectFormat(name) != .json;
}

fn printBatchUsage(io: std.Io) !void {
    var buf: [2048]u8 = undefined;
    var w = std.Io.File.stdout().writerStreaming(io, &buf);
    try w.interface.writeAll(batch_usage_text);
    try w.interface.flush();
}

// ===== Tests =====

test "expandFileList: parses lines, skips comments and blanks" {
    const allocator = std.testing.allocator;

    // Write a temporary file list.
    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    const content = "# comment\nfile1.pdb\n  file2.cif  \n\n# another comment\nfile3.ent\n";
    try tmp_dir.dir.writeFile(std.testing.io, .{ .sub_path = "list.txt", .data = content });

    var file_paths: std.ArrayListUnmanaged([]const u8) = .empty;
    defer file_paths.deinit(allocator);
    var owned: std.ArrayListUnmanaged([]const u8) = .empty;
    defer {
        for (owned.items) |s| allocator.free(s);
        owned.deinit(allocator);
    }

    // Get the tmp dir path for expandFileList.
    const list_path = try tmp_dir.dir.realPathFileAlloc(std.testing.io, "list.txt", allocator);
    defer allocator.free(list_path);

    try expandFileList(allocator, std.testing.io, list_path, &file_paths, &owned);

    try std.testing.expectEqual(@as(usize, 3), file_paths.items.len);
    try std.testing.expectEqualStrings("file1.pdb", file_paths.items[0]);
    try std.testing.expectEqualStrings("file2.cif", file_paths.items[1]);
    try std.testing.expectEqualStrings("file3.ent", file_paths.items[2]);
}

test "expandFileList: all-comments file produces zero entries" {
    const allocator = std.testing.allocator;

    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    const content = "# only comments\n# nothing here\n\n   \n";
    try tmp_dir.dir.writeFile(std.testing.io, .{ .sub_path = "empty.txt", .data = content });

    var file_paths: std.ArrayListUnmanaged([]const u8) = .empty;
    defer file_paths.deinit(allocator);
    var owned: std.ArrayListUnmanaged([]const u8) = .empty;
    defer {
        for (owned.items) |s| allocator.free(s);
        owned.deinit(allocator);
    }

    const list_path = try tmp_dir.dir.realPathFileAlloc(std.testing.io, "empty.txt", allocator);
    defer allocator.free(list_path);

    try expandFileList(allocator, std.testing.io, list_path, &file_paths, &owned);

    try std.testing.expectEqual(@as(usize, 0), file_paths.items.len);
}

test "expandFileList: handles CRLF line endings" {
    const allocator = std.testing.allocator;

    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    const content = "file1.pdb\r\nfile2.cif\r\n";
    try tmp_dir.dir.writeFile(std.testing.io, .{ .sub_path = "crlf.txt", .data = content });

    var file_paths: std.ArrayListUnmanaged([]const u8) = .empty;
    defer file_paths.deinit(allocator);
    var owned: std.ArrayListUnmanaged([]const u8) = .empty;
    defer {
        for (owned.items) |s| allocator.free(s);
        owned.deinit(allocator);
    }

    const list_path = try tmp_dir.dir.realPathFileAlloc(std.testing.io, "crlf.txt", allocator);
    defer allocator.free(list_path);

    try expandFileList(allocator, std.testing.io, list_path, &file_paths, &owned);

    try std.testing.expectEqual(@as(usize, 2), file_paths.items.len);
    // Verify no trailing \r.
    try std.testing.expectEqualStrings("file1.pdb", file_paths.items[0]);
    try std.testing.expectEqualStrings("file2.cif", file_paths.items[1]);
}

test "hasKnownExtension: recognizes structural formats" {
    try std.testing.expect(hasKnownExtension("protein.pdb"));
    try std.testing.expect(hasKnownExtension("protein.PDB"));
    try std.testing.expect(hasKnownExtension("protein.ent"));
    try std.testing.expect(hasKnownExtension("protein.cif"));
    try std.testing.expect(hasKnownExtension("protein.CIF"));
    try std.testing.expect(hasKnownExtension("protein.mmcif"));
    try std.testing.expect(hasKnownExtension("protein.mmCIF"));
    try std.testing.expect(!hasKnownExtension("protein.txt"));
    try std.testing.expect(!hasKnownExtension("protein.json"));
    try std.testing.expect(!hasKnownExtension("README.md"));
}

test "expandDirectory: finds files with known extensions" {
    const allocator = std.testing.allocator;

    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    // Create test files.
    try tmp_dir.dir.writeFile(std.testing.io, .{ .sub_path = "a.pdb", .data = "" });
    try tmp_dir.dir.writeFile(std.testing.io, .{ .sub_path = "b.cif", .data = "" });
    try tmp_dir.dir.writeFile(std.testing.io, .{ .sub_path = "c.txt", .data = "" });
    try tmp_dir.dir.writeFile(std.testing.io, .{ .sub_path = "d.ent", .data = "" });

    var file_paths: std.ArrayListUnmanaged([]const u8) = .empty;
    defer file_paths.deinit(allocator);
    var owned: std.ArrayListUnmanaged([]const u8) = .empty;
    defer {
        for (owned.items) |s| allocator.free(s);
        owned.deinit(allocator);
    }

    const dir_path = try tmp_dir.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(dir_path);

    try expandDirectory(allocator, std.testing.io, dir_path, &file_paths, &owned);

    // Should find a.pdb, b.cif, d.ent but not c.txt — in sorted order.
    try std.testing.expectEqual(@as(usize, 3), file_paths.items.len);

    for (file_paths.items) |p| {
        try std.testing.expect(hasKnownExtension(p));
    }

    // Verify sorted order (a.pdb < b.cif < d.ent).
    try std.testing.expect(std.mem.endsWith(u8, file_paths.items[0], "/a.pdb"));
    try std.testing.expect(std.mem.endsWith(u8, file_paths.items[1], "/b.cif"));
    try std.testing.expect(std.mem.endsWith(u8, file_paths.items[2], "/d.ent"));
}

test "expandDirectory: empty directory produces zero entries" {
    const allocator = std.testing.allocator;

    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    var file_paths: std.ArrayListUnmanaged([]const u8) = .empty;
    defer file_paths.deinit(allocator);
    var owned: std.ArrayListUnmanaged([]const u8) = .empty;
    defer {
        for (owned.items) |s| allocator.free(s);
        owned.deinit(allocator);
    }

    const dir_path = try tmp_dir.dir.realPathFileAlloc(std.testing.io, ".", allocator);
    defer allocator.free(dir_path);

    try expandDirectory(allocator, std.testing.io, dir_path, &file_paths, &owned);

    try std.testing.expectEqual(@as(usize, 0), file_paths.items.len);
}
