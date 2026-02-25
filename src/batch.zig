//! Batch processing mode for zpocket.
//!
//! Processes multiple PDB/mmCIF/JSON files sequentially and outputs results as
//! JSON Lines (one JSON object per line). Fault-tolerant: a single file failure
//! emits an error JSON line and processing continues.
//!
//! Usage:
//!   zpocket batch [options] <file1.pdb> [file2.pdb ...]
//!   zpocket batch [options] --list <filelist.txt>
//!   zpocket batch [options] --dir <directory>

const std = @import("std");
const zpocket = @import("root.zig");
const cli = @import("cli.zig");
const types = @import("types.zig");

pub const BatchParams = struct {
    pipeline_params: types.PipelineParams = .{},
    output_path: ?[]const u8 = null, // null = stdout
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
    \\  -m, --min-radius <f64>  Min alpha sphere radius (default: 3.4)
    \\  -M, --max-radius <f64>  Max alpha sphere radius (default: 6.2)
    \\  -d, --distance <f64>    Clustering distance (default: 2.4)
    \\  -n, --min-spheres <u32> Min spheres per pocket (default: 15)
    \\  -h, --help              Show this help message
    \\
;

/// Entry point for `zpocket batch ...`. Parses batch-specific args and runs the batch loop.
pub fn runBatch(allocator: std.mem.Allocator, raw_args: []const []const u8) !void {
    var params = BatchParams{};
    var list_path: ?[]const u8 = null;
    var dir_path: ?[]const u8 = null;
    var positional = std.ArrayListUnmanaged([]const u8){};
    defer positional.deinit(allocator);

    // Parse batch-specific arguments (raw_args excludes argv[0] and "batch").
    var i: usize = 0;
    while (i < raw_args.len) : (i += 1) {
        const arg = raw_args[i];

        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            try printBatchUsage();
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
    var file_paths = std.ArrayListUnmanaged([]const u8){};
    defer file_paths.deinit(allocator);

    // Track which entries are owned allocations so we can free them.
    var owned_strings = std.ArrayListUnmanaged([]const u8){};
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
        try expandFileList(allocator, lp, &file_paths, &owned_strings);
    }

    // Expand --dir.
    if (dir_path) |dp| {
        try expandDirectory(allocator, dp, &file_paths, &owned_strings);
    }

    if (file_paths.items.len == 0) {
        cli.fatal("no input files specified");
    }

    // Run batch processing.
    try processBatch(allocator, file_paths.items, params);
}

/// Process a list of files sequentially, writing JSON Lines output.
fn processBatch(
    allocator: std.mem.Allocator,
    file_paths: []const []const u8,
    params: BatchParams,
) !void {
    // Open output writer.
    const out_file: ?std.fs.File = if (params.output_path) |path|
        std.fs.cwd().createFile(path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create output '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (out_file) |f| f.close();

    const raw_file = out_file orelse std.fs.File.stdout();
    var out_buf: [65536]u8 = undefined;
    var writer = raw_file.writer(&out_buf);
    const w = &writer.interface;

    var success_count: usize = 0;
    var timer = std.time.Timer.start() catch null;

    for (file_paths, 0..) |path, idx| {
        // Per-file timer.
        var file_timer = std.time.Timer.start() catch null;

        cli.stderrPrint("[{d}/{d}] processing {s}...", .{ idx + 1, file_paths.len, path });

        // Process single file with error recovery.
        processOneFile(allocator, path, params.pipeline_params, w) catch |err| {
            // Write error JSON line and continue.
            zpocket.json_writer.writeBatchError(w, path, @errorName(err)) catch |write_err| {
                cli.stderrPrint(" write error: {s}\n", .{@errorName(write_err)});
                return write_err;
            };
            cli.stderrPrint(" error: {s}\n", .{@errorName(err)});
            continue;
        };

        success_count += 1;
        if (file_timer) |*ft| {
            const elapsed_ns = ft.read();
            const elapsed_s = @as(f64, @floatFromInt(elapsed_ns)) / 1_000_000_000.0;
            cli.stderrPrint(" done ({d:.1}s)\n", .{elapsed_s});
        } else {
            cli.stderrPrint(" done\n", .{});
        }
    }

    // Flush output.
    try w.flush();

    // Print summary.
    if (timer) |*t| {
        const total_ns = t.read();
        const total_s = @as(f64, @floatFromInt(total_ns)) / 1_000_000_000.0;
        cli.stderrPrint("Processed {d}/{d} files successfully ({d:.1}s)\n", .{
            success_count,
            file_paths.len,
            total_s,
        });
    } else {
        cli.stderrPrint("Processed {d}/{d} files successfully\n", .{
            success_count,
            file_paths.len,
        });
    }

    // Exit code: 1 if all files failed, 0 otherwise.
    if (success_count == 0) {
        std.process.exit(1);
    }
}

/// Process a single file: read, parse, detect pockets, write JSON line.
fn processOneFile(
    allocator: std.mem.Allocator,
    path: []const u8,
    params: types.PipelineParams,
    writer: *std.io.Writer,
) !void {
    // Read the input file.
    const file_bytes = try std.fs.cwd().readFileAlloc(allocator, path, 256 * 1024 * 1024);
    defer allocator.free(file_bytes);

    // Parse atom data.
    const format = cli.detectFormat(path);
    var atoms = switch (format) {
        .pdb => try zpocket.pdb_reader.parsePdbAtomData(allocator, file_bytes),
        .mmcif => try zpocket.mmcif_reader.parseMmcifAtomData(allocator, file_bytes),
        .json => try zpocket.json_reader.parseAtomData(allocator, file_bytes),
    };
    defer atoms.deinit();

    // Run the pocket-detection pipeline.
    var result = try zpocket.pipeline.detectPockets(allocator, atoms, params);
    defer result.deinit();

    // Write one JSON Lines record.
    try zpocket.json_writer.writeBatchLine(writer, path, result.pockets, result.spheres);
}

/// Read file paths from a text file. Skips empty lines and # comments.
fn expandFileList(
    allocator: std.mem.Allocator,
    list_path: []const u8,
    file_paths: *std.ArrayListUnmanaged([]const u8),
    owned_strings: *std.ArrayListUnmanaged([]const u8),
) !void {
    const content = std.fs.cwd().readFileAlloc(allocator, list_path, 16 * 1024 * 1024) catch |err| {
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
    dir_path: []const u8,
    file_paths: *std.ArrayListUnmanaged([]const u8),
    owned_strings: *std.ArrayListUnmanaged([]const u8),
) !void {
    var dir = std.fs.cwd().openDir(dir_path, .{ .iterate = true }) catch |err| {
        cli.stderrPrint("error: cannot open directory '{s}': {s}\n", .{ dir_path, @errorName(err) });
        return err;
    };
    defer dir.close();

    // Strip trailing slashes for clean path construction.
    const clean_dir = std.mem.trimRight(u8, dir_path, "/");

    // Track how many entries we add so we can sort just those.
    const start_len = file_paths.items.len;

    var iter = dir.iterate();
    while (try iter.next()) |entry| {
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

fn printBatchUsage() !void {
    var buf: [2048]u8 = undefined;
    var w = std.fs.File.Writer.initStreaming(std.fs.File.stdout(), &buf);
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
    try tmp_dir.dir.writeFile(.{ .sub_path = "list.txt", .data = content });

    var file_paths = std.ArrayListUnmanaged([]const u8){};
    defer file_paths.deinit(allocator);
    var owned = std.ArrayListUnmanaged([]const u8){};
    defer {
        for (owned.items) |s| allocator.free(s);
        owned.deinit(allocator);
    }

    // Get the tmp dir path for expandFileList.
    const list_path = try tmp_dir.dir.realpathAlloc(allocator, "list.txt");
    defer allocator.free(list_path);

    try expandFileList(allocator, list_path, &file_paths, &owned);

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
    try tmp_dir.dir.writeFile(.{ .sub_path = "empty.txt", .data = content });

    var file_paths = std.ArrayListUnmanaged([]const u8){};
    defer file_paths.deinit(allocator);
    var owned = std.ArrayListUnmanaged([]const u8){};
    defer {
        for (owned.items) |s| allocator.free(s);
        owned.deinit(allocator);
    }

    const list_path = try tmp_dir.dir.realpathAlloc(allocator, "empty.txt");
    defer allocator.free(list_path);

    try expandFileList(allocator, list_path, &file_paths, &owned);

    try std.testing.expectEqual(@as(usize, 0), file_paths.items.len);
}

test "expandFileList: handles CRLF line endings" {
    const allocator = std.testing.allocator;

    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    const content = "file1.pdb\r\nfile2.cif\r\n";
    try tmp_dir.dir.writeFile(.{ .sub_path = "crlf.txt", .data = content });

    var file_paths = std.ArrayListUnmanaged([]const u8){};
    defer file_paths.deinit(allocator);
    var owned = std.ArrayListUnmanaged([]const u8){};
    defer {
        for (owned.items) |s| allocator.free(s);
        owned.deinit(allocator);
    }

    const list_path = try tmp_dir.dir.realpathAlloc(allocator, "crlf.txt");
    defer allocator.free(list_path);

    try expandFileList(allocator, list_path, &file_paths, &owned);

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
    try tmp_dir.dir.writeFile(.{ .sub_path = "a.pdb", .data = "" });
    try tmp_dir.dir.writeFile(.{ .sub_path = "b.cif", .data = "" });
    try tmp_dir.dir.writeFile(.{ .sub_path = "c.txt", .data = "" });
    try tmp_dir.dir.writeFile(.{ .sub_path = "d.ent", .data = "" });

    var file_paths = std.ArrayListUnmanaged([]const u8){};
    defer file_paths.deinit(allocator);
    var owned = std.ArrayListUnmanaged([]const u8){};
    defer {
        for (owned.items) |s| allocator.free(s);
        owned.deinit(allocator);
    }

    const dir_path = try tmp_dir.dir.realpathAlloc(allocator, ".");
    defer allocator.free(dir_path);

    try expandDirectory(allocator, dir_path, &file_paths, &owned);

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

    var file_paths = std.ArrayListUnmanaged([]const u8){};
    defer file_paths.deinit(allocator);
    var owned = std.ArrayListUnmanaged([]const u8){};
    defer {
        for (owned.items) |s| allocator.free(s);
        owned.deinit(allocator);
    }

    const dir_path = try tmp_dir.dir.realpathAlloc(allocator, ".");
    defer allocator.free(dir_path);

    try expandDirectory(allocator, dir_path, &file_paths, &owned);

    try std.testing.expectEqual(@as(usize, 0), file_paths.items.len);
}
