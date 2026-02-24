//! zpocket CLI entry point.
//!
//! Usage: zpocket [options] <input.pdb|input.cif|input.json>
//!
//! Reads atom data from a PDB, mmCIF, or JSON file, runs the pocket-detection
//! pipeline, and writes detected pockets as JSON to stdout (or a file via -o).

const std = @import("std");
const zpocket = @import("zpocket");

const version = "0.0.1";

const usage_text =
    \\Usage: zpocket [options] <input.pdb|input.cif|input.json>
    \\
    \\  Detect protein pockets from atom coordinate data.
    \\  Input format is auto-detected from file extension (.pdb, .cif, .mmcif, or .json).
    \\
    \\Options:
    \\  -o, --output <path>     Output JSON file (default: stdout)
    \\  -m, --min-radius <f64>  Min alpha sphere radius (default: 3.4)
    \\  -M, --max-radius <f64>  Max alpha sphere radius (default: 6.2)
    \\  -d, --distance <f64>    Clustering distance (default: 2.4)
    \\  -n, --min-spheres <u32> Min spheres per pocket (default: 15)
    \\  -h, --help              Show this help message
    \\  -v, --version           Show version
    \\
;

pub fn main() !void {
    var gpa_impl: std.heap.DebugAllocator(.{}) = .init;
    const gpa = gpa_impl.allocator();
    defer if (gpa_impl.deinit() != .ok) {
        @panic("memory leak detected");
    };

    const args = try std.process.argsAlloc(gpa);
    defer std.process.argsFree(gpa, args);

    var input_path: ?[]const u8 = null;
    var output_path: ?[]const u8 = null;
    var params = zpocket.types.PipelineParams{};

    var i: usize = 1; // skip argv[0]
    while (i < args.len) : (i += 1) {
        const arg = args[i];

        if (eql(arg, "-h") or eql(arg, "--help")) {
            try printUsage();
            return;
        } else if (eql(arg, "-v") or eql(arg, "--version")) {
            try printVersion();
            return;
        } else if (eql(arg, "-o") or eql(arg, "--output")) {
            i += 1;
            if (i >= args.len) fatal("missing argument for -o/--output");
            output_path = args[i];
        } else if (eql(arg, "-m") or eql(arg, "--min-radius")) {
            i += 1;
            if (i >= args.len) fatal("missing argument for -m/--min-radius");
            params.min_alpha_radius = parseF64(args[i], "-m/--min-radius");
        } else if (eql(arg, "-M") or eql(arg, "--max-radius")) {
            i += 1;
            if (i >= args.len) fatal("missing argument for -M/--max-radius");
            params.max_alpha_radius = parseF64(args[i], "-M/--max-radius");
        } else if (eql(arg, "-d") or eql(arg, "--distance")) {
            i += 1;
            if (i >= args.len) fatal("missing argument for -d/--distance");
            params.clustering_distance = parseF64(args[i], "-d/--distance");
        } else if (eql(arg, "-n") or eql(arg, "--min-spheres")) {
            i += 1;
            if (i >= args.len) fatal("missing argument for -n/--min-spheres");
            params.min_spheres_per_pocket = parseU32(args[i], "-n/--min-spheres");
        } else if (arg.len > 0 and arg[0] == '-') {
            var msg_buf: [256]u8 = undefined;
            const msg = std.fmt.bufPrint(&msg_buf, "unknown option: {s}", .{arg}) catch "unknown option";
            fatal(msg);
        } else {
            if (input_path != null) {
                var msg_buf: [256]u8 = undefined;
                const msg = std.fmt.bufPrint(&msg_buf, "unexpected argument: {s}", .{arg}) catch "unexpected argument";
                fatal(msg);
            }
            input_path = arg;
        }
    }

    const in_path = input_path orelse {
        fatal("missing input file");
    };

    // Validate parameters early so the user gets a clear error message.
    params.validate() catch {
        fatal("invalid parameters (check min-radius <= max-radius, positive counts)");
    };

    // Read the input file.
    const file_bytes = std.fs.cwd().readFileAlloc(gpa, in_path, 256 * 1024 * 1024) catch |err| {
        stderrPrint("error: cannot read '{s}': {s}\n", .{ in_path, @errorName(err) });
        std.process.exit(1);
    };
    defer gpa.free(file_bytes);

    // Parse atom data: auto-detect format from file extension.
    const format = detectFormat(in_path);
    var atoms = switch (format) {
        .pdb => zpocket.pdb_reader.parsePdbAtomData(gpa, file_bytes) catch |err| {
            stderrPrint("error: failed to parse PDB '{s}': {s}\n", .{ in_path, @errorName(err) });
            std.process.exit(1);
        },
        .mmcif => zpocket.mmcif_reader.parseMmcifAtomData(gpa, file_bytes) catch |err| {
            stderrPrint("error: failed to parse mmCIF '{s}': {s}\n", .{ in_path, @errorName(err) });
            std.process.exit(1);
        },
        .json => zpocket.json_reader.parseAtomData(gpa, file_bytes) catch |err| {
            stderrPrint("error: failed to parse JSON '{s}': {s}\n", .{ in_path, @errorName(err) });
            std.process.exit(1);
        },
    };
    defer atoms.deinit();

    // Run the pocket-detection pipeline.
    var result = zpocket.pipeline.detectPockets(gpa, atoms, params) catch |err| {
        stderrPrint("error: pipeline failed: {s}\n", .{@errorName(err)});
        std.process.exit(1);
    };
    defer result.deinit();

    // Write output to file or stdout.
    if (output_path) |path| {
        const file = std.fs.cwd().createFile(path, .{}) catch |err| {
            stderrPrint("error: cannot create '{s}': {s}\n", .{ path, @errorName(err) });
            std.process.exit(1);
        };
        defer file.close();

        var out_buf: [65536]u8 = undefined;
        var file_writer = file.writer(&out_buf);
        try zpocket.json_writer.writePockets(&file_writer.interface, result.pockets, result.spheres);
        try file_writer.interface.flush();
    } else {
        var out_buf: [65536]u8 = undefined;
        var stdout_writer = std.fs.File.Writer.initStreaming(std.fs.File.stdout(), &out_buf);
        try zpocket.json_writer.writePockets(&stdout_writer.interface, result.pockets, result.spheres);
        try stdout_writer.interface.flush();
    }
}

/// Print usage text to stdout.
fn printUsage() !void {
    var buf: [1024]u8 = undefined;
    var w = std.fs.File.Writer.initStreaming(std.fs.File.stdout(), &buf);
    try w.interface.writeAll(usage_text);
    try w.interface.flush();
}

/// Print version to stdout.
fn printVersion() !void {
    var buf: [64]u8 = undefined;
    var w = std.fs.File.Writer.initStreaming(std.fs.File.stdout(), &buf);
    try w.interface.print("zpocket {s}\n", .{version});
    try w.interface.flush();
}

/// Print an error message to stderr and exit with code 1.
fn fatal(message: []const u8) noreturn {
    var fmt_buf: [768]u8 = undefined;
    const text = std.fmt.bufPrint(&fmt_buf, "error: {s}\nRun 'zpocket --help' for usage.\n", .{message}) catch "error\n";
    var w_buf: [256]u8 = undefined;
    var w = std.fs.File.Writer.initStreaming(std.fs.File.stderr(), &w_buf);
    w.interface.writeAll(text) catch {};
    w.interface.flush() catch {};
    std.process.exit(1);
}

/// Print a formatted message to stderr. Ignores write errors.
/// The `catch {}` on write/flush is intentional: if stderr itself is broken
/// (e.g., pipe closed), there is nothing useful to do — we are already in
/// an error-reporting path, so silently dropping the message is the least-bad
/// option. The caller will still exit with a non-zero status code.
fn stderrPrint(comptime fmt: []const u8, args: anytype) void {
    var buf: [1024]u8 = undefined;
    var w = std.fs.File.Writer.initStreaming(std.fs.File.stderr(), &buf);
    w.interface.print(fmt, args) catch {};
    w.interface.flush() catch {};
}

/// Parse a f64 from a string, calling fatal() on failure.
/// Rejects NaN and infinity values with a clear error message.
fn parseF64(s: []const u8, flag: []const u8) f64 {
    const val = std.fmt.parseFloat(f64, s) catch {
        var buf: [256]u8 = undefined;
        const msg = std.fmt.bufPrint(&buf, "invalid float value '{s}' for {s}", .{ s, flag }) catch "invalid float value";
        fatal(msg);
    };
    if (!std.math.isFinite(val)) {
        var buf: [256]u8 = undefined;
        const msg = std.fmt.bufPrint(&buf, "non-finite value '{s}' for {s}", .{ s, flag }) catch "non-finite value";
        fatal(msg);
    }
    return val;
}

/// Parse a u32 from a string, calling fatal() on failure.
fn parseU32(s: []const u8, flag: []const u8) u32 {
    return std.fmt.parseInt(u32, s, 10) catch {
        var buf: [256]u8 = undefined;
        const msg = std.fmt.bufPrint(&buf, "invalid integer value '{s}' for {s}", .{ s, flag }) catch "invalid integer value";
        fatal(msg);
    };
}

/// Supported input file formats.
const Format = enum { pdb, mmcif, json };

/// Detect the input format from the file path extension.
/// Returns .pdb for .pdb/.PDB/.ent, .mmcif for .cif/.CIF/.mmcif/.mmCIF, .json for everything else.
fn detectFormat(path: []const u8) Format {
    const known_exts = [_]struct { ext: []const u8, fmt: Format }{
        .{ .ext = ".pdb", .fmt = .pdb },
        .{ .ext = ".PDB", .fmt = .pdb },
        .{ .ext = ".ent", .fmt = .pdb },
        .{ .ext = ".cif", .fmt = .mmcif },
        .{ .ext = ".CIF", .fmt = .mmcif },
        .{ .ext = ".mmcif", .fmt = .mmcif },
        .{ .ext = ".mmCIF", .fmt = .mmcif },
    };
    for (known_exts) |entry| {
        if (std.mem.endsWith(u8, path, entry.ext)) return entry.fmt;
    }
    return .json;
}

/// Compare two byte slices for equality.
fn eql(a: []const u8, b: []const u8) bool {
    return std.mem.eql(u8, a, b);
}
