//! Shared CLI utilities for zpocket.
//!
//! Common helpers used by both the single-file entry point (`main.zig`) and the
//! batch processing module (`batch.zig`).

const std = @import("std");

/// Supported input file formats.
pub const Format = enum { pdb, mmcif, json };

/// Detect the input format from the file path extension.
/// Returns .pdb for .pdb/.PDB/.ent, .mmcif for .cif/.CIF/.mmcif/.mmCIF.
/// Unknown extensions (including .json) fall through to .json; unrecognized
/// formats will fail at parse time if the content is not valid JSON.
pub fn detectFormat(path: []const u8) Format {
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

/// Parse a f64 from a string, calling fatal() on failure.
/// Rejects NaN and infinity values with a clear error message.
pub fn parseF64(s: []const u8, flag: []const u8) f64 {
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
pub fn parseU32(s: []const u8, flag: []const u8) u32 {
    return std.fmt.parseInt(u32, s, 10) catch {
        var buf: [256]u8 = undefined;
        const msg = std.fmt.bufPrint(&buf, "invalid integer value '{s}' for {s}", .{ s, flag }) catch "invalid integer value";
        fatal(msg);
    };
}

/// Print an error message to stderr and exit with code 1.
pub fn fatal(message: []const u8) noreturn {
    var fmt_buf: [768]u8 = undefined;
    const text = std.fmt.bufPrint(&fmt_buf, "error: {s}\nRun 'zpocket --help' for usage.\n", .{message}) catch "error\n";
    var w_buf: [256]u8 = undefined;
    var w = std.fs.File.Writer.initStreaming(std.fs.File.stderr(), &w_buf);
    w.interface.writeAll(text) catch {};
    w.interface.flush() catch {};
    std.process.exit(1);
}

/// Print a formatted message to stderr. Ignores write errors.
pub fn stderrPrint(comptime fmt: []const u8, args: anytype) void {
    var buf: [1024]u8 = undefined;
    var w = std.fs.File.Writer.initStreaming(std.fs.File.stderr(), &buf);
    w.interface.print(fmt, args) catch {};
    w.interface.flush() catch {};
}

/// Compare two byte slices for equality.
pub fn eql(a: []const u8, b: []const u8) bool {
    return std.mem.eql(u8, a, b);
}

// ===== Tests =====

test "detectFormat: PDB extensions" {
    try std.testing.expectEqual(Format.pdb, detectFormat("protein.pdb"));
    try std.testing.expectEqual(Format.pdb, detectFormat("protein.PDB"));
    try std.testing.expectEqual(Format.pdb, detectFormat("protein.ent"));
}

test "detectFormat: mmCIF extensions" {
    try std.testing.expectEqual(Format.mmcif, detectFormat("protein.cif"));
    try std.testing.expectEqual(Format.mmcif, detectFormat("protein.CIF"));
    try std.testing.expectEqual(Format.mmcif, detectFormat("protein.mmcif"));
    try std.testing.expectEqual(Format.mmcif, detectFormat("protein.mmCIF"));
}

test "detectFormat: unknown defaults to json" {
    try std.testing.expectEqual(Format.json, detectFormat("data.json"));
    try std.testing.expectEqual(Format.json, detectFormat("data.xyz"));
}
