//! Shared CLI utilities for zpocket.
//!
//! Common helpers used by both the single-file entry point (`main.zig`) and the
//! batch processing module (`batch.zig`).

const std = @import("std");
const types = @import("types.zig");
const pdb_reader = @import("pdb_reader.zig");
const mmcif_reader = @import("mmcif_reader.zig");
const json_reader = @import("json_reader.zig");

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

/// Atoms parsed from one input file.
pub const ParsedAtoms = struct {
    /// ATOM records: the atoms pockets are detected in.
    detection: types.AtomData,
    /// ATOM plus non-water HETATM records, which bury surface in the SASA
    /// check (fpocket's pdb_w_lig). Null for JSON input, which has no HETATM
    /// records; `sasa()` then returns `detection`.
    sasa_owned: ?types.AtomData,

    pub fn sasa(self: *const ParsedAtoms) types.AtomData {
        return self.sasa_owned orelse self.detection;
    }

    pub fn deinit(self: *ParsedAtoms) void {
        self.detection.deinit();
        if (self.sasa_owned) |*sa| sa.deinit();
        self.* = undefined;
    }
};

/// Parse both atom sets of `bytes` in a single pass over the file.
pub fn parseAtoms(
    allocator: std.mem.Allocator,
    format: Format,
    bytes: []const u8,
) !ParsedAtoms {
    const sets: types.AtomSets = switch (format) {
        .pdb => try pdb_reader.parsePdbAtomSets(allocator, bytes),
        .mmcif => try mmcif_reader.parseMmcifAtomSets(allocator, bytes),
        .json => return .{ .detection = try json_reader.parseAtomData(allocator, bytes), .sasa_owned = null },
    };
    return .{ .detection = sets.detection, .sasa_owned = sets.sasa };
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
    std.debug.print("error: {s}\nRun 'zpocket --help' for usage.\n", .{message});
    std.process.exit(1);
}

/// Print a formatted message to stderr. Ignores write errors.
pub fn stderrPrint(comptime fmt: []const u8, args: anytype) void {
    std.debug.print(fmt, args);
}

/// Compare two byte slices for equality.
pub fn eql(a: []const u8, b: []const u8) bool {
    return std.mem.eql(u8, a, b);
}

/// A monotonic-clock timer that captures a timestamp and reports elapsed
/// nanoseconds. Replaces Zig 0.15's `std.time.Timer` for the 0.16 migration.
pub const Timer = struct {
    start: std.Io.Clock.Timestamp,

    pub fn startNow(io: std.Io) Timer {
        return .{ .start = std.Io.Clock.Timestamp.now(io, .awake) };
    }

    /// Returns elapsed time in nanoseconds since `startNow`.
    pub fn read(self: Timer, io: std.Io) u64 {
        const dur = self.start.untilNow(io);
        const ns = dur.raw.nanoseconds;
        if (ns < 0) return 0;
        if (ns > std.math.maxInt(u64)) return std.math.maxInt(u64);
        return @intCast(ns);
    }
};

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
