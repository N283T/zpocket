//! Shared CLI parsing & timer utilities for zpocket.

const std = @import("std");
const params_mod = @import("model/params.zig");

pub fn parseDetector(s: []const u8) params_mod.DetectorKind {
    return params_mod.DetectorKind.fromString(s) orelse fatal("unknown --method (expected alpha_sphere, castp, ligsite, pocketpicker, ghecom, kvfinder, autosite, sitemap, qsitefinder, topofield, sasrank, consensus)");
}

pub fn parseScorer(s: []const u8) params_mod.ScorerKind {
    return params_mod.ScorerKind.fromString(s) orelse fatal("unknown --scorer (expected auto, calibrated, zscore, fpocket, geometric, druggability, energy, sitemap, autosite, topofield, sasrank)");
}

/// True if the `--scorer` argument requests automatic default selection (`auto`).
pub fn isAutoScorer(s: []const u8) bool {
    return std.ascii.eqlIgnoreCase(s, "auto");
}

/// Default scorer paired with a detector when `--scorer` is not explicitly provided on the CLI.
pub fn defaultScorerForDetector(detector: params_mod.DetectorKind) params_mod.ScorerKind {
    return params_mod.defaultScorerForDetector(detector);
}

pub fn parseF64(s: []const u8, flag: []const u8) f64 {
    return std.fmt.parseFloat(f64, s) catch {
        stderrPrint("error: invalid number for {s}: '{s}'\n", .{ flag, s });
        std.process.exit(1);
    };
}

pub fn parseU32(s: []const u8, flag: []const u8) u32 {
    return std.fmt.parseInt(u32, s, 10) catch {
        stderrPrint("error: invalid integer for {s}: '{s}'\n", .{ flag, s });
        std.process.exit(1);
    };
}

pub fn fatal(message: []const u8) noreturn {
    stderrPrint("error: {s}\n", .{message});
    std.process.exit(1);
}

pub fn stderrPrint(comptime fmt: []const u8, args: anytype) void {
    std.debug.print(fmt, args);
}

pub fn eql(a: []const u8, b: []const u8) bool {
    return std.mem.eql(u8, a, b);
}

pub const Timer = struct {
    io: std.Io,
    start_ts: std.Io.Clock.Timestamp,

    pub fn start(io: std.Io) Timer {
        return .{ .io = io, .start_ts = std.Io.Clock.Timestamp.now(io, .awake) };
    }

    pub fn elapsedMs(self: Timer) f64 {
        const elapsed = self.start_ts.durationTo(std.Io.Clock.Timestamp.now(self.io, .awake));
        return @as(f64, @floatFromInt(elapsed.raw.nanoseconds)) / 1_000_000.0;
    }
};
