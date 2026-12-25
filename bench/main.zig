//! zpocket benchmark harness.
//!
//! Usage: zig build bench -- <input.pdb|.cif|.bcif[.gz]> [iterations] [threads]

const std = @import("std");
const zpocket = @import("zpocket");
const Timing = zpocket.timing.Timing;

const default_iterations: u32 = 3;

fn eprint(comptime fmt: []const u8, args: anytype) void {
    std.debug.print(fmt, args);
}

pub fn main(init: std.process.Init) !void {
    const gpa = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(init.arena.allocator());

    if (args.len < 2) {
        eprint("Usage: zpocket-bench <input.pdb|.cif|.bcif> [iterations] [threads]\n", .{});
        std.process.exit(1);
    }

    const input_path = args[1];
    const iterations: u32 = if (args.len >= 3) blk: {
        const n = std.fmt.parseInt(u32, args[2], 10) catch 0;
        if (n == 0) {
            eprint("error: invalid iteration count '{s}'\n", .{args[2]});
            std.process.exit(1);
        }
        break :blk n;
    } else default_iterations;
    const n_threads: u32 = if (args.len >= 4) blk: {
        const n = std.fmt.parseInt(u32, args[3], 10) catch {
            eprint("error: invalid thread count '{s}'\n", .{args[3]});
            std.process.exit(1);
        };
        break :blk if (n == 0) @intCast(std.Thread.getCpuCount() catch 1) else n;
    } else 1;

    var load_timing: Timing = .init(io);
    var lap = zpocket.timing.Lap.start(&load_timing);
    var loaded = try zpocket.io.loader.loadFile(gpa, io, input_path, .{});
    defer loaded.deinit();
    lap.mark(.parse);

    const params = zpocket.PipelineParams{ .n_threads = n_threads };

    // Warm-up run.
    {
        var result = try zpocket.detectPockets(gpa, loaded.detectionView(), loaded.sasaView(), params);
        result.deinit();
    }

    var sum: Timing = .init(io);
    var min_ns: u64 = std.math.maxInt(u64);
    var max_ns: u64 = 0;
    for (0..iterations) |_| {
        var t: Timing = .init(io);
        var result = try zpocket.detectPocketsTimed(gpa, loaded.detectionView(), loaded.sasaView(), params, &t);
        result.deinit();
        const total = t.total();
        min_ns = @min(min_ns, total);
        max_ns = @max(max_ns, total);
        sum.add(&t);
    }
    for (&sum.ns, load_timing.ns) |*a, b| a.* += b * iterations;

    var buf: [4096]u8 = undefined;
    var w = std.Io.File.stdout().writerStreaming(io, &buf);
    const out = &w.interface;
    try out.print("zpocket benchmark: {s}, {d} iterations, {d} threads\n", .{ input_path, iterations, n_threads });
    try out.print("pipeline min {d:.3} ms, max {d:.3} ms\n", .{
        @as(f64, @floatFromInt(min_ns)) / 1e6,
        @as(f64, @floatFromInt(max_ns)) / 1e6,
    });
    try sum.write(out, iterations);
    try out.flush();
}
