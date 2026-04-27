//! zpocket benchmark harness.
//!
//! Measures wall-clock time for the full pocket-detection pipeline.
//! Build with: zig build bench
//! Usage: zig build bench -- <input.json> [iterations]

const std = @import("std");
const zpocket = @import("zpocket");

const default_iterations: u32 = 3;

fn print(io: std.Io, comptime fmt: []const u8, args: anytype) !void {
    var buf: [4096]u8 = undefined;
    var w = std.Io.File.stdout().writerStreaming(io, &buf);
    try w.interface.print(fmt, args);
    try w.interface.flush();
}

/// Print a formatted message to stderr. Ignores write errors.
/// Uses `std.debug.print` which writes directly to stderr without needing io.
fn eprint(comptime fmt: []const u8, args: anytype) void {
    std.debug.print(fmt, args);
}

pub fn main(init: std.process.Init) !void {
    const gpa = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(init.arena.allocator());

    if (args.len < 2) {
        eprint("Usage: zpocket-bench <input.json> [iterations]\n", .{});
        std.process.exit(1);
    }

    const input_path = args[1];
    const iterations: u32 = if (args.len >= 3) blk: {
        break :blk std.fmt.parseInt(u32, args[2], 10) catch {
            eprint("error: invalid iteration count '{s}'\n", .{args[2]});
            std.process.exit(1);
        };
    } else default_iterations;

    // Read input JSON.
    const json_bytes = try std.Io.Dir.cwd().readFileAlloc(io, input_path, gpa, .limited(100 * 1024 * 1024));
    defer gpa.free(json_bytes);

    var atoms = try zpocket.json_reader.parseAtomData(gpa, json_bytes);
    defer atoms.deinit();

    const params = zpocket.types.PipelineParams{};

    try print(io, "zpocket benchmark\n", .{});
    try print(io, "  Input: {s}\n", .{input_path});
    try print(io, "  Atoms: {d}\n", .{atoms.atomCount()});
    try print(io, "  Iterations: {d}\n", .{iterations});
    try print(io, "---\n", .{});

    // Warm-up run (not timed).
    {
        var result = try zpocket.pipeline.detectPockets(gpa, atoms, atoms, params);
        result.deinit();
    }

    // Timed iterations.
    var total_ns: u64 = 0;
    var min_ns: u64 = std.math.maxInt(u64);
    var max_ns: u64 = 0;
    var pocket_count: usize = 0;
    var sphere_count: usize = 0;

    for (0..iterations) |_| {
        const start = std.Io.Clock.Timestamp.now(io, .awake);
        var result = try zpocket.pipeline.detectPockets(gpa, atoms, atoms, params);
        const end = std.Io.Clock.Timestamp.now(io, .awake);

        pocket_count = result.pockets.len;
        sphere_count = result.spheres.len;
        result.deinit();

        const dur = start.durationTo(end);
        const raw_elapsed = dur.raw.nanoseconds;
        if (raw_elapsed < 0) {
            eprint("warning: clock went backwards, skipping iteration\n", .{});
            continue;
        }
        const elapsed: u64 = @intCast(raw_elapsed);

        total_ns += elapsed;
        if (elapsed < min_ns) min_ns = elapsed;
        if (elapsed > max_ns) max_ns = elapsed;
    }

    const avg_ns = total_ns / iterations;

    try print(io, "Results:\n", .{});
    try print(io, "  Pockets found: {d}\n", .{pocket_count});
    try print(io, "  Alpha spheres: {d}\n", .{sphere_count});
    try print(io, "Timing (full pipeline):\n", .{});
    try print(io, "  Min:  {d:.1} ms\n", .{@as(f64, @floatFromInt(min_ns)) / 1e6});
    try print(io, "  Max:  {d:.1} ms\n", .{@as(f64, @floatFromInt(max_ns)) / 1e6});
    try print(io, "  Avg:  {d:.1} ms\n", .{@as(f64, @floatFromInt(avg_ns)) / 1e6});
}
