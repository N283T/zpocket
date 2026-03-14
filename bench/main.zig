//! zpocket benchmark harness.
//!
//! Measures wall-clock time for the full pocket-detection pipeline.
//! Build with: zig build bench
//! Usage: zig build bench -- <input.json> [iterations]

const std = @import("std");
const zpocket = @import("zpocket");

const default_iterations: u32 = 3;

fn print(comptime fmt: []const u8, args: anytype) !void {
    var buf: [4096]u8 = undefined;
    var w = std.fs.File.Writer.initStreaming(std.fs.File.stdout(), &buf);
    try w.interface.print(fmt, args);
    try w.interface.flush();
}

/// Print a formatted message to stderr. Ignores write errors.
/// The `catch {}` on write/flush is intentional: if stderr itself is broken,
/// there is nothing useful to do — the caller will still exit non-zero.
fn eprint(comptime fmt: []const u8, args: anytype) void {
    var buf: [4096]u8 = undefined;
    var w = std.fs.File.Writer.initStreaming(std.fs.File.stderr(), &buf);
    w.interface.print(fmt, args) catch {};
    w.interface.flush() catch {};
}

pub fn main() !void {
    var gpa_impl: std.heap.DebugAllocator(.{}) = .init;
    const gpa = gpa_impl.allocator();
    defer if (gpa_impl.deinit() != .ok) {
        @panic("memory leak detected");
    };

    const args = try std.process.argsAlloc(gpa);
    defer std.process.argsFree(gpa, args);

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
    const json_bytes = try std.fs.cwd().readFileAlloc(gpa, input_path, 100 * 1024 * 1024);
    defer gpa.free(json_bytes);

    var atoms = try zpocket.json_reader.parseAtomData(gpa, json_bytes);
    defer atoms.deinit();

    const params = zpocket.types.PipelineParams{};

    try print("zpocket benchmark\n", .{});
    try print("  Input: {s}\n", .{input_path});
    try print("  Atoms: {d}\n", .{atoms.atomCount()});
    try print("  Iterations: {d}\n", .{iterations});
    try print("---\n", .{});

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
        const start = std.time.nanoTimestamp();
        var result = try zpocket.pipeline.detectPockets(gpa, atoms, atoms, params);
        const end = std.time.nanoTimestamp();

        pocket_count = result.pockets.len;
        sphere_count = result.spheres.len;
        result.deinit();

        const raw_elapsed = end - start;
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

    try print("Results:\n", .{});
    try print("  Pockets found: {d}\n", .{pocket_count});
    try print("  Alpha spheres: {d}\n", .{sphere_count});
    try print("Timing (full pipeline):\n", .{});
    try print("  Min:  {d:.1} ms\n", .{@as(f64, @floatFromInt(min_ns)) / 1e6});
    try print("  Max:  {d:.1} ms\n", .{@as(f64, @floatFromInt(max_ns)) / 1e6});
    try print("  Avg:  {d:.1} ms\n", .{@as(f64, @floatFromInt(avg_ns)) / 1e6});
}
