//! zpocket benchmark harness.
//!
//! Measures wall-clock time for the full pocket-detection pipeline and its
//! stages (see src/timing.zig).
//! Build with: zig build bench
//! Usage: zig build bench -- <input.pdb|input.cif|input.json> [iterations] [threads]
//!
//! `threads` is PipelineParams.n_threads (default 1; 0 = CPU count).
//!
//! PDB input uses ATOM + non-water HETATM atoms for the SASA burial check,
//! as the CLI does. Read and parse are timed once; pipeline stages are
//! averaged over the timed iterations (after one warm-up run).

const std = @import("std");
const zpocket = @import("zpocket");
const Timing = zpocket.timing.Timing;

const default_iterations: u32 = 3;

/// Print a formatted message to stderr. Ignores write errors.
fn eprint(comptime fmt: []const u8, args: anytype) void {
    std.debug.print(fmt, args);
}

pub fn main(init: std.process.Init) !void {
    const gpa = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(init.arena.allocator());

    if (args.len < 2) {
        eprint("Usage: zpocket-bench <input.pdb|input.cif|input.json> [iterations] [threads]\n", .{});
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

    var load: Timing = .init(io);
    var lap = zpocket.timing.Lap.start(&load);

    const bytes = try std.Io.Dir.cwd().readFileAlloc(io, input_path, gpa, .limited(1024 * 1024 * 1024));
    defer gpa.free(bytes);
    lap.mark(.read);

    const format = zpocket.cli.detectFormat(input_path);
    var atoms = switch (format) {
        .pdb => try zpocket.pdb_reader.parsePdbAtomData(gpa, bytes),
        .mmcif => try zpocket.mmcif_reader.parseMmcifAtomData(gpa, bytes),
        .json => try zpocket.json_reader.parseAtomData(gpa, bytes),
    };
    defer atoms.deinit();
    lap.mark(.parse);

    var sasa_atoms_owned: ?zpocket.types.AtomData = if (format == .pdb)
        try zpocket.pdb_reader.parsePdbAtomDataEx(gpa, bytes, true)
    else
        null;
    defer if (sasa_atoms_owned) |*sa| sa.deinit();
    const sasa_atoms = if (sasa_atoms_owned) |sa| sa else atoms;
    lap.mark(.parse_sasa_atoms);

    const params = zpocket.types.PipelineParams{ .n_threads = n_threads };

    // Warm-up run (not timed).
    {
        var result = try zpocket.pipeline.detectPockets(gpa, atoms, sasa_atoms, params);
        result.deinit();
    }

    var sum: Timing = .init(io);
    var min_ns: u64 = std.math.maxInt(u64);
    var max_ns: u64 = 0;
    for (0..iterations) |_| {
        var t: Timing = .init(io);
        var result = try zpocket.pipeline.detectPocketsTimed(gpa, atoms, sasa_atoms, params, &t);
        result.deinit();
        const total = t.total();
        min_ns = @min(min_ns, total);
        max_ns = @max(max_ns, total);
        sum.add(&t);
    }
    // Read and parse ran once; scale them so the averaged table includes them.
    for (&sum.ns, load.ns) |*a, b| a.* += b * iterations;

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
