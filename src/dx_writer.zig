//! OpenDX (.dx) file writer for energy grids.
//!
//! Writes 3D scalar field data in the standard OpenDX format
//! compatible with VMD visualization. Produces one file per
//! grid (VdW or electrostatic) per pocket.

const std = @import("std");
const energy = @import("energy.zig");

/// Write an energy grid in OpenDX format.
///
/// Format:
///   - Header with grid positions, origin, delta (spacing), connections
///   - Data values (3 per line, %.3f format)
pub fn writeDx(
    writer: *std.Io.Writer,
    grid: energy.EnergyGrid,
) !void {
    const nx = grid.nx;
    const ny = grid.ny;
    const nz = grid.nz;
    const total = @as(usize, nx) * @as(usize, ny) * @as(usize, nz);

    // Header.
    try writer.print(
        \\# Data calculated by zpocket
        \\object 1 class gridpositions counts {d} {d} {d}
        \\origin {d:.6} {d:.6} {d:.6}
        \\delta {d:.6} 0.000000 0.000000
        \\delta 0.000000 {d:.6} 0.000000
        \\delta 0.000000 0.000000 {d:.6}
        \\object 2 class gridconnections counts {d} {d} {d}
        \\object 3 class array type double rank 0 items {d} data follows
        \\
    , .{
        nx,              ny,              nz,
        grid.origin[0],  grid.origin[1],  grid.origin[2],
        grid.resolution, grid.resolution, grid.resolution,
        nx,              ny,              nz,
        total,
    });

    // Data values, 3 per line (matching fpocket format).
    var col: u32 = 0;
    for (0..nx) |ix| {
        for (0..ny) |iy| {
            for (0..nz) |iz| {
                const fi = grid.flatIndex(@intCast(ix), @intCast(iy), @intCast(iz));
                const val = grid.values[fi];
                if (col > 0) try writer.writeAll(" ");
                try writer.print("{d:.3}", .{val});
                col += 1;
                if (col == 3) {
                    try writer.writeAll("\n");
                    col = 0;
                }
            }
        }
    }
    // Trailing newline if last line wasn't complete.
    if (col > 0) try writer.writeAll("\n");
}

// ===== Tests =====

test "writeDx: 2x2x2 grid produces valid output" {
    const allocator = std.testing.allocator;
    const vals = try allocator.alloc(f32, 8);
    defer allocator.free(vals);
    for (vals, 0..) |*v, i| {
        v.* = @floatFromInt(i);
    }

    const grid = energy.EnergyGrid{
        .values = vals,
        .origin = .{ 1.0, 2.0, 3.0 },
        .nx = 2,
        .ny = 2,
        .nz = 2,
        .resolution = 0.3,
        .allocator = allocator,
    };

    // Write to a temp file and verify contents.
    var tmp_dir = std.testing.tmpDir(.{});
    defer tmp_dir.cleanup();

    const file = try tmp_dir.dir.createFile(std.testing.io, "test.dx", .{});
    var buf: [4096]u8 = undefined;
    var fw = file.writer(std.testing.io, &buf);
    try writeDx(&fw.interface, grid);
    try fw.interface.flush();
    file.close(std.testing.io);

    // Read back and verify header.
    const content = try tmp_dir.dir.readFileAlloc(std.testing.io, "test.dx", allocator, .limited(65536));
    defer allocator.free(content);

    try std.testing.expect(std.mem.find(u8, content, "# Data calculated by zpocket") != null);
    try std.testing.expect(std.mem.find(u8, content, "counts 2 2 2") != null);
    try std.testing.expect(std.mem.find(u8, content, "items 8") != null);
}
