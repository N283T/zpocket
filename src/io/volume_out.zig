//! Volumetric map writers (MRC2014 `.mrc` and OpenDX `.dx`) built on
//! `zbiokit_commons.io.grid`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const grid_io = @import("zbiokit_commons").io.grid;
const energy = @import("../chem/energy_grid.zig");

/// Write an `EnergyGrid` (stored in C-order `(x * ny + y) * nz + z`) to OpenDX (`.dx`).
pub fn writeDx(allocator: Allocator, writer: *std.Io.Writer, grid: energy.EnergyGrid) !void {
    const vals = try allocator.alloc(f64, grid.values.len);
    defer allocator.free(vals);
    for (grid.values, vals) |v, *dst| dst.* = @floatCast(v);

    const r: f64 = @floatCast(grid.resolution);
    const dx_grid: grid_io.dx.Grid = .{
        .allocator = allocator,
        .counts = .{ grid.nx, grid.ny, grid.nz },
        .origin = .{ @floatCast(grid.origin[0]), @floatCast(grid.origin[1]), @floatCast(grid.origin[2]) },
        .delta = .{ .{ r, 0, 0 }, .{ 0, r, 0 }, .{ 0, 0, r } },
        .values = vals,
    };
    try grid_io.dx.write(writer, &dx_grid);
}

/// Write an `EnergyGrid` (stored in C-order `(x * ny + y) * nz + z`) to MRC2014 (`.mrc`)
/// in standard MRC order `(z * ny + y) * nx + x`.
pub fn writeMrc(allocator: Allocator, writer: *std.Io.Writer, grid: energy.EnergyGrid) !void {
    const nx = grid.nx;
    const ny = grid.ny;
    const nz = grid.nz;
    const total = @as(usize, nx) * @as(usize, ny) * @as(usize, nz);
    const mrc_voxels = try allocator.alloc(f32, total);
    defer allocator.free(mrc_voxels);

    for (0..nz) |iz| {
        for (0..ny) |iy| {
            for (0..nx) |ix| {
                const src_i = (ix * ny + iy) * nz + iz;
                const dst_i = (iz * ny + iy) * nx + ix;
                mrc_voxels[dst_i] = grid.values[src_i];
            }
        }
    }

    try grid_io.mrc.writeF32(
        writer,
        nx,
        ny,
        nz,
        .{ grid.resolution, grid.resolution, grid.resolution },
        grid.origin,
        mrc_voxels,
    );
}

test "volume_out: DX and MRC round-trip via zbiokit_commons.io.grid" {
    const alloc = std.testing.allocator;
    const vals = try alloc.dupe(f32, &.{ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0 });
    defer alloc.free(vals);
    const g: energy.EnergyGrid = .{
        .values = vals,
        .origin = .{ -1.0, 0.0, 2.0 },
        .nx = 2,
        .ny = 2,
        .nz = 2,
        .resolution = 0.5,
        .allocator = alloc,
    };

    var dx_aw: std.Io.Writer.Allocating = .init(alloc);
    defer dx_aw.deinit();
    try writeDx(alloc, &dx_aw.writer, g);
    var parsed_dx = try grid_io.dx.parse(alloc, dx_aw.written());
    defer parsed_dx.deinit();
    try std.testing.expectApproxEqAbs(@as(f64, 8.0), parsed_dx.at(1, 1, 1), 1e-5);

    var mrc_aw: std.Io.Writer.Allocating = .init(alloc);
    defer mrc_aw.deinit();
    try writeMrc(alloc, &mrc_aw.writer, g);
    var parsed_mrc = try grid_io.mrc.parseAsF32(alloc, mrc_aw.written());
    defer parsed_mrc.deinit();
    try std.testing.expectApproxEqAbs(@as(f32, 8.0), parsed_mrc.at(1, 1, 1), 1e-5);
}
