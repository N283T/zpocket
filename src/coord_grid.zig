//! Spatial coordinate grid for fast atom neighbor lookup.
//!
//! Divides 3D space into a uniform grid (default 1.0 Å resolution) and
//! stores atom indices in each cell. Given a query point, returns all
//! atoms in the surrounding 3×3×3 neighborhood (27 cells).
//!
//! Used by the energy grid calculation to find nearby atoms efficiently.

const std = @import("std");
const topology = @import("topology.zig");

/// Default grid resolution in Angstroms.
pub const default_resolution: f32 = 1.0;

/// A spatial grid that indexes atoms by their 3D coordinates.
pub const CoordGrid = struct {
    /// Flat array of cell contents. Each cell stores a variable-length list of atom indices.
    cells: []Cell,
    /// Grid origin (minimum coordinates).
    origin: [3]f32,
    /// Grid dimensions (number of cells in each axis).
    dims: [3]u32,
    /// Grid cell size in Angstroms.
    resolution: f32,
    allocator: std.mem.Allocator,

    pub const Cell = struct {
        indices: []u32,
    };

    /// Free all memory held by this grid.
    pub fn deinit(self: *CoordGrid) void {
        for (self.cells) |cell| {
            if (cell.indices.len > 0) {
                self.allocator.free(cell.indices);
            }
        }
        self.allocator.free(self.cells);
        self.* = undefined;
    }

    /// Convert a 3D cell index to a flat index.
    fn flatIndex(self: CoordGrid, ix: u32, iy: u32, iz: u32) usize {
        return @as(usize, ix) * @as(usize, self.dims[1]) * @as(usize, self.dims[2]) +
            @as(usize, iy) * @as(usize, self.dims[2]) +
            @as(usize, iz);
    }

    /// Get the cell indices for a world-space position.
    fn cellIndices(self: CoordGrid, x: f32, y: f32, z: f32) ?[3]u32 {
        const ix_f = (x - self.origin[0]) / self.resolution;
        const iy_f = (y - self.origin[1]) / self.resolution;
        const iz_f = (z - self.origin[2]) / self.resolution;

        if (ix_f < 0.0 or iy_f < 0.0 or iz_f < 0.0) return null;

        const ix: u32 = @intFromFloat(ix_f);
        const iy: u32 = @intFromFloat(iy_f);
        const iz: u32 = @intFromFloat(iz_f);

        if (ix >= self.dims[0] or iy >= self.dims[1] or iz >= self.dims[2]) return null;

        return .{ ix, iy, iz };
    }

    /// Get all atom indices in the 3×3×3 neighborhood around a position.
    /// Returns slices into internal storage; valid until grid is modified or freed.
    pub fn getNeighborAtoms(
        self: CoordGrid,
        x: f32,
        y: f32,
        z: f32,
        result_buf: []u32,
    ) []u32 {
        const center = self.cellIndices(x, y, z) orelse return result_buf[0..0];

        var count: usize = 0;
        const offsets = [_]i32{ -1, 0, 1 };

        for (offsets) |dx| {
            for (offsets) |dy| {
                for (offsets) |dz| {
                    const nx = @as(i64, center[0]) + dx;
                    const ny = @as(i64, center[1]) + dy;
                    const nz = @as(i64, center[2]) + dz;

                    if (nx < 0 or ny < 0 or nz < 0) continue;
                    if (nx >= self.dims[0] or ny >= self.dims[1] or nz >= self.dims[2]) continue;

                    const fi = self.flatIndex(@intCast(nx), @intCast(ny), @intCast(nz));
                    for (self.cells[fi].indices) |idx| {
                        if (count < result_buf.len) {
                            result_buf[count] = idx;
                            count += 1;
                        }
                    }
                }
            }
        }

        return result_buf[0..count];
    }
};

/// Build a coordinate grid from atom positions and force field parameters.
///
/// Only atoms with valid FF parameters (`has_well_depth == true`) are indexed.
/// The grid bounds are computed from the atom positions with a small margin.
pub fn buildCoordGrid(
    allocator: std.mem.Allocator,
    xs: []const f64,
    ys: []const f64,
    zs: []const f64,
    ff_atoms: []const topology.AtomFF,
    resolution: f32,
) !CoordGrid {
    std.debug.assert(xs.len == ys.len and ys.len == zs.len);
    std.debug.assert(xs.len == ff_atoms.len);
    const n = xs.len;

    if (n == 0) {
        const cells = try allocator.alloc(CoordGrid.Cell, 0);
        return CoordGrid{
            .cells = cells,
            .origin = .{ 0.0, 0.0, 0.0 },
            .dims = .{ 0, 0, 0 },
            .resolution = resolution,
            .allocator = allocator,
        };
    }

    // Find bounding box.
    var xmin: f32 = @floatCast(xs[0]);
    var xmax: f32 = @floatCast(xs[0]);
    var ymin: f32 = @floatCast(ys[0]);
    var ymax: f32 = @floatCast(ys[0]);
    var zmin: f32 = @floatCast(zs[0]);
    var zmax: f32 = @floatCast(zs[0]);

    for (0..n) |i| {
        const x: f32 = @floatCast(xs[i]);
        const y: f32 = @floatCast(ys[i]);
        const z: f32 = @floatCast(zs[i]);
        xmin = @min(xmin, x);
        xmax = @max(xmax, x);
        ymin = @min(ymin, y);
        ymax = @max(ymax, y);
        zmin = @min(zmin, z);
        zmax = @max(zmax, z);
    }

    // Add margin (one cell on each side).
    xmin -= resolution;
    ymin -= resolution;
    zmin -= resolution;
    xmax += resolution;
    ymax += resolution;
    zmax += resolution;

    const nx: u32 = @as(u32, @intFromFloat(@ceil((xmax - xmin) / resolution))) + 1;
    const ny: u32 = @as(u32, @intFromFloat(@ceil((ymax - ymin) / resolution))) + 1;
    const nz: u32 = @as(u32, @intFromFloat(@ceil((zmax - zmin) / resolution))) + 1;

    const total_cells = @as(usize, nx) * @as(usize, ny) * @as(usize, nz);
    const cells = try allocator.alloc(CoordGrid.Cell, total_cells);
    for (cells) |*c| {
        c.indices = &.{};
    }
    errdefer {
        for (cells) |c| {
            if (c.indices.len > 0) allocator.free(c.indices);
        }
        allocator.free(cells);
    }

    // Count atoms per cell first (for pre-allocation).
    const counts = try allocator.alloc(u32, total_cells);
    defer allocator.free(counts);
    @memset(counts, 0);

    for (0..n) |i| {
        if (!ff_atoms[i].has_well_depth) continue;
        const x: f32 = @floatCast(xs[i]);
        const y: f32 = @floatCast(ys[i]);
        const z: f32 = @floatCast(zs[i]);
        const ix: u32 = @intFromFloat((x - xmin) / resolution);
        const iy: u32 = @intFromFloat((y - ymin) / resolution);
        const iz: u32 = @intFromFloat((z - zmin) / resolution);
        const fi = @as(usize, ix) * @as(usize, ny) * @as(usize, nz) +
            @as(usize, iy) * @as(usize, nz) + @as(usize, iz);
        counts[fi] += 1;
    }

    // Allocate per-cell index arrays.
    for (cells, 0..) |*cell, ci| {
        if (counts[ci] > 0) {
            cell.indices = try allocator.alloc(u32, counts[ci]);
        }
    }
    @memset(counts, 0);

    // Fill cells.
    for (0..n) |i| {
        if (!ff_atoms[i].has_well_depth) continue;
        const x: f32 = @floatCast(xs[i]);
        const y: f32 = @floatCast(ys[i]);
        const z: f32 = @floatCast(zs[i]);
        const ix: u32 = @intFromFloat((x - xmin) / resolution);
        const iy: u32 = @intFromFloat((y - ymin) / resolution);
        const iz: u32 = @intFromFloat((z - zmin) / resolution);
        const fi = @as(usize, ix) * @as(usize, ny) * @as(usize, nz) +
            @as(usize, iy) * @as(usize, nz) + @as(usize, iz);
        cells[fi].indices[counts[fi]] = @intCast(i);
        counts[fi] += 1;
    }

    return CoordGrid{
        .cells = cells,
        .origin = .{ xmin, ymin, zmin },
        .dims = .{ nx, ny, nz },
        .resolution = resolution,
        .allocator = allocator,
    };
}

// ===== Tests =====

test "buildCoordGrid: empty input" {
    const allocator = std.testing.allocator;
    const xs = [_]f64{};
    const ys = [_]f64{};
    const zs = [_]f64{};
    const ff = [_]topology.AtomFF{};
    var grid = try buildCoordGrid(allocator, &xs, &ys, &zs, &ff, 1.0);
    defer grid.deinit();
    try std.testing.expectEqual(@as(u32, 0), grid.dims[0]);
}

test "buildCoordGrid: single atom" {
    const allocator = std.testing.allocator;
    const xs = [_]f64{5.0};
    const ys = [_]f64{5.0};
    const zs = [_]f64{5.0};
    const ff = [_]topology.AtomFF{.{ .charge = 0.1, .radius = 1.9, .well_depth = 0.1, .has_well_depth = true }};
    var grid = try buildCoordGrid(allocator, &xs, &ys, &zs, &ff, 1.0);
    defer grid.deinit();

    // The atom should be findable near (5, 5, 5).
    var buf: [100]u32 = undefined;
    const neighbors = grid.getNeighborAtoms(5.0, 5.0, 5.0, &buf);
    try std.testing.expectEqual(@as(usize, 1), neighbors.len);
    try std.testing.expectEqual(@as(u32, 0), neighbors[0]);
}

test "buildCoordGrid: skips atoms without well_depth" {
    const allocator = std.testing.allocator;
    const xs = [_]f64{ 5.0, 6.0 };
    const ys = [_]f64{ 5.0, 5.0 };
    const zs = [_]f64{ 5.0, 5.0 };
    const ff = [_]topology.AtomFF{
        .{ .charge = 0.1, .radius = 1.9, .well_depth = 0.1, .has_well_depth = true },
        .{ .charge = 0.1, .radius = 1.9, .well_depth = 0.0, .has_well_depth = false },
    };
    var grid = try buildCoordGrid(allocator, &xs, &ys, &zs, &ff, 1.0);
    defer grid.deinit();

    // Only atom 0 should be indexed.
    var buf: [100]u32 = undefined;
    const neighbors = grid.getNeighborAtoms(5.5, 5.0, 5.0, &buf);
    // Atom 0 is at (5,5,5), atom 1 at (6,5,5) but has_well_depth=false.
    var found_0 = false;
    var found_1 = false;
    for (neighbors) |idx| {
        if (idx == 0) found_0 = true;
        if (idx == 1) found_1 = true;
    }
    try std.testing.expect(found_0);
    try std.testing.expect(!found_1);
}

test "buildCoordGrid: neighbor search finds nearby atoms" {
    const allocator = std.testing.allocator;
    const xs = [_]f64{ 0.0, 0.5, 5.0, 10.0 };
    const ys = [_]f64{ 0.0, 0.5, 5.0, 10.0 };
    const zs = [_]f64{ 0.0, 0.5, 5.0, 10.0 };
    const ff_atom = topology.AtomFF{ .charge = 0.1, .radius = 1.9, .well_depth = 0.1, .has_well_depth = true };
    const ff = [_]topology.AtomFF{ ff_atom, ff_atom, ff_atom, ff_atom };
    var grid = try buildCoordGrid(allocator, &xs, &ys, &zs, &ff, 1.0);
    defer grid.deinit();

    // Query near (0.2, 0.2, 0.2) should find atoms 0 and 1.
    var buf: [100]u32 = undefined;
    const neighbors = grid.getNeighborAtoms(0.2, 0.2, 0.2, &buf);
    var found_0 = false;
    var found_1 = false;
    for (neighbors) |idx| {
        if (idx == 0) found_0 = true;
        if (idx == 1) found_1 = true;
    }
    try std.testing.expect(found_0);
    try std.testing.expect(found_1);
}
