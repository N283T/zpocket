//! Spatial grid for efficient neighbor queries in 3D space.
//!
//! Points are hashed into cubic cells of a fixed size. Neighbor queries
//! examine only the 27 adjacent cells (3x3x3 neighborhood), giving O(1)
//! expected time per query when points are well-distributed. Intended to
//! replace O(n^2) brute-force scans in clustering and pocket refinement.

const std = @import("std");

pub const SpatialGrid = struct {
    /// Grid cell coordinate (signed to support negative point coordinates).
    const CellCoord = struct { x: i32, y: i32, z: i32 };

    /// Index range [start, start+count) into the flat `indices` array.
    const CellRange = struct { start: u32, count: u32 };

    allocator: std.mem.Allocator,
    cell_size: f64,
    inv_cell_size: f64,
    /// Maps cell coordinates to index ranges in the flat `indices` array.
    cells: std.AutoHashMapUnmanaged(CellCoord, CellRange),
    /// Flat array of point indices grouped by cell. Cache-friendly layout
    /// avoids per-cell ArrayLists and their scattered heap allocations.
    indices: []u32,
    /// Borrowed reference to the original point coordinates (not owned).
    points: []const [3]f64,

    pub const Error = error{
        /// cell_size must be positive and finite.
        InvalidCellSize,
        /// All point coordinates must be finite (no NaN/infinity).
        InvalidCoordinate,
        /// Point count exceeds u32 index range.
        TooManyPoints,
    };

    /// Build a spatial grid from a set of 3D points.
    ///
    /// cell_size should match the expected query distance for optimal
    /// performance: each neighbor query then checks at most 27 cells.
    /// Two passes over the points avoid per-cell dynamic arrays.
    pub fn init(allocator: std.mem.Allocator, points: []const [3]f64, cell_size: f64) (Error || std.mem.Allocator.Error)!SpatialGrid {
        if (!(cell_size > 0.0) or !std.math.isFinite(cell_size)) return error.InvalidCellSize;

        const n = points.len;
        if (n > std.math.maxInt(u32)) return error.TooManyPoints;

        const inv = 1.0 / cell_size;

        // Validate coordinates are finite (NaN/infinity would produce
        // invalid cell coordinates via @intFromFloat).
        for (points) |p| {
            for (p) |coord| {
                if (!std.math.isFinite(coord)) return error.InvalidCoordinate;
            }
        }

        // Pass 1: count points per cell.
        var counts = std.AutoHashMapUnmanaged(CellCoord, u32){};
        defer counts.deinit(allocator);

        for (points) |p| {
            const key = cellCoord(p, inv);
            const gop = try counts.getOrPut(allocator, key);
            if (gop.found_existing) {
                gop.value_ptr.* += 1;
            } else {
                gop.value_ptr.* = 1;
            }
        }

        // Convert counts to ranges: each cell gets a contiguous region
        // in the flat index array.
        var cells = std.AutoHashMapUnmanaged(CellCoord, CellRange){};
        errdefer cells.deinit(allocator);
        try cells.ensureTotalCapacity(allocator, counts.count());

        var offset: u32 = 0;
        var it = counts.iterator();
        while (it.next()) |entry| {
            cells.putAssumeCapacity(entry.key_ptr.*, .{ .start = offset, .count = 0 });
            offset += entry.value_ptr.*;
        }

        // Pass 2: place point indices into the flat array.
        // NOTE: range.count is intentionally mutated in place as a write cursor.
        // It starts at 0 (set during range construction above) and increments
        // to its final value, which equals the original count from Pass 1.
        const indices = try allocator.alloc(u32, n);
        errdefer allocator.free(indices);

        for (points, 0..) |p, i| {
            const key = cellCoord(p, inv);
            const range = cells.getPtr(key).?;
            indices[range.start + range.count] = @intCast(i);
            range.count += 1;
        }

        return .{
            .allocator = allocator,
            .cell_size = cell_size,
            .inv_cell_size = inv,
            .cells = cells,
            .indices = indices,
            .points = points,
        };
    }

    /// Free grid-owned memory. The struct is poisoned to catch use-after-free.
    pub fn deinit(self: *SpatialGrid) void {
        self.cells.deinit(self.allocator);
        self.allocator.free(self.indices);
        self.* = undefined;
    }

    /// Map a 3D point to its grid cell coordinate.
    fn cellCoord(point: [3]f64, inv_cell_size: f64) CellCoord {
        return .{
            .x = @intFromFloat(@floor(point[0] * inv_cell_size)),
            .y = @intFromFloat(@floor(point[1] * inv_cell_size)),
            .z = @intFromFloat(@floor(point[2] * inv_cell_size)),
        };
    }

    /// Return an iterator over all points within `distance` of the point
    /// at index `point_idx`. The query point itself is excluded.
    ///
    /// Returns InvalidDistance if distance is negative or exceeds cell_size.
    /// The iterator scans only 27 cells (3x3x3 neighborhood), so a larger
    /// distance would silently miss results.
    pub fn neighbors(self: *const SpatialGrid, point_idx: u32, distance: f64) error{InvalidDistance}!NeighborIterator {
        if (!(distance >= 0.0) or distance > self.cell_size) return error.InvalidDistance;
        const center = self.points[point_idx];
        const cc = cellCoord(center, self.inv_cell_size);
        return .{
            .grid = self,
            .query_point = center,
            .query_idx = point_idx,
            .distance_sq = distance * distance,
            .center_cx = cc.x,
            .center_cy = cc.y,
            .center_cz = cc.z,
            .cell_offset = 0,
            .cell_indices = &.{},
            .cell_pos = 0,
        };
    }

    /// Iterator yielding indices of points within a distance threshold.
    /// Scans the 27 neighboring cells (3x3x3 around the query point's cell).
    pub const NeighborIterator = struct {
        grid: *const SpatialGrid,
        query_point: [3]f64,
        query_idx: u32,
        distance_sq: f64,
        center_cx: i32,
        center_cy: i32,
        center_cz: i32,
        /// Position in the 3x3x3 cell neighborhood (0..27).
        cell_offset: u8,
        /// Point indices in the cell currently being scanned.
        cell_indices: []const u32,
        /// Position within cell_indices.
        cell_pos: u32,

        /// Return the next neighbor index, or null when exhausted.
        pub fn next(self: *NeighborIterator) ?u32 {
            while (true) {
                // Try remaining points in the current cell.
                while (self.cell_pos < self.cell_indices.len) {
                    const idx = self.cell_indices[self.cell_pos];
                    self.cell_pos += 1;
                    if (idx == self.query_idx) continue;
                    const p = self.grid.points[idx];
                    const dx = self.query_point[0] - p[0];
                    const dy = self.query_point[1] - p[1];
                    const dz = self.query_point[2] - p[2];
                    if (dx * dx + dy * dy + dz * dz <= self.distance_sq) {
                        return idx;
                    }
                }
                // Advance to the next non-empty cell.
                if (!self.advanceCell()) return null;
            }
        }

        /// Move to the next non-empty cell in the 3x3x3 neighborhood.
        fn advanceCell(self: *NeighborIterator) bool {
            while (self.cell_offset < 27) {
                const off = self.cell_offset;
                self.cell_offset += 1;

                // Decode offset 0..26 into dx,dy,dz in {-1, 0, 1}.
                const dx: i32 = @as(i32, @intCast(off % 3)) - 1;
                const dy: i32 = @as(i32, @intCast((off / 3) % 3)) - 1;
                const dz: i32 = @as(i32, @intCast(off / 9)) - 1;

                const key = CellCoord{
                    .x = self.center_cx + dx,
                    .y = self.center_cy + dy,
                    .z = self.center_cz + dz,
                };

                if (self.grid.cells.get(key)) |range| {
                    self.cell_indices = self.grid.indices[range.start..][0..range.count];
                    self.cell_pos = 0;
                    return true;
                }
            }
            return false;
        }
    };
};

// ===== Test Helpers =====

/// Ascending comparator for u32 sort.
fn u32Asc(_: void, a: u32, b: u32) bool {
    return a < b;
}

/// Brute-force O(n^2) reference: collect all neighbor indices within distance.
fn bruteForceNeighbors(
    allocator: std.mem.Allocator,
    points: []const [3]f64,
    query_idx: u32,
    distance: f64,
) ![]u32 {
    var result = std.ArrayList(u32).empty;
    errdefer result.deinit(allocator);
    const dist_sq = distance * distance;
    const q = points[query_idx];
    for (points, 0..) |p, i| {
        if (i == query_idx) continue;
        const dx = q[0] - p[0];
        const dy = q[1] - p[1];
        const dz = q[2] - p[2];
        if (dx * dx + dy * dy + dz * dz <= dist_sq) {
            try result.append(allocator, @intCast(i));
        }
    }
    const slice = try result.toOwnedSlice(allocator);
    std.mem.sort(u32, slice, {}, u32Asc);
    return slice;
}

/// Collect neighbors from the grid iterator into a sorted slice.
fn collectGridNeighbors(
    allocator: std.mem.Allocator,
    grid: *const SpatialGrid,
    query_idx: u32,
    distance: f64,
) ![]u32 {
    var result = std.ArrayList(u32).empty;
    errdefer result.deinit(allocator);
    var it = try grid.neighbors(query_idx, distance);
    while (it.next()) |idx| {
        try result.append(allocator, idx);
    }
    const slice = try result.toOwnedSlice(allocator);
    std.mem.sort(u32, slice, {}, u32Asc);
    return slice;
}

// ===== Tests =====

test "grid vs brute-force: 3x3x3 regular grid" {
    const allocator = std.testing.allocator;

    // 27 points on a regular grid with spacing 1.0.
    var points: [27][3]f64 = undefined;
    var idx: usize = 0;
    for (0..3) |iz| {
        for (0..3) |iy| {
            for (0..3) |ix| {
                points[idx] = .{
                    @floatFromInt(ix),
                    @floatFromInt(iy),
                    @floatFromInt(iz),
                };
                idx += 1;
            }
        }
    }

    var grid = try SpatialGrid.init(allocator, &points, 1.5);
    defer grid.deinit();

    // For every point, grid neighbors must match brute-force neighbors.
    for (0..27) |i| {
        const grid_result = try collectGridNeighbors(allocator, &grid, @intCast(i), 1.5);
        defer allocator.free(grid_result);
        const brute_result = try bruteForceNeighbors(allocator, &points, @intCast(i), 1.5);
        defer allocator.free(brute_result);
        try std.testing.expectEqualSlices(u32, brute_result, grid_result);
    }
}

test "all points in same cell" {
    const allocator = std.testing.allocator;

    const points = [_][3]f64{
        .{ 0.1, 0.1, 0.1 },
        .{ 0.2, 0.2, 0.2 },
        .{ 0.3, 0.3, 0.3 },
    };

    var grid = try SpatialGrid.init(allocator, &points, 5.0);
    defer grid.deinit();

    // All three within distance 1.0 of each other.
    const result = try collectGridNeighbors(allocator, &grid, 0, 1.0);
    defer allocator.free(result);
    try std.testing.expectEqual(@as(usize, 2), result.len);
}

test "single point: no neighbors" {
    const allocator = std.testing.allocator;

    const points = [_][3]f64{.{ 5.0, 5.0, 5.0 }};

    var grid = try SpatialGrid.init(allocator, &points, 2.0);
    defer grid.deinit();

    var it = try grid.neighbors(0, 2.0);
    try std.testing.expectEqual(@as(?u32, null), it.next());
}

test "empty input" {
    const allocator = std.testing.allocator;

    const points = [_][3]f64{};

    var grid = try SpatialGrid.init(allocator, &points, 2.0);
    defer grid.deinit();

    try std.testing.expectEqual(@as(usize, 0), grid.indices.len);
}

test "boundary: point exactly at distance is included" {
    const allocator = std.testing.allocator;

    const points = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 2.0, 0.0, 0.0 },
    };

    var grid = try SpatialGrid.init(allocator, &points, 2.0);
    defer grid.deinit();

    // distance = 2.0: point 1 is exactly at threshold (<=).
    const result = try collectGridNeighbors(allocator, &grid, 0, 2.0);
    defer allocator.free(result);
    try std.testing.expectEqual(@as(usize, 1), result.len);
    try std.testing.expectEqual(@as(u32, 1), result[0]);
}

test "boundary: point just beyond distance is excluded" {
    const allocator = std.testing.allocator;

    const points = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 2.001, 0.0, 0.0 },
    };

    var grid = try SpatialGrid.init(allocator, &points, 2.0);
    defer grid.deinit();

    const result = try collectGridNeighbors(allocator, &grid, 0, 2.0);
    defer allocator.free(result);
    try std.testing.expectEqual(@as(usize, 0), result.len);
}

test "negative coordinates" {
    const allocator = std.testing.allocator;

    const points = [_][3]f64{
        .{ -10.0, -10.0, -10.0 },
        .{ -9.5, -10.0, -10.0 },
        .{ 10.0, 10.0, 10.0 },
    };

    var grid = try SpatialGrid.init(allocator, &points, 2.0);
    defer grid.deinit();

    // Points 0 and 1 are 0.5 apart.
    const result = try collectGridNeighbors(allocator, &grid, 0, 1.0);
    defer allocator.free(result);
    try std.testing.expectEqual(@as(usize, 1), result.len);
    try std.testing.expectEqual(@as(u32, 1), result[0]);
}

test "symmetry: A neighbor of B implies B neighbor of A" {
    const allocator = std.testing.allocator;

    const points = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 1.0, 1.0, 0.0 },
        .{ 3.0, 0.0, 0.0 },
        .{ 0.0, 3.0, 3.0 },
    };

    var grid = try SpatialGrid.init(allocator, &points, 2.0);
    defer grid.deinit();

    for (0..4) |i| {
        const ni = try collectGridNeighbors(allocator, &grid, @intCast(i), 2.0);
        defer allocator.free(ni);
        for (ni) |j| {
            const nj = try collectGridNeighbors(allocator, &grid, j, 2.0);
            defer allocator.free(nj);
            var found = false;
            for (nj) |k| {
                if (k == @as(u32, @intCast(i))) {
                    found = true;
                    break;
                }
            }
            try std.testing.expect(found);
        }
    }
}

test "cross-cell boundary: neighbors in adjacent cells found" {
    const allocator = std.testing.allocator;

    // Two points in adjacent cells but within query distance.
    // Cell size = 1.0, so (0.9, 0, 0) is in cell 0 and (1.1, 0, 0) is in cell 1.
    const points = [_][3]f64{
        .{ 0.9, 0.0, 0.0 },
        .{ 1.1, 0.0, 0.0 },
    };

    var grid = try SpatialGrid.init(allocator, &points, 1.0);
    defer grid.deinit();

    // Points are 0.2 apart; query distance 0.5 captures them.
    const result = try collectGridNeighbors(allocator, &grid, 0, 0.5);
    defer allocator.free(result);
    try std.testing.expectEqual(@as(usize, 1), result.len);
    try std.testing.expectEqual(@as(u32, 1), result[0]);
}

// ===== Error Validation Tests =====

test "invalid cell_size: zero" {
    const allocator = std.testing.allocator;
    const points = [_][3]f64{.{ 0.0, 0.0, 0.0 }};
    try std.testing.expectError(error.InvalidCellSize, SpatialGrid.init(allocator, &points, 0.0));
}

test "invalid cell_size: negative" {
    const allocator = std.testing.allocator;
    const points = [_][3]f64{.{ 0.0, 0.0, 0.0 }};
    try std.testing.expectError(error.InvalidCellSize, SpatialGrid.init(allocator, &points, -1.0));
}

test "invalid cell_size: NaN" {
    const allocator = std.testing.allocator;
    const points = [_][3]f64{.{ 0.0, 0.0, 0.0 }};
    try std.testing.expectError(error.InvalidCellSize, SpatialGrid.init(allocator, &points, std.math.nan(f64)));
}

test "invalid cell_size: infinity" {
    const allocator = std.testing.allocator;
    const points = [_][3]f64{.{ 0.0, 0.0, 0.0 }};
    try std.testing.expectError(error.InvalidCellSize, SpatialGrid.init(allocator, &points, std.math.inf(f64)));
}

test "invalid coordinate: NaN rejected" {
    const allocator = std.testing.allocator;
    const points = [_][3]f64{.{ 1.0, std.math.nan(f64), 0.0 }};
    try std.testing.expectError(error.InvalidCoordinate, SpatialGrid.init(allocator, &points, 1.0));
}

test "invalid coordinate: infinity rejected" {
    const allocator = std.testing.allocator;
    const points = [_][3]f64{.{ std.math.inf(f64), 0.0, 0.0 }};
    try std.testing.expectError(error.InvalidCoordinate, SpatialGrid.init(allocator, &points, 1.0));
}

test "invalid distance: exceeds cell_size" {
    const allocator = std.testing.allocator;
    const points = [_][3]f64{.{ 0.0, 0.0, 0.0 }};
    var grid = try SpatialGrid.init(allocator, &points, 2.0);
    defer grid.deinit();
    try std.testing.expectError(error.InvalidDistance, grid.neighbors(0, 2.001));
}

test "invalid distance: negative" {
    const allocator = std.testing.allocator;
    const points = [_][3]f64{.{ 0.0, 0.0, 0.0 }};
    var grid = try SpatialGrid.init(allocator, &points, 2.0);
    defer grid.deinit();
    try std.testing.expectError(error.InvalidDistance, grid.neighbors(0, -1.0));
}

// ===== Additional Coverage Tests =====

test "points on cell boundary: exact integer coords" {
    const allocator = std.testing.allocator;

    // Points placed exactly at cell boundaries (integer multiples of cell_size).
    const points = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 2.0, 0.0, 0.0 },
        .{ 0.0, 2.0, 0.0 },
        .{ 2.0, 2.0, 0.0 },
    };

    var grid = try SpatialGrid.init(allocator, &points, 2.0);
    defer grid.deinit();

    for (0..4) |i| {
        const grid_result = try collectGridNeighbors(allocator, &grid, @intCast(i), 2.0);
        defer allocator.free(grid_result);
        const brute_result = try bruteForceNeighbors(allocator, &points, @intCast(i), 2.0);
        defer allocator.free(brute_result);
        try std.testing.expectEqualSlices(u32, brute_result, grid_result);
    }
}

test "diagonal neighbor at near-maximum distance" {
    const allocator = std.testing.allocator;

    // Two points at diagonal distance just under cell_size.
    // sqrt(0.57^2 + 0.57^2 + 0.57^2) = ~0.987 < 1.0
    const points = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 0.57, 0.57, 0.57 },
    };

    var grid = try SpatialGrid.init(allocator, &points, 1.0);
    defer grid.deinit();

    const result = try collectGridNeighbors(allocator, &grid, 0, 1.0);
    defer allocator.free(result);
    try std.testing.expectEqual(@as(usize, 1), result.len);
}

test "distance much smaller than cell_size" {
    const allocator = std.testing.allocator;

    // Large cell_size (10.0), tiny query distance (0.1).
    const points = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 0.05, 0.0, 0.0 }, // within 0.1
        .{ 0.5, 0.0, 0.0 }, // outside 0.1
        .{ 5.0, 0.0, 0.0 }, // far away
    };

    var grid = try SpatialGrid.init(allocator, &points, 10.0);
    defer grid.deinit();

    const result = try collectGridNeighbors(allocator, &grid, 0, 0.1);
    defer allocator.free(result);
    try std.testing.expectEqual(@as(usize, 1), result.len);
    try std.testing.expectEqual(@as(u32, 1), result[0]);
}

test "duplicate points" {
    const allocator = std.testing.allocator;

    const points = [_][3]f64{
        .{ 1.0, 1.0, 1.0 },
        .{ 1.0, 1.0, 1.0 },
        .{ 1.0, 1.0, 1.0 },
    };

    var grid = try SpatialGrid.init(allocator, &points, 2.0);
    defer grid.deinit();

    // All duplicates are at distance 0 from each other.
    const result = try collectGridNeighbors(allocator, &grid, 0, 1.0);
    defer allocator.free(result);
    try std.testing.expectEqual(@as(usize, 2), result.len);
}

test "iterator post-exhaustion returns null" {
    const allocator = std.testing.allocator;

    const points = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 0.5, 0.0, 0.0 },
    };

    var grid = try SpatialGrid.init(allocator, &points, 2.0);
    defer grid.deinit();

    var it = try grid.neighbors(0, 1.0);
    // Consume the one neighbor.
    try std.testing.expectEqual(@as(?u32, 1), it.next());
    // Repeated calls after exhaustion should keep returning null.
    try std.testing.expectEqual(@as(?u32, null), it.next());
    try std.testing.expectEqual(@as(?u32, null), it.next());
}

test "grid vs brute-force: boundary-aligned points" {
    const allocator = std.testing.allocator;

    // Points placed exactly at cell boundaries with cell_size = 1.0.
    const points = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 1.0, 0.0, 0.0 },
        .{ 0.0, 1.0, 0.0 },
        .{ 0.0, 0.0, 1.0 },
        .{ 1.0, 1.0, 0.0 },
        .{ 1.0, 0.0, 1.0 },
        .{ 0.0, 1.0, 1.0 },
        .{ 1.0, 1.0, 1.0 },
    };

    var grid = try SpatialGrid.init(allocator, &points, 1.0);
    defer grid.deinit();

    for (0..8) |i| {
        const grid_result = try collectGridNeighbors(allocator, &grid, @intCast(i), 1.0);
        defer allocator.free(grid_result);
        const brute_result = try bruteForceNeighbors(allocator, &points, @intCast(i), 1.0);
        defer allocator.free(brute_result);
        try std.testing.expectEqualSlices(u32, brute_result, grid_result);
    }
}
