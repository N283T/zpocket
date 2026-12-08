//! Uniform grid (cell list) over points for fixed-radius neighbor queries.
//!
//! A query returns candidate points from every cell that overlaps the box
//! `[p - reach, p + reach]`; callers apply their own exact distance test to
//! the candidates. A grid is only a filter: as long as every point the
//! caller's test would accept lies inside the queried box, results are
//! identical to a full scan. `queryReach` pads the radius so that this holds
//! under floating-point rounding (see there).
//!
//! Points inside a cell are stored in ascending index order.

const std = @import("std");

/// Cell edge length for a grid queried with radius `threshold`.
///
/// Kept in one place so the margin can be adjusted. The cell index of a
/// coordinate is `floor((x - min) * (1 / cell))`, clamped to the grid.
pub fn cellSize(threshold: f64) f64 {
    return threshold * (1.0 + 1e-9);
}

/// Half-width of the box to query for a distance test with radius `r`.
///
/// The callers' distance tests run in f32 on f32-rounded coordinates (or in
/// f64), so a pair the test accepts can be up to a few f32 ulps farther
/// apart in f64 than `r`. The relative and absolute pads (1e-6, 1e-3 A)
/// exceed that for coordinates below 10^4 A; a larger box only adds
/// candidates, never drops one.
pub fn queryReach(r: f64) f64 {
    return r * (1.0 + 1e-6) + 1e-3;
}

/// Grids with more cells than this per point get larger cells (a sparse
/// structure with a few far outliers would otherwise allocate huge arrays).
const max_cells_per_point = 8;

pub const Grid = struct {
    lo: [3]f64,
    inv_cell: f64,
    dims: [3]u32,
    /// `start[c]..start[c+1]` indexes `items` for cell `c`.
    start: []u32,
    /// Point indices grouped by cell, ascending within a cell.
    items: []u32,

    pub const Range = struct {
        lo: [3]u32,
        hi: [3]u32,
    };

    /// Grid over `points` with cells of edge `cell_edge` (from `cellSize`), or
    /// larger if the bounding box would need too many cells.
    pub fn init(allocator: std.mem.Allocator, points: []const [3]f64, cell_edge: f64) !Grid {
        std.debug.assert(cell_edge > 0.0);
        const n = points.len;
        var lo: [3]f64 = @splat(0.0);
        var hi: [3]f64 = @splat(0.0);
        if (n > 0) {
            lo = points[0];
            hi = points[0];
            for (points[1..]) |p| for (0..3) |a| {
                lo[a] = @min(lo[a], p[a]);
                hi[a] = @max(hi[a], p[a]);
            };
        }
        var edge = cell_edge;
        var dims: [3]u32 = undefined;
        while (true) {
            var total: f64 = 1.0;
            for (0..3) |a| {
                const d = @floor((hi[a] - lo[a]) / edge) + 1.0;
                total *= d;
            }
            if (total <= @as(f64, @floatFromInt(max_cells_per_point * n + 64))) {
                for (0..3) |a| dims[a] = @intFromFloat(@floor((hi[a] - lo[a]) / edge) + 1.0);
                break;
            }
            edge *= 2.0;
        }

        var self: Grid = .{
            .lo = lo,
            .inv_cell = 1.0 / edge,
            .dims = dims,
            .start = undefined,
            .items = undefined,
        };
        const n_cells = @as(usize, dims[0]) * dims[1] * dims[2];
        self.start = try allocator.alloc(u32, n_cells + 1);
        errdefer allocator.free(self.start);
        self.items = try allocator.alloc(u32, n);
        errdefer allocator.free(self.items);

        const cell_of = try allocator.alloc(u32, n);
        defer allocator.free(cell_of);
        @memset(self.start, 0);
        for (points, cell_of) |p, *c| {
            c.* = self.cellIndex(.{ self.coord(p[0], 0), self.coord(p[1], 1), self.coord(p[2], 2) });
            self.start[c.* + 1] += 1;
        }
        for (1..n_cells + 1) |c| self.start[c] += self.start[c - 1];
        // Counting sort; stable, so indices stay ascending within a cell.
        const fill = try allocator.dupe(u32, self.start[0..n_cells]);
        defer allocator.free(fill);
        for (cell_of, 0..) |c, i| {
            self.items[fill[c]] = @intCast(i);
            fill[c] += 1;
        }
        return self;
    }

    pub fn deinit(self: *Grid, allocator: std.mem.Allocator) void {
        allocator.free(self.start);
        allocator.free(self.items);
        self.* = undefined;
    }

    /// Cell coordinate of `x` along `axis`: floor((x - min) * inv_cell), clamped.
    pub fn coord(self: *const Grid, x: f64, axis: usize) u32 {
        const c = @floor((x - self.lo[axis]) * self.inv_cell);
        if (!(c >= 0.0)) return 0; // also catches NaN
        const max: f64 = @floatFromInt(self.dims[axis] - 1);
        return @intFromFloat(@min(c, max));
    }

    fn cellIndex(self: *const Grid, c: [3]u32) u32 {
        return (c[0] * self.dims[1] + c[1]) * self.dims[2] + c[2];
    }

    /// Cells overlapping the box `[p - reach, p + reach]`.
    pub fn range(self: *const Grid, p: [3]f64, reach: f64) Range {
        var r: Range = undefined;
        for (0..3) |a| {
            r.lo[a] = self.coord(p[a] - reach, a);
            r.hi[a] = self.coord(p[a] + reach, a);
        }
        return r;
    }

    /// Points in cell (x, y, z), ascending.
    pub fn cell(self: *const Grid, x: u32, y: u32, z: u32) []const u32 {
        const c = self.cellIndex(.{ x, y, z });
        return self.items[self.start[c]..self.start[c + 1]];
    }

    /// Iterator over the candidate points of a range, cell by cell.
    pub fn iterate(self: *const Grid, r: Range) Iterator {
        return .{ .grid = self, .r = r, .x = r.lo[0], .y = r.lo[1], .z = r.lo[2], .cur = &.{} };
    }

    pub const Iterator = struct {
        grid: *const Grid,
        r: Range,
        x: u32,
        y: u32,
        z: u32,
        cur: []const u32,
        done: bool = false,

        pub fn next(it: *Iterator) ?u32 {
            while (it.cur.len == 0) {
                if (it.done) return null;
                it.cur = it.grid.cell(it.x, it.y, it.z);
                // Advance to the next cell (z fastest).
                if (it.z < it.r.hi[2]) {
                    it.z += 1;
                } else if (it.y < it.r.hi[1]) {
                    it.z = it.r.lo[2];
                    it.y += 1;
                } else if (it.x < it.r.hi[0]) {
                    it.z = it.r.lo[2];
                    it.y = it.r.lo[1];
                    it.x += 1;
                } else {
                    it.done = true;
                }
            }
            const v = it.cur[0];
            it.cur = it.cur[1..];
            return v;
        }
    };
};

// ===== Tests =====

const testing = std.testing;

fn bruteForce(allocator: std.mem.Allocator, pts: []const [3]f64, p: [3]f64, r: f64) ![]u32 {
    var out: std.ArrayList(u32) = .empty;
    for (pts, 0..) |q, i| {
        const d = [3]f64{ q[0] - p[0], q[1] - p[1], q[2] - p[2] };
        if (d[0] * d[0] + d[1] * d[1] + d[2] * d[2] <= r * r) try out.append(allocator, @intCast(i));
    }
    return out.toOwnedSlice(allocator);
}

test "Grid: range queries find exactly the points of a full scan" {
    const allocator = testing.allocator;
    var prng = std.Random.DefaultPrng.init(7);
    const rng = prng.random();
    var pts: [500][3]f64 = undefined;
    for (&pts) |*p| p.* = .{ rng.float(f64) * 30.0 - 5.0, rng.float(f64) * 20.0, rng.float(f64) * 10.0 + 100.0 };

    for ([_]f64{ 0.5, 2.4, 7.3 }) |r| {
        var grid = try Grid.init(allocator, &pts, cellSize(2.4));
        defer grid.deinit(allocator);
        for (pts[0..50]) |p| {
            const expected = try bruteForce(allocator, &pts, p, r);
            defer allocator.free(expected);
            var got: std.ArrayList(u32) = .empty;
            defer got.deinit(allocator);
            var it = grid.iterate(grid.range(p, queryReach(r)));
            while (it.next()) |i| {
                const q = pts[i];
                const d = [3]f64{ q[0] - p[0], q[1] - p[1], q[2] - p[2] };
                if (d[0] * d[0] + d[1] * d[1] + d[2] * d[2] <= r * r) try got.append(allocator, i);
            }
            std.mem.sort(u32, got.items, {}, std.sort.asc(u32));
            try testing.expectEqualSlices(u32, expected, got.items);
        }
    }
}

test "Grid: empty input and far outliers" {
    const allocator = testing.allocator;
    var empty = try Grid.init(allocator, &.{}, 1.0);
    defer empty.deinit(allocator);
    var it = empty.iterate(empty.range(.{ 0, 0, 0 }, 5.0));
    try testing.expect(it.next() == null);

    const pts = [_][3]f64{ .{ 0, 0, 0 }, .{ 1e6, 1e6, 1e6 }, .{ 0.5, 0, 0 } };
    var grid = try Grid.init(allocator, &pts, 1.0);
    defer grid.deinit(allocator);
    try testing.expect(@as(usize, grid.dims[0]) * grid.dims[1] * grid.dims[2] <= max_cells_per_point * 3 + 64);
    var it2 = grid.iterate(grid.range(.{ 0, 0, 0 }, 1.0));
    var count: usize = 0;
    while (it2.next()) |_| count += 1;
    try testing.expect(count >= 2);
}
