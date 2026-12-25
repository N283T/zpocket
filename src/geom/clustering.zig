//! Single-linkage hierarchical clustering using `zbiokit_commons.spatial.Grid`.
//!
//! Uses Union-Find with path compression and union by rank. Candidate pairs
//! come from `zbiokit_commons.spatial.Grid` (which implements the exact cell
//! rule proven in `proofs/`, `ZpocketProofs.clusterLabels_grid_eq_float`).
//!
//! Lean 4 invariants preserved:
//! - Same f64 distance expression (`dx*dx + dy*dy + dz*dz <= threshold_sq`) in
//!   both `linkNearPairs` and the brute-force fallback/oracle `linkAllPairs`.
//! - Pairs are always tested as `(i, j)` with `i < j`.
//! - Canonical cluster IDs are assigned in ascending index order `0..n-1`.

const std = @import("std");
const spatial = @import("zbiokit_commons").spatial;
const simd = @import("simd.zig");
const candidate = @import("../model/candidate.zig");

fn find(parent: []u32, x: u32) u32 {
    var node = x;
    while (parent[node] != node) {
        parent[node] = parent[parent[node]];
        node = parent[node];
    }
    return node;
}

fn merge(parent: []u32, rank: []u32, x: u32, y: u32) void {
    const rx = find(parent, x);
    const ry = find(parent, y);
    if (rx == ry) return;

    if (rank[rx] < rank[ry]) {
        parent[rx] = ry;
    } else if (rank[rx] > rank[ry]) {
        parent[ry] = rx;
    } else {
        parent[ry] = rx;
        rank[rx] += 1;
    }
}

/// Perform single-linkage clustering on arbitrary 3D points.
/// Two points are linked if `dist^2 <= max_distance^2`.
/// Returns an owned slice of contiguous cluster IDs assigned in first-appearance order.
pub fn singleLinkagePoints(
    allocator: std.mem.Allocator,
    centers: []const [3]f64,
    max_distance: f64,
) ![]u32 {
    const n = centers.len;
    if (n > std.math.maxInt(u32)) return error.OutOfMemory;

    const parent = try allocator.alloc(u32, n);
    errdefer allocator.free(parent);
    const rank = try allocator.alloc(u32, n);
    defer allocator.free(rank);

    for (0..n) |i| {
        parent[i] = @intCast(i);
        rank[i] = 0;
    }

    const threshold_sq = max_distance * max_distance;
    if (!try linkNearPairs(allocator, centers, max_distance, threshold_sq, parent, rank)) {
        linkAllPairs(centers, threshold_sq, parent, rank);
    }

    for (0..n) |i| {
        parent[i] = find(parent, @intCast(i));
    }

    const root_to_cluster = rank;
    @memset(root_to_cluster, std.math.maxInt(u32));

    var next_id: u32 = 0;
    for (0..n) |i| {
        const root = parent[i];
        if (root_to_cluster[root] == std.math.maxInt(u32)) {
            root_to_cluster[root] = next_id;
            next_id += 1;
        }
        parent[i] = root_to_cluster[root];
    }

    return parent;
}

/// Single-linkage clustering on alpha spheres (convenience wrapper over `singleLinkagePoints`).
pub fn singleLinkageClustering(
    allocator: std.mem.Allocator,
    spheres: []const candidate.AlphaSphere,
    max_distance: f64,
) ![]u32 {
    const centers = try allocator.alloc([3]f64, spheres.len);
    defer allocator.free(centers);
    for (spheres, centers) |s, *c| c.* = s.center;
    return singleLinkagePoints(allocator, centers, max_distance);
}

/// Grid-accelerated pair linking justified by `ZpocketProofs.clusterLabels_grid_eq_float`.
fn linkNearPairs(
    allocator: std.mem.Allocator,
    centers: []const [3]f64,
    max_distance: f64,
    threshold_sq: f64,
    parent: []u32,
    rank: []u32,
) !bool {
    var grid = (try spatial.Grid.init(allocator, centers, max_distance)) orelse return false;
    defer grid.deinit(allocator);

    for (centers, 0..) |ci, i| {
        var it = grid.neighbors(ci).?;
        while (it.next()) |j| {
            if (j <= i) continue;
            const cj = centers[j];
            const dx = ci[0] - cj[0];
            const dy = ci[1] - cj[1];
            const dz = ci[2] - cj[2];
            if (dx * dx + dy * dy + dz * dz <= threshold_sq) {
                merge(parent, rank, @intCast(i), j);
            }
        }
    }
    return true;
}

/// Brute-force all-pairs scan (fallback outside proven grid range & test oracle).
fn linkAllPairs(
    centers: []const [3]f64,
    threshold_sq: f64,
    parent: []u32,
    rank: []u32,
) void {
    const n = centers.len;
    for (0..n) |i| {
        const ci = centers[i];
        var j: usize = i + 1;

        while (j + 4 <= n) : (j += 4) {
            const targets = [4][3]f64{
                centers[j],
                centers[j + 1],
                centers[j + 2],
                centers[j + 3],
            };
            const mask = simd.withinDistanceMask4(ci, targets, threshold_sq);
            if (mask != 0) {
                inline for (0..4) |k| {
                    if (mask & (@as(u4, 1) << @intCast(k)) != 0) {
                        merge(parent, rank, @intCast(i), @intCast(j + k));
                    }
                }
            }
        }

        while (j < n) : (j += 1) {
            const cj = centers[j];
            const dx = ci[0] - cj[0];
            const dy = ci[1] - cj[1];
            const dz = ci[2] - cj[2];
            if (dx * dx + dy * dy + dz * dz <= threshold_sq) {
                merge(parent, rank, @intCast(i), @intCast(j));
            }
        }
    }
}

// ===== Tests =====

fn expectGridMatchesAllPairs(centers: []const [3]f64, d: f64) !void {
    const allocator = std.testing.allocator;
    const ids = try singleLinkagePoints(allocator, centers, d);
    defer allocator.free(ids);

    const parent = try allocator.alloc(u32, centers.len);
    defer allocator.free(parent);
    const rank = try allocator.alloc(u32, centers.len);
    defer allocator.free(rank);
    for (parent, rank, 0..) |*p, *r, i| {
        p.* = @intCast(i);
        r.* = 0;
    }
    linkAllPairs(centers, d * d, parent, rank);
    const root_to_cluster = try allocator.alloc(u32, centers.len);
    defer allocator.free(root_to_cluster);
    @memset(root_to_cluster, std.math.maxInt(u32));
    var next_id: u32 = 0;
    for (0..centers.len) |i| {
        const root = find(parent, @intCast(i));
        if (root_to_cluster[root] == std.math.maxInt(u32)) {
            root_to_cluster[root] = next_id;
            next_id += 1;
        }
        try std.testing.expectEqual(root_to_cluster[root], ids[i]);
    }
}

test "clustering: transitivity and basic separation" {
    const alloc = std.testing.allocator;
    const pts = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 2.0, 0.0, 0.0 },
        .{ 4.0, 0.0, 0.0 },
        .{ 50.0, 0.0, 0.0 },
    };
    const ids = try singleLinkagePoints(alloc, &pts, 2.4);
    defer alloc.free(ids);
    try std.testing.expectEqual(ids[0], ids[1]);
    try std.testing.expectEqual(ids[0], ids[2]);
    try std.testing.expect(ids[0] != ids[3]);
}

test "grid clustering matches all-pairs oracle: random & adversarial" {
    var prng = std.Random.DefaultPrng.init(11);
    const rng = prng.random();
    var pts: [600][3]f64 = undefined;
    for (&pts) |*p| p.* = .{ rng.float(f64) * 40.0, rng.float(f64) * 25.0 - 60.0, rng.float(f64) * 15.0 };
    pts[1] = .{ pts[0][0] + 1.75, pts[0][1], pts[0][2] };
    for ([_]f64{ 0.9, 1.75, 2.4, 4.0 }) |d| try expectGridMatchesAllPairs(&pts, d);

    const d: f64 = 2.4;
    var lattice: [5 * 5 * 5][3]f64 = undefined;
    var k: usize = 0;
    for (0..5) |i| for (0..5) |j| for (0..5) |l| {
        lattice[k] = .{ @as(f64, @floatFromInt(i)) * d, @as(f64, @floatFromInt(j)) * d, @as(f64, @floatFromInt(l)) * d };
        k += 1;
    };
    try expectGridMatchesAllPairs(&lattice, d);
    try expectGridMatchesAllPairs(&lattice, d * 0.999);

    const edge = 1.0 / spatial.invCell(d);
    var bound: [30][3]f64 = undefined;
    for (&bound, 0..) |*p, i| p.* = .{ @as(f64, @floatFromInt(i)) * edge, 0.0, @as(f64, @floatFromInt(i % 2)) * edge };
    try expectGridMatchesAllPairs(&bound, d);

    const same: [10][3]f64 = @splat(.{ 3.0, -1.0, 2.0 });
    try expectGridMatchesAllPairs(&same, d);
    try expectGridMatchesAllPairs(&same, 0.0);
}
