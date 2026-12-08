//! Single-linkage hierarchical clustering for alpha spheres.
//!
//! Uses a Union-Find (Disjoint Set Union) data structure with path compression
//! and union by rank. Candidate pairs come from a cell list (`spatial.Grid`),
//! so the work is proportional to the number of close pairs rather than n².

const std = @import("std");
const simd = @import("simd.zig");
const spatial = @import("spatial.zig");
const types = @import("types.zig");

// ===== Distance Helper =====

/// Euclidean distance between two alpha sphere centers ([3]f64).
inline fn sphereDistance(a: types.AlphaSphere, b: types.AlphaSphere) f64 {
    const dx = a.center[0] - b.center[0];
    const dy = a.center[1] - b.center[1];
    const dz = a.center[2] - b.center[2];
    return @sqrt(dx * dx + dy * dy + dz * dz);
}

// ===== Union-Find =====
//
// NOTE: find() and merge() intentionally MUTATE the parent[] and rank[]
// slices in place. This is the standard Union-Find algorithm where path
// compression and union by rank require mutable state. These slices are
// local temporaries allocated within singleLinkageClustering() and freed
// before returning — no caller-visible mutation occurs.

/// Find the representative root of the set containing x.
/// Applies path compression: every node along the path is made
/// to point directly at the root, flattening future lookups.
fn find(parent: []u32, x: u32) u32 {
    var node = x;
    while (parent[node] != node) {
        // Path compression: point directly to grandparent (mutates parent[]).
        parent[node] = parent[parent[node]];
        node = parent[node];
    }
    return node;
}

/// Merge the sets containing x and y using union by rank.
/// The root of the smaller-ranked tree is attached to the root of the
/// larger-ranked tree to keep the structure shallow.
fn merge(parent: []u32, rank: []u32, x: u32, y: u32) void {
    const rx = find(parent, x);
    const ry = find(parent, y);
    if (rx == ry) return; // Already in the same set.

    // Attach smaller rank tree under larger rank root (mutates parent[], rank[]).
    if (rank[rx] < rank[ry]) {
        parent[rx] = ry;
    } else if (rank[rx] > rank[ry]) {
        parent[ry] = rx;
    } else {
        parent[ry] = rx;
        rank[rx] += 1;
    }
}

// ===== Public API =====

/// Perform single-linkage hierarchical clustering on alpha spheres.
///
/// Two spheres are linked if the Euclidean distance between their centers
/// is ≤ max_distance. Transitivity is handled by union-find: if A–B and
/// B–C are within threshold, A, B, and C end up in the same cluster even
/// if A–C exceeds the threshold.
///
/// Returns an owned slice of length spheres.len where result[i] is the
/// cluster ID assigned to sphere i. Cluster IDs are contiguous starting
/// from 0. The caller must free the returned slice.
pub fn singleLinkageClustering(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    max_distance: f64,
) ![]u32 {
    const n = spheres.len;

    // Guard: indices are u32, so n must fit.
    if (n > std.math.maxInt(u32)) return error.OutOfMemory;

    // Allocate union-find arrays.
    const parent = try allocator.alloc(u32, n);
    errdefer allocator.free(parent);
    const rank = try allocator.alloc(u32, n);
    defer allocator.free(rank);

    // Initialize: each sphere is its own cluster.
    for (0..n) |i| {
        parent[i] = @intCast(i);
        rank[i] = 0;
    }

    // Build clusters: union pairs within max_distance.
    // Uses squared threshold to avoid sqrt; dist <= max ⟺ dist² <= max².
    // The partition does not depend on the order of the merges, and cluster
    // IDs are assigned below by first occurrence, so the result is the same
    // as merging all pairs in index order.
    const threshold_sq = max_distance * max_distance;
    if (!try linkNearPairs(allocator, spheres, max_distance, threshold_sq, parent, rank)) {
        linkAllPairs(spheres, threshold_sq, parent, rank);
    }

    // Resolve all roots FIRST before overwriting parent with cluster IDs.
    // find() does path compression (mutates parent[]), so we must complete
    // all find() calls before repurposing parent[] for output.
    for (0..n) |i| {
        parent[i] = find(parent, @intCast(i));
    }

    // Now parent[i] = root of node i. Assign contiguous cluster IDs.
    // Reuse `rank` as a temporary map: root_id → cluster_id.
    const root_to_cluster = rank; // reuse allocation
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

    // `parent` now holds the cluster assignment for each sphere.
    return parent;
}

/// Union every pair within `threshold_sq`, with candidates from a grid.
/// Returns false (and does nothing) if no grid can be built for this input
/// (`max_distance` outside the proven range, extreme extents), in which
/// case the caller scans all pairs.
///
/// Justified by `ZpocketProofs.clusterLabels_grid_eq_float`: every pair is
/// tested as (min index, max index) with the same f64 expression as
/// `linkAllPairs`, the candidates of `i` include every sphere in the 27
/// cells around it (`spatial.Grid`), and the labels assigned afterwards
/// depend only on the partition, not on the merge order.
fn linkNearPairs(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    max_distance: f64,
    threshold_sq: f64,
    parent: []u32,
    rank: []u32,
) !bool {
    const centers = try allocator.alloc([3]f64, spheres.len);
    defer allocator.free(centers);
    for (spheres, centers) |s, *c| c.* = s.center;
    var grid = (try spatial.Grid.init(allocator, centers, max_distance)) orelse return false;
    defer grid.deinit(allocator);

    for (centers, 0..) |ci, i| {
        // The centres built the grid, so they are always inside its box.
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

/// Union every pair within `threshold_sq` by testing all pairs: the
/// brute-force scan, used when no grid can be built and as the test oracle.
fn linkAllPairs(
    spheres: []const types.AlphaSphere,
    threshold_sq: f64,
    parent: []u32,
    rank: []u32,
) void {
    const n = spheres.len;
    for (0..n) |i| {
        const ci = spheres[i].center;
        var j: usize = i + 1;

        // SIMD batch: process 4 spheres at a time.
        while (j + 4 <= n) : (j += 4) {
            const targets = [4][3]f64{
                spheres[j].center,
                spheres[j + 1].center,
                spheres[j + 2].center,
                spheres[j + 3].center,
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

        // Scalar tail: remaining elements that don't fill a 4-wide batch.
        while (j < n) : (j += 1) {
            const cj = spheres[j].center;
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

test "2 close + 1 far: 2 clusters" {
    const allocator = std.testing.allocator;

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 1.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 100.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
    };

    const ids = try singleLinkageClustering(allocator, &spheres, 2.0);
    defer allocator.free(ids);

    // Spheres 0 and 1 are 1.0 apart (within 2.0) → same cluster.
    // Sphere 2 is 99 Å away → different cluster.
    try std.testing.expectEqual(ids[0], ids[1]);
    try std.testing.expect(ids[0] != ids[2]);

    // Exactly 2 distinct cluster IDs.
    const id_set = [_]u32{ ids[0], ids[2] };
    try std.testing.expect(id_set[0] != id_set[1]);
}

test "all within distance: 1 cluster" {
    const allocator = std.testing.allocator;

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 1.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 2.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 3.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
    };

    const ids = try singleLinkageClustering(allocator, &spheres, 5.0);
    defer allocator.free(ids);

    // All pairs are within 5.0 Å → single cluster.
    try std.testing.expectEqual(ids[0], ids[1]);
    try std.testing.expectEqual(ids[0], ids[2]);
    try std.testing.expectEqual(ids[0], ids[3]);
}

test "threshold 0: every sphere is its own cluster" {
    const allocator = std.testing.allocator;

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 1.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 2.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
    };

    // max_distance = 0.0: only zero-distance pairs would merge, but no two
    // distinct spheres have identical centers, so every sphere is isolated.
    const ids = try singleLinkageClustering(allocator, &spheres, 0.0);
    defer allocator.free(ids);

    try std.testing.expect(ids[0] != ids[1]);
    try std.testing.expect(ids[0] != ids[2]);
    try std.testing.expect(ids[1] != ids[2]);
    try std.testing.expectEqual(@as(usize, 3), ids.len);
}

test "large threshold: all spheres in 1 cluster" {
    const allocator = std.testing.allocator;

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 50.0, 50.0, 50.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ -30.0, 20.0, 10.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
    };

    const ids = try singleLinkageClustering(allocator, &spheres, 1000.0);
    defer allocator.free(ids);

    try std.testing.expectEqual(ids[0], ids[1]);
    try std.testing.expectEqual(ids[0], ids[2]);
}

test "chain clustering: A-B close, B-C close, A-C far → 1 cluster (transitivity)" {
    const allocator = std.testing.allocator;

    // A at origin, B at 2.0 (within 2.4), C at 4.0 from A but 2.0 from B.
    // dist(A,C) = 4.0 > 2.4, but A and C are linked through B.
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false }, // A
        .{ .center = .{ 2.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false }, // B
        .{ .center = .{ 4.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false }, // C
    };

    // dist(A,B) = 2.0 ≤ 2.4 ✓  dist(B,C) = 2.0 ≤ 2.4 ✓  dist(A,C) = 4.0 > 2.4
    const ids = try singleLinkageClustering(allocator, &spheres, 2.4);
    defer allocator.free(ids);

    // All three should end up in the same cluster via transitivity.
    try std.testing.expectEqual(ids[0], ids[1]);
    try std.testing.expectEqual(ids[0], ids[2]);
}

test "empty input: empty result" {
    const allocator = std.testing.allocator;

    const spheres = [_]types.AlphaSphere{};
    const ids = try singleLinkageClustering(allocator, &spheres, 2.4);
    defer allocator.free(ids);

    try std.testing.expectEqual(@as(usize, 0), ids.len);
}

test "single sphere: 1 cluster" {
    const allocator = std.testing.allocator;

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 5.0, 3.0, -1.0 }, .radius = 2.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = true },
    };

    const ids = try singleLinkageClustering(allocator, &spheres, 2.4);
    defer allocator.free(ids);

    try std.testing.expectEqual(@as(usize, 1), ids.len);
    try std.testing.expectEqual(@as(u32, 0), ids[0]);
}

test "SIMD path: 6 spheres, 2 clusters (exercises 4-wide batch)" {
    // 6 spheres ensures the SIMD inner loop (j + 4 <= n) is entered for i=0.
    // Cluster A: spheres 0-3 spaced 1.0 apart along x-axis (within 1.5 threshold).
    // Cluster B: spheres 4-5 at x=100, spaced 1.0 apart.
    const allocator = std.testing.allocator;

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 1.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 2.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 3.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 100.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 101.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
    };

    const ids = try singleLinkageClustering(allocator, &spheres, 1.5);
    defer allocator.free(ids);

    try std.testing.expectEqual(@as(usize, 6), ids.len);

    // Cluster A: spheres 0-3 all in same cluster.
    try std.testing.expectEqual(ids[0], ids[1]);
    try std.testing.expectEqual(ids[0], ids[2]);
    try std.testing.expectEqual(ids[0], ids[3]);

    // Cluster B: spheres 4-5 in same cluster.
    try std.testing.expectEqual(ids[4], ids[5]);

    // Clusters A and B are different.
    try std.testing.expect(ids[0] != ids[4]);
}

test "SIMD path: 8 spheres, all one cluster via transitivity" {
    // 8 spheres in a chain along x-axis, each 2.0 apart.
    // Threshold 2.5 links each adjacent pair; transitivity merges all.
    // Exercises both SIMD batches and scalar tail in the inner loop.
    const allocator = std.testing.allocator;

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 2.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 4.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 6.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 8.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 10.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 12.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 14.0, 0.0, 0.0 }, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
    };

    const ids = try singleLinkageClustering(allocator, &spheres, 2.5);
    defer allocator.free(ids);

    try std.testing.expectEqual(@as(usize, 8), ids.len);

    // All 8 spheres should be in the same cluster.
    for (1..8) |i| {
        try std.testing.expectEqual(ids[0], ids[i]);
    }
}

fn expectGridMatchesAllPairs(spheres: []const types.AlphaSphere, d: f64) !void {
    const allocator = std.testing.allocator;
    const ids = try singleLinkageClustering(allocator, spheres, d);
    defer allocator.free(ids);

    // Oracle: the all-pairs scan with the same labelling.
    const parent = try allocator.alloc(u32, spheres.len);
    defer allocator.free(parent);
    const rank = try allocator.alloc(u32, spheres.len);
    defer allocator.free(rank);
    for (parent, rank, 0..) |*p, *r, i| {
        p.* = @intCast(i);
        r.* = 0;
    }
    linkAllPairs(spheres, d * d, parent, rank);
    const root_to_cluster = try allocator.alloc(u32, spheres.len);
    defer allocator.free(root_to_cluster);
    @memset(root_to_cluster, std.math.maxInt(u32));
    var next_id: u32 = 0;
    for (0..spheres.len) |i| {
        const root = find(parent, @intCast(i));
        if (root_to_cluster[root] == std.math.maxInt(u32)) {
            root_to_cluster[root] = next_id;
            next_id += 1;
        }
        try std.testing.expectEqual(root_to_cluster[root], ids[i]);
    }
}

fn testSphere(c: [3]f64) types.AlphaSphere {
    return .{ .center = c, .radius = 1.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false };
}

test "grid clustering matches the all-pairs scan: random input" {
    var prng = std.Random.DefaultPrng.init(11);
    const rng = prng.random();
    var spheres: [600]types.AlphaSphere = undefined;
    for (&spheres) |*s| s.* = testSphere(.{ rng.float(f64) * 40.0, rng.float(f64) * 25.0 - 60.0, rng.float(f64) * 15.0 });
    // A pair exactly at the threshold must link in both versions.
    spheres[1].center = .{ spheres[0].center[0] + 1.75, spheres[0].center[1], spheres[0].center[2] };
    for ([_]f64{ 0.9, 1.75, 2.4, 4.0 }) |d| try expectGridMatchesAllPairs(&spheres, d);
}

test "grid clustering matches the all-pairs scan: adversarial input" {
    // Lattice at exactly the threshold spacing: every neighbour pair is at
    // the threshold and every coordinate sits on a multiple of it.
    const d: f64 = 2.4;
    var lattice: [5 * 5 * 5]types.AlphaSphere = undefined;
    var k: usize = 0;
    for (0..5) |i| for (0..5) |j| for (0..5) |l| {
        lattice[k] = testSphere(.{ @as(f64, @floatFromInt(i)) * d, @as(f64, @floatFromInt(j)) * d, @as(f64, @floatFromInt(l)) * d });
        k += 1;
    };
    try expectGridMatchesAllPairs(&lattice, d);
    try expectGridMatchesAllPairs(&lattice, d * 0.999);

    // Points on the grid's own cell boundaries.
    const edge = 1.0 / spatial.invCell(d);
    var bound: [30]types.AlphaSphere = undefined;
    for (&bound, 0..) |*s, i| s.* = testSphere(.{ @as(f64, @floatFromInt(i)) * edge, 0.0, @as(f64, @floatFromInt(i % 2)) * edge });
    try expectGridMatchesAllPairs(&bound, d);

    // Coincident points, all in a single cell, and an elongated box.
    const same: [10]types.AlphaSphere = @splat(testSphere(.{ 3.0, -1.0, 2.0 }));
    try expectGridMatchesAllPairs(&same, d);
    try expectGridMatchesAllPairs(&same, 0.0);
    var line: [400]types.AlphaSphere = undefined;
    for (&line, 0..) |*s, i| s.* = testSphere(.{ @as(f64, @floatFromInt(i)) * 1.3 + @as(f64, @floatFromInt(i % 7)) * 0.9, 0.0, 0.0 });
    try expectGridMatchesAllPairs(&line, d);
}
