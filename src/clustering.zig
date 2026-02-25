//! Single-linkage hierarchical clustering for alpha spheres.
//!
//! Uses a Union-Find (Disjoint Set Union) data structure with path compression
//! and union by rank. Distances are computed inline in O(n²) time without
//! allocating a full distance matrix, keeping memory usage at O(n).

const std = @import("std");
const simd = @import("simd.zig");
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

    // Build clusters: union pairs within max_distance (upper triangle only).
    // Uses squared threshold to avoid sqrt; dist <= max ⟺ dist² <= max².
    const threshold_sq = max_distance * max_distance;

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
