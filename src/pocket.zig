//! Pocket assignment, filtering, and refinement.
//!
//! Groups alpha spheres by cluster ID into candidate pockets, filters out
//! pockets with too few spheres, and iteratively merges pockets whose
//! barycenters are within a refinement distance threshold.

const std = @import("std");
const types = @import("types.zig");

// ===== Public Result Type =====

/// Owned result of pocket assignment. Call deinit() to free all memory.
pub const PocketResult = struct {
    pockets: []types.Pocket,
    allocator: std.mem.Allocator,

    pub fn deinit(self: *PocketResult) void {
        for (self.pockets) |pocket| {
            self.allocator.free(pocket.sphere_indices);
        }
        self.allocator.free(self.pockets);
    }
};

// ===== Internal Helpers =====

/// Compute the barycenter (average center) of the given sphere indices.
fn computeCenter(spheres: []const types.AlphaSphere, indices: []const u32) [3]f64 {
    if (indices.len == 0) return .{ 0, 0, 0 };
    var cx: f64 = 0;
    var cy: f64 = 0;
    var cz: f64 = 0;
    for (indices) |idx| {
        cx += spheres[idx].center[0];
        cy += spheres[idx].center[1];
        cz += spheres[idx].center[2];
    }
    const n = @as(f64, @floatFromInt(indices.len));
    return .{ cx / n, cy / n, cz / n };
}

/// Count apolar and polar spheres from indices.
fn countPolarities(
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    n_apol: *u32,
    n_pol: *u32,
) void {
    n_apol.* = 0;
    n_pol.* = 0;
    for (indices) |idx| {
        if (spheres[idx].is_apolar) {
            n_apol.* += 1;
        } else {
            n_pol.* += 1;
        }
    }
}

/// Euclidean distance between two 3D points.
inline fn dist3(a: [3]f64, b: [3]f64) f64 {
    const dx = a[0] - b[0];
    const dy = a[1] - b[1];
    const dz = a[2] - b[2];
    return @sqrt(dx * dx + dy * dy + dz * dz);
}

// ===== Grouping =====

/// A mutable, owned pocket during construction (before becoming types.Pocket).
const MutablePocket = struct {
    /// Owned indices; grows as spheres are added.
    indices: std.ArrayList(u32),

    fn deinit(self: *MutablePocket, allocator: std.mem.Allocator) void {
        self.indices.deinit(allocator);
    }
};

/// Group sphere indices by cluster ID.
/// Returns a slice of MutablePocket (one per unique cluster ID).
/// Caller must free each pocket's indices list and the outer slice.
///
/// Assumes cluster_ids are contiguous 0..max_id (as produced by
/// singleLinkageClustering). Non-contiguous IDs would create empty
/// pockets for the gaps, which are later filtered out by filterBySize.
fn groupByClusters(
    allocator: std.mem.Allocator,
    n_spheres: usize,
    cluster_ids: []const u32,
) ![]MutablePocket {
    // Find the number of distinct clusters.
    var max_id: u32 = 0;
    for (cluster_ids) |id| {
        if (id > max_id) max_id = id;
    }
    const n_clusters = if (n_spheres == 0) 0 else max_id + 1;

    const pockets = try allocator.alloc(MutablePocket, n_clusters);
    errdefer {
        for (pockets) |*p| p.deinit(allocator);
        allocator.free(pockets);
    }
    for (pockets) |*p| {
        p.indices = std.ArrayList(u32){};
    }

    for (0..n_spheres) |i| {
        const cid = cluster_ids[i];
        try pockets[cid].indices.append(allocator, @intCast(i));
    }

    return pockets;
}

// ===== Filtering =====

/// Remove pockets with fewer than min_spheres from the list (in-place).
/// Freed pockets' index lists are deallocated.
fn filterBySize(
    allocator: std.mem.Allocator,
    pockets: *std.ArrayList(types.Pocket),
    min_spheres: u32,
) void {
    var i: usize = 0;
    while (i < pockets.items.len) {
        if (pockets.items[i].sphere_indices.len < @as(usize, min_spheres)) {
            allocator.free(pockets.items[i].sphere_indices);
            _ = pockets.swapRemove(i);
        } else {
            i += 1;
        }
    }
}

// ===== Merging =====

/// Merge pocket at index `src` into pocket at index `dst`.
/// After merging: dst's indices contain both sets, center and counts are updated.
/// src's sphere_indices slice is freed and replaced with an empty sentinel.
fn mergePocketInto(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    pockets: []types.Pocket,
    dst: usize,
    src: usize,
) !void {
    const dst_len = pockets[dst].sphere_indices.len;
    const src_len = pockets[src].sphere_indices.len;

    // Allocate combined slice.
    const combined = try allocator.alloc(u32, dst_len + src_len);
    @memcpy(combined[0..dst_len], pockets[dst].sphere_indices);
    @memcpy(combined[dst_len..], pockets[src].sphere_indices);

    // Free old allocations.
    allocator.free(pockets[dst].sphere_indices);
    allocator.free(pockets[src].sphere_indices);

    pockets[dst].sphere_indices = combined;
    // Empty sentinel: &.{} is a zero-length slice pointing to comptime storage.
    // This is safe to skip in deinit (free of a zero-length slice is a no-op)
    // and signals that this pocket has been merged away. The same pattern is
    // used in pipeline.zig to transfer ownership from PocketResult to PipelineResult.
    pockets[src].sphere_indices = &.{};

    // Recompute center and polarity counts.
    pockets[dst].center = computeCenter(spheres, combined);
    countPolarities(spheres, combined, &pockets[dst].n_alpha_apol, &pockets[dst].n_alpha_pol);
}

/// Iteratively merge pockets whose centers are within refine_distance.
/// Repeats until no merge occurs in a full pass.
fn refinePockets(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    pockets: *std.ArrayList(types.Pocket),
    refine_distance: f64,
) !void {
    var merged = true;
    while (merged) {
        merged = false;
        const n = pockets.items.len;
        outer: for (0..n) |i| {
            for (i + 1..n) |j| {
                if (dist3(pockets.items[i].center, pockets.items[j].center) <= refine_distance) {
                    try mergePocketInto(allocator, spheres, pockets.items, i, j);
                    // Remove the now-empty pocket j (its slice is &.{}, no free).
                    _ = pockets.swapRemove(j);
                    merged = true;
                    break :outer;
                }
            }
        }
    }
}

// ===== Public API =====

/// Assign alpha spheres to pockets, filter, and refine.
///
/// Steps:
///   1. Group spheres by cluster ID.
///   2. Filter out clusters with fewer than params.min_spheres_per_pocket spheres.
///   3. Merge pockets whose barycenters are within params.refine_distance (Å).
///   4. Filter again after merging.
///
/// Returns an owned PocketResult. Caller must call deinit().
pub fn assignPockets(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    cluster_ids: []const u32,
    params: types.PipelineParams,
) !PocketResult {
    // Step 1: group by cluster.
    const mut_pockets = try groupByClusters(allocator, spheres.len, cluster_ids);
    defer {
        for (mut_pockets) |*p| p.deinit(allocator);
        allocator.free(mut_pockets);
    }

    // Step 2: build typed pockets, skipping clusters below minimum size.
    var pockets = std.ArrayList(types.Pocket){};
    errdefer {
        for (pockets.items) |p| allocator.free(p.sphere_indices);
        pockets.deinit(allocator);
    }

    for (mut_pockets) |*mp| {
        const count = mp.indices.items.len;
        if (count < params.min_spheres_per_pocket) continue;

        const owned_indices = try allocator.dupe(u32, mp.indices.items);
        errdefer allocator.free(owned_indices);

        var n_apol: u32 = 0;
        var n_pol: u32 = 0;
        countPolarities(spheres, owned_indices, &n_apol, &n_pol);

        try pockets.append(allocator, types.Pocket{
            .sphere_indices = owned_indices,
            .score = 0.0,
            .drug_score = 0.0,
            .center = computeCenter(spheres, owned_indices),
            .n_alpha_apol = n_apol,
            .n_alpha_pol = n_pol,
            .descriptors = null,
        });
    }

    // Step 3: refine by merging nearby pockets.
    try refinePockets(allocator, spheres, &pockets, params.refine_distance);

    // Step 4: filter again after merging.
    filterBySize(allocator, &pockets, params.min_spheres_per_pocket);

    // Transfer ownership to result.
    const owned_pockets = try pockets.toOwnedSlice(allocator);
    return PocketResult{
        .pockets = owned_pockets,
        .allocator = allocator,
    };
}

// ===== Tests =====

/// Build a sphere at a given center with the given apolar flag.
fn makeSphere(cx: f64, cy: f64, cz: f64, apolar: bool) types.AlphaSphere {
    return .{
        .center = .{ cx, cy, cz },
        .radius = 1.0,
        .neighbor_atoms = .{ 0, 1, 2, 3 },
        .is_apolar = apolar,
    };
}

/// Build a slice of N identical spheres at the given center.
fn makeSpheres(
    allocator: std.mem.Allocator,
    n: usize,
    cx: f64,
    cy: f64,
    cz: f64,
    apolar: bool,
) ![]types.AlphaSphere {
    const s = try allocator.alloc(types.AlphaSphere, n);
    for (s) |*sp| sp.* = makeSphere(cx, cy, cz, apolar);
    return s;
}

test "basic pocket creation: 2 clusters, each with >15 spheres" {
    const allocator = std.testing.allocator;
    const params = types.PipelineParams{ .min_spheres_per_pocket = 15 };

    // 20 spheres in cluster 0 at (0,0,0), 20 spheres in cluster 1 at (100,0,0).
    const s0 = try makeSpheres(allocator, 20, 0, 0, 0, true);
    defer allocator.free(s0);
    const s1 = try makeSpheres(allocator, 20, 100, 0, 0, false);
    defer allocator.free(s1);

    var all_spheres = std.ArrayList(types.AlphaSphere){};
    defer all_spheres.deinit(allocator);
    try all_spheres.appendSlice(allocator, s0);
    try all_spheres.appendSlice(allocator, s1);

    var cluster_ids = std.ArrayList(u32){};
    defer cluster_ids.deinit(allocator);
    for (0..20) |_| try cluster_ids.append(allocator, 0);
    for (0..20) |_| try cluster_ids.append(allocator, 1);

    var result = try assignPockets(allocator, all_spheres.items, cluster_ids.items, params);
    defer result.deinit();

    try std.testing.expectEqual(@as(usize, 2), result.pockets.len);
    try std.testing.expectEqual(@as(usize, 20), result.pockets[0].sphere_indices.len);
    try std.testing.expectEqual(@as(usize, 20), result.pockets[1].sphere_indices.len);
}

test "min spheres filter: small cluster filtered, large cluster kept" {
    const allocator = std.testing.allocator;
    const params = types.PipelineParams{ .min_spheres_per_pocket = 15, .refine_distance = 4.5 };

    // Cluster 0: 5 spheres at origin (below threshold).
    // Cluster 1: 20 spheres far away (above threshold).
    var spheres = std.ArrayList(types.AlphaSphere){};
    defer spheres.deinit(allocator);
    for (0..5) |_| try spheres.append(allocator, makeSphere(0, 0, 0, true));
    for (0..20) |_| try spheres.append(allocator, makeSphere(100, 0, 0, false));

    var cluster_ids = std.ArrayList(u32){};
    defer cluster_ids.deinit(allocator);
    for (0..5) |_| try cluster_ids.append(allocator, 0);
    for (0..20) |_| try cluster_ids.append(allocator, 1);

    var result = try assignPockets(allocator, spheres.items, cluster_ids.items, params);
    defer result.deinit();

    try std.testing.expectEqual(@as(usize, 1), result.pockets.len);
    try std.testing.expectEqual(@as(usize, 20), result.pockets[0].sphere_indices.len);
}

test "center calculation: barycenter is average of sphere centers" {
    const allocator = std.testing.allocator;
    // Use a very low min_spheres so no filtering occurs.
    const params = types.PipelineParams{ .min_spheres_per_pocket = 1, .refine_distance = 0.0 };

    // 3 spheres at known positions.
    const spheres = [_]types.AlphaSphere{
        makeSphere(0, 0, 0, true),
        makeSphere(6, 0, 0, true),
        makeSphere(3, 9, 0, true),
    };
    const cluster_ids = [_]u32{ 0, 0, 0 };

    var result = try assignPockets(allocator, &spheres, &cluster_ids, params);
    defer result.deinit();

    try std.testing.expectEqual(@as(usize, 1), result.pockets.len);
    const center = result.pockets[0].center;
    // Expected: ((0+6+3)/3, (0+0+9)/3, 0) = (3, 3, 0)
    try std.testing.expectApproxEqAbs(@as(f64, 3.0), center[0], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 3.0), center[1], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), center[2], 1e-10);
}

test "apolar/polar count: correct counts for mixed spheres" {
    const allocator = std.testing.allocator;
    const params = types.PipelineParams{ .min_spheres_per_pocket = 1, .refine_distance = 0.0 };

    // 12 apolar, 8 polar in the same cluster (at the same position to avoid merging issues).
    var spheres = std.ArrayList(types.AlphaSphere){};
    defer spheres.deinit(allocator);
    for (0..12) |_| try spheres.append(allocator, makeSphere(0, 0, 0, true));
    for (0..8) |_| try spheres.append(allocator, makeSphere(0, 0, 0, false));

    var cluster_ids = std.ArrayList(u32){};
    defer cluster_ids.deinit(allocator);
    for (0..20) |_| try cluster_ids.append(allocator, 0);

    var result = try assignPockets(allocator, spheres.items, cluster_ids.items, params);
    defer result.deinit();

    try std.testing.expectEqual(@as(usize, 1), result.pockets.len);
    try std.testing.expectEqual(@as(u32, 12), result.pockets[0].n_alpha_apol);
    try std.testing.expectEqual(@as(u32, 8), result.pockets[0].n_alpha_pol);
}

test "pocket merging: 2 pockets within refine_distance merge into 1" {
    const allocator = std.testing.allocator;
    // refine_distance = 4.5: centers at (0,0,0) and (2,0,0) are 2.0 Å apart → merge.
    const params = types.PipelineParams{ .min_spheres_per_pocket = 15, .refine_distance = 4.5 };

    var spheres = std.ArrayList(types.AlphaSphere){};
    defer spheres.deinit(allocator);
    for (0..20) |_| try spheres.append(allocator, makeSphere(0, 0, 0, true));
    for (0..20) |_| try spheres.append(allocator, makeSphere(2, 0, 0, false));

    var cluster_ids = std.ArrayList(u32){};
    defer cluster_ids.deinit(allocator);
    for (0..20) |_| try cluster_ids.append(allocator, 0);
    for (0..20) |_| try cluster_ids.append(allocator, 1);

    var result = try assignPockets(allocator, spheres.items, cluster_ids.items, params);
    defer result.deinit();

    // Both pockets have centers 2.0 Å apart → merged into 1.
    try std.testing.expectEqual(@as(usize, 1), result.pockets.len);
    try std.testing.expectEqual(@as(usize, 40), result.pockets[0].sphere_indices.len);
}

test "no merging: pockets > refine_distance apart remain separate" {
    const allocator = std.testing.allocator;
    // refine_distance = 4.5: centers at (0,0,0) and (10,0,0) are 10 Å apart → no merge.
    const params = types.PipelineParams{ .min_spheres_per_pocket = 15, .refine_distance = 4.5 };

    var spheres = std.ArrayList(types.AlphaSphere){};
    defer spheres.deinit(allocator);
    for (0..20) |_| try spheres.append(allocator, makeSphere(0, 0, 0, true));
    for (0..20) |_| try spheres.append(allocator, makeSphere(10, 0, 0, false));

    var cluster_ids = std.ArrayList(u32){};
    defer cluster_ids.deinit(allocator);
    for (0..20) |_| try cluster_ids.append(allocator, 0);
    for (0..20) |_| try cluster_ids.append(allocator, 1);

    var result = try assignPockets(allocator, spheres.items, cluster_ids.items, params);
    defer result.deinit();

    try std.testing.expectEqual(@as(usize, 2), result.pockets.len);
}

test "empty input: 0 spheres → 0 pockets" {
    const allocator = std.testing.allocator;
    const params = types.PipelineParams{};

    var result = try assignPockets(allocator, &.{}, &.{}, params);
    defer result.deinit();

    try std.testing.expectEqual(@as(usize, 0), result.pockets.len);
}

test "all filtered: all clusters below min_spheres → 0 pockets" {
    const allocator = std.testing.allocator;
    const params = types.PipelineParams{ .min_spheres_per_pocket = 15, .refine_distance = 0.0 };

    // 3 clusters of 5 spheres each — all below threshold of 15.
    var spheres = std.ArrayList(types.AlphaSphere){};
    defer spheres.deinit(allocator);
    for (0..5) |_| try spheres.append(allocator, makeSphere(0, 0, 0, true));
    for (0..5) |_| try spheres.append(allocator, makeSphere(100, 0, 0, false));
    for (0..5) |_| try spheres.append(allocator, makeSphere(200, 0, 0, true));

    var cluster_ids = std.ArrayList(u32){};
    defer cluster_ids.deinit(allocator);
    for (0..5) |_| try cluster_ids.append(allocator, 0);
    for (0..5) |_| try cluster_ids.append(allocator, 1);
    for (0..5) |_| try cluster_ids.append(allocator, 2);

    var result = try assignPockets(allocator, spheres.items, cluster_ids.items, params);
    defer result.deinit();

    try std.testing.expectEqual(@as(usize, 0), result.pockets.len);
}
