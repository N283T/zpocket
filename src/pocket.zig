//! Pocket assignment and filtering.
//!
//! Groups alpha spheres by cluster ID into candidate pockets and filters out
//! pockets with too few spheres. Matches fpocket's apply_clustering() flow.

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

// ===== Public API =====

/// Drop pockets that are too small or have low-quality alpha sphere density.
/// Matches fpocket's dropSmallNpolarPockets() logic.
///
/// fpocket's C code (line 129-130 in refine.c):
///   pasph < (refine_min_apolar_asphere_prop || as_density < min_as_density)
///
/// With default refine_min_apolar_asphere_prop = 0.0 (falsy in C), the || evaluates
/// to (as_density < min_as_density) which is 0 or 1. Then pasph < 1 is always true
/// for any proportion < 1.0. So effectively: drop if as_density < min_as_density.
///
/// A pocket is dropped if:
///   - sphere count < min_spheres, OR
///   - alpha_density < min_alpha_density (spheres too tightly clustered = artifact)
///
/// Returns the new number of live pockets (swap-removed in-place).
pub fn dropLowQualityPockets(
    allocator: std.mem.Allocator,
    pockets: []types.Pocket,
    params: types.PipelineParams,
) usize {
    var count = pockets.len;
    var i: usize = 0;
    while (i < count) {
        const p = pockets[i];
        const n = p.sphere_indices.len;
        const drop = blk: {
            // Too few spheres.
            if (n < params.min_spheres_per_pocket) break :blk true;

            // Match fpocket's C operator precedence:
            // pasph < (refine_min_apolar_prop || (as_density < min_as_density))
            // The || produces 0 or 1 (int). pasph is a float proportion [0,1).
            if (p.descriptors) |d| {
                const apolar_prop = if (n > 0)
                    @as(f64, @floatFromInt(p.n_alpha_apol)) / @as(f64, @floatFromInt(n))
                else
                    0.0;

                // Replicate C's `float || bool` → int(0 or 1) logic.
                const threshold: f64 = if (params.refine_min_apolar_proportion != 0.0 or
                    d.alpha_density < params.min_alpha_density)
                    1.0
                else
                    0.0;

                if (apolar_prop < threshold) break :blk true;
            }

            break :blk false;
        };

        if (drop) {
            allocator.free(p.sphere_indices);
            count -= 1;
            if (i < count) {
                pockets[i] = pockets[count];
            }
        } else {
            i += 1;
        }
    }
    return count;
}

/// Assign alpha spheres to pockets and filter.
///
/// Steps:
///   1. Group spheres by cluster ID.
///   2. Filter out clusters with fewer than params.min_spheres_per_pocket spheres.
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
    const params = types.PipelineParams{ .min_spheres_per_pocket = 15 };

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
    const params = types.PipelineParams{ .min_spheres_per_pocket = 1 };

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
    const params = types.PipelineParams{ .min_spheres_per_pocket = 1 };

    // 12 apolar, 8 polar in the same cluster.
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


test "empty input: 0 spheres → 0 pockets" {
    const allocator = std.testing.allocator;
    const params = types.PipelineParams{};

    var result = try assignPockets(allocator, &.{}, &.{}, params);
    defer result.deinit();

    try std.testing.expectEqual(@as(usize, 0), result.pockets.len);
}

test "all filtered: all clusters below min_spheres → 0 pockets" {
    const allocator = std.testing.allocator;
    const params = types.PipelineParams{ .min_spheres_per_pocket = 15 };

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

test "dropLowQualityPockets: low alpha_density pocket is dropped (fpocket C-precedence)" {
    const allocator = std.testing.allocator;
    // Default refine_min_apolar_proportion = 0.0 (falsy in C).
    // min_alpha_density = 0.7.
    // C logic: threshold = (0.0 || (alpha_density < 0.7)) → 1.0 when density < 0.7.
    // Pocket 0: alpha_density 0.5 (< 0.7) → threshold 1.0, apolar_prop 0.1 < 1.0 → DROP.
    // Pocket 1: alpha_density 0.9 (>= 0.7) → threshold 0.0, apolar_prop 0.75 >= 0.0 → KEEP.
    const params = types.PipelineParams{
        .min_spheres_per_pocket = 15,
        .min_alpha_density = 0.7,
    };

    const indices0 = try allocator.alloc(u32, 20);
    const indices1 = try allocator.alloc(u32, 20);
    for (indices0, 0..) |*v, i| v.* = @intCast(i);
    for (indices1, 0..) |*v, i| v.* = @intCast(i);

    var pockets = [_]types.Pocket{
        .{
            .sphere_indices = indices0,
            .score = 0.0,
            .drug_score = 0.0,
            .center = .{ 0, 0, 0 },
            .n_alpha_apol = 2,
            .n_alpha_pol = 18,
            .descriptors = types.Descriptors{
                .volume = 0,
                .mean_alpha_radius = 0,
                .alpha_density = 0.5,
                .max_alpha_distance = 0,
                .mean_local_hyd_density = 0,
                .hydrophobicity_score = 0,
                .volume_score = 0,
                .polarity_score = 0,
                .charge_score = 0,
                .prop_polar_atoms = 0,
                .prop_apolar_alpha = 0.1,
                .flexibility = 0,
                .surf_pol_vdw22 = 0,
                .surf_apol_vdw22 = 0,
                .surf_vdw22 = 0,
                .surf_pol_vdw14 = 0,
                .surf_apol_vdw14 = 0,
                .surf_vdw14 = 0,
                .aa_composition = [_]u32{0} ** 20,
            },
        },
        .{
            .sphere_indices = indices1,
            .score = 0.0,
            .drug_score = 0.0,
            .center = .{ 50, 0, 0 },
            .n_alpha_apol = 15,
            .n_alpha_pol = 5,
            .descriptors = types.Descriptors{
                .volume = 0,
                .mean_alpha_radius = 0,
                .alpha_density = 0.9,
                .max_alpha_distance = 0,
                .mean_local_hyd_density = 0,
                .hydrophobicity_score = 0,
                .volume_score = 0,
                .polarity_score = 0,
                .charge_score = 0,
                .prop_polar_atoms = 0,
                .prop_apolar_alpha = 0.75,
                .flexibility = 0,
                .surf_pol_vdw22 = 0,
                .surf_apol_vdw22 = 0,
                .surf_vdw22 = 0,
                .surf_pol_vdw14 = 0,
                .surf_apol_vdw14 = 0,
                .surf_vdw14 = 0,
                .aa_composition = [_]u32{0} ** 20,
            },
        },
    };

    const new_count = dropLowQualityPockets(allocator, &pockets, params);
    defer allocator.free(pockets[0].sphere_indices);

    try std.testing.expectEqual(@as(usize, 1), new_count);
    // The surviving pocket should be the one with alpha_density 0.9 (>= 0.7).
    try std.testing.expectEqual(@as(u32, 15), pockets[0].n_alpha_apol);
}

test "dropLowQualityPockets: pocket with good alpha_density is kept" {
    const allocator = std.testing.allocator;
    // alpha_density 0.8 >= 0.7 → threshold 0.0, apolar_prop 0.5 >= 0.0 → KEEP.
    const params = types.PipelineParams{
        .min_spheres_per_pocket = 15,
        .min_alpha_density = 0.7,
    };

    const indices = try allocator.alloc(u32, 20);
    for (indices, 0..) |*v, i| v.* = @intCast(i);

    var pockets = [_]types.Pocket{
        .{
            .sphere_indices = indices,
            .score = 0.0,
            .drug_score = 0.0,
            .center = .{ 0, 0, 0 },
            .n_alpha_apol = 10,
            .n_alpha_pol = 10,
            .descriptors = types.Descriptors{
                .volume = 0,
                .mean_alpha_radius = 0,
                .alpha_density = 0.8,
                .max_alpha_distance = 0,
                .mean_local_hyd_density = 0,
                .hydrophobicity_score = 0,
                .volume_score = 0,
                .polarity_score = 0,
                .charge_score = 0,
                .prop_polar_atoms = 0,
                .prop_apolar_alpha = 0.5,
                .flexibility = 0,
                .surf_pol_vdw22 = 0,
                .surf_apol_vdw22 = 0,
                .surf_vdw22 = 0,
                .surf_pol_vdw14 = 0,
                .surf_apol_vdw14 = 0,
                .surf_vdw14 = 0,
                .aa_composition = [_]u32{0} ** 20,
            },
        },
    };

    const new_count = dropLowQualityPockets(allocator, &pockets, params);
    defer allocator.free(pockets[0].sphere_indices);

    try std.testing.expectEqual(@as(usize, 1), new_count);
}

test "dropLowQualityPockets: empty pocket list" {
    const allocator = std.testing.allocator;
    const params = types.PipelineParams{};

    var pockets = [_]types.Pocket{};
    const new_count = dropLowQualityPockets(allocator, &pockets, params);
    try std.testing.expectEqual(@as(usize, 0), new_count);
}
