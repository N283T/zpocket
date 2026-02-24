//! Pocket scoring and ranking — fpocket scoring.c equivalent.
//!
//! Computes pocketScore (PLS binding score) and drugScore (logistic regression)
//! for each detected pocket, then ranks pockets by drug score descending.
//! Formulas mirror fpocket's score_pocket() and compute_drug_score() functions.

const std = @import("std");
const types = @import("types.zig");

// ===== Public Types =====

/// Per-pocket min-max normalized descriptor values used in scoring.
/// Each field is in [0, 1] (or 0.0 when all pockets share the same value).
pub const NormParams = struct {
    /// Normalized number of alpha spheres (sphere_indices.len).
    nas_norm: f64,
    /// Normalized proportion of apolar alpha spheres (prop_apolar_alpha).
    prop_asapol_norm: f64,
    /// Normalized mean local hydrophobic density (mean_local_hyd_density).
    mean_loc_hyd_dens_norm: f64,
};

// ===== Internal Helpers =====

/// Compute (val - min) / (max - min), returning 0.0 when max == min.
inline fn minMaxNorm(val: f64, min: f64, max: f64) f64 {
    const range = max - min;
    if (range == 0.0) return 0.0;
    return (val - min) / range;
}

// ===== Public API =====

/// Compute min-max normalized descriptor values for every pocket.
///
/// Returns an owned slice of length `pockets.len`; caller must free with the
/// same allocator.  Pockets whose `descriptors` field is null contribute 0.0
/// for the corresponding descriptor.
pub fn normalizeDescriptors(
    allocator: std.mem.Allocator,
    pockets: []const types.Pocket,
) ![]NormParams {
    const n = pockets.len;
    const result = try allocator.alloc(NormParams, n);
    errdefer allocator.free(result);

    if (n == 0) return result;

    // --- Gather raw values ---
    const nas_vals = try allocator.alloc(f64, n);
    defer allocator.free(nas_vals);
    const prop_vals = try allocator.alloc(f64, n);
    defer allocator.free(prop_vals);
    const hyd_vals = try allocator.alloc(f64, n);
    defer allocator.free(hyd_vals);

    for (pockets, 0..) |p, i| {
        nas_vals[i] = @as(f64, @floatFromInt(p.sphere_indices.len));
        if (p.descriptors) |d| {
            prop_vals[i] = d.prop_apolar_alpha;
            hyd_vals[i] = d.mean_local_hyd_density;
        } else {
            prop_vals[i] = 0.0;
            hyd_vals[i] = 0.0;
        }
    }

    // --- Find min/max for each descriptor ---
    var nas_min = nas_vals[0];
    var nas_max = nas_vals[0];
    var prop_min = prop_vals[0];
    var prop_max = prop_vals[0];
    var hyd_min = hyd_vals[0];
    var hyd_max = hyd_vals[0];

    for (1..n) |i| {
        nas_min = @min(nas_min, nas_vals[i]);
        nas_max = @max(nas_max, nas_vals[i]);
        prop_min = @min(prop_min, prop_vals[i]);
        prop_max = @max(prop_max, prop_vals[i]);
        hyd_min = @min(hyd_min, hyd_vals[i]);
        hyd_max = @max(hyd_max, hyd_vals[i]);
    }

    // --- Normalize ---
    for (0..n) |i| {
        result[i] = NormParams{
            .nas_norm = minMaxNorm(nas_vals[i], nas_min, nas_max),
            .prop_asapol_norm = minMaxNorm(prop_vals[i], prop_min, prop_max),
            .mean_loc_hyd_dens_norm = minMaxNorm(hyd_vals[i], hyd_min, hyd_max),
        };
    }

    return result;
}

/// PLS-derived binding score (higher = more likely binding pocket).
/// Mirrors fpocket's score_pocket() linear model.
///
/// Reference: Le Guilloux, Schmidtke & Tuffery, "Fpocket: An open source
/// platform for ligand pocket detection", BMC Bioinformatics 10:168 (2009),
/// Table 2 — PLS regression coefficients.
pub fn pocketScore(d: types.Descriptors, norms: NormParams) f64 {
    return -0.65784
        + 29.78270 * norms.nas_norm
        - 4.06632 * norms.prop_asapol_norm
        + 11.72346 * norms.mean_loc_hyd_dens_norm
        + 1.16349 * @as(f64, @floatFromInt(d.polarity_score))
        - 2.06835 * d.alpha_density;
}

/// Logistic drug-score in (0, 1) — higher means more drug-like.
/// Mirrors fpocket's compute_drug_score() logistic model.
///
/// Reference: Schmidtke & Barril, "Understanding and predicting druggability.
/// A high-throughput method for detection of drug binding sites",
/// J. Med. Chem. 53:5858–5867 (2010), Table 3 — logistic regression coefficients.
pub fn drugScore(d: types.Descriptors, norms: NormParams) f64 {
    const z = -9.5698768
        + 7.479844 * norms.mean_loc_hyd_dens_norm
        + 0.3696134 * d.max_alpha_distance
        - 0.04671833 * d.surf_pol_vdw22;
    return 1.0 / (1.0 + @exp(-z));
}

/// Score all pockets and sort them by drug_score descending in place.
///
/// For each pocket:
/// 1. normalizeDescriptors is called across all pockets.
/// 2. pocketScore and drugScore are computed and stored in the pocket.
/// 3. Pockets are sorted by drug_score descending.
///
/// Pockets whose `descriptors` field is null receive zero scores.
pub fn scoreAndRank(
    allocator: std.mem.Allocator,
    pockets: []types.Pocket,
) !void {
    if (pockets.len == 0) return;

    const norms = try normalizeDescriptors(allocator, pockets);
    defer allocator.free(norms);

    for (pockets, 0..) |*p, i| {
        if (p.descriptors) |d| {
            p.score = pocketScore(d, norms[i]);
            p.drug_score = drugScore(d, norms[i]);
        } else {
            p.score = 0.0;
            p.drug_score = 0.0;
        }
    }

    // Sort descending by drug_score.
    std.sort.block(types.Pocket, pockets, {}, struct {
        fn lessThan(_: void, lhs: types.Pocket, rhs: types.Pocket) bool {
            // Descending: lhs comes before rhs when lhs.drug_score > rhs.drug_score.
            // NaN-safe: treat NaN as -inf so it sorts to the end.
            const l = if (std.math.isNan(lhs.drug_score)) -std.math.inf(f64) else lhs.drug_score;
            const r = if (std.math.isNan(rhs.drug_score)) -std.math.inf(f64) else rhs.drug_score;
            return l > r;
        }
    }.lessThan);
}

// ===== Tests =====

/// Build a Pocket with the given sphere backing slice and descriptor values.
/// The backing slice determines sphere_indices.len (= number of alpha spheres).
fn makePocketN(
    backing: []u32,
    prop_apolar: f64,
    mean_hyd: f64,
    polarity: i32,
    alpha_density: f64,
    max_alpha_dist: f64,
    surf_pol: f64,
) types.Pocket {
    return types.Pocket{
        .sphere_indices = backing,
        .score = 0.0,
        .drug_score = 0.0,
        .center = .{ 0, 0, 0 },
        .n_alpha_apol = 0,
        .n_alpha_pol = 0,
        .descriptors = types.Descriptors{
            .volume = 0.0,
            .mean_alpha_radius = 0.0,
            .alpha_density = alpha_density,
            .max_alpha_distance = max_alpha_dist,
            .mean_local_hyd_density = mean_hyd,
            .hydrophobicity_score = 0.0,
            .volume_score = 0.0,
            .polarity_score = polarity,
            .charge_score = 0,
            .prop_polar_atoms = 0.0,
            .prop_apolar_alpha = prop_apolar,
            .flexibility = 0.0,
            .surf_pol_vdw22 = surf_pol,
            .surf_apol_vdw22 = 0.0,
            .surf_vdw22 = 0.0,
            .aa_composition = [_]u32{0} ** 20,
        },
    };
}

test "drug score is always in [0, 1]" {
    // Test a range of extreme descriptor values.
    const TestCase = struct { hyd: f64, dist: f64, surf: f64 };
    const cases = [_]TestCase{
        .{ .hyd = 0.0, .dist = 0.0, .surf = 0.0 },
        .{ .hyd = 1.0, .dist = 50.0, .surf = 200.0 },
        .{ .hyd = 0.5, .dist = 25.0, .surf = 100.0 },
        .{ .hyd = 1.0, .dist = 0.0, .surf = 0.0 },
        .{ .hyd = 0.0, .dist = 100.0, .surf = 500.0 },
    };
    for (cases) |c| {
        const norms = NormParams{
            .nas_norm = 0.5,
            .prop_asapol_norm = 0.5,
            .mean_loc_hyd_dens_norm = c.hyd,
        };
        const d = types.Descriptors{
            .volume = 0.0,
            .mean_alpha_radius = 0.0,
            .alpha_density = 0.0,
            .max_alpha_distance = c.dist,
            .mean_local_hyd_density = c.hyd,
            .hydrophobicity_score = 0.0,
            .volume_score = 0.0,
            .polarity_score = 0,
            .charge_score = 0,
            .prop_polar_atoms = 0.0,
            .prop_apolar_alpha = 0.0,
            .flexibility = 0.0,
            .surf_pol_vdw22 = c.surf,
            .surf_apol_vdw22 = 0.0,
            .surf_vdw22 = 0.0,
            .aa_composition = [_]u32{0} ** 20,
        };
        const s = drugScore(d, norms);
        try std.testing.expect(s >= 0.0);
        try std.testing.expect(s <= 1.0);
    }
}

test "drug score: known inputs produce known output" {
    // Hand-calculate:
    //   z = -9.5698768
    //       + 7.479844  * 0.8   =  5.9838752
    //       + 0.3696134 * 20.0  =  7.392268
    //       - 0.04671833 * 50.0 = -2.3359165
    //   z = -9.5698768 + 5.9838752 + 7.392268 - 2.3359165 = 1.4703499
    //   drugScore = 1 / (1 + exp(-1.4703499))
    const norms = NormParams{
        .nas_norm = 0.5,
        .prop_asapol_norm = 0.5,
        .mean_loc_hyd_dens_norm = 0.8,
    };
    const d = types.Descriptors{
        .volume = 0.0,
        .mean_alpha_radius = 0.0,
        .alpha_density = 0.0,
        .max_alpha_distance = 20.0,
        .mean_local_hyd_density = 0.8,
        .hydrophobicity_score = 0.0,
        .volume_score = 0.0,
        .polarity_score = 0,
        .charge_score = 0,
        .prop_polar_atoms = 0.0,
        .prop_apolar_alpha = 0.0,
        .flexibility = 0.0,
        .surf_pol_vdw22 = 50.0,
        .surf_apol_vdw22 = 0.0,
        .surf_vdw22 = 0.0,
        .aa_composition = [_]u32{0} ** 20,
    };
    const z = -9.5698768 + 7.479844 * 0.8 + 0.3696134 * 20.0 - 0.04671833 * 50.0;
    const expected = 1.0 / (1.0 + @exp(-z));
    const got = drugScore(d, norms);
    try std.testing.expectApproxEqAbs(expected, got, 1e-12);
}

test "pocket score: known inputs produce known output" {
    // Hand-calculate:
    //   pocketScore = -0.65784
    //     + 29.78270 * 0.6        = 17.86962
    //     -  4.06632 * 0.3        = -1.219896
    //     + 11.72346 * 0.5        =  5.86173
    //     +  1.16349 * 2 (i32→f64) = 2.32698
    //     -  2.06835 * 1.5        = -3.102525
    //
    //   sum = -0.65784 + 17.86962 - 1.219896 + 5.86173 + 2.32698 - 3.102525
    //       = 21.078169
    const norms = NormParams{
        .nas_norm = 0.6,
        .prop_asapol_norm = 0.3,
        .mean_loc_hyd_dens_norm = 0.5,
    };
    const d = types.Descriptors{
        .volume = 0.0,
        .mean_alpha_radius = 0.0,
        .alpha_density = 1.5,
        .max_alpha_distance = 0.0,
        .mean_local_hyd_density = 0.0,
        .hydrophobicity_score = 0.0,
        .volume_score = 0.0,
        .polarity_score = 2,
        .charge_score = 0,
        .prop_polar_atoms = 0.0,
        .prop_apolar_alpha = 0.0,
        .flexibility = 0.0,
        .surf_pol_vdw22 = 0.0,
        .surf_apol_vdw22 = 0.0,
        .surf_vdw22 = 0.0,
        .aa_composition = [_]u32{0} ** 20,
    };

    const expected = -0.65784
        + 29.78270 * 0.6
        - 4.06632 * 0.3
        + 11.72346 * 0.5
        + 1.16349 * 2.0
        - 2.06835 * 1.5;
    const got = pocketScore(d, norms);
    try std.testing.expectApproxEqAbs(expected, got, 1e-10);
}

test "normalization: three pockets with known values" {
    const allocator = std.testing.allocator;

    // Pocket A: 10 spheres, prop_apolar=0.2, mean_hyd=1.0
    // Pocket B: 30 spheres, prop_apolar=0.8, mean_hyd=3.0
    // Pocket C: 20 spheres, prop_apolar=0.5, mean_hyd=2.0
    var backing_a = [_]u32{0} ** 10;
    var backing_b = [_]u32{0} ** 30;
    var backing_c = [_]u32{0} ** 20;

    const pockets = [_]types.Pocket{
        makePocketN(&backing_a, 0.2, 1.0, 0, 0.0, 0.0, 0.0),
        makePocketN(&backing_b, 0.8, 3.0, 0, 0.0, 0.0, 0.0),
        makePocketN(&backing_c, 0.5, 2.0, 0, 0.0, 0.0, 0.0),
    };

    const norms = try normalizeDescriptors(allocator, &pockets);
    defer allocator.free(norms);

    // nas_norm: min=10, max=30 → A=(10-10)/20=0.0, B=(30-10)/20=1.0, C=(20-10)/20=0.5
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), norms[0].nas_norm, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), norms[1].nas_norm, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.5), norms[2].nas_norm, 1e-12);

    // prop_asapol_norm: min=0.2, max=0.8 → A=0.0, B=1.0, C=0.5
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), norms[0].prop_asapol_norm, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), norms[1].prop_asapol_norm, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.5), norms[2].prop_asapol_norm, 1e-12);

    // mean_loc_hyd_dens_norm: min=1.0, max=3.0 → A=0.0, B=1.0, C=0.5
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), norms[0].mean_loc_hyd_dens_norm, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), norms[1].mean_loc_hyd_dens_norm, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.5), norms[2].mean_loc_hyd_dens_norm, 1e-12);
}

test "ranking: three pockets sorted by drug_score descending" {
    const allocator = std.testing.allocator;

    // Give pockets clearly different max_alpha_distance to drive different drug scores.
    // Higher max_alpha_distance → higher z → higher drug_score (all else equal).
    var backing_a = [_]u32{0} ** 20;
    var backing_b = [_]u32{0} ** 20;
    var backing_c = [_]u32{0} ** 20;

    var pockets = [_]types.Pocket{
        makePocketN(&backing_a, 0.5, 1.0, 0, 0.0, 10.0, 0.0), // low dist  → low score
        makePocketN(&backing_b, 0.5, 1.0, 0, 0.0, 50.0, 0.0), // high dist → high score
        makePocketN(&backing_c, 0.5, 1.0, 0, 0.0, 30.0, 0.0), // mid dist  → mid score
    };

    try scoreAndRank(allocator, &pockets);

    // After sorting: pocket with dist=50 first, dist=30 second, dist=10 last.
    try std.testing.expect(pockets[0].drug_score >= pockets[1].drug_score);
    try std.testing.expect(pockets[1].drug_score >= pockets[2].drug_score);

    // All drug scores must be in (0, 1).
    for (pockets) |p| {
        try std.testing.expect(p.drug_score > 0.0);
        try std.testing.expect(p.drug_score < 1.0);
    }
}

test "edge case: single pocket normalization yields 0.0" {
    const allocator = std.testing.allocator;

    var backing = [_]u32{0} ** 25;
    const pockets = [_]types.Pocket{
        makePocketN(&backing, 0.7, 2.5, 3, 1.2, 15.0, 80.0),
    };

    const norms = try normalizeDescriptors(allocator, &pockets);
    defer allocator.free(norms);

    // With a single pocket min == max for every descriptor → all normalized to 0.0.
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), norms[0].nas_norm, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), norms[0].prop_asapol_norm, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), norms[0].mean_loc_hyd_dens_norm, 1e-12);
}

test "edge case: empty pocket list does not crash" {
    const allocator = std.testing.allocator;

    // normalizeDescriptors on empty slice returns empty slice without crash.
    const norms = try normalizeDescriptors(allocator, &.{});
    defer allocator.free(norms);
    try std.testing.expectEqual(@as(usize, 0), norms.len);

    // scoreAndRank on empty slice returns without crash.
    var pockets = [_]types.Pocket{};
    try scoreAndRank(allocator, &pockets);
}
