//! Pocket scoring and ranking — fpocket scoring.c equivalent.
//!
//! Computes pocketScore (binding score, fpocket pscoring.c:241-247) and
//! drugScore (logistic regression) for each detected pocket, then ranks
//! pockets by pocket_score descending.
//! Formulas mirror fpocket's score_pocket() and drug_score_pocket() functions.

const std = @import("std");
const types = @import("types.zig");

// ===== Public Types =====

/// Per-pocket normalized descriptor values used in scoring.
/// Typically in [0, 1] from min-max normalization across pockets.
/// Single-pocket case uses PDB-wide defaults and may produce values outside [0, 1].
pub const NormParams = struct {
    /// Normalized number of alpha spheres (sphere_indices.len).
    nas_norm: f64,
    /// Normalized proportion of apolar alpha spheres (prop_apolar_alpha).
    prop_asapol_norm: f64,
    /// Normalized mean local hydrophobic density (mean_local_hyd_density).
    mean_loc_hyd_dens_norm: f64,
    /// Normalized alpha sphere density (min-max across pockets).
    as_density_norm: f64,
    /// Normalized maximum alpha sphere distance (min-max across pockets).
    as_max_dst_norm: f64,
    /// Normalized polarity score (min-max across pockets).
    polarity_score_norm: f64,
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

    // --- Single-pocket special case (fpocket pocket.c:768-784) ---
    // When only 1 pocket, fpocket uses PDB-wide defaults from 3decision analysis
    // instead of min-max normalization (which would yield 0.0 for everything).
    // PDB-wide hydrophobic density range from 3decision statistical analysis.
    const hyd_pop_min: f64 = 8.23;
    const hyd_pop_max: f64 = 24.20;
    if (n == 1) {
        const raw_hyd = if (pockets[0].descriptors) |d| d.mean_local_hyd_density else 0.0;
        // NOTE: Result is intentionally NOT clamped to [0,1] — matches fpocket behavior.
        // For structures with low hydrophobic density, this can be negative.
        // fpocket pocket.c:777-783: single-pocket case sets all norms to 0.0
        // except mean_loc_hyd_dens_norm which uses PDB-wide population defaults.
        result[0] = NormParams{
            .nas_norm = 0.0,
            .prop_asapol_norm = 0.0,
            .mean_loc_hyd_dens_norm = (raw_hyd - hyd_pop_min) / (hyd_pop_max - hyd_pop_min),
            .as_density_norm = 0.0,
            .as_max_dst_norm = 0.0,
            .polarity_score_norm = 0.0,
        };
        return result;
    }

    // --- Gather raw values ---
    const nas_vals = try allocator.alloc(f64, n);
    defer allocator.free(nas_vals);
    const prop_vals = try allocator.alloc(f64, n);
    defer allocator.free(prop_vals);
    const hyd_vals = try allocator.alloc(f64, n);
    defer allocator.free(hyd_vals);
    const density_vals = try allocator.alloc(f64, n);
    defer allocator.free(density_vals);
    const max_dst_vals = try allocator.alloc(f64, n);
    defer allocator.free(max_dst_vals);
    const polarity_vals = try allocator.alloc(f64, n);
    defer allocator.free(polarity_vals);

    for (pockets, 0..) |p, i| {
        nas_vals[i] = @as(f64, @floatFromInt(p.sphere_indices.len));
        if (p.descriptors) |d| {
            prop_vals[i] = d.prop_apolar_alpha;
            hyd_vals[i] = d.mean_local_hyd_density;
            density_vals[i] = d.alpha_density;
            max_dst_vals[i] = d.max_alpha_distance;
            polarity_vals[i] = @as(f64, @floatFromInt(d.polarity_score));
        } else {
            prop_vals[i] = 0.0;
            hyd_vals[i] = 0.0;
            density_vals[i] = 0.0;
            max_dst_vals[i] = 0.0;
            polarity_vals[i] = 0.0;
        }
    }

    // --- Find min/max for each descriptor ---
    var nas_min = nas_vals[0];
    var nas_max = nas_vals[0];
    var prop_min = prop_vals[0];
    var prop_max = prop_vals[0];
    var hyd_min = hyd_vals[0];
    var hyd_max = hyd_vals[0];
    var density_min = density_vals[0];
    var density_max = density_vals[0];
    var max_dst_min = max_dst_vals[0];
    var max_dst_max = max_dst_vals[0];
    var polarity_min = polarity_vals[0];
    var polarity_max = polarity_vals[0];

    for (1..n) |i| {
        nas_min = @min(nas_min, nas_vals[i]);
        nas_max = @max(nas_max, nas_vals[i]);
        prop_min = @min(prop_min, prop_vals[i]);
        prop_max = @max(prop_max, prop_vals[i]);
        hyd_min = @min(hyd_min, hyd_vals[i]);
        hyd_max = @max(hyd_max, hyd_vals[i]);
        density_min = @min(density_min, density_vals[i]);
        density_max = @max(density_max, density_vals[i]);
        max_dst_min = @min(max_dst_min, max_dst_vals[i]);
        max_dst_max = @max(max_dst_max, max_dst_vals[i]);
        polarity_min = @min(polarity_min, polarity_vals[i]);
        polarity_max = @max(polarity_max, polarity_vals[i]);
    }

    // --- Normalize ---
    for (0..n) |i| {
        result[i] = NormParams{
            .nas_norm = minMaxNorm(nas_vals[i], nas_min, nas_max),
            .prop_asapol_norm = minMaxNorm(prop_vals[i], prop_min, prop_max),
            .mean_loc_hyd_dens_norm = minMaxNorm(hyd_vals[i], hyd_min, hyd_max),
            .as_density_norm = minMaxNorm(density_vals[i], density_min, density_max),
            .as_max_dst_norm = minMaxNorm(max_dst_vals[i], max_dst_min, max_dst_max),
            .polarity_score_norm = minMaxNorm(polarity_vals[i], polarity_min, polarity_max),
        };
    }

    return result;
}

/// Scale applied to SASA terms before they enter fpocket's score models.
///
/// This is not a physical factor. fpocket's burial test never skips the
/// atom itself (`a != cura` compares the wrong indices), so about half of
/// each atom's test points are buried by the atom it belongs to, and every
/// SASA it reports is roughly half the true value. The score weights below
/// were fitted on those areas. zpocket reports the corrected areas, and
/// feeds them to the scores scaled back to the scale the weights expect.
///
/// Measured ratio corrected/fpocket, median per pocket, on the mini_bench
/// set plus 1ss8, 1aon and 1jj2: 1.90-2.07 per structure at the 1.4 A probe
/// (2.01 pooled), 1.92 pooled for the polar 2.2 A area. The two are close
/// enough to share one constant. Remove this when the weights are refitted
/// on corrected areas.
pub const fpocket_sasa_calibration: f64 = 0.5;

/// Pocket binding score — fpocket's ACTIVE formula (pscoring.c:241-247).
///
/// This replaces the older PLS formula from the 2009 paper.  fpocket's
/// `score_pocket()` computes the PLS score first but immediately overwrites
/// it with this newer model, so only this formula matters for ranking.
///
/// Uses raw (unnormalized) as_density, convex_hull_volume,
/// surf_pol_vdw14, and surf_apol_vdw14.  Only nas_norm is normalized.
/// The SASA terms are scaled by `fpocket_sasa_calibration`.
pub fn pocketScore(d: types.Descriptors, norms: NormParams) f64 {
    const pol14 = fpocket_sasa_calibration * d.surf_pol_vdw14;
    const apol14 = fpocket_sasa_calibration * d.surf_apol_vdw14;
    return -0.03783394 + 0.48461469 * norms.nas_norm + 0.09093926 * d.alpha_density + 0.0004155899 * d.convex_hull_volume - 0.003995233 * pol14 - 0.004072336 * apol14;
}

/// Logistic drug-score in (0, 1) — higher means more drug-like.
/// Mirrors fpocket's compute_drug_score() logistic model.
///
/// Reference: Schmidtke & Barril, "Understanding and predicting druggability.
/// A high-throughput method for detection of drug binding sites",
/// J. Med. Chem. 53:5858–5867 (2010), Table 3 — logistic regression coefficients.
/// The SASA term is scaled by `fpocket_sasa_calibration`.
pub fn drugScore(d: types.Descriptors, norms: NormParams) f64 {
    const pol22 = fpocket_sasa_calibration * d.surf_pol_vdw22;
    const z = -9.5698768 + 7.479844 * norms.mean_loc_hyd_dens_norm + 0.3696134 * d.max_alpha_distance - 0.04671833 * pol22;
    return 1.0 / (1.0 + @exp(-z));
}

/// Normalize descriptors and compute scores for all pockets.
///
/// fpocket computes scores on the full pocket set (before filtering), so this
/// must be called before dropLowQualityPockets.  Sorting is done separately
/// by rankPockets after filtering.
///
/// Pockets whose `descriptors` field is null receive zero scores.
pub fn scorePockets(
    allocator: std.mem.Allocator,
    pockets: []types.Pocket,
) !void {
    if (pockets.len == 0) return;

    // --- Normalize flexibility in-place (fpocket pocket.c:756,781) ---
    // fpocket overwrites desc->flex with min-max normalized value.
    // Single-pocket: flex = 0.0.
    normalizeFlexibility(pockets);

    const norms = try normalizeDescriptors(allocator, pockets);
    defer allocator.free(norms);

    for (pockets, 0..) |*p, i| {
        if (p.descriptors) |d| {
            p.score = pocketScore(d, norms[i]);
            p.drug_score = drugScore(d, norms[i]);
            // Store normalized values back into descriptors for JSON output.
            p.descriptors.?.nas_norm = norms[i].nas_norm;
            p.descriptors.?.prop_asapol_norm = norms[i].prop_asapol_norm;
            p.descriptors.?.mean_loc_hyd_dens_norm = norms[i].mean_loc_hyd_dens_norm;
            p.descriptors.?.as_density_norm = norms[i].as_density_norm;
            p.descriptors.?.as_max_dst_norm = norms[i].as_max_dst_norm;
            p.descriptors.?.polarity_score_norm = norms[i].polarity_score_norm;
        } else {
            p.score = 0.0;
            p.drug_score = 0.0;
        }
    }
}

/// Normalize flexibility (B-factor average) in-place across all pockets.
/// Matches fpocket's set_normalized_descriptors (pocket.c:756,781):
///   - Multi-pocket: flex = (flex - flex_min) / (flex_max - flex_min)
///   - Single-pocket: flex = 0.0
fn normalizeFlexibility(pockets: []types.Pocket) void {
    if (pockets.len == 0) return;

    if (pockets.len == 1) {
        if (pockets[0].descriptors) |*d| {
            d.flexibility = 0.0;
        }
        return;
    }

    // Find min/max flexibility across all pockets.
    var flex_min: f64 = std.math.inf(f64);
    var flex_max: f64 = -std.math.inf(f64);
    for (pockets) |p| {
        if (p.descriptors) |d| {
            flex_min = @min(flex_min, d.flexibility);
            flex_max = @max(flex_max, d.flexibility);
        }
    }

    const range = flex_max - flex_min;
    if (range == 0.0) {
        // All same value — fpocket leaves flex unchanged when range == 0.
        return;
    }

    for (pockets) |*p| {
        if (p.descriptors) |*d| {
            d.flexibility = (d.flexibility - flex_min) / range;
        }
    }
}

/// Sort pockets by pocket_score descending.
///
/// fpocket sorts after dropSmallNpolarPockets, so this should be called
/// after filtering.
pub fn rankPockets(pockets: []types.Pocket) void {
    std.sort.block(types.Pocket, pockets, {}, struct {
        fn lessThan(_: void, lhs: types.Pocket, rhs: types.Pocket) bool {
            const l = if (std.math.isNan(lhs.score)) -std.math.inf(f64) else lhs.score;
            const r = if (std.math.isNan(rhs.score)) -std.math.inf(f64) else rhs.score;
            return l > r;
        }
    }.lessThan);
}

/// Score all pockets and sort them by pocket_score descending in place.
///
/// Convenience wrapper that calls scorePockets + rankPockets.
/// Note: for fpocket-matching behavior, use scorePockets before filtering
/// and rankPockets after filtering instead.
pub fn scoreAndRank(
    allocator: std.mem.Allocator,
    pockets: []types.Pocket,
) !void {
    try scorePockets(allocator, pockets);
    rankPockets(pockets);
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
            .surf_pol_vdw14 = 0.0,
            .surf_apol_vdw14 = 0.0,
            .surf_vdw14 = 0.0,
            .aa_composition = @splat(0),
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
            .as_density_norm = 0.0,
            .as_max_dst_norm = 0.0,
            .polarity_score_norm = 0.0,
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
            .surf_pol_vdw14 = 0.0,
            .surf_apol_vdw14 = 0.0,
            .surf_vdw14 = 0.0,
            .aa_composition = @splat(0),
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
    //       - 0.04671833 * (0.5 * 100.0) = -2.3359165
    //   z = -9.5698768 + 5.9838752 + 7.392268 - 2.3359165 = 1.4703499
    //   drugScore = 1 / (1 + exp(-1.4703499))
    const norms = NormParams{
        .nas_norm = 0.5,
        .prop_asapol_norm = 0.5,
        .mean_loc_hyd_dens_norm = 0.8,
        .as_density_norm = 0.0,
        .as_max_dst_norm = 0.0,
        .polarity_score_norm = 0.0,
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
        .surf_pol_vdw22 = 100.0,
        .surf_apol_vdw22 = 0.0,
        .surf_vdw22 = 0.0,
        .surf_pol_vdw14 = 0.0,
        .surf_apol_vdw14 = 0.0,
        .surf_vdw14 = 0.0,
        .aa_composition = @splat(0),
    };
    const z = -9.5698768 + 7.479844 * 0.8 + 0.3696134 * 20.0 - 0.04671833 * 50.0;
    const expected = 1.0 / (1.0 + @exp(-z));
    const got = drugScore(d, norms);
    try std.testing.expectApproxEqAbs(expected, got, 1e-12);
}

test "pocket score: known inputs produce known output" {
    // Hand-calculate with new formula (fpocket pscoring.c:241-247):
    //   pocketScore = -0.03783394
    //     + 0.48461469  * 0.6 (nas_norm)       = 0.290768814
    //     + 0.09093926  * 1.5 (alpha_density)   = 0.13640889
    //     + 0.0004155899 * 500.0 (volume)       = 0.20779495
    //     - 0.003995233 * 0.5 * 60.0 (surf_pol_vdw14) = -0.11985699
    //     - 0.004072336 * 0.5 * 40.0 (surf_apol_vdw14)= -0.08144672
    const norms = NormParams{
        .nas_norm = 0.6,
        .prop_asapol_norm = 0.3,
        .mean_loc_hyd_dens_norm = 0.5,
        .as_density_norm = 0.0,
        .as_max_dst_norm = 0.0,
        .polarity_score_norm = 0.0,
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
        .surf_pol_vdw14 = 60.0,
        .surf_apol_vdw14 = 40.0,
        .surf_vdw14 = 100.0,
        .aa_composition = @splat(0),
        .convex_hull_volume = 500.0,
    };

    const expected = -0.03783394 + 0.48461469 * 0.6 + 0.09093926 * 1.5 + 0.0004155899 * 500.0 - 0.003995233 * 30.0 - 0.004072336 * 20.0;
    const got = pocketScore(d, norms);
    try std.testing.expectApproxEqAbs(expected, got, 1e-10);
}

test "normalization: three pockets with known values" {
    const allocator = std.testing.allocator;

    // Pocket A: 10 spheres, prop_apolar=0.2, mean_hyd=1.0
    // Pocket B: 30 spheres, prop_apolar=0.8, mean_hyd=3.0
    // Pocket C: 20 spheres, prop_apolar=0.5, mean_hyd=2.0
    var backing_a: [10]u32 = @splat(0);
    var backing_b: [30]u32 = @splat(0);
    var backing_c: [20]u32 = @splat(0);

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

test "ranking: three pockets sorted by pocket_score descending" {
    const allocator = std.testing.allocator;

    // Give pockets clearly different alpha_density to drive different pocket scores.
    // Higher alpha_density → higher pocket_score (positive coefficient 0.09093926).
    var backing_a: [20]u32 = @splat(0);
    var backing_b: [20]u32 = @splat(0);
    var backing_c: [20]u32 = @splat(0);

    var pockets = [_]types.Pocket{
        makePocketN(&backing_a, 0.5, 1.0, 0, 1.0, 10.0, 0.0), // low density  → low score
        makePocketN(&backing_b, 0.5, 1.0, 0, 5.0, 50.0, 0.0), // high density → high score
        makePocketN(&backing_c, 0.5, 1.0, 0, 3.0, 30.0, 0.0), // mid density  → mid score
    };

    try scoreAndRank(allocator, &pockets);

    // After sorting: pocket with density=5 first, density=3 second, density=1 last.
    try std.testing.expect(pockets[0].score >= pockets[1].score);
    try std.testing.expect(pockets[1].score >= pockets[2].score);

    // All drug scores must be in (0, 1).
    for (pockets) |p| {
        try std.testing.expect(p.drug_score > 0.0);
        try std.testing.expect(p.drug_score < 1.0);
    }
}

test "ranking: SASA terms affect pocket order" {
    const allocator = std.testing.allocator;

    // Two pockets with identical properties EXCEPT surf_pol_vdw14 and surf_apol_vdw14.
    // The pocket with large SASA should rank lower (negative coefficients in pocketScore).
    var backing_a: [20]u32 = @splat(0);
    var backing_b: [20]u32 = @splat(0);

    var pockets = [_]types.Pocket{
        makePocketN(&backing_a, 0.5, 1.0, 0, 2.0, 10.0, 0.0), // low SASA → higher score
        makePocketN(&backing_b, 0.5, 1.0, 0, 2.0, 10.0, 0.0), // will set high SASA → lower score
    };
    // Set large SASA on pockets[1] to push its score down.
    pockets[1].descriptors.?.surf_pol_vdw14 = 100.0;
    pockets[1].descriptors.?.surf_apol_vdw14 = 100.0;
    pockets[1].descriptors.?.surf_vdw14 = 200.0;

    try scoreAndRank(allocator, &pockets);

    // Pocket with zero SASA should rank first (higher score).
    try std.testing.expect(pockets[0].score > pockets[1].score);
    // Verify identity: the first pocket should have zero SASA.
    try std.testing.expectEqual(@as(f64, 0.0), pockets[0].descriptors.?.surf_pol_vdw14);
}

test "pocket score: all-zero inputs produce intercept only" {
    const norms = NormParams{
        .nas_norm = 0.0,
        .prop_asapol_norm = 0.0,
        .mean_loc_hyd_dens_norm = 0.0,
        .as_density_norm = 0.0,
        .as_max_dst_norm = 0.0,
        .polarity_score_norm = 0.0,
    };
    const d = types.Descriptors{
        .volume = 0.0,
        .mean_alpha_radius = 0.0,
        .alpha_density = 0.0,
        .max_alpha_distance = 0.0,
        .mean_local_hyd_density = 0.0,
        .hydrophobicity_score = 0.0,
        .volume_score = 0.0,
        .polarity_score = 0,
        .charge_score = 0,
        .prop_polar_atoms = 0.0,
        .prop_apolar_alpha = 0.0,
        .flexibility = 0.0,
        .surf_pol_vdw22 = 0.0,
        .surf_apol_vdw22 = 0.0,
        .surf_vdw22 = 0.0,
        .surf_pol_vdw14 = 0.0,
        .surf_apol_vdw14 = 0.0,
        .surf_vdw14 = 0.0,
        .aa_composition = @splat(0),
    };
    const got = pocketScore(d, norms);
    try std.testing.expectApproxEqAbs(@as(f64, -0.03783394), got, 1e-12);
}

test "edge case: single pocket normalization uses PDB-wide defaults" {
    const allocator = std.testing.allocator;

    var backing: [25]u32 = @splat(0);
    const pockets = [_]types.Pocket{
        makePocketN(&backing, 0.7, 2.5, 3, 1.2, 15.0, 80.0),
    };

    const norms = try normalizeDescriptors(allocator, &pockets);
    defer allocator.free(norms);

    // fpocket single-pocket case (pocket.c:768-784):
    // nas_norm = 0.0, prop_asapol_norm = 0.0
    // mean_loc_hyd_dens_norm = (2.5 - 8.23) / (24.20 - 8.23) = -5.73 / 15.97
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), norms[0].nas_norm, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), norms[0].prop_asapol_norm, 1e-12);
    const expected_hyd = (2.5 - 8.23) / (24.20 - 8.23);
    try std.testing.expectApproxEqAbs(expected_hyd, norms[0].mean_loc_hyd_dens_norm, 1e-12);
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
