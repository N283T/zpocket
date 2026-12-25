//! Halgren (2009) SiteScore & Dscore physics/interpretable pocket scoring model.
//!
//! Reference:
//!   T. A. Halgren, "Identifying and Characterizing Binding Sites and Assessing
//!   Druggability", J. Chem. Inf. Model. 2009, 49 (2), 377–389.
//!
//! Exact scoring equations:
//!   SiteScore = 0.0733 * sqrt(min(n, 100)) + 0.6688 * e - 0.20 * min(p, 1.0)
//!   Dscore    = 0.094  * sqrt(min(n, 100)) + 0.60   * e - 0.324 * p
//!
//! Thresholds (Halgren 2009):
//!   SiteScore: >= 0.80 binding site, >= 1.00 strong/promising binding site.
//!   Dscore:    < 0.83 undruggable, 0.83..0.98 difficult, > 0.98 druggable.
//!
//! Open detector-agnostic normalization of (n, e, p):
//!   - `n`: Effective site-point count. For 1.0 A probe-point detectors (`autosite`,
//!     `sitemap`, `qsitefinder`), `n` is the probe-point count directly. For all
//!     other detectors (`alpha_sphere`, `castp`, `grid_ray`, `dual_probe`, `topofield`),
//!     `n = max(0, descriptors.volume)` (1.0 A^3 lattice equivalent), which matches
//!     `points.len` continuously at 1.0 A spacing.
//!   - `e`: Isotropic 110-ray Fibonacci-sphere enclosure in [0, 1], computed uniformly
//!     for every detector in `model/descriptors.zig`.
//!   - `p`: Hydrophilic score normalized so `p = 1.0` equals the mean hydrophilicity
//!     of typical submicromolar drug-binding sites (`reference_polar_fraction = 0.35`):
//!       * SASA component: `p_sasa = (surf_pol_vdw14 / surf_vdw14) / 0.35`
//!         (falling back to `(prop_polar_atoms / 100) / 0.35` when `surf_vdw14 == 0`).
//!       * When multi-probe polar hits (OA/HD vs C) are available (`.autosite`,
//!         `.sitemap`, `.energy_probe`), `p_probe = ((n_oa + n_hd) / (n_c + n_oa + n_hd)) / 0.35`
//!         is blended 50/50 with `p_sasa`: `p = 0.5 * p_sasa + 0.5 * p_probe`.
//!       * Note: `p` is capped at `1.0` in `SiteScore` (so strongly hydrophilic cavities
//!         can still qualify as binding sites) and left uncapped in `Dscore` (penalizing
//!         overly polar cavities as undruggable, matching Halgren 2009).

const std = @import("std");
const candidate = @import("../model/candidate.zig");
const desc_mod = @import("../model/descriptors.zig");

/// Reference polar SASA / probe fraction corresponding to Halgren's average site `p = 1.0`.
pub const reference_polar_fraction: f64 = 0.35;

/// Halgren SiteScore binding-site classification.
pub const SiteClass = enum {
    non_site,
    binding_site,
    strong_site,

    pub fn name(self: SiteClass) []const u8 {
        return switch (self) {
            .non_site => "non_site",
            .binding_site => "binding_site",
            .strong_site => "strong_site",
        };
    }
};

/// Halgren Dscore druggability classification.
pub const DruggabilityClass = enum {
    undruggable,
    difficult,
    druggable,

    pub fn name(self: DruggabilityClass) []const u8 {
        return switch (self) {
            .undruggable => "undruggable",
            .difficult => "difficult",
            .druggable => "druggable",
        };
    }
};

/// Full SiteMap scoring breakdown for a single pocket.
pub const SiteMapScore = struct {
    site_score: f64,
    dscore: f64,
    n_effective: f64,
    enclosure: f64,
    hydrophilic: f64,
    site_class: SiteClass,
    drug_class: DruggabilityClass,
};

/// Exact Halgren (2009) SiteScore:
///   `0.0733 * sqrt(min(n, 100)) + 0.6688 * e - 0.20 * min(p, 1.0)`
pub fn calcSiteScore(n: f64, e: f64, p: f64) f64 {
    const n_eff = @min(@max(n, 0.0), 100.0);
    const p_capped = @min(@max(p, 0.0), 1.0);
    return 0.0733 * @sqrt(n_eff) + 0.6688 * e - 0.20 * p_capped;
}

/// Exact Halgren (2009) Dscore:
///   `0.094 * sqrt(min(n, 100)) + 0.60 * e - 0.324 * p`
pub fn calcDscore(n: f64, e: f64, p: f64) f64 {
    const n_eff = @min(@max(n, 0.0), 100.0);
    const p_nonneg = @max(p, 0.0);
    return 0.094 * @sqrt(n_eff) + 0.60 * e - 0.324 * p_nonneg;
}

pub fn classifySiteScore(site_score: f64) SiteClass {
    if (site_score >= 1.00) return .strong_site;
    if (site_score >= 0.80) return .binding_site;
    return .non_site;
}

pub fn classifyDscore(dscore: f64) DruggabilityClass {
    if (dscore > 0.98) return .druggable;
    if (dscore >= 0.83) return .difficult;
    return .undruggable;
}

/// Detector-agnostic effective site-point count `n`.
pub fn computeEffectiveN(p: candidate.PocketCandidate, d: desc_mod.PocketDescriptors) f64 {
    return switch (p.geometry) {
        .probe_points => |pg| @floatFromInt(pg.points.len),
        else => @max(0.0, d.volume),
    };
}

/// Open detector-agnostic hydrophilic score `p` (average drug-site hydrophilicity = 1.0).
pub fn computeHydrophilicP(p: candidate.PocketCandidate, d: desc_mod.PocketDescriptors) f64 {
    const sasa_frac: f64 = if (d.surf_vdw14 > 0.0)
        std.math.clamp(d.surf_pol_vdw14 / d.surf_vdw14, 0.0, 1.0)
    else
        std.math.clamp(d.prop_polar_atoms / 100.0, 0.0, 1.0);
    const p_sasa = sasa_frac / reference_polar_fraction;

    const has_polar_probes = (p.detector == .autosite or p.detector == .sitemap or p.detector == .energy_probe);
    const n_total_probes = d.n_probe_c + d.n_probe_oa + d.n_probe_hd;
    if (has_polar_probes and n_total_probes > 0) {
        const probe_pol_frac = @as(f64, @floatFromInt(d.n_probe_oa + d.n_probe_hd)) /
            @as(f64, @floatFromInt(n_total_probes));
        const p_probe = probe_pol_frac / reference_polar_fraction;
        return 0.5 * p_sasa + 0.5 * p_probe;
    }
    return p_sasa;
}

/// Evaluate Halgren SiteScore & Dscore on any `PocketCandidate` (detector-agnostic).
pub fn scorePocket(p: candidate.PocketCandidate) SiteMapScore {
    const d = p.descriptors orelse return .{
        .site_score = 0.0,
        .dscore = 0.0,
        .n_effective = 0.0,
        .enclosure = 0.0,
        .hydrophilic = 0.0,
        .site_class = .non_site,
        .drug_class = .undruggable,
    };
    const n = computeEffectiveN(p, d);
    const e = std.math.clamp(d.enclosure, 0.0, 1.0);
    const hyd_p = computeHydrophilicP(p, d);
    const ss = calcSiteScore(n, e, hyd_p);
    const ds = calcDscore(n, e, hyd_p);
    return .{
        .site_score = ss,
        .dscore = ds,
        .n_effective = n,
        .enclosure = e,
        .hydrophilic = hyd_p,
        .site_class = classifySiteScore(ss),
        .drug_class = classifyDscore(ds),
    };
}

/// Score all pockets in place with Halgren SiteScore (`p.score`) and Dscore (`p.drug_score`).
pub fn scorePockets(pockets: []candidate.PocketCandidate) void {
    for (pockets) |*p| {
        const res = scorePocket(p.*);
        p.score = res.site_score;
        p.drug_score = res.dscore;
    }
}

// ===== Tests =====

test "Halgren SiteScore and Dscore exact formula verification" {
    // Case 1: Typical druggable binding site (n=100, e=0.80, p=1.0).
    // SiteScore = 0.0733 * 10 + 0.6688 * 0.80 - 0.20 * 1.0 = 0.733 + 0.53504 - 0.20 = 1.06804
    // Dscore    = 0.094  * 10 + 0.60   * 0.80 - 0.324 * 1.0 = 0.94  + 0.48    - 0.324 = 1.096
    try std.testing.expectApproxEqAbs(@as(f64, 1.06804), calcSiteScore(100.0, 0.80, 1.0), 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 1.096), calcDscore(100.0, 0.80, 1.0), 1e-12);
    try std.testing.expectEqual(SiteClass.strong_site, classifySiteScore(calcSiteScore(100.0, 0.80, 1.0)));
    try std.testing.expectEqual(DruggabilityClass.druggable, classifyDscore(calcDscore(100.0, 0.80, 1.0)));

    // Case 2: n > 100 cap (n=250 must equal n=100 in both SiteScore and Dscore).
    try std.testing.expectEqual(calcSiteScore(100.0, 0.75, 0.8), calcSiteScore(250.0, 0.75, 0.8));
    try std.testing.expectEqual(calcDscore(100.0, 0.75, 0.8), calcDscore(250.0, 0.75, 0.8));

    // Case 3: p > 1.0 cap in SiteScore vs uncapped in Dscore!
    // For n=100, e=0.80, p=2.0:
    // SiteScore caps p at 1.0 -> stays 1.06804 (still a strong binding site!)
    // Dscore does NOT cap p  -> 0.94 + 0.48 - 0.324 * 2.0 = 0.772 (undruggable < 0.83!)
    const ss_hi_p = calcSiteScore(100.0, 0.80, 2.0);
    const ds_hi_p = calcDscore(100.0, 0.80, 2.0);
    try std.testing.expectApproxEqAbs(@as(f64, 1.06804), ss_hi_p, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.772), ds_hi_p, 1e-12);
    try std.testing.expectEqual(SiteClass.strong_site, classifySiteScore(ss_hi_p));
    try std.testing.expectEqual(DruggabilityClass.undruggable, classifyDscore(ds_hi_p));

    // Case 4: Small/medium pocket (n=36 -> sqrt=6, e=0.65, p=0.9):
    // SiteScore = 0.0733 * 6 + 0.6688 * 0.65 - 0.20 * 0.9 = 0.4398 + 0.43472 - 0.18 = 0.69452
    // Dscore    = 0.094  * 6 + 0.60   * 0.65 - 0.324 * 0.9 = 0.564  + 0.39    - 0.2916 = 0.6624
    try std.testing.expectApproxEqAbs(@as(f64, 0.69452), calcSiteScore(36.0, 0.65, 0.9), 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.6624), calcDscore(36.0, 0.65, 0.9), 1e-12);
    try std.testing.expectEqual(SiteClass.non_site, classifySiteScore(0.69452));

    // Case 5: Difficult druggability regime (0.83 <= Dscore <= 0.98).
    // n=81 (sqrt=9), e=0.70, p=1.1 -> Dscore = 0.846 + 0.42 - 0.3564 = 0.9096
    const ds_diff = calcDscore(81.0, 0.70, 1.1);
    try std.testing.expectApproxEqAbs(@as(f64, 0.9096), ds_diff, 1e-12);
    try std.testing.expectEqual(DruggabilityClass.difficult, classifyDscore(ds_diff));
    try std.testing.expectEqual(SiteClass.binding_site, classifySiteScore(calcSiteScore(81.0, 0.70, 1.1)));
}
