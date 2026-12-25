//! Ravindranath & Sanner (2016) AutoSite composite pocket scoring model
//! plus scale-free detector-agnostic equivalents.
//!
//! Reference:
//!   P. A. Ravindranath and M. F. Sanner, "AutoSite: an automated approach for
//!   pseudo-ligands prediction—from ligand-binding sites identification to
//!   predicting key ligand atoms", Bioinformatics 2016, 32 (20), 3142–3149.
//!
//! Exact AutoSite composite score:
//!   AutoSiteScore = v * buriedness^2 / r_g
//! where:
//!   - `v`: fill volume (number of 1.0 A fill points for AutoSite, or pocket volume in A^3).
//!   - `buriedness`: fraction of external surface shell points within `r_vdw + 1.0 A`
//!     of receptor atoms (in [0, 1]).
//!   - `r_g`: radius of gyration of the pocket points in Angstroms.
//!
//! Detector-agnostic & scale-free equivalents:
//!   - `calcDetectorAgnosticScore(volume, enclosure, r_g) = volume * enclosure^2 / r_g`
//!     (identical physical units to AutoSite across alpha spheres, tetrahedra, voxels, and probes).
//!   - `calcScaleFreeCompactness(volume, enclosure, r_g) = (cbrt(volume) / r_g) * enclosure^2`
//!     (dimensionless and invariant under uniform coordinate scaling `x -> lambda * x`).

const std = @import("std");
const candidate = @import("../model/candidate.zig");
const sitemap = @import("sitemap.zig");

/// Full AutoSite scoring breakdown for a single pocket.
pub const AutoSiteScore = struct {
    /// Exact Ravindranath & Sanner composite score `v * buriedness^2 / r_g`.
    autosite_score: f64,
    /// Detector-agnostic volume/enclosure analog `volume * enclosure^2 / r_g`.
    detector_agnostic_score: f64,
    /// Dimensionless, scale-invariant compactness-buriedness index `(cbrt(volume) / r_g) * enclosure^2`.
    scale_free_compactness: f64,
    /// Companion Halgren Dscore for druggability assessment.
    dscore: f64,
};

/// Exact Ravindranath & Sanner (2016) AutoSite composite score: `v * buriedness^2 / r_g`.
pub fn calcAutoSiteScore(v: f64, buriedness: f64, r_g: f64) f64 {
    if (!std.math.isFinite(v) or !std.math.isFinite(buriedness) or !std.math.isFinite(r_g)) return 0.0;
    if (v <= 0.0 or buriedness <= 0.0 or r_g <= 0.0) return 0.0;
    return v * buriedness * buriedness / r_g;
}

/// Detector-agnostic AutoSite equivalent using pocket volume, 110-ray enclosure, and `r_g`.
pub fn calcDetectorAgnosticScore(volume: f64, enclosure: f64, r_g: f64) f64 {
    return calcAutoSiteScore(volume, enclosure, r_g);
}

/// Scale-free (dimensionless) compactness-buriedness score: `(cbrt(volume) / r_g) * enclosure^2`.
/// Strictly invariant under uniform spatial scaling `(x, y, z) -> lambda * (x, y, z)`.
pub fn calcScaleFreeCompactness(volume: f64, enclosure: f64, r_g: f64) f64 {
    if (!std.math.isFinite(volume) or !std.math.isFinite(enclosure) or !std.math.isFinite(r_g)) return 0.0;
    if (volume <= 0.0 or enclosure <= 0.0 or r_g <= 0.0) return 0.0;
    return (std.math.cbrt(volume) / r_g) * enclosure * enclosure;
}

/// Evaluate AutoSite score on any `PocketCandidate` (detector-agnostic).
pub fn scorePocket(p: candidate.PocketCandidate) AutoSiteScore {
    const d = p.descriptors orelse return .{
        .autosite_score = 0.0,
        .detector_agnostic_score = 0.0,
        .scale_free_compactness = 0.0,
        .dscore = 0.0,
    };
    const v = @max(0.0, d.volume);
    const b = if (d.buriedness > 0.0) std.math.clamp(d.buriedness, 0.0, 1.0) else std.math.clamp(d.enclosure, 0.0, 1.0);
    const e = std.math.clamp(d.enclosure, 0.0, 1.0);
    // Guard single-point / near-zero r_g pockets cleanly.
    const rg = if (d.radius_gyration > 1e-6) d.radius_gyration else 0.0;
    const sm = sitemap.scorePocket(p);
    return .{
        .autosite_score = calcAutoSiteScore(v, b, rg),
        .detector_agnostic_score = calcDetectorAgnosticScore(v, e, rg),
        .scale_free_compactness = calcScaleFreeCompactness(v, e, rg),
        .dscore = sm.dscore,
    };
}

/// Score all pockets in place with AutoSite composite score (`p.score`) and Dscore (`p.drug_score`).
pub fn scorePockets(pockets: []candidate.PocketCandidate) void {
    for (pockets) |*p| {
        const res = scorePocket(p.*);
        p.score = res.autosite_score;
        p.drug_score = res.dscore;
    }
}

// ===== Tests =====

test "AutoSite exact v * buriedness^2 / r_g formula and scale-free compactness" {
    // Exact check: v = 120, buriedness = 0.8, r_g = 4.0 -> 120 * 0.64 / 4.0 = 19.2
    try std.testing.expectApproxEqAbs(@as(f64, 19.2), calcAutoSiteScore(120.0, 0.8, 4.0), 1e-12);

    // Compact vs elongated pocket with identical volume & buriedness: smaller r_g scores higher.
    try std.testing.expect(calcAutoSiteScore(100.0, 0.75, 3.0) > calcAutoSiteScore(100.0, 0.75, 6.0));

    // Quadratic buriedness sensitivity: 0.9 vs 0.45 is 4x higher.
    try std.testing.expectApproxEqRel(
        4.0 * calcAutoSiteScore(100.0, 0.45, 3.5),
        calcAutoSiteScore(100.0, 0.90, 3.5),
        1e-12,
    );

    // Edge cases return 0.0 cleanly (never NaN/Inf).
    try std.testing.expectEqual(@as(f64, 0.0), calcAutoSiteScore(100.0, 0.8, 0.0));
    try std.testing.expectEqual(@as(f64, 0.0), calcAutoSiteScore(0.0, 0.8, 3.0));
    try std.testing.expectEqual(@as(f64, 0.0), calcAutoSiteScore(100.0, 0.0, 3.0));

    // Scale-free compactness is strictly invariant under uniform scaling by lambda = 2.5:
    // volume scales by lambda^3, r_g scales by lambda, enclosure is dimensionless.
    const lambda: f64 = 2.5;
    const c1 = calcScaleFreeCompactness(100.0, 0.8, 3.2);
    const c2 = calcScaleFreeCompactness(100.0 * lambda * lambda * lambda, 0.8, 3.2 * lambda);
    try std.testing.expectApproxEqRel(c1, c2, 1e-12);
}
