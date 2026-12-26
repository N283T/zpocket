//! Pluggable pocket scoring and ranking interface.

const std = @import("std");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");

pub const calibrated = @import("calibrated.zig");
pub const fpocket = @import("fpocket.zig");
pub const sitemap = @import("sitemap.zig");
pub const autosite = @import("autosite.zig");
pub const topofield = @import("topofield.zig");

/// Resolve an optional explicit scorer (`null` represents `--scorer auto`) for `detector`.
/// Explicit choices always take precedence (including `--scorer calibrated` for any detector);
/// `null` (`auto`) selects the benchmark-verified default for `detector`.
pub fn resolveScorer(
    explicit: ?params_mod.ScorerKind,
    detector: params_mod.DetectorKind,
) params_mod.ScorerKind {
    return explicit orelse params_mod.defaultScorerForDetector(detector);
}

/// Score all pockets in place using the configured scorer (with default sub-parameters).
pub fn scorePockets(
    allocator: std.mem.Allocator,
    pockets: []candidate.PocketCandidate,
    kind: params_mod.ScorerKind,
) !void {
    try scorePocketsWithParams(allocator, pockets, .{ .scorer = kind });
}

/// Score all pockets in place using the full `PipelineParams` (propagates TopoField ablation flags).
pub fn scorePocketsWithParams(
    allocator: std.mem.Allocator,
    pockets: []candidate.PocketCandidate,
    params: params_mod.PipelineParams,
) !void {
    switch (params.scorer) {
        .calibrated => calibrated.scorePockets(pockets),
        .fpocket => try fpocket.scorePockets(allocator, pockets),
        .geometric => scoreGeometric(pockets),
        .druggability => scoreDruggability(pockets),
        .energy => scoreEnergy(pockets),
        .sitemap => sitemap.scorePockets(pockets),
        .autosite => autosite.scorePockets(pockets),
        .topofield => try topofield.scorePockets(allocator, pockets, params.topofield),
        .sasrank => scoreSasRank(pockets),
    }
}

/// SASRank native scorer: preserves the P2Rank squared-probability cluster sum `p.score = sum(p_i^2)`
/// while assigning NRDLD calibrated `zdrug` druggability probabilities.
fn scoreSasRank(pockets: []candidate.PocketCandidate) void {
    const zdrug_mdl = calibrated.zdrugModelForDetector(.sasrank);
    for (pockets) |*p| {
        if (p.descriptors != null) {
            const x = calibrated.extractFeatures(p.*);
            p.drug_score = zdrug_mdl.probability(x);
        } else {
            p.drug_score = 0.0;
        }
    }
}

/// Detector-agnostic geometric score: favors well-enclosed, deep, moderate-to-large pockets.
fn scoreGeometric(pockets: []candidate.PocketCandidate) void {
    for (pockets) |*p| {
        const d = p.descriptors orelse {
            p.score = 0.0;
            p.drug_score = 0.0;
            continue;
        };
        const vol_term = std.math.log1p(@max(0.0, d.volume));
        const enc_term = 0.5 + d.enclosure;
        const depth_term = 1.0 + 0.1 * @min(d.depth_max, 20.0);
        p.score = vol_term * enc_term * depth_term;
        // Logistic druggability heuristic in (0, 1) based on volume, enclosure, and apolar fraction.
        const apol_frac = 1.0 - (d.prop_polar_atoms / 100.0);
        const z = -4.0 + 0.004 * @min(d.volume, 1500.0) + 3.0 * d.enclosure + 2.0 * apol_frac;
        p.drug_score = 1.0 / (1.0 + @exp(-z));
    }
}

/// Physics/empirical druggability score combining volume, enclosure, hydrophobicity, and H-bond sites.
fn scoreDruggability(pockets: []candidate.PocketCandidate) void {
    for (pockets) |*p| {
        const d = p.descriptors orelse {
            p.score = 0.0;
            p.drug_score = 0.0;
            continue;
        };
        const apol_frac = 1.0 - (d.prop_polar_atoms / 100.0);
        const hb_term = @min(@as(f64, @floatFromInt(d.n_hbd + d.n_hba)), 15.0) * 0.05;
        const z = -4.5 + 0.0045 * @min(d.volume, 1500.0) + 3.2 * d.enclosure + 2.2 * apol_frac + hb_term;
        const ds = 1.0 / (1.0 + @exp(-z));
        p.drug_score = ds;
        p.score = ds;
    }
}

/// Energy-based score favoring pockets with strong favorable VdW & electrostatic wells
/// (or total probe interaction energy sum `-probe_energy_sum` for Q-SiteFinder).
fn scoreEnergy(pockets: []candidate.PocketCandidate) void {
    for (pockets) |*p| {
        const d = p.descriptors orelse {
            p.score = 0.0;
            p.drug_score = 0.0;
            continue;
        };
        if (d.probe_energy_sum) |esum| {
            // Q-SiteFinder / probe-cluster total interaction energy ranking (more negative = higher score).
            p.score = @max(0.0, -esum);
            p.drug_score = sitemap.scorePocket(p.*).dscore;
        } else if (d.energy_vdw_min != null or d.energy_elec_min != null) {
            const vdw_fav = @max(0.0, -(d.energy_vdw_min orelse 0.0));
            const elec_fav = @max(0.0, -(d.energy_elec_min orelse 0.0));
            p.score = vdw_fav + 0.5 * elec_fav + 0.001 * @min(d.volume, 1500.0);
            const z = -3.0 + 0.5 * vdw_fav + 0.3 * elec_fav + 2.0 * d.enclosure;
            p.drug_score = 1.0 / (1.0 + @exp(-z));
        } else {
            // Fall back to geometric score if energy grids were not requested.
            const vol_term = std.math.log1p(@max(0.0, d.volume));
            p.score = vol_term * (0.5 + d.enclosure);
            p.drug_score = 1.0 / (1.0 + @exp(-(p.score - 4.0)));
        }
    }
}

/// Sort pockets by `score` descending, remap inter-pocket portal neighbor indices,
/// and assign 1-based `id` ranks.
pub fn rankPockets(pockets: []candidate.PocketCandidate) void {
    std.sort.block(candidate.PocketCandidate, pockets, {}, struct {
        fn lessThan(_: void, lhs: candidate.PocketCandidate, rhs: candidate.PocketCandidate) bool {
            const l = if (std.math.isNan(lhs.score)) -std.math.inf(f64) else lhs.score;
            const r = if (std.math.isNan(rhs.score)) -std.math.inf(f64) else rhs.score;
            return l > r;
        }
    }.lessThan);
    // Remap portal neighbor indices using pre-sort 1-based IDs before overwriting `id`.
    for (pockets) |*p| {
        if (p.portals.len == 0) continue;
        for (p.portals) |*pt| {
            const old_id = pt.neighbor_idx + 1;
            for (pockets, 0..) |other, new_idx| {
                if (other.id == old_id) {
                    pt.neighbor_idx = @intCast(new_idx);
                    break;
                }
            }
        }
    }
    for (pockets, 0..) |*p, i| {
        p.id = @intCast(i + 1);
    }
}

test "resolveScorer: auto selects benchmark-verified defaults and honors explicit overrides" {
    // Detectors that performed measurably better with their native scorer under --scorer auto.
    try std.testing.expectEqual(params_mod.ScorerKind.geometric, resolveScorer(null, .kvfinder));
    try std.testing.expectEqual(params_mod.ScorerKind.sitemap, resolveScorer(null, .sitemap));

    // Detectors that benefit from the zero-leakage calibrated zscore/zdrug scorer under --scorer auto.
    const calibrated_detectors = [_]params_mod.DetectorKind{
        .alpha_sphere,
        .castp,
        .ligsite,
        .pocketpicker,
        .ghecom,
        .autosite,
        .qsitefinder,
        .topofield,
        .consensus,
        .grid_ray,
        .dual_probe,
        .energy_probe,
    };
    for (calibrated_detectors) |det| {
        try std.testing.expectEqual(params_mod.ScorerKind.calibrated, resolveScorer(null, det));
    }

    // Explicit scorer flags always override `--scorer auto` (including `--scorer calibrated` on any detector).
    try std.testing.expectEqual(params_mod.ScorerKind.calibrated, resolveScorer(.calibrated, .kvfinder));
    try std.testing.expectEqual(params_mod.ScorerKind.calibrated, resolveScorer(.calibrated, .sitemap));
    try std.testing.expectEqual(params_mod.ScorerKind.fpocket, resolveScorer(.fpocket, .alpha_sphere));
    try std.testing.expectEqual(params_mod.ScorerKind.topofield, resolveScorer(.topofield, .topofield));
    try std.testing.expectEqual(params_mod.ScorerKind.autosite, resolveScorer(.autosite, .autosite));
    try std.testing.expectEqual(params_mod.ScorerKind.energy, resolveScorer(.energy, .qsitefinder));
}
