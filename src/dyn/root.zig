//! `zpocket.dyn` (`DynPocket`): Sub-second, physics-based NMA-Driven Dynamic,
//! Cryptic & Allosteric Pocket Engine.
//!
//! Combines:
//!   - `ensemble`: Deterministic Elastic Network Model (pfANM/ANM/RTB) normal
//!     modes, rigid-residue all-atom lifting, AutoGrid steric-clash damping
//!     guard, and exact Boltzmann ensemble weights.
//!   - `tracker`: Parallel deterministic multi-frame pocket detection,
//!     non-chaining anchor track matching, and 3D openness / cryptic gain maps.
//!   - `cryptic`: Dimensionless crypticity scoring, Linear Response Theory PRS
//!     allosteric effectiveness/sensitivity/coupling, and per-residue dynamic
//!     profiles directly evaluable on CryptoBench & PocketMiner.

const std = @import("std");
const Allocator = std.mem.Allocator;
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");

pub const ensemble = @import("ensemble.zig");
pub const tracker = @import("tracker.zig");
pub const cryptic = @import("cryptic.zig");

pub const EnmKind = ensemble.EnmKind;
pub const DeviceKind = ensemble.DeviceKind;
pub const EnsembleParams = ensemble.EnsembleParams;
pub const Ensemble = ensemble.Ensemble;
pub const EnsembleFrame = ensemble.EnsembleFrame;
pub const TrackParams = tracker.TrackParams;
pub const TrackingResult = tracker.TrackingResult;
pub const DynVolumeMaps = tracker.DynVolumeMaps;
pub const DynamicPocketTrack = cryptic.DynamicPocketTrack;
pub const ResidueDynProfile = cryptic.ResidueDynProfile;
pub const AllostericCoupling = cryptic.AllostericCoupling;
pub const TrackRankMode = cryptic.TrackRankMode;
pub const ScoreParams = cryptic.ScoreParams;
pub const PrsResult = cryptic.PrsResult;
pub const ScoredDynResult = cryptic.ScoredDynResult;

/// Unified configuration for a full `zpocket dyn` run.
pub const DynParams = struct {
    ensemble: EnsembleParams = .{},
    pipeline: params_mod.PipelineParams = .{},
    track: TrackParams = .{},
    score: ScoreParams = .{},

    pub fn validate(self: DynParams) !void {
        try self.ensemble.validate();
        try self.pipeline.validate();
        try self.track.validate();
        try self.score.validate();
    }
};

/// Owned complete output of `runDyn`.
pub const DynResult = struct {
    allocator: Allocator,
    ensemble: Ensemble,
    tracking: TrackingResult,
    scored: ScoredDynResult,

    pub fn tracks(self: *const DynResult) []const DynamicPocketTrack {
        return self.scored.tracks;
    }

    pub fn residues(self: *const DynResult) []const ResidueDynProfile {
        return self.scored.residues;
    }

    /// Return the best-scoring `PocketCandidate` (in its best opened frame) for track `track_idx`.
    pub fn bestPocketCandidate(self: *const DynResult, track_idx: usize) candidate.PocketCandidate {
        const t = self.scored.tracks[track_idx];
        return self.tracking.frame_results[t.best_frame_idx].pockets[t.best_pocket_idx];
    }

    /// Return the `EnsembleFrame` corresponding to the best opened conformation of track `track_idx`.
    pub fn bestOpenedFrame(self: *const DynResult, track_idx: usize) *const EnsembleFrame {
        const t = self.scored.tracks[track_idx];
        return &self.ensemble.frames[t.best_frame_idx];
    }

    pub fn deinit(self: *DynResult) void {
        self.scored.deinit();
        self.tracking.deinit();
        self.ensemble.deinit();
        self.* = undefined;
    }
};

/// Execute the full `DynPocket` pipeline on a borrowed `StructureView`.
pub fn runDyn(
    allocator: Allocator,
    atoms: sv.StructureView,
    params: DynParams,
) !DynResult {
    try params.validate();

    var ens = try ensemble.generateEnsemble(allocator, atoms, params.ensemble);
    errdefer ens.deinit();

    var trk = try tracker.trackEnsemble(allocator, atoms, &ens, params.pipeline, params.track);
    errdefer trk.deinit();

    var sc = try cryptic.scoreDynamicTracks(allocator, &ens, &trk, params.score, params.track.n_threads);
    errdefer sc.deinit();

    return .{
        .allocator = allocator,
        .ensemble = ens,
        .tracking = trk,
        .scored = sc,
    };
}

// ===== Synthetic Physics Oracles & Controls =====

/// Build a synthetic two-domain clam-shell protein whose inter-domain cleft is
/// tightly closed in the apo reference (0 pockets detected) and opens cleanly
/// along the lowest hinge-bending normal mode (mode 0) into a drug-sized
/// cryptic cavity (`vol_apo == 0`, `vol_max > 100`, `cryptic_score > 0`).
///
/// Geometry:
/// - Two dense half-shells (upper jaw z >= +1.5 A, lower jaw z <= -1.5 A)
///   joined by a flexible rear hinge at x = -11 A.
/// - In apo, the jaws are only ~3.0 A apart (smaller than the 3.4 A alpha-sphere
///   min radius and 1.4 A solvent pocket clearance, so 0 pockets exist in apo).
/// - Because the front lip (x > 0) is unconnected while the rear hinge (x = -11)
///   links both domains, the softest pfANM normal mode is the clam-shell hinge
///   opening that separates the jaws at the front lip!
fn buildClamShellOracle(allocator: Allocator) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    errdefer b.deinit(allocator);

    var seq: i32 = 1;
    // Build a 3D U-shaped clam-shell:
    //   Lower lobe (z in [-7, -2.1]), Upper lobe (z in [+2.1, +7]),
    //   Rear hinge (x in [-11, -7.5], z in [-2.0, +2.0]).
    // Each residue has a CA + 3 local sidechain/backbone heavy atoms on a 4.0 A
    // intra-domain lattice so intra-residue bond invariance (< 1e-12 A) is
    // rigorously exercised with zero artificial steric overlap in apo.
    const offsets = [_][3]f64{
        .{ 0.0, 0.0, 0.0 }, // CA
        .{ 1.25, 0.0, 0.0 }, // N
        .{ 0.0, 1.30, 0.0 }, // CB
        .{ -0.60, -0.95, 0.50 }, // CG
    };
    const names = [_][]const u8{ "CA", "N", "CB", "CG" };
    const elems = [_]u8{ 6, 7, 6, 6 };
    const vdws = [_]f64{ 1.70, 1.55, 1.70, 1.70 };
    const polars = [_]bool{ false, true, false, false };

    const appendRes = struct {
        fn run(
            alloc: Allocator,
            builder: *sv.OwnedAtomsBuilder,
            s: *i32,
            cx: f64,
            cy: f64,
            cz: f64,
        ) !void {
            const cur_seq = s.*;
            s.* += 1;
            for (0..4) |k| {
                try builder.append(alloc, .{
                    .x = cx + offsets[k][0],
                    .y = cy + offsets[k][1],
                    .z = cz + offsets[k][2],
                    .vdw_radius = vdws[k],
                    .element = elems[k],
                    .is_polar = polars[k],
                    .atom_name = names[k],
                    .comp_id = "TRP",
                    .label_asym_id = "A",
                    .label_seq_id = cur_seq,
                    .auth_asym_id = "A",
                    .auth_seq_id = cur_seq,
                });
            }
        }
    }.run;

    // Lower jaw: 5x4 grid at z = -1.7 and -5.7 (tightly closed interface at z = +-1.7 -> 0 apo pockets).
    const xs = [_]f64{ -7.5, -3.75, 0.0, 3.75, 7.5 };
    const ys = [_]f64{ -5.625, -1.875, 1.875, 5.625 };
    for (xs) |x| {
        for (ys) |y| {
            try appendRes(allocator, &b, &seq, x, y, -1.7);
            try appendRes(allocator, &b, &seq, x, y, -5.7);
        }
    }
    // Single flexible rear hinge along x = -10.5, z = 0.0 linking lower & upper domains,
    // plus lateral cup walls along y = +-8.0 so the opened clam-shell forms a deeply
    // enclosed, drug-like cryptic cavity (calibrated score_max >= 0.25).
    for (ys) |y| {
        try appendRes(allocator, &b, &seq, -10.5, y, 0.0);
    }
    for (xs) |x| {
        try appendRes(allocator, &b, &seq, x, -8.0, -2.2);
        try appendRes(allocator, &b, &seq, x, 8.0, -2.2);
        try appendRes(allocator, &b, &seq, x, -8.0, 2.2);
        try appendRes(allocator, &b, &seq, x, 8.0, 2.2);
    }
    // Upper jaw: 5x4 grid at z = +1.7 and +5.7.
    for (xs) |x| {
        for (ys) |y| {
            try appendRes(allocator, &b, &seq, x, y, 1.7);
            try appendRes(allocator, &b, &seq, x, y, 5.7);
        }
    }

    return b.toOwned(allocator);
}

/// Build a compact rigid solid ball of atoms (negative control: no cryptic cavity).
fn buildRigidBallControl(allocator: Allocator) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    errdefer b.deinit(allocator);

    var seq: i32 = 1;
    var ix: i32 = -2;
    while (ix <= 2) : (ix += 1) {
        var iy: i32 = -2;
        while (iy <= 2) : (iy += 1) {
            var iz: i32 = -2;
            while (iz <= 2) : (iz += 1) {
                const fx: f64 = @as(f64, @floatFromInt(ix)) * 3.2;
                const fy: f64 = @as(f64, @floatFromInt(iy)) * 3.2;
                const fz: f64 = @as(f64, @floatFromInt(iz)) * 3.2;
                if (fx * fx + fy * fy + fz * fz > 7.5 * 7.5) continue;
                const cur_seq = seq;
                seq += 1;
                try b.append(allocator, .{
                    .x = fx,
                    .y = fy,
                    .z = fz,
                    .vdw_radius = 1.7,
                    .element = 6,
                    .is_polar = false,
                    .atom_name = "CA",
                    .comp_id = "ALA",
                    .label_asym_id = "A",
                    .label_seq_id = cur_seq,
                    .auth_asym_id = "A",
                    .auth_seq_id = cur_seq,
                });
                try b.append(allocator, .{
                    .x = fx + 1.5,
                    .y = fy,
                    .z = fz,
                    .vdw_radius = 1.7,
                    .element = 6,
                    .is_polar = false,
                    .atom_name = "CB",
                    .comp_id = "ALA",
                    .label_asym_id = "A",
                    .label_seq_id = cur_seq,
                    .auth_asym_id = "A",
                    .auth_seq_id = cur_seq,
                });
            }
        }
    }
    return b.toOwned(allocator);
}

test "dyn oracle: two-domain clam-shell opens cryptic pocket with exact bond invariance" {
    const alloc = std.testing.allocator;
    var owned = try buildClamShellOracle(alloc);
    defer owned.deinit();
    const view = owned.view();

    var res = try runDyn(alloc, view, .{
        .ensemble = .{
            .enm_kind = .pfanm,
            .n_modes = 3,
            .rmsd = 2.5,
            .n_samples = 7, // apo + 3 modes (+/-)
            .device = .cpu,
            .clash_cutoff = 1.8,
        },
        .pipeline = .{
            .detector = .alpha_sphere,
            .scorer = .calibrated,
        },
        .track = .{
            .compute_volume_maps = true,
            .volume_grid_spacing = 1.5,
            .n_threads = 2,
        },
    });
    defer res.deinit();

    // 1. Apo conformation must have 0 pockets (closed clam-shell).
    try std.testing.expectEqual(@as(usize, 0), res.tracking.frame_results[0].pockets.len);

    // 2. Dynamic ensemble must detect at least 1 cryptic pocket track with vol_apo == 0,
    //    vol_max > 100 A^3, and cryptic_score > 0.
    try std.testing.expect(res.tracks().len >= 1);
    const top = res.tracks()[0];
    try std.testing.expectEqual(@as(f64, 0.0), top.vol_apo);
    try std.testing.expect(!top.present_in_apo);
    try std.testing.expect(top.vol_max > 100.0);
    try std.testing.expect(top.cryptic_score > 0.0);
    try std.testing.expect(top.boltzmann_p_open > 0.0 and top.boltzmann_p_open <= 1.0);
    try std.testing.expect(top.dominant_mode != null);

    // 3. Exact intra-residue covalent bond-length preservation (< 1e-12 A) & clash guard.
    for (res.ensemble.frames) |*fr| {
        const err = ensemble.maxIntraResidueBondError(view, &res.ensemble.res_map, fr);
        try std.testing.expect(err < 1e-12);
        try std.testing.expect(fr.min_inter_res_dist >= 1.8);
    }

    // 4. Volumetric cryptic gain map must be strictly positive somewhere and non-negative everywhere.
    const vm = res.tracking.volume_maps.?;
    var max_cg: f32 = 0.0;
    for (vm.openness_freq, vm.cryptic_gain) |f, cg| {
        try std.testing.expect(f >= 0.0 and f <= 1.0001);
        try std.testing.expect(cg >= 0.0);
        if (cg > max_cg) max_cg = cg;
    }
    try std.testing.expect(max_cg > 0.0);
}

test "dyn control: static zero-RMSD rigid ball produces zero cryptic gain" {
    const alloc = std.testing.allocator;
    var owned = try buildRigidBallControl(alloc);
    defer owned.deinit();
    const view = owned.view();

    // Zero-amplitude static control (all frames identical to apo) -> strictly 0 cryptic_score.
    var res = try runDyn(alloc, view, .{
        .ensemble = .{
            .enm_kind = .pfanm,
            .n_modes = 3,
            .rmsd = 0.0,
            .n_samples = 5,
            .device = .cpu,
        },
        .pipeline = .{
            .detector = .alpha_sphere,
            .scorer = .calibrated,
        },
        .track = .{
            .compute_volume_maps = true,
            .volume_grid_spacing = 1.5,
            .n_threads = 1,
        },
    });
    defer res.deinit();

    for (res.tracks()) |t| {
        try std.testing.expectEqual(@as(f64, 0.0), t.cryptic_score);
        try std.testing.expectEqual(@as(f64, 0.0), t.vol_delta);
        try std.testing.expectEqual(@as(f64, 0.0), t.score_gain);
    }
    for (res.residues()) |r| {
        try std.testing.expectEqual(@as(f64, 0.0), r.cryptic_score);
    }
    for (res.tracking.volume_maps.?.cryptic_gain) |cg| {
        try std.testing.expectEqual(@as(f32, 0.0), cg);
    }
}

test "dyn steric guard: extreme RMSD activates clash damping and enforces min_inter_res_dist >= 1.8 A" {
    const alloc = std.testing.allocator;
    var owned = try buildClamShellOracle(alloc);
    defer owned.deinit();
    const view = owned.view();

    var ens = try ensemble.generateEnsemble(alloc, view, .{
        .enm_kind = .pfanm,
        .n_modes = 3,
        .rmsd = 6.0,
        .n_samples = 7,
        .device = .cpu,
        .clash_cutoff = 1.8,
        .enable_clash_guard = true,
    });
    defer ens.deinit();

    var any_damped = false;
    for (ens.frames[1..]) |*fr| {
        if (fr.damping_factor < 1.0) any_damped = true;
        try std.testing.expect(fr.min_inter_res_dist >= 1.8);
        const err = ensemble.maxIntraResidueBondError(view, &ens.res_map, fr);
        try std.testing.expect(err < 1e-12);
    }
    try std.testing.expect(any_damped);
}

test "dyn models and PRS symmetry: ANM/RTB + symmetric allosteric pocket couplings" {
    const alloc = std.testing.allocator;
    const loader = @import("../io/loader.zig");
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    for ([_]EnmKind{ .anm, .rtb }) |kind| {
        var res = try runDyn(alloc, loaded.detectionView(), .{
            .ensemble = .{
                .enm_kind = kind,
                .n_modes = 3,
                .rmsd = 1.5,
                .n_samples = 7,
                .device = .cpu,
            },
            .pipeline = .{
                .detector = .alpha_sphere,
                .scorer = .calibrated,
            },
            .track = .{
                .n_threads = 2,
            },
        });
        defer res.deinit();

        try std.testing.expectEqual(@as(usize, 7), res.ensemble.frames.len);
        for (res.tracks()) |t| {
            try std.testing.expect(std.math.isFinite(t.allosteric_effectiveness) and t.allosteric_effectiveness >= 0.0);
            try std.testing.expect(std.math.isFinite(t.allosteric_sensitivity) and t.allosteric_sensitivity >= 0.0);
            try std.testing.expect(std.math.isFinite(t.mechanical_compliance) and t.mechanical_compliance >= 0.0);
            try std.testing.expect(t.boltzmann_p_open >= 0.0 and t.boltzmann_p_open <= 1.0);
            try std.testing.expect(t.cryptic_score >= 0.0);
        }

        // Verify strict symmetry of PRS response matrix & pocket-to-pocket coupling.
        const prs = &res.scored.prs;
        for (0..prs.n_nodes) |i| {
            for (i + 1..prs.n_nodes) |j| {
                try std.testing.expectEqual(prs.responseAt(i, j), prs.responseAt(j, i));
            }
        }
        if (res.tracks().len >= 2) {
            const c01 = try @import("znma").prs.sitePairCoupling(prs, res.tracks()[0].lining_res_indices, res.tracks()[1].lining_res_indices);
            const c10 = try @import("znma").prs.sitePairCoupling(prs, res.tracks()[1].lining_res_indices, res.tracks()[0].lining_res_indices);
            try std.testing.expectApproxEqAbs(c01.mean_response, c10.mean_response, 1e-12);
            try std.testing.expectApproxEqAbs(c01.mean_normalized, c10.mean_normalized, 1e-12);
        }
    }
}

test "dyn improvements: --enm auto threshold, --rank hybrid/allosteric, and distal >= 8 A top-20 couplings" {
    const alloc = std.testing.allocator;
    const loader = @import("../io/loader.zig");
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/medium.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    // 1. `--enm auto` resolves to `pfanm` when n_res <= rtb_threshold, and `rtb` when n_res > rtb_threshold.
    try std.testing.expectEqual(EnmKind.pfanm, EnmKind.auto.resolve(600, 600));
    try std.testing.expectEqual(EnmKind.rtb, EnmKind.auto.resolve(601, 600));
    try std.testing.expectEqual(EnmKind.anm, EnmKind.anm.resolve(1000, 600));

    var r_auto_pfanm = try runDyn(alloc, loaded.detectionView(), .{
        .ensemble = .{
            .enm_kind = .auto,
            .rtb_threshold = 600,
            .n_modes = 3,
            .rmsd = 1.5,
            .n_samples = 7,
            .device = .cpu,
        },
        .score = .{ .rank_mode = .hybrid, .allosteric_min_dist = 8.0, .max_allosteric_couplings = 20 },
        .track = .{ .n_threads = 2 },
    });
    defer r_auto_pfanm.deinit();
    try std.testing.expectEqual(EnmKind.pfanm, r_auto_pfanm.ensemble.enm_kind);

    var r_auto_rtb = try runDyn(alloc, loaded.detectionView(), .{
        .ensemble = .{
            .enm_kind = .auto,
            .rtb_threshold = 20, // force auto -> rtb on medium.pdb
            .n_modes = 3,
            .rmsd = 1.5,
            .n_samples = 7,
            .device = .cpu,
        },
        .score = .{ .rank_mode = .allosteric, .allosteric_min_dist = 8.0, .max_allosteric_couplings = 20 },
        .track = .{ .n_threads = 2 },
    });
    defer r_auto_rtb.deinit();
    try std.testing.expectEqual(EnmKind.rtb, r_auto_rtb.ensemble.enm_kind);

    // 2. Verify monotonic ordering for hybrid and allosteric rank modes.
    for (1..r_auto_pfanm.tracks().len) |i| {
        try std.testing.expect(r_auto_pfanm.tracks()[i - 1].hybrid_score >= r_auto_pfanm.tracks()[i].hybrid_score);
    }
    for (1..r_auto_rtb.tracks().len) |i| {
        try std.testing.expect(r_auto_rtb.tracks()[i - 1].allosteric_score >= r_auto_rtb.tracks()[i].allosteric_score);
    }

    // 3. Verify all emitted allosteric_couplings satisfy distance >= 8.0 A, <= 20 entries, and descending coupling_mean.
    for (r_auto_pfanm.tracks()) |t| {
        try std.testing.expect(t.allosteric_couplings.len <= 20);
        try std.testing.expect(t.hybrid_score >= @max(0.0, t.score_apo));
        try std.testing.expect(t.allosteric_score >= 0.0);
        for (t.allosteric_couplings, 0..) |ac, ci| {
            try std.testing.expect(ac.distance >= 8.0);
            try std.testing.expect(ac.coupling_mean >= 0.0);
            try std.testing.expect(ac.coupling_max >= ac.coupling_mean - 1e-12);
            if (ci > 0) {
                try std.testing.expect(t.allosteric_couplings[ci - 1].coupling_mean >= ac.coupling_mean);
            }
        }
    }
}

test {
    _ = ensemble;
    _ = tracker;
    _ = cryptic;
}
