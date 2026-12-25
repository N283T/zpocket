//! Cryptic Pocket Scoring, Linear-Response Allosteric PRS Coupling (via `znma.prs`)
//! & Per-Residue Dynamic Profiling (`zpocket dyn`).
//!
//! Computes:
//! 1. Per Dynamic Pocket Track (`DynamicPocketTrack`):
//!    - Openness probabilities (`p_open`, `boltzmann_p_open` in `[0, 1]`)
//!    - Volume & score dynamics (`vol_apo`, `vol_max`, `vol_delta`, `vol_cv`,
//!      `score_apo`, `score_max`, `score_gain`, `drug_apo`, `drug_max`, `drug_gain`)
//!    - Noise-gated dimensionless `cryptic_score`:
//!      `0` when `score_max < min_score` or `boltzmann_p_open < min_boltz_open`;
//!      otherwise `boltzmann_p_open * max(0, score_max) * max(0, max(0, score_max) - max(0, score_apo)) * vol_gain_factor`
//!      where `vol_gain_factor = max(0, vol_max - vol_apo) / (vol_max + vol_ref)` in `[0, 1)`.
//!    - Composite track scores:
//!      - `hybrid_score = max(0, score_apo) + cryptic_score` (default `--rank hybrid`)
//!      - `allosteric_score = 0.8 * max(0, score_max) + 0.2 * (eff / max_track_eff)` (`--rank allosteric`)
//!    - Dominant NMA mode & collectivity, best opened frame index
//!    - Allosteric PRS metrics via `znma.prs`: `allosteric_effectiveness`,
//!      `allosteric_sensitivity`, `mechanical_compliance`, and distal (`>= 8.0 A`)
//!      symmetric LRT pocket-to-pocket `allosteric_couplings[]` (top 20).
//! 2. Per-Residue Dynamic Profile (`ResidueDynProfile`) with dual `label_*`/`auth_*` IDs:
//!    - `apo_pocket_score`, `dyn_max_score`, `p_open`, `cryptic_score`,
//!      `nma_msf`, `prs_effectiveness`, `prs_sensitivity` — directly evaluable on
//!      CryptoBench and PocketMiner residue-level ROC-AUC / PR-AUC / MCC!

const std = @import("std");
const Allocator = std.mem.Allocator;
const znma = @import("znma");
const candidate = @import("../model/candidate.zig");
const ensemble_mod = @import("ensemble.zig");
const tracker_mod = @import("tracker.zig");

/// Reference volume scale (A^3) in `vol_gain_factor = vol_delta / (vol_max + vol_ref)`.
/// Smoothly damps tiny < 20 A^3 noise artifacts while rewarding drug-sized >= 150 A^3 openings.
pub const default_vol_ref: f64 = 50.0;

pub const default_cryptic_min_score: f64 = 0.25;
pub const default_cryptic_min_boltz_open: f64 = 0.05;
pub const default_allosteric_min_dist: f64 = 8.0;
pub const default_max_allosteric_couplings: u32 = 20;

pub const PrsResult = znma.prs.PrsResult;

/// Primary ranking criterion for `DynamicPocketTrack` ordering (`--rank`).
pub const TrackRankMode = enum {
    /// Default: `hybrid_score = max(0, score_apo) + cryptic_score` (preserves constitutive
    /// orthosteric Top-1 while elevating genuine noise-gated cryptic openings).
    hybrid,
    /// Peak dynamic ligandability score `score_max` across ensemble frames.
    max,
    /// Noise-gated `cryptic_score` (highlights de novo cryptic openings first).
    cryptic,
    /// `allosteric_score = 0.8 * max(0, score_max) + 0.2 * norm_prs_effectiveness`
    /// (enriches distal allosteric / secondary sites).
    allosteric,

    pub fn name(self: TrackRankMode) []const u8 {
        return switch (self) {
            .hybrid => "hybrid",
            .max => "max",
            .cryptic => "cryptic",
            .allosteric => "allosteric",
        };
    }

    pub fn fromString(s: []const u8) ?TrackRankMode {
        if (std.ascii.eqlIgnoreCase(s, "hybrid")) return .hybrid;
        if (std.ascii.eqlIgnoreCase(s, "max") or std.ascii.eqlIgnoreCase(s, "score_max") or std.ascii.eqlIgnoreCase(s, "score-max")) return .max;
        if (std.ascii.eqlIgnoreCase(s, "cryptic")) return .cryptic;
        if (std.ascii.eqlIgnoreCase(s, "allosteric") or std.ascii.eqlIgnoreCase(s, "allostery")) return .allosteric;
        return null;
    }
};

/// Parameters controlling dynamic track scoring, noise gating, ranking, and distal PRS couplings.
pub const ScoreParams = struct {
    rank_mode: TrackRankMode = .hybrid,
    /// Minimum `score_max` required for non-zero `cryptic_score` (filters transient surface flickers).
    cryptic_min_score: f64 = default_cryptic_min_score,
    /// Minimum `boltzmann_p_open` required for non-zero `cryptic_score`.
    cryptic_min_boltz_open: f64 = default_cryptic_min_boltz_open,
    /// Volume gain denominator reference scale in A^3.
    vol_ref: f64 = default_vol_ref,
    /// Minimum centroid separation (A) for distal `allosteric_couplings[]` partners (default: 8.0 A).
    allosteric_min_dist: f64 = default_allosteric_min_dist,
    /// Maximum number of distal allosteric couplings emitted per track (default: 20).
    max_allosteric_couplings: u32 = default_max_allosteric_couplings,

    pub fn validate(self: ScoreParams) error{InvalidParams}!void {
        if (!std.math.isFinite(self.cryptic_min_score) or self.cryptic_min_score < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.cryptic_min_boltz_open) or self.cryptic_min_boltz_open < 0.0 or self.cryptic_min_boltz_open > 1.0) return error.InvalidParams;
        if (!std.math.isFinite(self.vol_ref) or self.vol_ref <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.allosteric_min_dist) or self.allosteric_min_dist < 0.0) return error.InvalidParams;
    }
};

/// Symmetric LRT allosteric coupling between two distinct distal dynamic pocket tracks.
pub const AllostericCoupling = struct {
    /// 1-based rank ID of the distal partner dynamic pocket track.
    partner_track_id: u32,
    /// Euclidean distance between track centroids in Angstroms (`>= allosteric_min_dist`).
    distance: f64,
    /// Symmetric mean raw LRT RMSD response `R(track_i, track_j) >= 0` (`znma.prs.sitePairCoupling`).
    coupling_mean: f64,
    /// Symmetric max raw LRT RMSD response `max_{a in i, b in j} R_{ab} >= 0`.
    coupling_max: f64,
    /// Symmetric mean row-normalized ProDy PRS coupling `0.5 * (A->B + B->A)`.
    normalized_coupling: f64 = 0.0,
};

/// Scored dynamic pocket track across an NMA conformational ensemble.
pub const DynamicPocketTrack = struct {
    /// 1-based canonical rank ID after sorting according to `ScoreParams.rank_mode`.
    id: u32 = 0,
    /// Unweighted fraction of ensemble frames containing this pocket (`in [0, 1]`).
    p_open: f64 = 0.0,
    /// Boltzmann-weighted fraction of ensemble frames containing this pocket (`in [0, 1]`).
    boltzmann_p_open: f64 = 0.0,
    /// Number of frames where this pocket was detected.
    n_open_frames: u32 = 0,
    /// True if the pocket was present in static apo frame 0.
    present_in_apo: bool = false,

    /// Pocket volume in static apo frame 0 (`0.0` if closed/absent in apo).
    vol_apo: f64 = 0.0,
    /// Maximum pocket volume across ensemble frames.
    vol_max: f64 = 0.0,
    /// Mean pocket volume across frames where pocket is open.
    vol_mean: f64 = 0.0,
    /// Volume opening gain `max(0, vol_max - vol_apo)`.
    vol_delta: f64 = 0.0,
    /// Coefficient of variation `std(vol) / mean(vol)` across open frames.
    vol_cv: f64 = 0.0,

    /// Pocket score in static apo frame 0 (`0.0` if absent).
    score_apo: f64 = 0.0,
    /// Maximum pocket score across ensemble frames.
    score_max: f64 = 0.0,
    /// Positive score gain `max(0, max(0, score_max) - max(0, score_apo))`.
    score_gain: f64 = 0.0,

    /// Druggability score in static apo frame 0 (`0.0` if absent).
    drug_apo: f64 = 0.0,
    /// Maximum druggability score across ensemble frames.
    drug_max: f64 = 0.0,
    /// Positive druggability gain `max(0, drug_max - drug_apo)`.
    drug_gain: f64 = 0.0,

    /// Noise-gated dimensionless crypticity index (`>= 0`, `0` on static or sub-threshold flickers).
    cryptic_score: f64 = 0.0,
    /// Hybrid ranking score `max(0, score_apo) + cryptic_score`.
    hybrid_score: f64 = 0.0,
    /// Allosteric ranking score `0.8 * max(0, score_max) + 0.2 * (eff / max_track_eff)`.
    allosteric_score: f64 = 0.0,

    /// Frame index achieving `score_max` (lowest index breaks ties).
    best_frame_idx: u32 = 0,
    /// Pocket index inside `frame_results[best_frame_idx].pockets`.
    best_pocket_idx: u32 = 0,
    /// Dominant 0-based NMA mode driving `best_frame_idx` (`null` if best frame is apo frame 0).
    dominant_mode: ?u32 = null,
    /// Bruschweiler collectivity `kappa` of `dominant_mode` (`0.0` if apo).
    dominant_mode_collectivity: f64 = 0.0,

    /// Centroid in the best-scoring frame (Angstroms).
    centroid: [3]f64 = .{ 0, 0, 0 },
    /// Axis-aligned bounding box in the best-scoring frame (Angstroms).
    aabb_min: [3]f64 = .{ 0, 0, 0 },
    aabb_max: [3]f64 = .{ 0, 0, 0 },

    /// Mean PRS allosteric effectiveness across lining residues (`znma.prs.siteEffectiveness`).
    allosteric_effectiveness: f64 = 0.0,
    /// Mean PRS allosteric sensitivity across lining residues (`znma.prs.siteSensitivity`).
    allosteric_sensitivity: f64 = 0.0,
    /// Mean mechanical compliance `tr(C_ii)` across lining residues (`znma.prs.siteCompliance`).
    mechanical_compliance: f64 = 0.0,
    /// Top symmetric LRT couplings to distal (`>= allosteric_min_dist`) tracks on the same protein.
    allosteric_couplings: []AllostericCoupling = &.{},

    /// Unique dual-numbered lining residues in the best-scoring frame.
    lining_residues: []candidate.ResidueRef = &.{},
    /// Unique coarse-grained residue indices (`0..n_res-1`) lining the best-scoring frame.
    lining_res_indices: []usize = &.{},

    pub fn deinit(self: *DynamicPocketTrack, allocator: Allocator) void {
        if (self.allosteric_couplings.len > 0) allocator.free(self.allosteric_couplings);
        if (self.lining_residues.len > 0) allocator.free(self.lining_residues);
        if (self.lining_res_indices.len > 0) allocator.free(self.lining_res_indices);
        self.* = undefined;
    }
};

/// Per-residue dynamic pocket, NMA flexibility, and PRS allosteric profile.
/// Directly evaluable against CryptoBench & PocketMiner residue ground truth.
pub const ResidueDynProfile = struct {
    residue: candidate.ResidueRef,
    apo_pocket_score: f64 = 0.0,
    dyn_max_score: f64 = 0.0,
    p_open: f64 = 0.0,
    cryptic_score: f64 = 0.0,
    nma_msf: f64 = 0.0,
    prs_effectiveness: f64 = 0.0,
    prs_sensitivity: f64 = 0.0,
};

/// Pure ungated dimensionless crypticity score formula (formalized in `ZpocketProofs.DynPocket`).
pub fn computeCrypticScore(
    boltzmann_p_open: f64,
    score_apo: f64,
    score_max: f64,
    vol_apo: f64,
    vol_max: f64,
    vol_ref: f64,
) f64 {
    const p = std.math.clamp(boltzmann_p_open, 0.0, 1.0);
    const s_max = @max(0.0, score_max);
    const s_apo = @max(0.0, score_apo);
    const s_gain = @max(0.0, s_max - s_apo);
    const v_max = @max(0.0, vol_max);
    const v_apo = @max(0.0, vol_apo);
    const v_delta = @max(0.0, v_max - v_apo);
    const denom = v_max + @max(vol_ref, 1e-12);
    const vol_gain_factor = if (denom > 0.0) v_delta / denom else 0.0;
    return p * s_max * s_gain * vol_gain_factor;
}

/// Noise-gated dimensionless crypticity score (formalized in `ZpocketProofs.DynPocket.gatedCrypticScore`).
/// Returns `0.0` for transient low-score surface flickers (`score_max < min_score`
/// or `boltzmann_p_open < min_boltz_open`).
pub fn computeGatedCrypticScore(
    boltzmann_p_open: f64,
    score_apo: f64,
    score_max: f64,
    vol_apo: f64,
    vol_max: f64,
    vol_ref: f64,
    min_score: f64,
    min_boltz_open: f64,
) f64 {
    const p = std.math.clamp(boltzmann_p_open, 0.0, 1.0);
    if (score_max < min_score or p < min_boltz_open) return 0.0;
    return computeCrypticScore(p, score_apo, score_max, vol_apo, vol_max, vol_ref);
}

/// Complete scored output of `zpocket dyn`.
pub const ScoredDynResult = struct {
    allocator: Allocator,
    rank_mode: TrackRankMode,
    prs: PrsResult,
    tracks: []DynamicPocketTrack,
    residues: []ResidueDynProfile,

    pub fn deinit(self: *ScoredDynResult) void {
        self.prs.deinit();
        for (self.tracks) |*t| t.deinit(self.allocator);
        self.allocator.free(self.tracks);
        self.allocator.free(self.residues);
        self.* = undefined;
    }
};

fn centroidDist(a: [3]f64, b: [3]f64) f64 {
    const dx = a[0] - b[0];
    const dy = a[1] - b[1];
    const dz = a[2] - b[2];
    return @sqrt(dx * dx + dy * dy + dz * dz);
}

/// Score all tracked dynamic pockets, compute distal symmetric allosteric PRS
/// couplings via `znma.prs`, rank tracks according to `score_params.rank_mode`,
/// and compute per-residue dynamic/cryptic profiles.
pub fn scoreDynamicTracks(
    allocator: Allocator,
    ensemble: *const ensemble_mod.Ensemble,
    tracking: *const tracker_mod.TrackingResult,
    score_params: ScoreParams,
    n_threads: u32,
) (Allocator.Error || znma.prs.Error || error{InvalidParams})!ScoredDynResult {
    try score_params.validate();

    var prs = try znma.prs.calcPrs(allocator, &ensemble.nma, .{
        .n_modes = 0,
        .normalization = .row_prody,
        .n_threads = n_threads,
    });
    errdefer prs.deinit();

    const n_frames = ensemble.frames.len;
    const n_res = ensemble.res_map.residueCount();
    const inv_f = if (n_frames > 0) 1.0 / @as(f64, @floatFromInt(n_frames)) else 0.0;
    const inv_z = if (ensemble.partition_z > 0.0) 1.0 / ensemble.partition_z else 0.0;

    // Build fast lookup from residue key -> coarse-grained residue index 0..n_res-1.
    const ResKey = struct { auth_chain: [8]u8, auth_seq: i32, ins_code: u8 };
    var res_lookup: std.AutoHashMapUnmanaged(ResKey, usize) = .empty;
    defer res_lookup.deinit(allocator);
    try res_lookup.ensureTotalCapacity(allocator, @intCast(n_res));
    for (ensemble.res_map.residues, 0..) |rr, r| {
        res_lookup.putAssumeCapacity(.{
            .auth_chain = rr.auth_asym_id.data,
            .auth_seq = rr.auth_seq_id,
            .ins_code = rr.ins_code,
        }, r);
    }

    const n_tracks = tracking.tracks.len;
    const tracks = try allocator.alloc(DynamicPocketTrack, n_tracks);
    var built_tracks: usize = 0;
    errdefer {
        for (tracks[0..built_tracks]) |*t| t.deinit(allocator);
        allocator.free(tracks);
    }

    var max_track_eff: f64 = 0.0;

    for (tracking.tracks, 0..) |raw_t, ti| {
        var present_in_apo = false;
        var vol_apo: f64 = 0.0;
        var vol_max: f64 = 0.0;
        var vol_sum: f64 = 0.0;
        var score_apo: f64 = 0.0;
        var score_max: f64 = -std.math.inf(f64);
        var drug_apo: f64 = 0.0;
        var drug_max: f64 = 0.0;
        var boltz_sum: f64 = 0.0;
        var best_frame: u32 = raw_t.anchor_frame;
        var best_pocket: u32 = raw_t.anchor_pocket;

        for (raw_t.observations) |ob| {
            const w = ensemble.frames[ob.frame_idx].boltzmann_weight;
            boltz_sum += w;
            vol_sum += ob.volume;
            if (ob.volume > vol_max) vol_max = ob.volume;
            if (ob.drug_score > drug_max) drug_max = ob.drug_score;
            if (ob.frame_idx == 0) {
                present_in_apo = true;
                vol_apo = ob.volume;
                score_apo = ob.score;
                drug_apo = ob.drug_score;
            }
            if (ob.score > score_max or (ob.score == score_max and ob.frame_idx < best_frame)) {
                score_max = ob.score;
                best_frame = ob.frame_idx;
                best_pocket = ob.pocket_idx;
            }
        }
        if (!std.math.isFinite(score_max)) score_max = 0.0;

        const n_open = raw_t.observations.len;
        const vol_mean = if (n_open > 0) vol_sum / @as(f64, @floatFromInt(n_open)) else 0.0;
        var vol_var: f64 = 0.0;
        if (n_open > 1 and vol_mean > 0.0) {
            for (raw_t.observations) |ob| {
                const dv = ob.volume - vol_mean;
                vol_var += dv * dv;
            }
            vol_var /= @as(f64, @floatFromInt(n_open));
        }
        const vol_cv = if (vol_mean > 1e-12) @sqrt(vol_var) / vol_mean else 0.0;
        const vol_delta = @max(0.0, vol_max - vol_apo);
        const score_gain = @max(0.0, @max(0.0, score_max) - @max(0.0, score_apo));
        const drug_gain = @max(0.0, drug_max - drug_apo);

        const p_open = std.math.clamp(@as(f64, @floatFromInt(n_open)) * inv_f, 0.0, 1.0);
        const boltz_p_open = std.math.clamp(boltz_sum * inv_z, 0.0, 1.0);
        const c_score = computeGatedCrypticScore(
            boltz_p_open,
            score_apo,
            score_max,
            vol_apo,
            vol_max,
            score_params.vol_ref,
            score_params.cryptic_min_score,
            score_params.cryptic_min_boltz_open,
        );
        const h_score = @max(0.0, score_apo) + c_score;

        const best_pk = tracking.frame_results[best_frame].pockets[best_pocket];
        const dom_mode = ensemble.frames[best_frame].primary_mode;
        const dom_kappa = if (dom_mode) |m|
            if (m < ensemble.collectivities.len) ensemble.collectivities[m] else 0.0
        else
            0.0;

        const lining_copy = try allocator.dupe(candidate.ResidueRef, best_pk.lining_residues);
        errdefer allocator.free(lining_copy);

        var res_idx_list: std.ArrayList(usize) = .empty;
        errdefer res_idx_list.deinit(allocator);
        for (best_pk.lining_residues) |lr| {
            if (res_lookup.get(.{
                .auth_chain = lr.auth_asym_id.data,
                .auth_seq = lr.auth_seq_id,
                .ins_code = lr.ins_code,
            })) |r_idx| {
                try res_idx_list.append(allocator, r_idx);
            }
        }
        const lining_res_indices = try res_idx_list.toOwnedSlice(allocator);
        errdefer allocator.free(lining_res_indices);

        // Compute mean PRS effectiveness, sensitivity, and mechanical compliance via `znma.prs`.
        const eff = if (lining_res_indices.len > 0)
            try znma.prs.siteEffectiveness(&prs, lining_res_indices)
        else
            0.0;
        const sens = if (lining_res_indices.len > 0)
            try znma.prs.siteSensitivity(&prs, lining_res_indices)
        else
            0.0;
        const comp = if (lining_res_indices.len > 0)
            try znma.prs.siteCompliance(&ensemble.nma, lining_res_indices, 0)
        else
            0.0;

        if (eff > max_track_eff) max_track_eff = eff;

        tracks[ti] = .{
            .id = 0,
            .p_open = p_open,
            .boltzmann_p_open = boltz_p_open,
            .n_open_frames = @intCast(n_open),
            .present_in_apo = present_in_apo,
            .vol_apo = vol_apo,
            .vol_max = vol_max,
            .vol_mean = vol_mean,
            .vol_delta = vol_delta,
            .vol_cv = vol_cv,
            .score_apo = score_apo,
            .score_max = score_max,
            .score_gain = score_gain,
            .drug_apo = drug_apo,
            .drug_max = drug_max,
            .drug_gain = drug_gain,
            .cryptic_score = c_score,
            .hybrid_score = h_score,
            .allosteric_score = 0.0,
            .best_frame_idx = best_frame,
            .best_pocket_idx = best_pocket,
            .dominant_mode = dom_mode,
            .dominant_mode_collectivity = dom_kappa,
            .centroid = best_pk.centroid,
            .aabb_min = best_pk.aabb_min,
            .aabb_max = best_pk.aabb_max,
            .allosteric_effectiveness = eff,
            .allosteric_sensitivity = sens,
            .mechanical_compliance = comp,
            .lining_residues = lining_copy,
            .lining_res_indices = lining_res_indices,
        };
        built_tracks += 1;
    }

    // Compute within-protein normalized allosteric_score = 0.8 * max(0, score_max) + 0.2 * (eff / max_track_eff).
    const inv_max_eff = if (max_track_eff > 1e-15) 1.0 / max_track_eff else 0.0;
    for (tracks) |*t| {
        const norm_eff = std.math.clamp(t.allosteric_effectiveness * inv_max_eff, 0.0, 1.0);
        t.allosteric_score = 0.8 * @max(0.0, t.score_max) + 0.2 * norm_eff;
    }

    // Canonical ranking according to `score_params.rank_mode`.
    const SortCtx = struct {
        mode: TrackRankMode,

        fn primaryKey(self: @This(), t: DynamicPocketTrack) f64 {
            return switch (self.mode) {
                .hybrid => t.hybrid_score,
                .max => t.score_max,
                .cryptic => t.cryptic_score,
                .allosteric => t.allosteric_score,
            };
        }

        fn lessThan(self: @This(), a: DynamicPocketTrack, b: DynamicPocketTrack) bool {
            const ka = self.primaryKey(a);
            const kb = self.primaryKey(b);
            if (ka != kb) return ka > kb;
            if (a.score_max != b.score_max) return a.score_max > b.score_max;
            if (a.cryptic_score != b.cryptic_score) return a.cryptic_score > b.cryptic_score;
            if (a.boltzmann_p_open != b.boltzmann_p_open) return a.boltzmann_p_open > b.boltzmann_p_open;
            if (a.vol_max != b.vol_max) return a.vol_max > b.vol_max;
            if (a.best_frame_idx != b.best_frame_idx) return a.best_frame_idx < b.best_frame_idx;
            return a.best_pocket_idx < b.best_pocket_idx;
        }
    };
    std.sort.block(DynamicPocketTrack, tracks, SortCtx{ .mode = score_params.rank_mode }, SortCtx.lessThan);

    for (tracks, 0..) |*t, idx| {
        t.id = @intCast(idx + 1);
    }

    // Compute distal (>= allosteric_min_dist) symmetric LRT allosteric couplings via `znma.prs.sitePairCoupling`.
    const max_couplings: usize = @intCast(score_params.max_allosteric_couplings);
    if (n_tracks > 1 and max_couplings > 0) {
        for (0..n_tracks) |i| {
            var c_list: std.ArrayList(AllostericCoupling) = .empty;
            defer c_list.deinit(allocator);
            const li = tracks[i].lining_res_indices;
            if (li.len > 0) {
                for (0..n_tracks) |j| {
                    if (i == j) continue;
                    const lj = tracks[j].lining_res_indices;
                    if (lj.len == 0) continue;
                    const dist = centroidDist(tracks[i].centroid, tracks[j].centroid);
                    if (dist < score_params.allosteric_min_dist) continue;
                    const pair = try znma.prs.sitePairCoupling(&prs, li, lj);
                    try c_list.append(allocator, .{
                        .partner_track_id = tracks[j].id,
                        .distance = dist,
                        .coupling_mean = pair.mean_response,
                        .coupling_max = pair.max_response,
                        .normalized_coupling = pair.mean_normalized,
                    });
                }
                std.sort.block(AllostericCoupling, c_list.items, {}, struct {
                    fn lessThan(_: void, a: AllostericCoupling, b: AllostericCoupling) bool {
                        if (a.coupling_mean != b.coupling_mean) return a.coupling_mean > b.coupling_mean;
                        if (a.coupling_max != b.coupling_max) return a.coupling_max > b.coupling_max;
                        return a.partner_track_id < b.partner_track_id;
                    }
                }.lessThan);
                const keep = @min(c_list.items.len, max_couplings);
                tracks[i].allosteric_couplings = try allocator.dupe(AllostericCoupling, c_list.items[0..keep]);
            }
        }
    }

    // Compute per-residue dynamic profiles for all receptor residues 0..n_res-1.
    const residues = try allocator.alloc(ResidueDynProfile, n_res);
    errdefer allocator.free(residues);
    for (0..n_res) |r| {
        residues[r] = .{
            .residue = ensemble.res_map.residues[r],
            .nma_msf = ensemble.msf[r],
            .prs_effectiveness = prs.effectiveness[r],
            .prs_sensitivity = prs.sensitivity[r],
        };
    }

    const res_seen_in_frame = try allocator.alloc(bool, n_res);
    defer allocator.free(res_seen_in_frame);
    const res_boltz_open = try allocator.alloc(f64, n_res);
    defer allocator.free(res_boltz_open);
    @memset(res_boltz_open, 0.0);

    for (tracking.frame_results, 0..) |res, fi| {
        @memset(res_seen_in_frame, false);
        const w = ensemble.frames[fi].boltzmann_weight;
        for (res.pockets) |pk| {
            const sc = if (std.math.isFinite(pk.score) and pk.score > 0.0) pk.score else 0.0;
            for (pk.lining_residues) |lr| {
                const r_idx = res_lookup.get(.{
                    .auth_chain = lr.auth_asym_id.data,
                    .auth_seq = lr.auth_seq_id,
                    .ins_code = lr.ins_code,
                }) orelse continue;
                if (!res_seen_in_frame[r_idx]) {
                    res_seen_in_frame[r_idx] = true;
                    res_boltz_open[r_idx] += w;
                }
                if (fi == 0 and sc > residues[r_idx].apo_pocket_score) {
                    residues[r_idx].apo_pocket_score = sc;
                }
                if (sc > residues[r_idx].dyn_max_score) {
                    residues[r_idx].dyn_max_score = sc;
                }
            }
        }
    }

    // Combine residue-level dynamic score gain with max covering track cryptic_score.
    const res_track_cryptic = try allocator.alloc(f64, n_res);
    defer allocator.free(res_track_cryptic);
    @memset(res_track_cryptic, 0.0);
    for (tracks) |t| {
        for (t.lining_res_indices) |ri| {
            if (t.cryptic_score > res_track_cryptic[ri]) {
                res_track_cryptic[ri] = t.cryptic_score;
            }
        }
    }

    for (0..n_res) |r| {
        const p_open = std.math.clamp(res_boltz_open[r] * inv_z, 0.0, 1.0);
        residues[r].p_open = p_open;
        const s_max = @max(0.0, residues[r].dyn_max_score);
        const s_apo = @max(0.0, residues[r].apo_pocket_score);
        const s_gain = @max(0.0, s_max - s_apo);
        const local_cryptic = if (s_max >= score_params.cryptic_min_score and p_open >= score_params.cryptic_min_boltz_open)
            p_open * s_max * s_gain
        else
            0.0;
        residues[r].cryptic_score = @max(res_track_cryptic[r], local_cryptic);
    }

    return .{
        .allocator = allocator,
        .rank_mode = score_params.rank_mode,
        .prs = prs,
        .tracks = tracks,
        .residues = residues,
    };
}

// ===== Tests =====

test "cryptic: score and noise-gate invariants (non-negative, zero on static/flickers, bounded)" {
    try std.testing.expectEqual(@as(f64, 0.0), computeCrypticScore(1.0, 0.8, 0.8, 300.0, 300.0, 50.0));
    try std.testing.expectEqual(@as(f64, 0.0), computeCrypticScore(1.0, 0.8, 0.9, 300.0, 300.0, 50.0));
    try std.testing.expectEqual(@as(f64, 0.0), computeCrypticScore(1.0, 0.8, 0.7, 100.0, 300.0, 50.0));
    const c = computeCrypticScore(0.5, 0.0, 0.8, 0.0, 200.0, 50.0);
    try std.testing.expect(c > 0.0 and c <= 1.0);
    try std.testing.expectApproxEqAbs(@as(f64, 0.256), c, 1e-12);

    // Noise gate: sub-threshold score_max (< 0.25) or boltzmann_p_open (< 0.05) yields 0.0.
    try std.testing.expectEqual(@as(f64, 0.0), computeGatedCrypticScore(0.5, 0.0, 0.24, 0.0, 200.0, 50.0, 0.25, 0.05));
    try std.testing.expectEqual(@as(f64, 0.0), computeGatedCrypticScore(0.04, 0.0, 0.80, 0.0, 200.0, 50.0, 0.25, 0.05));
    // Above threshold matches exact formula.
    try std.testing.expectApproxEqAbs(
        @as(f64, 0.256),
        computeGatedCrypticScore(0.5, 0.0, 0.8, 0.0, 200.0, 50.0, 0.25, 0.05),
        1e-12,
    );
}
