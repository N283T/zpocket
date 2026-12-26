//! `zpocket sasrank`: Clean-Room, Pure-Zig P2Rank-Inspired Segmentation-Free
//! SAS-Point + Flat-Array GBDT (+ Optional Verified Physics) Pocket & Cryptic-Site Engine.
//!
//! Public sub-modules:
//!   - `surface.zig`  : Deterministic parallel Fibonacci-sphere SAS point generator
//!   - `features.zig` : Exact 40-feature (34 static + 6 physics) local descriptor extractor + binary/JSONL exporter
//!   - `gbdt.zig`     : Zero-dependency pure-Zig flat-array GBDT engine + runtime JSON loader
//!   - `cluster.zig`  : P2Rank-style single-linkage clustering, PocketCandidate aggregation & residue profiles
//!   - `models.zig`   : Embedded pure-Zig GBDT weights (`ligand`, `cryptic-static`, `cryptic-physics`)

const std = @import("std");
const math = std.math;
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const thread = commons.thread;
const znma = @import("znma");
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const desc_mod = @import("../model/descriptors.zig");
const sasa = @import("../geom/pocket_sasa.zig");
const calibrated = @import("../score/calibrated.zig");
const ensemble_mod = @import("../dyn/ensemble.zig");

pub const surface = @import("surface.zig");
pub const features = @import("features.zig");
pub const gbdt = @import("gbdt.zig");
pub const cluster = @import("cluster.zig");
pub const models = @import("models.zig");

pub const SasPoint = surface.SasPoint;
pub const SasSurface = surface.SasSurface;
pub const FeatureMatrix = features.FeatureMatrix;
pub const ClusterStats = cluster.ClusterStats;
pub const ResidueSasRankProfile = cluster.ResidueSasRankProfile;
pub const Profile = models.Profile;
pub const FEATURE_NAMES = features.FEATURE_NAMES;
pub const N_FEATURES = features.N_FEATURES;

/// Complete configuration for `runSasRank`.
pub const RunParams = struct {
    profile: Profile = .ligand,
    /// Enable the 6 optional verified physics channels (`znma` mechanics/PRS/MSF + Top8000 rotamer gate).
    /// When false, physics channels are strictly 0.0 (static P2Rank-equivalent mode).
    enable_physics: bool = false,
    /// Optional runtime GBDT model override (from `--model <path.json>`). When null, uses embedded `models.selectEmbedded`.
    external_model: ?gbdt.Model = null,
    /// Solvent probe radius for SAS point generation (default: 1.4 A).
    probe_radius: f64 = 1.4,
    /// Fibonacci sphere points sampled per heavy atom (default: 24).
    points_per_atom: u32 = 24,
    /// Optional point probability threshold override (`null` uses model's `default_point_threshold`, typically `0.35`).
    point_threshold: ?f64 = null,
    /// Single-linkage clustering distance in Angstroms (default: 3.0 A).
    cluster_distance: f64 = 3.0,
    /// Minimum positive SAS points per emitted pocket cluster (default: 3).
    min_cluster_points: u32 = 3,
    /// Lining atom distance cutoff around cluster SAS points (default: 4.0 A).
    lining_distance: f64 = 4.0,
    /// Compute full unified `PocketDescriptors` & NRDLD `zdrug` `drug_score` on each ranked pocket.
    compute_descriptors: bool = true,
    /// Retain `surface` and `feature_matrix` in `SasRankResult` (needed for `--dump-features`).
    keep_features: bool = false,
    /// ENM model when `enable_physics` is true (`auto|pfanm|anm|rtb`).
    enm_kind: ensemble_mod.EnmKind = .auto,
    /// Compute device for `znma` when `enable_physics` is true.
    device: znma.enm.DeviceKind = .auto,
    /// Worker thread count (1 = sequential).
    n_threads: u32 = 1,

    pub fn resolvedModel(self: RunParams) gbdt.Model {
        return self.external_model orelse models.selectEmbedded(self.profile, self.enable_physics);
    }

    pub fn resolvedPointThreshold(self: RunParams) f64 {
        return self.point_threshold orelse self.resolvedModel().default_point_threshold;
    }

    pub fn validate(self: RunParams) !void {
        try (surface.SurfaceParams{
            .probe_radius = self.probe_radius,
            .points_per_atom = self.points_per_atom,
            .n_threads = self.n_threads,
        }).validate();
        try (cluster.ClusterParams{
            .point_threshold = self.resolvedPointThreshold(),
            .cluster_distance = self.cluster_distance,
            .min_cluster_points = self.min_cluster_points,
            .lining_distance = self.lining_distance,
        }).validate();
        try self.resolvedModel().validate();
    }
};

/// Owned result of a full `zpocket sasrank` run.
pub const SasRankResult = struct {
    allocator: Allocator,
    profile: Profile,
    model_name: []u8,
    physics_enabled: bool,
    point_threshold: f64,
    n_sas_points: usize,
    n_positive_points: usize,
    /// Ranked pockets (descending P2Rank `sum_p2` score) with standard `PocketCandidate` layout.
    pockets: []candidate.PocketCandidate,
    /// Parallel SASRank probability stats for each pocket in `pockets`.
    cluster_stats: []ClusterStats,
    /// Per-residue SASRank binding-site profile for every receptor residue.
    residues: []ResidueSasRankProfile,
    /// Per-point probabilities (length `n_sas_points`).
    point_probs: []f64,
    /// Optional retained SAS surface + features + residue map (when `keep_features == true`).
    retained_surface: ?SasSurface = null,
    retained_features: ?FeatureMatrix = null,
    retained_res_map: ?ensemble_mod.ResidueMap = null,

    /// Borrow a lightweight `DetectionResult` view over `pockets` for existing `io` exporters
    /// (mmCIF, BCIF, table, adapters). Caller must NOT call `.deinit()` on the returned view.
    pub fn asDetectionResult(self: *const SasRankResult) candidate.DetectionResult {
        return .{
            .allocator = self.allocator,
            .detector = .sasrank,
            .scorer = .sasrank,
            .pockets = self.pockets,
        };
    }

    pub fn deinit(self: *SasRankResult) void {
        for (self.pockets) |*p| p.deinit(self.allocator);
        if (self.pockets.len > 0) self.allocator.free(self.pockets);
        if (self.cluster_stats.len > 0) self.allocator.free(self.cluster_stats);
        if (self.residues.len > 0) self.allocator.free(self.residues);
        if (self.point_probs.len > 0) self.allocator.free(self.point_probs);
        if (self.model_name.len > 0) self.allocator.free(self.model_name);
        if (self.retained_surface) |*s| s.deinit();
        if (self.retained_features) |*f| f.deinit();
        if (self.retained_res_map) |*rm| rm.deinit();
        self.* = undefined;
    }
};

/// Run the full `zpocket sasrank` pipeline:
///   StructureView -> SAS points -> 40 features -> GBDT inference -> P2Rank clustering
///   -> unified descriptors + NRDLD zdrug + per-residue profiles.
pub fn runSasRank(
    allocator: Allocator,
    atoms: sv.StructureView,
    sasa_atoms: sv.StructureView,
    params: RunParams,
) !SasRankResult {
    atoms.validate();
    sasa_atoms.validate();
    try params.validate();

    const mdl = params.resolvedModel();
    const thresh = params.resolvedPointThreshold();

    var res_map = try ensemble_mod.extractResidueMap(allocator, atoms);
    errdefer res_map.deinit();

    var surf = try surface.generateSurface(allocator, atoms, &res_map, .{
        .probe_radius = params.probe_radius,
        .points_per_atom = params.points_per_atom,
        .n_threads = params.n_threads,
    });
    errdefer surf.deinit();

    var feats = try features.extractFeatures(allocator, atoms, &res_map, &surf, .{
        .enable_physics = params.enable_physics,
        .enm_kind = params.enm_kind,
        .device = params.device,
        .n_threads = params.n_threads,
    });
    errdefer feats.deinit();

    // Parallel deterministic GBDT inference across all SAS points.
    const n_pts = surf.points.len;
    const probs = try allocator.alloc(f64, n_pts);
    errdefer allocator.free(probs);

    if (n_pts > 0) {
        const EvalCtx = struct {
            mdl: gbdt.Model,
            feats: *const FeatureMatrix,
            probs: []f64,

            fn run(c: @This(), start: usize, end: usize) void {
                for (start..end) |pi| {
                    c.probs[pi] = gbdt.predictProbability(c.mdl, c.feats.row(pi));
                }
            }
        };

        try thread.parallelForRange(allocator, n_pts, .{
            .n_threads = params.n_threads,
            .min_items_per_thread = 64,
        }, EvalCtx{
            .mdl = mdl,
            .feats = &feats,
            .probs = probs,
        }, EvalCtx.run);
    }

    // P2Rank-style clustering & PocketCandidate aggregation.
    const cl_out = try cluster.clusterSasPoints(allocator, atoms, &surf, probs, .{
        .point_threshold = thresh,
        .cluster_distance = params.cluster_distance,
        .min_cluster_points = params.min_cluster_points,
        .lining_distance = params.lining_distance,
    });
    const pockets = cl_out.candidates;
    const stats = cl_out.stats;
    errdefer {
        for (pockets) |*p| p.deinit(allocator);
        if (pockets.len > 0) allocator.free(pockets);
        if (stats.len > 0) allocator.free(stats);
    }

    // Compute unified PocketDescriptors + NRDLD zdrug druggability on ranked pockets.
    if (params.compute_descriptors and pockets.len > 0) {
        try populateDescriptorsAndDruggability(allocator, atoms, sasa_atoms, pockets, &surf, params.n_threads);
    }

    // Per-residue profiles for CryptoBench / PocketMiner evaluation.
    const residues = try cluster.computeResidueProfiles(allocator, &res_map, &surf, probs);
    errdefer allocator.free(residues);

    const model_name = try allocator.dupe(u8, mdl.name);
    errdefer allocator.free(model_name);

    const phys_enabled = feats.physics_enabled;
    var retained_surface: ?SasSurface = null;
    var retained_features: ?FeatureMatrix = null;
    var retained_res_map: ?ensemble_mod.ResidueMap = null;

    if (params.keep_features) {
        retained_surface = surf;
        retained_features = feats;
        retained_res_map = res_map;
    } else {
        surf.deinit();
        feats.deinit();
        res_map.deinit();
    }

    return .{
        .allocator = allocator,
        .profile = params.profile,
        .model_name = model_name,
        .physics_enabled = phys_enabled,
        .point_threshold = thresh,
        .n_sas_points = n_pts,
        .n_positive_points = cl_out.n_positive_points,
        .pockets = pockets,
        .cluster_stats = stats,
        .residues = residues,
        .point_probs = probs,
        .retained_surface = retained_surface,
        .retained_features = retained_features,
        .retained_res_map = retained_res_map,
    };
}

/// Populate unified `PocketDescriptors` and NRDLD `zdrug` `drug_score` on SASRank pockets
/// while preserving their exact P2Rank `sum(p_i^2)` primary `score`.
fn populateDescriptorsAndDruggability(
    allocator: Allocator,
    atoms: sv.StructureView,
    sasa_atoms: sv.StructureView,
    pockets: []candidate.PocketCandidate,
    surf: *const SasSurface,
    n_threads: u32,
) !void {
    var sasa_grid = try sasa.buildGridWithReach(allocator, sasa_atoms, 8.0);
    defer if (sasa_grid) |*g| g.deinit(allocator);

    const self_idx = try sasa.selfIndex(allocator, atoms, sasa_atoms);
    defer allocator.free(self_idx);

    var ray_grid = try sasa.buildGridWithReach(allocator, atoms, desc_mod.enclosure_grid_reach);
    defer if (ray_grid) |*rg| rg.deinit(allocator);

    const sasa_struct: sasa.Structure = .{
        .atoms = atoms,
        .sasa_atoms = sasa_atoms,
        .sasa_grid = if (sasa_grid) |*g| g else null,
        .self_index = self_idx,
    };
    const protein_sasa = try sasa.calcProteinSasa(allocator, sasa_struct, n_threads);
    const n_protein_res = try sasa.countUniqueResidues(allocator, atoms);

    var sas_grid_opt: ?commons.spatial.AutoGrid = null;
    defer if (sas_grid_opt) |*g| g.deinit(allocator);
    if (surf.points.len >= 6) {
        const sc = try allocator.alloc([3]f64, surf.points.len);
        defer allocator.free(sc);
        for (surf.points, sc) |pt, *dst| dst.* = pt.pos();
        sas_grid_opt = try commons.spatial.AutoGrid.init(allocator, sc, 4.6);
    }

    const pipe_params: params_mod.PipelineParams = .{
        .detector = .sasrank,
        .scorer = .sasrank,
        .n_threads = n_threads,
    };
    const desc_ctx: desc_mod.Context = .{
        .structure = sasa_struct,
        .params = pipe_params,
        .ray_grid = if (ray_grid) |*rg| rg else null,
        .protein_sasa = protein_sasa,
        .n_protein_res = n_protein_res,
        .sas_surface = surf,
        .sas_grid = if (sas_grid_opt) |*sg| sg else null,
    };

    const kept = try allocator.alloc(u32, pockets.len);
    defer allocator.free(kept);
    for (pockets, 0..) |*p, i| {
        p.descriptors = try desc_mod.calculateBasic(allocator, desc_ctx, p.*, &.{}, null);
        kept[i] = @intCast(i);
    }

    const atom_sasa = try allocator.alloc(candidate.AtomSasa, atoms.atomCount());
    defer allocator.free(atom_sasa);
    @memset(atom_sasa, .{});

    try desc_mod.addExpensiveParallel(
        allocator,
        desc_ctx,
        pockets,
        kept,
        &.{},
        atom_sasa,
        n_threads,
        null,
    );

    // Assign NRDLD zdrug druggability probability while preserving `p.score = sum(p_i^2)`.
    const zdrug_mdl = calibrated.zdrugModelForDetector(.sasrank);
    for (pockets) |*p| {
        const feats_17 = calibrated.extractFeatures(p.*);
        p.drug_score = zdrug_mdl.probability(feats_17);
    }
}

/// Entry point used by `detectors/detector.zig` for `zpocket detect --method sasrank`.
pub fn detectCandidates(
    allocator: Allocator,
    atoms: sv.StructureView,
    params: params_mod.SasRankParams,
    n_threads: u32,
) ![]candidate.PocketCandidate {
    const profile: Profile = switch (params.profile) {
        .ligand => .ligand,
        .cryptic => .cryptic,
    };
    var res = try runSasRank(allocator, atoms, atoms, .{
        .profile = profile,
        .enable_physics = params.enable_physics,
        .probe_radius = params.probe_radius,
        .points_per_atom = params.points_per_atom,
        .point_threshold = params.point_threshold,
        .cluster_distance = params.cluster_distance,
        .min_cluster_points = params.min_cluster_points,
        .lining_distance = params.lining_distance,
        .compute_descriptors = false, // `apps/pipeline.zig` computes descriptors & zdrug cleanly
        .keep_features = false,
        .n_threads = n_threads,
    });
    const out = res.pockets;
    res.pockets = &.{};
    res.deinit();
    return out;
}

test {
    _ = surface;
    _ = features;
    _ = gbdt;
    _ = cluster;
    _ = models;
}

test "sasrank: all 3 embedded profiles deterministic end-to-end (threads 1 vs 8)" {
    const alloc = std.testing.allocator;
    const loader = @import("../io/loader.zig");
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    const cases = [_]struct {
        profile: Profile,
        enable_physics: bool,
        expected_model: []const u8,
    }{
        .{ .profile = .ligand, .enable_physics = false, .expected_model = "sasrank_ligand" },
        .{ .profile = .cryptic, .enable_physics = false, .expected_model = "sasrank_cryptic_static" },
        .{ .profile = .cryptic, .enable_physics = true, .expected_model = "sasrank_cryptic_physics" },
    };

    for (cases) |tc| {
        var r1 = try runSasRank(alloc, loaded.detectionView(), loaded.sasaView(), .{
            .profile = tc.profile,
            .enable_physics = tc.enable_physics,
            .device = .cpu,
            .n_threads = 1,
        });
        defer r1.deinit();
        var r8 = try runSasRank(alloc, loaded.detectionView(), loaded.sasaView(), .{
            .profile = tc.profile,
            .enable_physics = tc.enable_physics,
            .device = .cpu,
            .n_threads = 8,
        });
        defer r8.deinit();

        try std.testing.expectEqualStrings(tc.expected_model, r1.model_name);
        try std.testing.expectEqual(tc.enable_physics, r1.physics_enabled);
        try std.testing.expect(r1.n_sas_points > 100);
        try std.testing.expectEqual(r1.n_sas_points, r8.n_sas_points);
        try std.testing.expectEqualSlices(f64, r1.point_probs, r8.point_probs);
        for (r1.point_probs) |p| {
            try std.testing.expect(math.isFinite(p) and p > 0.0 and p < 1.0);
        }
        try std.testing.expectEqual(r1.pockets.len, r8.pockets.len);
        for (r1.pockets, r8.pockets) |a, b| {
            try std.testing.expectEqual(a.score, b.score);
            try std.testing.expectEqual(a.drug_score, b.drug_score);
            try std.testing.expect(a.drug_score >= 0.0 and a.drug_score <= 1.0);
        }
        try std.testing.expectEqual(r1.residues.len, r8.residues.len);
        for (r1.residues, r8.residues) |a, b| {
            try std.testing.expectEqual(a.max_prob, b.max_prob);
            try std.testing.expectEqual(a.top3_mean_prob, b.top3_mean_prob);
            try std.testing.expectEqual(a.sum_p2, b.sum_p2);
        }
    }
}
