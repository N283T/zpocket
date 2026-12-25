//! Zero-leakage calibrated detector-agnostic ligandability (`zscore`) and
//! druggability (`zdrug`) linear-logistic scorers.
//!
//! Weights were fit strictly on Track B training splits (`holo_train` +
//! `apo_holo_train`, lambda tuned on `holo_val` + `apo_holo_val`) for `zscore`,
//! and 5-fold superfamily-grouped CV on NRDLD 110 for `zdrug` (zero holdout
//! leakage; see `BENCHMARK_REPORT.md`).
//!
//! All 17 features are strictly detector-agnostic and scale-free (NO per-protein
//! min-max normalization), guaranteeing cross-protein comparability and strict
//! spatial locality invariance.

const std = @import("std");
const candidate = @import("../model/candidate.zig");
const desc_mod = @import("../model/descriptors.zig");
const params_mod = @import("../model/params.zig");

pub const n_features: usize = 17;

pub const feature_names: [n_features][]const u8 = .{
    "log1p_volume",
    "volume_capped_1500",
    "log1p_surface_area",
    "enclosure",
    "buriedness",
    "depth_max",
    "depth_mean",
    "radius_gyration",
    "compactness",
    "prop_polar_atoms",
    "hydrophobicity_score",
    "apolar_sasa_frac",
    "hbd_density",
    "hba_density",
    "abs_charge_per_res",
    "log1p_n_lining_residues",
    "mouth_area_ratio",
};

pub const CalibratedLinearModel = struct {
    means: [n_features]f64,
    stds: [n_features]f64,
    weights_std: [n_features]f64,
    bias_std: f64,
    weights_raw: [n_features]f64,
    bias_raw: f64,
    l2_lambda: f64,

    /// Compute exact standardized linear logit matching `bench_metrics.py::StandardizedLinearModel.decision_function`.
    pub fn logit(self: CalibratedLinearModel, x: [n_features]f64) f64 {
        var acc: f64 = self.bias_std;
        for (0..n_features) |i| {
            const z_i = (x[i] - self.means[i]) / self.stds[i];
            acc += self.weights_std[i] * z_i;
        }
        return acc;
    }

    /// Compute calibrated logistic probability in `(0, 1)`.
    pub fn probability(self: CalibratedLinearModel, x: [n_features]f64) f64 {
        const z = std.math.clamp(self.logit(x), -40.0, 40.0);
        return 1.0 / (1.0 + @exp(-z));
    }
};

/// Pooled multi-detector `zscore` ligandability model (237,867 training pockets).
pub const pooled_zscore_model: CalibratedLinearModel = .{
    .means = .{ 4.6437346809e+00, 1.3270268167e-01, 5.3618994050e+00, 7.9224468310e-01, 7.2953787407e-01, 4.0610079357e+00, 3.0271234645e+00, 3.1476285018e+00, 1.8552267546e+00, 3.5848677137e-01, 2.2556878590e+01, 5.5253808249e-01, 7.6249141891e-01, 8.2488504680e-01, 1.0313291297e-01, 2.6038834409e+00, 9.9860957652e-04 },
    .stds = .{ 1.2006712443e+00, 1.8521915862e-01, 1.3025358722e+00, 1.5395522017e-01, 1.8858030193e-01, 1.4472521003e+00, 8.5425564577e-01, 2.4231723496e+00, 7.0930059347e-01, 9.2684504529e-02, 2.1165661214e+01, 1.7242124041e-01, 2.9832190925e-01, 2.6246223814e-01, 1.0292600516e-01, 5.7588232553e-01, 2.4171467875e-02 },
    .weights_std = .{ 8.4671599211e-01, 2.3216345101e-01, 1.3697862085e+00, 2.4251120239e+00, -1.7099608615e+00, -3.2500388171e-01, 1.1795165381e+00, -1.0200769423e+00, 1.0176762790e-01, 2.4887349601e-01, 3.9682805527e-01, 4.1061747704e-01, 4.8667942234e-01, -5.0433157745e-01, 9.8536989955e-02, 5.6533546243e-01, -3.0495706478e-01 },
    .bias_std = -1.7687402724e+00,
    .weights_raw = .{ 7.0520219094e-01, 1.2534526814e+00, 1.0516303142e+00, 1.5752061029e+01, -9.0675475857e+00, -2.2456618418e-01, 1.3807535765e+00, -4.2096755622e-01, 1.4347602249e-01, 2.6851683275e+00, 1.8748672732e-02, 2.3814785004e+00, 1.6313901435e+00, -1.9215395747e+00, 9.5735756769e-01, 9.8168573225e-01, -1.2616406515e+01 },
    .bias_raw = -2.3924398991e+01,
    .l2_lambda = 1.0000000000e-04,
};

/// Detector-specific `alpha_sphere` `zscore` ligandability model.
pub const alpha_sphere_zscore_model: CalibratedLinearModel = .{
    .means = .{ 5.7228223623e+00, 2.3974255423e-01, 5.2451544719e+00, 7.2070658276e-01, 6.4564317436e-01, 4.5355184802e+00, 3.9073729980e+00, 2.8599757369e+00, 2.7092622470e+00, 4.4349689896e-01, 1.5150483158e+01, 5.0913059028e-01, 4.7754416086e-01, 6.9559933864e-01, 1.2794546701e-01, 2.3516774186e+00, 0.0000000000e+00 },
    .stds = .{ 5.7685700194e-01, 1.6578262120e-01, 5.5644142317e-01, 1.2672685061e-01, 1.3698965088e-01, 3.0602778399e-01, 1.5536902794e-01, 1.4482817155e+00, 7.7489569702e-01, 1.0274850221e-01, 1.9394069983e+01, 1.5093906111e-01, 2.1394168214e-01, 2.1271284288e-01, 1.2110932842e-01, 4.1562064510e-01, 1.0000000000e+00 },
    .weights_std = .{ -1.1725946456e+00, 2.0670832458e-01, 9.1037356244e-01, 2.1429130893e+00, -1.6664514241e+00, -5.8338088440e-02, 6.2066505644e-01, -1.0060602243e+00, -3.2439938769e-01, -1.7470204791e-01, 4.4790568588e-01, 2.9865905644e-01, 8.5349491150e-01, -7.8945469252e-02, 7.9442569233e-02, 1.7627155402e+00, 0.0000000000e+00 },
    .bias_std = -1.3763815104e+00,
    .weights_raw = .{ -2.0327301943e+00, 1.2468636525e+00, 1.6360636080e+00, 1.6909700501e+01, -1.2164797950e+01, -1.9063003914e-01, 3.9947798133e+00, -6.9465782353e-01, -4.1863619702e-01, -1.7002880252e+00, 2.3094981418e-02, 1.9786730767e+00, 3.9893811387e+00, -3.7113635539e-01, 6.5595747468e-01, 4.2411645355e+00, 0.0000000000e+00 },
    .bias_raw = -2.6888114739e+01,
    .l2_lambda = 1.0000000000e-04,
};

/// Detector-specific `topofield` `zscore` ligandability model.
pub const topofield_zscore_model: CalibratedLinearModel = .{
    .means = .{ 4.6151311934e+00, 1.2531483439e-01, 6.3799039744e+00, 6.6265540406e-01, 5.4595076177e-01, 4.9317663775e+00, 3.4512588317e+00, 4.1729492264e+00, 1.2260596042e+00, 3.3356142168e-01, 1.5648723631e+01, 5.2000816112e-01, 8.6899286713e-01, 9.2463704405e-01, 9.6043944224e-02, 2.8505797262e+00, 3.6722001104e-03 },
    .stds = .{ 1.0730067361e+00, 1.8785835009e-01, 6.1376464204e-01, 9.6654553592e-02, 7.4006540032e-02, 2.2197646036e+00, 9.0048981667e-01, 1.7381383546e+00, 2.4620354576e-01, 4.4874285787e-02, 1.4334045452e+01, 1.0694485277e-01, 2.0475562278e-01, 1.9791340765e-01, 8.8810568789e-02, 5.5209527420e-01, 4.6245956514e-02 },
    .weights_std = .{ 1.2218091218e+00, -7.2453566535e-02, 9.0996869608e-01, 1.7108299584e+00, -8.2189031341e-01, 8.5647820857e-02, 3.6434294290e-03, -1.0762225601e+00, -1.3712901998e-03, -2.6551036707e-01, 8.3066264023e-02, 4.4003283456e-01, 4.7626670342e-01, -3.9617271049e-01, 1.5427517730e-01, 6.1239386609e-01, -3.4473115027e-02 },
    .bias_std = -1.8046664291e+00,
    .weights_raw = .{ 1.1386779604e+00, -3.8568190607e-01, 1.4826020167e+00, 1.7700458952e+01, -1.1105644353e+01, 3.8584190738e-02, 4.0460528943e-03, -6.1918118152e-01, -5.5697418799e-03, -5.9167597303e+00, 5.7950328329e-03, 4.1145770289e+00, 2.3260250290e+00, -2.0017477098e+00, 1.7371263286e+00, 1.1092177287e+00, -7.4542981972e-01 },
    .bias_raw = -2.3503244399e+01,
    .l2_lambda = 1.0000000000e-04,
};

/// Primary NRDLD 110 5-fold superfamily-grouped-CV `zdrug` druggability model.
pub const zdrug_model: CalibratedLinearModel = .{
    .means = .{ 6.5530617597e+00, 5.3513700872e-01, 5.9899224231e+00, 8.5291027018e-01, 7.8498906537e-01, 4.7579251497e+00, 3.9655406771e+00, 4.8005901823e+00, 2.1402260505e+00, 4.0075862053e-01, 2.6092984459e+01, 5.6983923890e-01, 5.1884783017e-01, 6.2780793493e-01, 9.7550428977e-02, 3.0997542456e+00, 0.0000000000e+00 },
    .stds = .{ 6.6725720487e-01, 2.7825970726e-01, 6.1169462685e-01, 6.9673516769e-02, 1.0355812693e-01, 2.7486085444e-01, 9.9799529942e-02, 2.1343340483e+00, 6.5208412044e-01, 1.0710017977e-01, 1.8378615249e+01, 1.3903985932e-01, 1.9127379468e-01, 1.7518809814e-01, 8.6804417766e-02, 5.1503184405e-01, 1.0000000000e+00 },
    .weights_std = .{ 7.3021998356e-02, 7.4488146963e-02, 5.9868895325e-02, 4.2439794057e-02, 9.2219719141e-02, 4.3750854465e-02, 1.7728702717e-01, 5.6330527145e-02, -3.3140811228e-02, -2.4600957523e-01, 2.8603017211e-01, 2.6425166742e-01, -1.5106349526e-01, 3.0114544206e-05, -8.1519358720e-02, 4.5336253907e-02, 0.0000000000e+00 },
    .bias_std = 1.7671708677e-01,
    .weights_raw = .{ 1.0943605827e-01, 2.6769289631e-01, 9.7873829027e-02, 6.0912375354e-01, 8.9051165636e-01, 1.5917455599e-01, 1.7764314849e+00, 2.6392554245e-02, -5.0822907949e-02, -2.2970043165e+00, 1.5563205837e-02, 1.9005461363e+00, -7.8977622369e-01, 1.7189834541e-04, -9.3911532175e-01, 8.8026118056e-02, 0.0000000000e+00 },
    .bias_raw = -1.0648416701e+01,
    .l2_lambda = 5.0000000000e-01,
};

/// Detector-specific `topofield` NRDLD 110 5-fold grouped-CV `zdrug` model.
pub const topofield_zdrug_model: CalibratedLinearModel = .{
    .means = .{ 5.9987920666e+00, 3.5487045455e-01, 6.8852452028e+00, 7.6863080191e-01, 6.3186796526e-01, 8.3622770848e+00, 4.8099259828e+00, 5.8428666781e+00, 1.3526998220e+00, 3.1685776633e-01, 2.4887251661e+01, 5.7986909583e-01, 8.8477182722e-01, 8.9638511538e-01, 7.0616864858e-02, 3.6357256962e+00, 2.5409836269e-02 },
    .stds = .{ 8.9150889427e-01, 2.6630630386e-01, 6.8209720746e-01, 1.2030616350e-01, 7.7780304408e-02, 5.3164647967e+00, 2.5608258776e+00, 1.9773313749e+00, 1.9571270774e-01, 4.9622572501e-02, 1.5218301570e+01, 1.0845523087e-01, 1.6432390335e-01, 1.3496336231e-01, 5.8671196445e-02, 4.8740418066e-01, 6.6746667139e-02 },
    .weights_std = .{ 1.0764301867e-01, 6.2473156313e-02, 4.3411376959e-02, 8.2730124770e-02, 8.5226193804e-02, -5.3909423235e-02, -3.1814980296e-02, 5.2634804125e-02, 6.7799637873e-02, -2.0840933345e-01, 2.6237025169e-01, 1.6553006383e-01, -2.0903129870e-01, -2.5499672713e-02, -8.3194909739e-02, 6.5751017884e-02, -7.8817865312e-02 },
    .bias_std = 1.4434721881e-01,
    .weights_raw = .{ 1.2074250673e-01, 2.3459135367e-01, 6.3643974033e-02, 6.8766322822e-01, 1.0957297539e+00, -1.0140088442e-02, -1.2423718682e-02, 2.6619111391e-02, 3.4642430047e-01, -4.1998897467e+00, 1.7240442403e-02, 1.5262524684e+00, -1.2720687279e+00, -1.8893774040e-01, -1.4179855667e+00, 1.3490039785e-01, -1.1808509502e+00 },
    .bias_raw = -1.8507167117e+00,
    .l2_lambda = 5.0000000000e-01,
};

pub const ScoreComponents = struct {
    /// Calibrated ligandability probability `zscore in (0, 1)`.
    zscore: f64,
    /// Calibrated druggability probability `zdrug in (0, 1)` (strictly separated).
    zdrug: f64,
};

inline fn safeFloat(v: f64) f64 {
    return if (std.math.isFinite(v)) v else 0.0;
}

/// Extract the exact 17 scale-free descriptors matching `bench_metrics.py::CORE_FEATURE_NAMES`.
pub fn extractFeatures(p: candidate.PocketCandidate) [n_features]f64 {
    const d = p.descriptors orelse return @splat(0.0);
    const n_res: f64 = @floatFromInt(p.lining_residues.len);
    const denom_res = @max(n_res, 1.0);

    const volume = @max(0.0, safeFloat(d.volume));
    const surface_area = @max(0.0, safeFloat(d.surface_area));
    const enclosure = std.math.clamp(safeFloat(d.enclosure), 0.0, 1.0);
    const buriedness = std.math.clamp(safeFloat(d.buriedness), 0.0, 1.0);
    const depth_max = @max(0.0, safeFloat(d.depth_max));
    const depth_mean = @max(0.0, safeFloat(d.depth_mean));
    const rg = @max(0.0, safeFloat(d.radius_gyration));
    const compactness = if (volume > 0.0) std.math.cbrt(volume) / @max(rg, 1.0) else 0.0;

    // `prop_polar_atoms` in zpocket is in [0, 100]; normalize to [0, 1].
    const prop_polar = std.math.clamp(safeFloat(d.prop_polar_atoms) / 100.0, 0.0, 1.0);
    const hydrophobicity = safeFloat(d.hydrophobicity_score);

    const surf_vdw14 = @max(0.0, safeFloat(d.surf_vdw14));
    const surf_apol14 = @max(0.0, safeFloat(d.surf_apol_vdw14));
    const apolar_sasa_frac = if (surf_vdw14 > 1e-6)
        std.math.clamp(surf_apol14 / surf_vdw14, 0.0, 1.0)
    else
        (1.0 - prop_polar);

    const n_hbd: f64 = @floatFromInt(d.n_hbd);
    const n_hba: f64 = @floatFromInt(d.n_hba);
    const charge: f64 = @floatFromInt(d.charge_score);
    const mouth_area = @max(0.0, safeFloat(d.mouth_area));

    return .{
        std.math.log1p(volume),
        @min(volume, 1500.0) / 1500.0,
        std.math.log1p(surface_area),
        enclosure,
        buriedness,
        depth_max,
        depth_mean,
        rg,
        compactness,
        prop_polar,
        hydrophobicity,
        apolar_sasa_frac,
        n_hbd / denom_res,
        n_hba / denom_res,
        @abs(charge) / denom_res,
        std.math.log1p(n_res),
        mouth_area / @max(surface_area, 1.0),
    };
}

/// Select the calibrated ligandability model for `detector` (detector-specific for
/// `alpha_sphere` and `topofield`, pooled multi-detector `zscore` for all others).
pub fn zscoreModelForDetector(detector: params_mod.DetectorKind) CalibratedLinearModel {
    return switch (detector) {
        .alpha_sphere => alpha_sphere_zscore_model,
        .topofield => topofield_zscore_model,
        else => pooled_zscore_model,
    };
}

/// Select the calibrated NRDLD 110 druggability model for `detector`.
pub fn zdrugModelForDetector(detector: params_mod.DetectorKind) CalibratedLinearModel {
    return switch (detector) {
        .topofield => topofield_zdrug_model,
        else => zdrug_model,
    };
}

/// Score a single pocket using strictly local, cross-protein comparable calibrated models.
pub fn scorePocket(p: candidate.PocketCandidate) ScoreComponents {
    if (p.descriptors == null) return .{ .zscore = 0.0, .zdrug = 0.0 };
    const x = extractFeatures(p);
    const z_mdl = zscoreModelForDetector(p.detector);
    const d_mdl = zdrugModelForDetector(p.detector);
    return .{
        .zscore = z_mdl.probability(x),
        .zdrug = d_mdl.probability(x),
    };
}

/// Score all pockets in place using zero-leakage calibrated `zscore` and `zdrug`.
pub fn scorePockets(pockets: []candidate.PocketCandidate) void {
    for (pockets) |*p| {
        const sc = scorePocket(p.*);
        p.score = sc.zscore;
        p.drug_score = sc.zdrug;
    }
}

// ===== Tests =====

test "score/calibrated: feature extraction and standardized-vs-raw logit agreement" {
    const alloc = std.testing.allocator;
    const lining = try alloc.alloc(candidate.ResidueRef, 12);
    defer alloc.free(lining);
    @memset(lining, .{});

    const p = candidate.PocketCandidate{
        .detector = .alpha_sphere,
        .geometry = .{ .voxels = .{ .points = &.{}, .voxel_size = 1.0 } },
        .lining_residues = lining,
        .descriptors = desc_mod.PocketDescriptors{
            .volume = 450.0,
            .surface_area = 310.0,
            .enclosure = 0.82,
            .buriedness = 0.76,
            .depth_max = 5.4,
            .depth_mean = 3.8,
            .radius_gyration = 3.2,
            .prop_polar_atoms = 38.0,
            .hydrophobicity_score = 24.5,
            .surf_vdw14 = 310.0,
            .surf_apol_vdw14 = 195.0,
            .n_hbd = 7,
            .n_hba = 9,
            .charge_score = -2,
            .mouth_area = 18.0,
        },
    };

    const x = extractFeatures(p);
    try std.testing.expectApproxEqRel(std.math.log1p(@as(f64, 450.0)), x[0], 1e-12);
    try std.testing.expectApproxEqRel(@as(f64, 450.0 / 1500.0), x[1], 1e-12);
    try std.testing.expectApproxEqRel(@as(f64, 0.38), x[9], 1e-12);
    try std.testing.expectApproxEqRel(@as(f64, 195.0 / 310.0), x[11], 1e-12);
    try std.testing.expectApproxEqRel(@as(f64, 7.0 / 12.0), x[12], 1e-12);
    try std.testing.expectApproxEqRel(@as(f64, 9.0 / 12.0), x[13], 1e-12);
    try std.testing.expectApproxEqRel(@as(f64, 2.0 / 12.0), x[14], 1e-12);
    try std.testing.expectApproxEqRel(std.math.log1p(@as(f64, 12.0)), x[15], 1e-12);
    try std.testing.expectApproxEqRel(@as(f64, 18.0 / 310.0), x[16], 1e-12);

    // Verify standardized logit matches raw-weight logit across all 5 exported models.
    const models = [_]CalibratedLinearModel{
        pooled_zscore_model,
        alpha_sphere_zscore_model,
        topofield_zscore_model,
        zdrug_model,
        topofield_zdrug_model,
    };
    for (models) |mdl| {
        const z_std = mdl.logit(x);
        var z_raw = mdl.bias_raw;
        for (0..n_features) |i| z_raw += mdl.weights_raw[i] * x[i];
        try std.testing.expectApproxEqAbs(z_raw, z_std, 1e-7);
        const prob = mdl.probability(x);
        try std.testing.expect(prob > 0.0 and prob < 1.0);
    }

    // Exact numerical agreement with Python `bench_metrics.py::extract_scale_free_features`
    // + `StandardizedLinearModel.predict_proba` across detector-specific and pooled models.
    const sc_alpha = scorePocket(p);
    try std.testing.expectApproxEqAbs(@as(f64, 0.549969456005952), sc_alpha.zscore, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.431462915507858), sc_alpha.zdrug, 1e-12);

    var p_topo = p;
    p_topo.detector = .topofield;
    const sc_topo = scorePocket(p_topo);
    try std.testing.expectApproxEqAbs(@as(f64, 0.396910460580785), sc_topo.zscore, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.616846985423624), sc_topo.zdrug, 1e-12);

    var p_pool = p;
    p_pool.detector = .ghecom;
    const sc_pool = scorePocket(p_pool);
    try std.testing.expectApproxEqAbs(@as(f64, 0.571221507774669), sc_pool.zscore, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.431462915507858), sc_pool.zdrug, 1e-12);

    // Score is strictly local (adding arbitrary sibling pockets does not change it).
    var single = [_]candidate.PocketCandidate{p};
    var pair = [_]candidate.PocketCandidate{ p, .{
        .detector = .alpha_sphere,
        .geometry = .{ .voxels = .{ .points = &.{}, .voxel_size = 1.0 } },
        .descriptors = desc_mod.PocketDescriptors{ .volume = 5000.0, .enclosure = 0.99 },
    } };
    scorePockets(&single);
    scorePockets(&pair);
    try std.testing.expectEqual(single[0].score, pair[0].score);
    try std.testing.expectEqual(single[0].drug_score, pair[0].drug_score);
}
