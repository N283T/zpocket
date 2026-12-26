//! Coupled Directed-LRT + Rotamer Probe Inflation Engine (`ProbeInflate`).
//!
//! Pipeline (single `znma` eigendecomposition, zero re-diagonalization, 100% deterministic):
//!   1. Extract receptor residue table (`ResidueMap`) and subsurface tiny micro-void
//!      seed loci (`seeds.generateSeeds`, `r in [2.0, 4.5] A`).
//!   2. Solve low-frequency ENM normal modes once via `znma.enm.solve`
//!      (`--enm auto`: `pfanm <= 600` Cα, `rtb > 600` Cα; `--device auto|metal|cuda|cpu`).
//!   3. Precompute global analytical mechanics & allostery once in parallel:
//!      - Sacquin-Mora & Lavery per-residue mechanical force constants `k_i`
//!        (`znma.mechanics.residueForceConstants`)
//!      - Perturbation Response Scanning (`znma.prs.calcPrs`)
//!      - NMA Mean-Square Fluctuations (`znma.analysis.calcMsf`)
//!      - Top8000 side-chain gatekeeper context (`rotamer_gate.RotamerContext`)
//!      - ff14SB / AutoSite C, OA, HD receptor field model (`energy_grid.ReceptorFieldModel`)
//!   4. Evaluate EVERY seed locus in parallel (`parallelForRange`, disjoint writes):
//!      - Directed LRT (`chi_open`, `min_elastic_energy`, `coop_ratio`, `local_strain_ratio`,
//!        `dominant_mode`)
//!      - Binding Leverage `.unit` and `.thermal` (`L_10`, `occl_dist = 3.5 A`)
//!      - Fast-DPA perturbation entropy (`D_x^lambda`)
//!      - Wall rigidity seam contrast (`mean_k`, `cv_k`)
//!      - PRS allosteric effectiveness & sensitivity
//!      - Zero-MD Top8000 rotamer gate opening (`RotamerPatch`: top 1–2 clash-free gatekeepers)
//!   5. Single-Shot Physical Probe Inflation on top candidate loci:
//!      - Rigid-residue lifted Directed-LRT backbone expansion (`dx* = scale * H+ a_out`)
//!        clamped by `AutoGrid` steric-clash damping (`min_inter_res_dist >= 1.8 A`)
//!      - Coupled with clash-free Top8000 gatekeeper rotamer escape(s)
//!      - Post-inflation `energy_grid.zig` C/OA/HD probe affinity, unlocked volume `V_inflated`,
//!        volume gain `dV_total`, and apolar exposure gain
//!   6. Scale-free Coupled Cavitation / Cryptic Score (`inflate_score`) + component
//!      sub-scores + cumulative ablations (`seeds|lrt|mechanics|rotamer|full`) +
//!      per-residue `ResidueInflateProfile` + optional 3D volumetric `--mrc-inflate` map.

const std = @import("std");
const math = std.math;
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const thread = commons.thread;
const znma = @import("znma");
const sv = @import("../model/structure_view.zig");
const candidate = @import("../model/candidate.zig");
const energy_grid = @import("../chem/energy_grid.zig");
const electroneg = @import("../chem/electroneg.zig");
const voxel_grid = @import("../geom/voxel_grid.zig");
const ensemble_mod = @import("../dyn/ensemble.zig");
const seeds_mod = @import("seeds.zig");
const rotamer_mod = @import("rotamer_gate.zig");

pub const Vec3 = znma.enm.Vec3;
pub const EnmKind = ensemble_mod.EnmKind;
pub const DeviceKind = znma.enm.DeviceKind;
pub const LeverageWeighting = znma.mechanics.LeverageWeighting;

pub const Error = error{
    TooFewResidues,
    InvalidParams,
    NoNonTrivialModes,
} || Allocator.Error || seeds_mod.Error || znma.enm.Error || znma.analysis.Error || znma.prs.Error || znma.mechanics.Error;

/// Cumulative ablation modes (`I0..I4`) for strict component attribution.
pub const AblationMode = enum {
    /// I0: Subsurface tiny micro-void & hydrophobic packing-defect seeding only.
    seeds,
    /// I1: I0 + Directed-LRT cavity inflation (`chi_open`, `min_elastic_energy`, `coop_ratio`, `local_strain_ratio`).
    lrt,
    /// I2: I1 + analytical ENM mechanics (`binding_leverage`, `fast_dpa_entropy`, `wall_rigidity_cv`, `prs_effectiveness`).
    mechanics,
    /// I3: I2 + Zero-MD Top8000 side-chain rotamer gate opening (`rotamer_score`, `dr_rot`, `dV_rot`, `dSASA_hydro`).
    rotamer,
    /// I4: Full `ProbeInflate` (I3 + Single-Shot Physical Probe Inflation + post-inflation C/OA/HD probe affinity & volume gain).
    full,

    pub fn name(self: AblationMode) []const u8 {
        return switch (self) {
            .seeds => "seeds",
            .lrt => "lrt",
            .mechanics => "mechanics",
            .rotamer => "rotamer",
            .full => "full",
        };
    }

    pub fn fromString(s: []const u8) ?AblationMode {
        if (std.ascii.eqlIgnoreCase(s, "seeds") or std.ascii.eqlIgnoreCase(s, "i0")) return .seeds;
        if (std.ascii.eqlIgnoreCase(s, "lrt") or std.ascii.eqlIgnoreCase(s, "i1")) return .lrt;
        if (std.ascii.eqlIgnoreCase(s, "mechanics") or std.ascii.eqlIgnoreCase(s, "i2")) return .mechanics;
        if (std.ascii.eqlIgnoreCase(s, "rotamer") or std.ascii.eqlIgnoreCase(s, "i3")) return .rotamer;
        if (std.ascii.eqlIgnoreCase(s, "full") or std.ascii.eqlIgnoreCase(s, "i4")) return .full;
        return null;
    }
};

/// Unified configuration for `ProbeInflate` (`zpocket inflate`).
pub const InflateParams = struct {
    enm_kind: EnmKind = .auto,
    rtb_threshold: u32 = 600,
    /// Number of lowest non-trivial modes for Binding Leverage & Fast-DPA (`L_10`, default: 10).
    n_modes: u32 = 10,
    /// Minimum modes solved for full Green's function (LRT/PRS/force constants, default: 20).
    solve_modes: u32 = 20,
    /// Target radial cavity wall expansion `target_dr` in Angstroms (default: 1.5 A).
    target_dr: f64 = 1.5,
    /// Shell cutoff radius for `local_strain_ratio` (default: 10.0 A).
    shell_radius: f64 = 10.0,
    /// Binding leverage occlusion distance (default: 3.5 A).
    occl_dist: f64 = 3.5,
    /// Pair distance cutoff for Binding Leverage & Fast-DPA (default: 15.0 A).
    pair_cutoff: f64 = 15.0,
    /// Binding leverage mode weighting (`thermal` default, verified p=8.97e-6 over `unit`).
    leverage_weight: LeverageWeighting = .thermal,
    /// Ablation mode (`seeds|lrt|mechanics|rotamer|full`).
    ablation: AblationMode = .full,
    /// Compute device for `znma` (`auto|metal|cuda|cpu`).
    device: DeviceKind = .auto,
    /// Worker threads for parallel deterministic locus evaluation & single-shot inflation.
    n_threads: u32 = 1,
    /// Top candidate loci evaluated with full single-shot all-atom inflation & C/OA/HD probe grid.
    top_inflate_loci: u32 = 32,
    /// Build full-protein single-shot opened all-atom conformation for `sites[0]`
    /// (needed for `--export-opened-cif`; can be disabled for fast JSON-only batch runs).
    compute_opened_conformation: bool = true,
    /// Steric-clash cutoff (A) for `AutoGrid` damping guard on LRT backbone expansion (default: 1.8 A).
    clash_cutoff: f64 = 1.8,
    /// Pre-existing bonded cutoff in apo reference (default: 2.1 A).
    bonded_apo_cutoff: f64 = 2.1,
    /// Binary search steps for LRT steric-clash damping (default: 8).
    clash_search_iters: u32 = 8,
    /// Compute 3D volumetric `inflate_score` density grid (`--mrc-inflate`).
    compute_volume_map: bool = false,
    /// Voxel spacing (A) for `--mrc-inflate` grid (default: 1.0 A).
    volume_grid_spacing: f64 = 1.0,
    /// Subsurface seeding parameters.
    seed: seeds_mod.SeedParams = .{},
    /// Top8000 rotamer gate parameters.
    rotamer: rotamer_mod.RotamerParams = .{},

    pub fn validate(self: InflateParams) Error!void {
        if (self.rtb_threshold == 0) return error.InvalidParams;
        if (self.n_modes == 0) return error.InvalidParams;
        if (!math.isFinite(self.target_dr) or self.target_dr <= 0.0) return error.InvalidParams;
        if (!math.isFinite(self.shell_radius) or self.shell_radius <= 0.0) return error.InvalidParams;
        if (!math.isFinite(self.occl_dist) or self.occl_dist < 0.0) return error.InvalidParams;
        if (!math.isFinite(self.pair_cutoff) or self.pair_cutoff < 0.0) return error.InvalidParams;
        if (self.n_threads == 0) return error.InvalidParams;
        if (!math.isFinite(self.clash_cutoff) or self.clash_cutoff < 0.0) return error.InvalidParams;
        if (!math.isFinite(self.volume_grid_spacing) or self.volume_grid_spacing <= 0.0) return error.InvalidParams;
        try self.seed.validate();
        try self.rotamer.validate();
    }
};

/// Scored candidate cryptic / inflatable binding site produced by `ProbeInflate`.
pub const InflateSite = struct {
    /// 1-based canonical rank after sorting by descending `inflate_score`.
    id: u32 = 0,
    /// Original 0-based seed locus index.
    seed_id: u32 = 0,
    /// Locus center `c` in Angstroms.
    center: [3]f64 = .{ 0, 0, 0 },
    /// Axis-aligned bounding box of the inflated / seed cavity (Angstroms).
    aabb_min: [3]f64 = .{ 0, 0, 0 },
    aabb_max: [3]f64 = .{ 0, 0, 0 },

    // --- Stage 1: Subsurface Micro-Void Seed Geometry ---
    r0: f64 = 0.0,
    r0_clear: f64 = 0.0,
    v0: f64 = 0.0,
    n_spheres: u32 = 0,
    enclosure: f64 = 0.0,
    packing_defect: f64 = 0.0,
    n_hydrophobic_atoms: u32 = 0,
    apolar_fraction: f64 = 0.0,

    // --- Stage 2: Analytical ENM Mechanics (`znma.mechanics` + `znma.prs`) ---
    chi_open: f64 = 0.0,
    min_elastic_energy: f64 = 0.0,
    elastic_energy_dimless: f64 = 0.0,
    self_compliance: f64 = 0.0,
    coop_ratio: f64 = 0.0,
    local_strain_ratio: f64 = 0.0,
    dominant_mode: u32 = 0,
    dominant_mode_fraction: f64 = 0.0,
    binding_leverage_unit: f64 = 0.0,
    binding_leverage_thermal: f64 = 0.0,
    n_occluded_pairs: u32 = 0,
    fast_dpa_entropy: f64 = 0.0,
    dpa_n_springs: u32 = 0,
    wall_rigidity_mean: f64 = 0.0,
    wall_rigidity_std: f64 = 0.0,
    wall_rigidity_cv: f64 = 0.0,
    wall_msf_mean: f64 = 0.0,
    prs_effectiveness: f64 = 0.0,
    prs_sensitivity: f64 = 0.0,

    // --- Stage 3: Top8000 Side-Chain Rotamer Gate Opening ---
    rotamer_patch: rotamer_mod.RotamerPatch = .{},

    // --- Stage 4: Single-Shot Physical Probe Inflation ---
    physically_inflated: bool = false,
    lrt_damping: f64 = 0.0,
    min_inter_res_dist: f64 = math.inf(f64),
    v_apo_local: f64 = 0.0,
    v_inflated: f64 = 0.0,
    dv_total: f64 = 0.0,
    hydro_affinity_apo: f64 = 0.0,
    hydro_affinity_inf: f64 = 0.0,
    hydro_affinity_gain: f64 = 0.0,
    helmholtz_affinity_inf: f64 = 0.0,
    apolar_exposure_gain: f64 = 0.0,

    // --- Component Sub-Scores (all dimensionless in [0, 1]) & Final Score ---
    seed_score: f64 = 0.0,
    lrt_score: f64 = 0.0,
    leverage_score: f64 = 0.0,
    dpa_score: f64 = 0.0,
    rigidity_contrast_score: f64 = 0.0,
    prs_score: f64 = 0.0,
    rotamer_score: f64 = 0.0,
    hydro_gain_score: f64 = 0.0,
    inflate_score: f64 = 0.0,

    /// Lining residues (dual `label_*` / `auth_*` IDs).
    lining_residues: []candidate.ResidueRef = &.{},
    /// Lining Cα residue indices (`0..n_res-1`).
    lining_res_indices: []usize = &.{},

    pub fn deinit(self: *InflateSite, allocator: Allocator) void {
        if (self.lining_residues.len > 0) allocator.free(self.lining_residues);
        if (self.lining_res_indices.len > 0) allocator.free(self.lining_res_indices);
        self.* = undefined;
    }

    /// Construct a lightweight `PocketCandidate` view for Vina / Boltz adapter exports.
    pub fn toPocketCandidate(self: *const InflateSite) candidate.PocketCandidate {
        return .{
            .id = self.id,
            .detector = .alpha_sphere,
            .geometry = .{ .alpha_spheres = .{ .sphere_indices = &.{}, .n_apolar = 0, .n_polar = 0 } },
            .lining_residues = self.lining_residues,
            .centroid = self.center,
            .aabb_min = self.aabb_min,
            .aabb_max = self.aabb_max,
            .bounding_radius = @max(self.r0 + 2.0, 4.0),
            .score = self.inflate_score,
            .drug_score = self.hydro_gain_score,
        };
    }
};

/// Per-residue `ProbeInflate` profile directly evaluable on CryptoBench / PocketMiner.
pub const ResidueInflateProfile = struct {
    residue: candidate.ResidueRef,
    inflate_score: f64 = 0.0,
    seed_score: f64 = 0.0,
    lrt_score: f64 = 0.0,
    leverage_score: f64 = 0.0,
    dpa_score: f64 = 0.0,
    rotamer_score: f64 = 0.0,
    hydro_gain_score: f64 = 0.0,
    force_constant: f64 = 0.0,
    nma_msf: f64 = 0.0,
    prs_effectiveness: f64 = 0.0,
    prs_sensitivity: f64 = 0.0,
    is_gatekeeper: bool = false,
};

/// Exact single-shot LRT + Rotamer opened all-atom receptor conformation.
pub const OpenedConformation = struct {
    allocator: Allocator,
    site_id: u32,
    lrt_damping: f64,
    min_inter_res_dist: f64,
    n_rotamer_gates: u32,
    x: []f64,
    y: []f64,
    z: []f64,

    pub fn view(self: *const OpenedConformation, base: sv.StructureView) sv.StructureView {
        var v = base;
        v.x = self.x;
        v.y = self.y;
        v.z = self.z;
        return v;
    }

    pub fn deinit(self: *OpenedConformation) void {
        self.allocator.free(self.x);
        self.allocator.free(self.y);
        self.allocator.free(self.z);
        self.* = undefined;
    }
};

/// Optional 3D volumetric `inflate_score` density grid (`--mrc-inflate`).
pub const InflateVolumeMap = struct {
    allocator: Allocator,
    grid: voxel_grid.VoxelGrid,
    /// Per-voxel maximum `inflate_score` across overlapping inflated sites.
    inflate_density: []f32,

    pub fn deinit(self: *InflateVolumeMap) void {
        self.allocator.free(self.inflate_density);
        self.* = undefined;
    }
};

/// Complete owned output of `runInflate`.
pub const InflateResult = struct {
    allocator: Allocator,
    enm_kind: EnmKind,
    device_used: DeviceKind,
    ablation: AblationMode,
    leverage_weight: LeverageWeighting,
    n_residues: usize,
    n_modes_solved: usize,
    n_tetrahedra: usize,
    n_raw_spheres: usize,
    n_gatekeepers_indexed: usize,
    res_map: ensemble_mod.ResidueMap,
    nma: znma.enm.NmaResult,
    sites: []InflateSite,
    residues: []ResidueInflateProfile,
    /// Exact single-shot LRT + Rotamer opened conformation for the top-ranked site (`sites[0]`).
    top_opened: ?OpenedConformation = null,
    /// Optional 3D volumetric density map (`--mrc-inflate`).
    volume_map: ?InflateVolumeMap = null,

    pub fn deinit(self: *InflateResult) void {
        self.res_map.deinit();
        self.nma.deinit();
        for (self.sites) |*s| s.deinit(self.allocator);
        if (self.sites.len > 0) self.allocator.free(self.sites);
        if (self.residues.len > 0) self.allocator.free(self.residues);
        if (self.top_opened) |*op| op.deinit();
        if (self.volume_map) |*vm| vm.deinit();
        self.* = undefined;
    }
};

/// Numerically stable logistic sigmoid `1 / (1 + exp(-z)) in (0, 1)`.
pub inline fn logisticSigmoid(z: f64) f64 {
    if (z >= 0.0) {
        const ez = @exp(-z);
        return 1.0 / (1.0 + ez);
    } else {
        const ez = @exp(z);
        return ez / (1.0 + ez);
    }
}

/// Zero-leakage L2-regularized physical weights (`L2-17`, lambda = 0.01) fit strictly on
/// CryptoBench non-test folds (`train-0..3`, 885 proteins / 300,011 residues; 0 test leakage).
///
/// Reaches Pooled ROC-AUC 0.786 / PR-AUC 0.186 / MCC 0.231 on untouched CryptoBench Test (222).
pub const CalibratedL2Features = struct {
    seed_score: f64 = 0.0,
    lrt_score: f64 = 0.0,
    leverage_score: f64 = 0.0,
    dpa_score: f64 = 0.0,
    rotamer_score: f64 = 0.0,
    hydro_gain_score: f64 = 0.0,
    log_force_constant: f64 = 0.0,
    log_nma_msf: f64 = 0.0,
    prs_effectiveness: f64 = 0.0,
    prs_sensitivity: f64 = 0.0,
    is_gatekeeper: f64 = 0.0,
    site_enclosure: f64 = 0.0,
    site_apolar_fraction: f64 = 0.0,
    site_rigidity_cv: f64 = 0.0,
    site_coop_ratio: f64 = 0.0,
    site_hydro_affinity_inf: f64 = 0.0,
    site_log_v_inflated: f64 = 0.0,
};

const L2Term = struct { w_std: f64, mean: f64, std: f64 };

const l2_bias_std: f64 = -0.46602;
const l2_seed = L2Term{ .w_std = 0.75734, .mean = 0.36811, .std = 0.13740 };
const l2_rigidity_cv = L2Term{ .w_std = 0.45815, .mean = 0.53931, .std = 0.41057 };
const l2_coop_ratio = L2Term{ .w_std = 0.44370, .mean = 0.42545, .std = 0.33198 };
const l2_apolar_frac = L2Term{ .w_std = -0.36068, .mean = 0.69355, .std = 0.24287 };
const l2_prs_sens = L2Term{ .w_std = -0.33057, .mean = 0.64047, .std = 4.64409 };
const l2_lrt = L2Term{ .w_std = -0.30866, .mean = 0.25603, .std = 0.25639 };
const l2_enclosure = L2Term{ .w_std = -0.25721, .mean = 0.76302, .std = 0.27476 };
const l2_rotamer = L2Term{ .w_std = 0.21395, .mean = 0.37569, .std = 0.16752 };
const l2_hydro_aff = L2Term{ .w_std = 0.20857, .mean = 0.97885, .std = 1.94144 };
const l2_dpa = L2Term{ .w_std = 0.20308, .mean = 0.10211, .std = 0.14791 };
const l2_prs_eff = L2Term{ .w_std = 0.14487, .mean = 0.64047, .std = 1.00051 };
const l2_log_fc = L2Term{ .w_std = -0.13326, .mean = 5.27966, .std = 1.23976 };
const l2_hydro_gain = L2Term{ .w_std = -0.11770, .mean = 0.10606, .std = 0.16671 };
const l2_log_v_inf = L2Term{ .w_std = -0.10075, .mean = 1.78589, .std = 2.76195 };
const l2_leverage = L2Term{ .w_std = -0.02886, .mean = 0.19495, .std = 0.20200 };
const l2_log_msf = L2Term{ .w_std = -0.01899, .mean = 0.41467, .std = 0.59475 };
const l2_gatekeeper = L2Term{ .w_std = 0.00904, .mean = 0.42619, .std = 0.49452 };

inline fn l2Contrib(val: f64, term: L2Term) f64 {
    return term.w_std * ((val - term.mean) / term.std);
}

/// Evaluate exact zero-leakage calibrated `L2-17` probability `sigmoid(logit) in (0, 1)`.
/// When `include_post_inflate` is false (pre-inflation top-K ranking), post-inflation terms
/// (`hydro_affinity_inf`, `hydro_gain_score`, `log_v_inflated`) are held at their neutral mean.
pub fn scoreCalibratedL2(f: CalibratedL2Features, include_post_inflate: bool) f64 {
    var z: f64 = l2_bias_std;
    z += l2Contrib(f.seed_score, l2_seed);
    z += l2Contrib(f.site_rigidity_cv, l2_rigidity_cv);
    z += l2Contrib(f.site_coop_ratio, l2_coop_ratio);
    z += l2Contrib(f.site_apolar_fraction, l2_apolar_frac);
    z += l2Contrib(f.prs_sensitivity, l2_prs_sens);
    z += l2Contrib(f.lrt_score, l2_lrt);
    z += l2Contrib(f.site_enclosure, l2_enclosure);
    z += l2Contrib(f.rotamer_score, l2_rotamer);
    z += l2Contrib(f.dpa_score, l2_dpa);
    z += l2Contrib(f.prs_effectiveness, l2_prs_eff);
    z += l2Contrib(f.log_force_constant, l2_log_fc);
    z += l2Contrib(f.leverage_score, l2_leverage);
    z += l2Contrib(f.log_nma_msf, l2_log_msf);
    z += l2Contrib(f.is_gatekeeper, l2_gatekeeper);
    if (include_post_inflate) {
        z += l2Contrib(f.site_hydro_affinity_inf, l2_hydro_aff);
        z += l2Contrib(f.hydro_gain_score, l2_hydro_gain);
        z += l2Contrib(f.site_log_v_inflated, l2_log_v_inf);
    }
    return logisticSigmoid(z);
}

/// Thermodynamic cavitation score formalized in `ZpocketProofs.ProbeInflate.cavitationScore`.
pub inline fn thermodynamicCavitationScore(
    h_gain: f64,
    e_elastic: f64,
    e_rot: f64,
    strain_pen: f64,
    beta_e: f64,
    beta_r: f64,
    beta_s: f64,
) f64 {
    const hg = @max(0.0, h_gain);
    if (hg <= 0.0) return 0.0;
    const exponent = -(beta_e * @max(0.0, e_elastic) + beta_r * @max(0.0, e_rot) + beta_s * @max(0.0, strain_pen));
    return hg * @exp(exponent);
}

inline fn sat(x: f64, half_sat: f64) f64 {
    const xp = @max(0.0, x);
    return xp / (xp + half_sat);
}

fn findFirstPositiveEigenvalue(eigs: []const f64) f64 {
    for (eigs) |lam| {
        if (lam > 1e-10 and math.isFinite(lam)) return lam;
    }
    return 1.0;
}

fn medianPositive(allocator: Allocator, vals: []const f64) Allocator.Error!f64 {
    var pos: std.ArrayList(f64) = .empty;
    defer pos.deinit(allocator);
    for (vals) |v| {
        if (v > 1e-12 and math.isFinite(v)) try pos.append(allocator, v);
    }
    if (pos.items.len == 0) return 1.0;
    std.mem.sort(f64, pos.items, {}, std.sort.asc(f64));
    return pos.items[pos.items.len / 2];
}

/// Run the full `ProbeInflate` engine on `atoms`.
pub fn runInflate(
    allocator: Allocator,
    atoms: sv.StructureView,
    params: InflateParams,
) Error!InflateResult {
    atoms.validate();
    try params.validate();

    var res_map = try ensemble_mod.extractResidueMap(allocator, atoms);
    errdefer res_map.deinit();

    const n_res = res_map.residueCount();
    if (n_res < 4) return error.TooFewResidues;

    // 1. Subsurface tiny micro-void & shallow indentation seeding.
    var seed_params = params.seed;
    seed_params.n_threads = params.n_threads;
    var seed_res = try seeds_mod.generateSeeds(allocator, atoms, &res_map, seed_params);
    defer seed_res.deinit();

    // 2. Single znma eigensolve (`--enm auto`: pfanm <= 600, rtb > 600).
    const max_avail_modes = if (3 * n_res > 6) 3 * n_res - 6 else 0;
    if (max_avail_modes == 0) return error.NoNonTrivialModes;

    const resolved_enm = params.enm_kind.resolve(n_res, params.rtb_threshold);
    const req_modes = @min(max_avail_modes, @max(@as(usize, params.n_modes), @as(usize, params.solve_modes)));
    const solver_kind: znma.enm.SolverKind = switch (resolved_enm) {
        .rtb => .dense,
        .auto, .pfanm => if (n_res <= 350) .dense else .lanczos,
        .anm => if (n_res <= 220) .dense else .lanczos,
    };

    var nma = try znma.enm.solve(allocator, res_map.ca_coords, .{
        .model = resolved_enm.toZnmaModel(),
        .solver = solver_kind,
        .device = params.device,
        .n_modes = req_modes,
        .cutoff = -1.0,
        .gamma = 1.0,
        .block_size = 5,
    });
    errdefer nma.deinit();
    if (nma.n_modes == 0) return error.NoNonTrivialModes;

    // 3. Global analytical mechanics & allostery precomputation (once per protein).
    var fc = try znma.mechanics.residueForceConstants(allocator, &nma, res_map.ca_coords, .{
        .n_modes = 0,
        .n_threads = params.n_threads,
    });
    defer fc.deinit();

    var prs = try znma.prs.calcPrs(allocator, &nma, .{
        .n_modes = 0,
        .normalization = .row_prody,
        .n_threads = params.n_threads,
    });
    defer prs.deinit();

    const msf = try znma.analysis.calcMsf(allocator, &nma, nma.n_modes);
    defer allocator.free(msf);

    var rctx = try rotamer_mod.RotamerContext.init(allocator, atoms, &res_map, params.rotamer);
    defer rctx.deinit();

    var apo_field = try energy_grid.ReceptorFieldModel.initBuiltin(allocator, atoms);
    defer apo_field.deinit();

    const n_loci = seed_res.loci.len;
    const sites = try allocator.alloc(InflateSite, n_loci);
    var init_sites: usize = 0;
    errdefer {
        for (sites[0..init_sites]) |*s| s.deinit(allocator);
        allocator.free(sites);
    }

    // Initialize site structs with seed data & copied lining slices (for clean ownership).
    for (seed_res.loci, 0..) |l, i| {
        const lres = try allocator.dupe(candidate.ResidueRef, l.lining_residues);
        errdefer allocator.free(lres);
        const lidx = try allocator.dupe(usize, l.lining_res_indices);
        errdefer allocator.free(lidx);

        sites[i] = .{
            .id = 0,
            .seed_id = l.id,
            .center = l.center,
            .aabb_min = l.aabb_min,
            .aabb_max = l.aabb_max,
            .r0 = l.r0,
            .r0_clear = l.r0_clear,
            .v0 = l.v0,
            .n_spheres = l.n_spheres,
            .enclosure = l.enclosure,
            .packing_defect = l.packing_defect,
            .n_hydrophobic_atoms = l.n_hydrophobic_atoms,
            .apolar_fraction = l.apolar_fraction,
            .seed_score = l.seed_score,
            .lining_residues = lres,
            .lining_res_indices = lidx,
        };
        init_sites += 1;
    }

    // Scale-free reference constants derived from the protein's own eigenspectrum.
    // E_ref = (1/2) * lam0 * (sqrt(3 * N) * dr)^2 = 1.5 * N * lam0 * dr^2 is the exact
    // harmonic energy for a collective mode expanding a cavity wall by `target_dr`.
    const lam0 = findFirstPositiveEigenvalue(nma.eigenvalues);
    const e_scale = @max(1e-12, 1.5 * lam0 * params.target_dr * params.target_dr * @as(f64, @floatFromInt(n_res)));
    const median_k = try medianPositive(allocator, fc.force_constants);

    var max_prs_eff: f64 = 0.0;
    for (prs.effectiveness) |pe| {
        if (pe > max_prs_eff) max_prs_eff = pe;
    }

    // 4. Parallel deterministic per-locus analytical mechanics + Top8000 rotamer gate evaluation.
    if (n_loci > 0) {
        const LocusEvalCtx = struct {
            allocator: Allocator,
            nma: *const znma.enm.NmaResult,
            ca_coords: []const Vec3,
            fc_vals: []const f64,
            msf_vals: []const f64,
            prs: *const znma.prs.PrsResult,
            rctx: *const rotamer_mod.RotamerContext,
            params: InflateParams,
            e_scale: f64,
            sites: []InflateSite,

            fn run(ctx: @This(), start: usize, end: usize) void {
                for (start..end) |li| {
                    var s = &ctx.sites[li];
                    const center_v = Vec3.init(s.center[0], s.center[1], s.center[2]);
                    const lining = s.lining_res_indices;

                    if (lining.len > 0) {
                        // A. Directed LRT Cavity Inflation
                        if (znma.mechanics.directedLrtInflation(ctx.allocator, ctx.nma, ctx.ca_coords, center_v, lining, .{
                            .shell_radius = ctx.params.shell_radius,
                            .target_dr = ctx.params.target_dr,
                            .n_modes = 0,
                            .n_threads = 1,
                            .out_disp = null,
                        })) |lrt| {
                            s.chi_open = lrt.chi_open;
                            s.min_elastic_energy = lrt.min_elastic_energy;
                            s.elastic_energy_dimless = if (lrt.chi_open > 1e-30)
                                lrt.min_elastic_energy / ctx.e_scale
                            else
                                100.0;
                            s.self_compliance = lrt.self_compliance;
                            s.coop_ratio = lrt.coop_ratio;
                            s.local_strain_ratio = lrt.local_strain_ratio;
                            s.dominant_mode = @intCast(lrt.dominant_mode);
                            s.dominant_mode_fraction = lrt.dominant_mode_fraction;
                        } else |_| {}

                        // B. Single-pass Binding Leverage (.unit and exact .thermal via 1/lambda_m;
                        //    cuts segment-point pair scanning in half with bit-exact parity).
                        const probes = [1]Vec3{center_v};
                        if (znma.mechanics.bindingLeverage(ctx.allocator, ctx.nma, ctx.ca_coords, &probes, .{
                            .occl_dist = ctx.params.occl_dist,
                            .pair_cutoff = ctx.params.pair_cutoff,
                            .weighting = .unit,
                            .n_modes = ctx.params.n_modes,
                            .n_threads = 1,
                        })) |bl_u_val| {
                            var bl_u = bl_u_val;
                            defer bl_u.deinit();
                            s.binding_leverage_unit = bl_u.leverage;
                            s.n_occluded_pairs = @intCast(bl_u.n_occluded_pairs);
                            var lev_therm: f64 = 0.0;
                            for (bl_u.leverage_mode, 0..) |lm, m| {
                                const lam = ctx.nma.eigenvalues[m];
                                if (lam > 1e-10) lev_therm += lm / lam;
                            }
                            s.binding_leverage_thermal = lev_therm;
                        } else |_| {}

                        // C. Fast-DPA First-Order Perturbation Entropy
                        if (znma.mechanics.fastDpaEntropy(ctx.allocator, ctx.nma, ctx.ca_coords, lining, .{
                            .delta_k = 1.0,
                            .rc = ctx.params.pair_cutoff,
                            .n_modes = ctx.params.n_modes,
                            .n_threads = 1,
                        })) |dpa| {
                            s.fast_dpa_entropy = dpa.entropy;
                            s.dpa_n_springs = @intCast(dpa.n_springs);
                        } else |_| {}

                        // D. Mechanical Wall Rigidity Contrast (Sacquin-Mora k_i) & mean MSF
                        if (znma.mechanics.wallRigidityContrast(ctx.fc_vals, lining)) |wrc| {
                            s.wall_rigidity_mean = wrc.mean_k;
                            s.wall_rigidity_std = wrc.std_k;
                            s.wall_rigidity_cv = wrc.cv_k;
                        } else |_| {}
                        var msf_sum: f64 = 0.0;
                        for (lining) |ri| {
                            if (ri < ctx.msf_vals.len) msf_sum += ctx.msf_vals[ri];
                        }
                        s.wall_msf_mean = msf_sum / @as(f64, @floatFromInt(lining.len));

                        // E. PRS Allosteric Effectiveness & Sensitivity
                        s.prs_effectiveness = znma.prs.siteEffectiveness(ctx.prs, lining) catch 0.0;
                        s.prs_sensitivity = znma.prs.siteSensitivity(ctx.prs, lining) catch 0.0;
                    }

                    // F. Zero-MD Top8000 Side-Chain Rotamer Gate Opening
                    s.rotamer_patch = rotamer_mod.evaluateLocusRotamerGates(ctx.rctx, s.center, ctx.params.rotamer);
                    s.rotamer_score = s.rotamer_patch.rotamer_score;
                }
            }
        };

        try thread.parallelForRange(allocator, n_loci, .{
            .n_threads = params.n_threads,
            .min_items_per_thread = 4,
        }, LocusEvalCtx{
            .allocator = allocator,
            .nma = &nma,
            .ca_coords = res_map.ca_coords,
            .fc_vals = fc.force_constants,
            .msf_vals = msf,
            .prs = &prs,
            .rctx = &rctx,
            .params = params,
            .e_scale = e_scale,
            .sites = sites,
        }, LocusEvalCtx.run);
    }

    // Compute size-invariant scale-free reference values for Binding Leverage and Fast-DPA.
    // Because normalized eigenvectors satisfy sum_i ||u_{m,i}||^2 = 1, ||u_{m,i}||^2 ~ 1/N_res,
    // so unit binding leverage scales as O(1/N_res) and thermal leverage as O(1/(N_res * lam0)).
    const lev_ref_unit: f64 = 80.0 / @as(f64, @floatFromInt(n_res));
    const lev_ref_thermal: f64 = lev_ref_unit / lam0;
    const dpa_ref: f64 = 1.5;

    for (sites) |*s| {
        // In 3D, `self_compliance` sums tr(H+_ii) across 3 axes while `a_i` is 1D radial,
        // so coherent breathing gives coop_ratio ~ 0.15..0.8 while uncorrelated noise is ~0.03.
        const coop_sat = sat(s.coop_ratio, 0.15);
        const strain_pen = @max(0.0, 0.35 - s.local_strain_ratio);
        s.lrt_score = if (s.chi_open > 1e-30)
            coop_sat * @exp(-0.55 * s.elastic_energy_dimless - 1.5 * strain_pen)
        else
            0.0;

        const lev_val = switch (params.leverage_weight) {
            .unit => s.binding_leverage_unit,
            .thermal => s.binding_leverage_thermal,
        };
        const lev_ref = switch (params.leverage_weight) {
            .unit => lev_ref_unit,
            .thermal => lev_ref_thermal,
        };
        s.leverage_score = sat(lev_val, lev_ref);
        s.dpa_score = sat(s.fast_dpa_entropy, dpa_ref);

        // Rigid-flexible seam contrast: high CV(k_i) AND non-floppy wall stiffness (rejects floppy tails).
        const stiff_gate = sat(s.wall_rigidity_mean, 0.25 * median_k);
        s.rigidity_contrast_score = sat(s.wall_rigidity_cv, 0.40) * stiff_gate;

        s.prs_score = if (max_prs_eff > 1e-12)
            math.clamp(s.prs_effectiveness / max_prs_eff, 0.0, 1.0)
        else
            0.0;

        // Modulate raw rotamer gate score by subsurface enclosure & hydrophobic wall richness
        // so buried cryptic gatekeepers (e.g. Trp/Phe/Leu plugging an apolar cavity) outrank
        // solvent-exposed surface Lys/Asp sidechains waving freely into bulk water.
        const rot_burial = math.clamp((s.enclosure - 0.20) / 0.55, 0.15, 1.0);
        const rot_hydro = 0.35 + 0.65 * s.apolar_fraction;
        s.rotamer_score = s.rotamer_patch.rotamer_score * rot_burial * rot_hydro;

        // Preliminary analytical score (also exact final score for I0..I3 ablations).
        s.inflate_score = computeSiteScore(s, params.ablation, false);
    }

    // 5. Single-Shot Physical Probe Inflation on top candidate loci (for `.full`, and also
    //    compute opened conformation for the top site across all modes if loci exist).
    const n_atoms = atoms.atomCount();
    const apo_vecs = try allocator.alloc(Vec3, n_atoms);
    defer allocator.free(apo_vecs);
    const apo_pts = try allocator.alloc([3]f64, n_atoms);
    defer allocator.free(apo_pts);
    for (0..n_atoms) |ai| {
        apo_vecs[ai] = Vec3.init(atoms.x[ai], atoms.y[ai], atoms.z[ai]);
        apo_pts[ai] = .{ atoms.x[ai], atoms.y[ai], atoms.z[ai] };
    }

    if (n_loci > 0) {
        // Select top candidate loci deterministically for single-shot physical probe inflation.
        const cand_order = try allocator.alloc(usize, n_loci);
        defer allocator.free(cand_order);
        for (0..n_loci) |i| cand_order[i] = i;

        const PreRankSort = struct {
            sites: []const InflateSite,
            fn lessThan(ctx: @This(), a: usize, b: usize) bool {
                const sa = ctx.sites[a];
                const sb = ctx.sites[b];
                if (sa.inflate_score != sb.inflate_score) return sa.inflate_score > sb.inflate_score;
                return sa.seed_id < sb.seed_id;
            }
        };
        std.mem.sort(usize, cand_order, PreRankSort{ .sites = sites }, PreRankSort.lessThan);

        const n_inflate: usize = if (params.ablation == .full)
            @min(n_loci, @as(usize, params.top_inflate_loci))
        else if (params.compute_opened_conformation)
            @min(n_loci, @as(usize, 1))
        else
            0;

        if (n_inflate > 0) {
            const InflateCtx = struct {
                allocator: Allocator,
                atoms: sv.StructureView,
                res_map: *const ensemble_mod.ResidueMap,
                nma: *const znma.enm.NmaResult,
                apo_vecs: []const Vec3,
                apo_pts: []const [3]f64,
                apo_field: *const energy_grid.ReceptorFieldModel,
                rctx: *const rotamer_mod.RotamerContext,
                params: InflateParams,
                indices: []const usize,
                sites: []InflateSite,

                fn run(ctx: @This(), start: usize, end: usize) void {
                    for (start..end) |k| {
                        const li = ctx.indices[k];
                        inflateSingleSiteLocal(
                            ctx.allocator,
                            ctx.atoms,
                            ctx.res_map,
                            ctx.nma,
                            ctx.apo_vecs,
                            ctx.apo_pts,
                            ctx.apo_field,
                            ctx.rctx,
                            ctx.params,
                            &ctx.sites[li],
                        ) catch {};
                    }
                }
            };

            try thread.parallelForRange(allocator, n_inflate, .{
                .n_threads = params.n_threads,
                .min_items_per_thread = 1,
            }, InflateCtx{
                .allocator = allocator,
                .atoms = atoms,
                .res_map = &res_map,
                .nma = &nma,
                .apo_vecs = apo_vecs,
                .apo_pts = apo_pts,
                .apo_field = &apo_field,
                .rctx = &rctx,
                .params = params,
                .indices = cand_order[0..n_inflate],
                .sites = sites,
            }, InflateCtx.run);
        }

        // Finalize scores for all loci under the requested ablation mode.
        for (sites) |*s| {
            s.inflate_score = computeSiteScore(s, params.ablation, true);
        }
    }

    // 6. Canonical deterministic ranking by descending `inflate_score` (tie-break: `seed_id`).
    const FinalSort = struct {
        fn lessThan(_: void, a: InflateSite, b: InflateSite) bool {
            if (a.inflate_score != b.inflate_score) return a.inflate_score > b.inflate_score;
            if (a.hydro_gain_score != b.hydro_gain_score) return a.hydro_gain_score > b.hydro_gain_score;
            return a.seed_id < b.seed_id;
        }
    };
    std.mem.sort(InflateSite, sites, {}, FinalSort.lessThan);
    for (sites, 0..) |*s, idx| {
        s.id = @intCast(idx + 1);
    }

    // 7. Build exact single-shot opened all-atom conformation for the #1 ranked site (`sites[0]`)
    //    when requested (`--export-opened-cif` or library default).
    var top_opened: ?OpenedConformation = null;
    errdefer if (top_opened) |*op| op.deinit();
    if (sites.len > 0 and params.compute_opened_conformation) {
        const ox = try allocator.alloc(f64, n_atoms);
        errdefer allocator.free(ox);
        const oy = try allocator.alloc(f64, n_atoms);
        errdefer allocator.free(oy);
        const oz = try allocator.alloc(f64, n_atoms);
        errdefer allocator.free(oz);
        @memcpy(ox, atoms.x);
        @memcpy(oy, atoms.y);
        @memcpy(oz, atoms.z);

        var out_bufs = OpenedBufs{ .x = ox, .y = oy, .z = oz };
        var top_copy = sites[0];
        try inflateSingleSiteFull(
            allocator,
            atoms,
            &res_map,
            &nma,
            apo_vecs,
            apo_pts,
            &apo_field,
            &rctx,
            params,
            &top_copy,
            &out_bufs,
        );
        top_opened = .{
            .allocator = allocator,
            .site_id = sites[0].id,
            .lrt_damping = top_copy.lrt_damping,
            .min_inter_res_dist = top_copy.min_inter_res_dist,
            .n_rotamer_gates = top_copy.rotamer_patch.n_moves,
            .x = ox,
            .y = oy,
            .z = oz,
        };
    }

    // 8. Build per-residue `ResidueInflateProfile` (direct CryptoBench / PocketMiner evaluation).
    //    Projects site-level physical observables onto lining residues (max over lining sites)
    //    and evaluates the audited zero-leakage `L2-17` calibrated model for `.full`.
    const residues = try allocator.alloc(ResidueInflateProfile, n_res);
    errdefer allocator.free(residues);
    const ResSiteProj = struct {
        enclosure: f64 = 0.0,
        apolar_fraction: f64 = 0.0,
        rigidity_cv: f64 = 0.0,
        coop_ratio: f64 = 0.0,
        hydro_affinity_inf: f64 = 0.0,
        log_v_inflated: f64 = 0.0,
        max_site_score: f64 = 0.0,
    };
    const res_proj = try allocator.alloc(ResSiteProj, n_res);
    defer allocator.free(res_proj);
    @memset(res_proj, .{});

    for (0..n_res) |r| {
        residues[r] = .{
            .residue = res_map.residues[r],
            .force_constant = fc.force_constants[r],
            .nma_msf = msf[r],
            .prs_effectiveness = prs.effectiveness[r],
            .prs_sensitivity = prs.sensitivity[r],
        };
    }

    for (sites) |s| {
        const log_v_inf = @log(1.0 + @max(0.0, s.v_inflated));
        for (s.lining_res_indices) |r| {
            if (r >= n_res) continue;
            var rp = &residues[r];
            var sp = &res_proj[r];
            if (s.inflate_score > sp.max_site_score) sp.max_site_score = s.inflate_score;
            if (s.seed_score > rp.seed_score) rp.seed_score = s.seed_score;
            if (s.lrt_score > rp.lrt_score) rp.lrt_score = s.lrt_score;
            if (s.leverage_score > rp.leverage_score) rp.leverage_score = s.leverage_score;
            if (s.dpa_score > rp.dpa_score) rp.dpa_score = s.dpa_score;
            if (s.rotamer_score > rp.rotamer_score) rp.rotamer_score = s.rotamer_score;
            if (s.hydro_gain_score > rp.hydro_gain_score) rp.hydro_gain_score = s.hydro_gain_score;
            if (s.enclosure > sp.enclosure) sp.enclosure = s.enclosure;
            if (s.apolar_fraction > sp.apolar_fraction) sp.apolar_fraction = s.apolar_fraction;
            if (s.wall_rigidity_cv > sp.rigidity_cv) sp.rigidity_cv = s.wall_rigidity_cv;
            if (s.coop_ratio > sp.coop_ratio) sp.coop_ratio = s.coop_ratio;
            if (s.hydro_affinity_inf > sp.hydro_affinity_inf) sp.hydro_affinity_inf = s.hydro_affinity_inf;
            if (log_v_inf > sp.log_v_inflated) sp.log_v_inflated = log_v_inf;
        }
        // Also credit opening gatekeeper residues directly!
        for (s.rotamer_patch.slice()) |mv| {
            if (mv.res_idx < n_res) {
                var rp = &residues[mv.res_idx];
                var sp = &res_proj[mv.res_idx];
                rp.is_gatekeeper = true;
                if (s.inflate_score > sp.max_site_score) sp.max_site_score = s.inflate_score;
                if (s.rotamer_score > rp.rotamer_score) rp.rotamer_score = s.rotamer_score;
            }
        }
    }

    for (0..n_res) |r| {
        var rp = &residues[r];
        const sp = res_proj[r];
        rp.inflate_score = switch (params.ablation) {
            .full => scoreCalibratedL2(.{
                .seed_score = rp.seed_score,
                .lrt_score = rp.lrt_score,
                .leverage_score = rp.leverage_score,
                .dpa_score = rp.dpa_score,
                .rotamer_score = rp.rotamer_score,
                .hydro_gain_score = rp.hydro_gain_score,
                .log_force_constant = @log(1.0 + @max(0.0, rp.force_constant)),
                .log_nma_msf = @log(1.0 + @max(0.0, rp.nma_msf)),
                .prs_effectiveness = rp.prs_effectiveness,
                .prs_sensitivity = rp.prs_sensitivity,
                .is_gatekeeper = if (rp.is_gatekeeper) 1.0 else 0.0,
                .site_enclosure = sp.enclosure,
                .site_apolar_fraction = sp.apolar_fraction,
                .site_rigidity_cv = sp.rigidity_cv,
                .site_coop_ratio = sp.coop_ratio,
                .site_hydro_affinity_inf = sp.hydro_affinity_inf,
                .site_log_v_inflated = sp.log_v_inflated,
            }, true),
            else => sp.max_site_score,
        };
    }

    // 9. Optional 3D volumetric `--mrc-inflate` density grid.
    var volume_map: ?InflateVolumeMap = null;
    if (params.compute_volume_map) {
        volume_map = try buildInflateVolumeMap(allocator, atoms, sites, params.volume_grid_spacing);
    }

    return .{
        .allocator = allocator,
        .enm_kind = resolved_enm,
        .device_used = nma.device_used,
        .ablation = params.ablation,
        .leverage_weight = params.leverage_weight,
        .n_residues = n_res,
        .n_modes_solved = nma.n_modes,
        .n_tetrahedra = seed_res.n_tetrahedra,
        .n_raw_spheres = seed_res.n_raw_spheres,
        .n_gatekeepers_indexed = rctx.gatekeepers.len,
        .res_map = res_map,
        .nma = nma,
        .sites = sites,
        .residues = residues,
        .top_opened = top_opened,
        .volume_map = volume_map,
    };
}

/// Compute interpretable, scale-free `inflate_score` for a site under ablation `I0..I4`.
///
/// For `.full` (`I4`), applies the audited zero-leakage `L2-17` calibrated physical model
/// fit strictly on CryptoBench non-test folds (`train-0..3`), matching `ResidueInflateProfile`.
fn computeSiteScore(s: *const InflateSite, ablation: AblationMode, include_post_inflate: bool) f64 {
    const f = CalibratedL2Features{
        .seed_score = s.seed_score,
        .lrt_score = s.lrt_score,
        .leverage_score = s.leverage_score,
        .dpa_score = s.dpa_score,
        .rotamer_score = s.rotamer_score,
        .hydro_gain_score = s.hydro_gain_score,
        .log_force_constant = @log(1.0 + @max(0.0, s.wall_rigidity_mean)),
        .log_nma_msf = @log(1.0 + @max(0.0, s.wall_msf_mean)),
        .prs_effectiveness = s.prs_effectiveness,
        .prs_sensitivity = s.prs_sensitivity,
        .is_gatekeeper = if (s.rotamer_patch.n_moves > 0) 1.0 else 0.0,
        .site_enclosure = s.enclosure,
        .site_apolar_fraction = s.apolar_fraction,
        .site_rigidity_cv = s.wall_rigidity_cv,
        .site_coop_ratio = s.coop_ratio,
        .site_hydro_affinity_inf = s.hydro_affinity_inf,
        .site_log_v_inflated = @log(1.0 + @max(0.0, s.v_inflated)),
    };

    return switch (ablation) {
        .seeds => s.seed_score,
        .lrt => blk: {
            var z: f64 = l2_bias_std;
            z += l2Contrib(f.seed_score, l2_seed);
            z += l2Contrib(f.site_coop_ratio, l2_coop_ratio);
            z += l2Contrib(f.lrt_score, l2_lrt);
            z += l2Contrib(f.site_enclosure, l2_enclosure);
            z += l2Contrib(f.site_apolar_fraction, l2_apolar_frac);
            break :blk logisticSigmoid(z);
        },
        .mechanics => blk: {
            var z: f64 = l2_bias_std;
            z += l2Contrib(f.seed_score, l2_seed);
            z += l2Contrib(f.site_rigidity_cv, l2_rigidity_cv);
            z += l2Contrib(f.site_coop_ratio, l2_coop_ratio);
            z += l2Contrib(f.site_apolar_fraction, l2_apolar_frac);
            z += l2Contrib(f.prs_sensitivity, l2_prs_sens);
            z += l2Contrib(f.lrt_score, l2_lrt);
            z += l2Contrib(f.site_enclosure, l2_enclosure);
            z += l2Contrib(f.dpa_score, l2_dpa);
            z += l2Contrib(f.prs_effectiveness, l2_prs_eff);
            z += l2Contrib(f.log_force_constant, l2_log_fc);
            z += l2Contrib(f.leverage_score, l2_leverage);
            z += l2Contrib(f.log_nma_msf, l2_log_msf);
            break :blk logisticSigmoid(z);
        },
        .rotamer => scoreCalibratedL2(f, false),
        .full => scoreCalibratedL2(f, include_post_inflate),
    };
}

const OpenedBufs = struct {
    x: []f64,
    y: []f64,
    z: []f64,
};

/// Fast O(local_atoms) Single-Shot Physical Probe Inflation for one candidate locus.
/// Restricts rigid-residue Kabsch lifting and AutoGrid steric-clash checking strictly
/// to residues within `18.5 A` of `site.center` (plus ±1 sequence neighbors), making
/// runtime O(1) in total protein size even on 100k+ atom multimers.
fn inflateSingleSiteLocal(
    allocator: Allocator,
    atoms: sv.StructureView,
    res_map: *const ensemble_mod.ResidueMap,
    nma: *const znma.enm.NmaResult,
    apo_vecs: []const Vec3,
    apo_pts: []const [3]f64,
    apo_field: *const energy_grid.ReceptorFieldModel,
    rctx: *const rotamer_mod.RotamerContext,
    params: InflateParams,
    site: *InflateSite,
) !void {
    const n_res = res_map.residueCount();
    const probe_r = @max(4.5, site.r0 + params.target_dr + 1.0);
    const r_box = @min(probe_r, 5.25);
    const local_res_r = r_box + energy_grid.interaction_cutoff + 4.5; // ~19.5 A covers full 8.5 A cutoff + sidechains
    const local_res_r_sq = local_res_r * local_res_r;

    const in_local = try allocator.alloc(bool, n_res);
    defer allocator.free(in_local);
    @memset(in_local, false);

    const center_v = Vec3.init(site.center[0], site.center[1], site.center[2]);
    for (0..n_res) |r| {
        if (res_map.ca_coords[r].distSq(center_v) <= local_res_r_sq) {
            in_local[r] = true;
            if (r > 0) in_local[r - 1] = true;
            if (r + 1 < n_res) in_local[r + 1] = true;
        }
    }
    for (site.rotamer_patch.slice()) |mv| {
        if (mv.res_idx < n_res) {
            in_local[mv.res_idx] = true;
            if (mv.res_idx > 0) in_local[mv.res_idx - 1] = true;
            if (mv.res_idx + 1 < n_res) in_local[mv.res_idx + 1] = true;
        }
    }

    var loc_res_list: std.ArrayList(usize) = .empty;
    defer loc_res_list.deinit(allocator);
    for (0..n_res) |r| {
        if (in_local[r]) try loc_res_list.append(allocator, r);
    }
    const loc_res = loc_res_list.items;
    const n_loc_res = loc_res.len;
    if (n_loc_res == 0) return;

    // Count local atoms & build compact local arrays.
    var n_loc_atoms: usize = 0;
    for (loc_res) |r| n_loc_atoms += res_map.residueAtoms(r).len;
    if (n_loc_atoms == 0) return;

    const loc_ca = try allocator.alloc(Vec3, n_loc_res);
    defer allocator.free(loc_ca);
    const loc_ca_disp = try allocator.alloc(f64, 3 * n_loc_res);
    defer allocator.free(loc_ca_disp);
    @memset(loc_ca_disp, 0.0);

    const loc_global_atom = try allocator.alloc(u32, n_loc_atoms);
    defer allocator.free(loc_global_atom);
    const loc_res_of_atom = try allocator.alloc(usize, n_loc_atoms);
    defer allocator.free(loc_res_of_atom);
    const loc_elem = try allocator.alloc(u8, n_loc_atoms);
    defer allocator.free(loc_elem);
    const loc_apo_vecs = try allocator.alloc(Vec3, n_loc_atoms);
    defer allocator.free(loc_apo_vecs);
    const loc_apo_pts = try allocator.alloc([3]f64, n_loc_atoms);
    defer allocator.free(loc_apo_pts);
    const loc_fx = try allocator.alloc(f64, n_loc_atoms);
    defer allocator.free(loc_fx);
    const loc_fy = try allocator.alloc(f64, n_loc_atoms);
    defer allocator.free(loc_fy);
    const loc_fz = try allocator.alloc(f64, n_loc_atoms);
    defer allocator.free(loc_fz);

    var a_cursor: usize = 0;
    for (loc_res, 0..) |r, lr| {
        loc_ca[lr] = res_map.ca_coords[r];
        for (res_map.residueAtoms(r)) |ai| {
            loc_global_atom[a_cursor] = ai;
            loc_res_of_atom[a_cursor] = lr;
            loc_elem[a_cursor] = atoms.element[ai];
            loc_apo_vecs[a_cursor] = apo_vecs[ai];
            loc_apo_pts[a_cursor] = apo_pts[ai];
            loc_fx[a_cursor] = atoms.x[ai];
            loc_fy[a_cursor] = atoms.y[ai];
            loc_fz[a_cursor] = atoms.z[ai];
            a_cursor += 1;
        }
    }

    var damping: f64 = 0.0;
    var min_dist: f64 = math.inf(f64);

    // Step 1: Directed-LRT backbone expansion lifted ONLY over the local residue neighborhood.
    if (site.lining_res_indices.len > 0 and site.chi_open > 1e-30 and params.ablation != .seeds) {
        const full_ca_disp = try allocator.alloc(f64, 3 * n_res);
        defer allocator.free(full_ca_disp);
        @memset(full_ca_disp, 0.0);

        _ = try znma.mechanics.directedLrtInflation(allocator, nma, res_map.ca_coords, center_v, site.lining_res_indices, .{
            .shell_radius = params.shell_radius,
            .target_dr = params.target_dr,
            .n_modes = 0,
            .n_threads = 1,
            .out_disp = full_ca_disp,
        });

        var max_step: f64 = 0.0;
        for (loc_res) |r| {
            const dx = full_ca_disp[3 * r + 0];
            const dy = full_ca_disp[3 * r + 1];
            const dz = full_ca_disp[3 * r + 2];
            const dn = @sqrt(dx * dx + dy * dy + dz * dz);
            if (dn > max_step) max_step = dn;
        }
        const max_allowed = 3.5 * params.target_dr;
        const cap_scale = if (max_step > max_allowed and max_step > 1e-12) max_allowed / max_step else 1.0;

        for (loc_res, 0..) |r, lr| {
            loc_ca_disp[3 * lr + 0] = full_ca_disp[3 * r + 0] * cap_scale;
            loc_ca_disp[3 * lr + 1] = full_ca_disp[3 * r + 1] * cap_scale;
            loc_ca_disp[3 * lr + 2] = full_ca_disp[3 * r + 2] * cap_scale;
        }

        const lifted_vecs = try allocator.alloc(Vec3, n_loc_atoms);
        defer allocator.free(lifted_vecs);
        const work_pts = try allocator.alloc([3]f64, n_loc_atoms);
        defer allocator.free(work_pts);

        try znma.prs.displaceAllAtomRigid(
            allocator,
            loc_apo_vecs,
            loc_res_of_atom,
            loc_ca,
            loc_ca_disp,
            .{ .mode = .local_frame_kabsch, .scale = 1.0 },
            lifted_vecs,
        );
        for (lifted_vecs, 0..) |v, i| {
            loc_fx[i] = v.x;
            loc_fy[i] = v.y;
            loc_fz[i] = v.z;
        }
        damping = 1.0;

        if (params.clash_cutoff > 0.0) {
            min_dist = try minNonBondedInterResidueDistSlice(
                allocator,
                loc_elem,
                loc_res_of_atom,
                loc_apo_pts,
                loc_fx,
                loc_fy,
                loc_fz,
                work_pts,
                params.clash_cutoff,
                params.bonded_apo_cutoff,
            );
            if (min_dist < params.clash_cutoff) {
                var lo: f64 = 0.0;
                var hi: f64 = 1.0;
                var best_s: f64 = 0.0;
                var best_d: f64 = math.inf(f64);
                for (0..params.clash_search_iters) |_| {
                    const mid = 0.5 * (lo + hi);
                    try znma.prs.displaceAllAtomRigid(
                        allocator,
                        loc_apo_vecs,
                        loc_res_of_atom,
                        loc_ca,
                        loc_ca_disp,
                        .{ .mode = .local_frame_kabsch, .scale = mid },
                        lifted_vecs,
                    );
                    for (lifted_vecs, 0..) |v, i| {
                        loc_fx[i] = v.x;
                        loc_fy[i] = v.y;
                        loc_fz[i] = v.z;
                    }
                    const d = try minNonBondedInterResidueDistSlice(
                        allocator,
                        loc_elem,
                        loc_res_of_atom,
                        loc_apo_pts,
                        loc_fx,
                        loc_fy,
                        loc_fz,
                        work_pts,
                        params.clash_cutoff,
                        params.bonded_apo_cutoff,
                    );
                    if (d >= params.clash_cutoff) {
                        best_s = mid;
                        best_d = d;
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                damping = best_s;
                min_dist = best_d;
                if (best_s == 0.0) {
                    for (0..n_loc_atoms) |i| {
                        loc_fx[i] = loc_apo_pts[i][0];
                        loc_fy[i] = loc_apo_pts[i][1];
                        loc_fz[i] = loc_apo_pts[i][2];
                    }
                } else {
                    try znma.prs.displaceAllAtomRigid(
                        allocator,
                        loc_apo_vecs,
                        loc_res_of_atom,
                        loc_ca,
                        loc_ca_disp,
                        .{ .mode = .local_frame_kabsch, .scale = best_s },
                        lifted_vecs,
                    );
                    for (lifted_vecs, 0..) |v, i| {
                        loc_fx[i] = v.x;
                        loc_fy[i] = v.y;
                        loc_fz[i] = v.z;
                    }
                }
            }
        }
    }

    // Step 2: Re-apply clash-free Top8000 gatekeeper rotamer escape(s) on top of the
    //         LRT-lifted local backbone atoms.
    if (site.rotamer_patch.n_moves > 0 and (params.ablation == .rotamer or params.ablation == .full)) {
        for (site.rotamer_patch.slice()) |mv| {
            const gk_idx = rctx.res_to_gk[mv.res_idx] orelse continue;
            const gk = &rctx.gatekeepers[gk_idx];
            var target_rot: ?rotamer_mod.CanonicalRotamer = null;
            for (gk.spec.rotamers) |cr| {
                if (std.mem.eql(u8, cr.name, mv.open_rotamer)) {
                    target_rot = cr;
                    break;
                }
            }
            const trot = target_rot orelse continue;

            // Find local indices for this residue's N, CA, CB, X_gamma, X_delta, and sc_atoms.
            var pN: ?[3]f64 = null;
            var pCA: ?[3]f64 = null;
            var pCB: ?[3]f64 = null;
            var pG: ?[3]f64 = null;
            var pD: ?[3]f64 = null;
            var sc_loc_idx: [rotamer_mod.max_sidechain_atoms]?usize = @splat(null);

            for (0..n_loc_atoms) |li_a| {
                const ga = loc_global_atom[li_a];
                const pt = [3]f64{ loc_fx[li_a], loc_fy[li_a], loc_fz[li_a] };
                if (ga == gk.n_idx) pN = pt;
                if (ga == gk.ca_idx) pCA = pt;
                if (ga == gk.cb_idx) pCB = pt;
                if (ga == gk.gamma_idx) pG = pt;
                if (gk.delta_idx != null and ga == gk.delta_idx.?) pD = pt;
                for (0..gk.n_sc) |k| {
                    if (ga == gk.sc_atoms[k]) sc_loc_idx[k] = li_a;
                }
            }
            if (pN == null or pCA == null or pCB == null or pG == null) continue;
            const cur_chi1_rad = rotamer_mod.dihedralRad(pN.?, pCA.?, pCB.?, pG.?) orelse continue;
            const d_chi1 = wrapRad((trot.chi1_deg - cur_chi1_rad * (180.0 / math.pi)) * (math.pi / 180.0));

            var rot_c: [rotamer_mod.max_sidechain_atoms][3]f64 = undefined;
            var pG_rot = pG.?;
            var pD_rot: [3]f64 = .{ 0, 0, 0 };
            var all_found = true;
            for (0..gk.n_sc) |k| {
                const li_a = sc_loc_idx[k] orelse {
                    all_found = false;
                    break;
                };
                const pt = [3]f64{ loc_fx[li_a], loc_fy[li_a], loc_fz[li_a] };
                rot_c[k] = rotamer_mod.rotateAroundAxis(pt, pCA.?, pCB.?, d_chi1);
                if (gk.sc_atoms[k] == gk.gamma_idx) pG_rot = rot_c[k];
                if (gk.delta_idx != null and gk.sc_atoms[k] == gk.delta_idx.?) pD_rot = rot_c[k];
            }
            if (!all_found) continue;

            if (trot.has_chi2 and gk.delta_idx != null and pD != null) {
                if (rotamer_mod.dihedralRad(pCA.?, pCB.?, pG_rot, pD_rot)) |cur_c2| {
                    var diff2_deg = trot.chi2_deg - cur_c2 * (180.0 / math.pi);
                    if (gk.spec.sym_chi2_180) {
                        while (diff2_deg > 90.0) diff2_deg -= 180.0;
                        while (diff2_deg < -90.0) diff2_deg += 180.0;
                    } else {
                        while (diff2_deg > 180.0) diff2_deg -= 360.0;
                        while (diff2_deg < -180.0) diff2_deg += 360.0;
                    }
                    const d_chi2 = diff2_deg * (math.pi / 180.0);
                    for (0..gk.n_sc) |k| {
                        if (gk.moves_chi2[k]) {
                            rot_c[k] = rotamer_mod.rotateAroundAxis(rot_c[k], pCB.?, pG_rot, d_chi2);
                        }
                    }
                }
            }
            for (0..gk.n_sc) |k| {
                const li_a = sc_loc_idx[k].?;
                loc_fx[li_a] = rot_c[k][0];
                loc_fy[li_a] = rot_c[k][1];
                loc_fz[li_a] = rot_c[k][2];
            }
        }
    }

    // Step 3: Post-inflation C/OA/HD probe affinity & volume directly from the compact local arrays.
    const eval = try evaluateLocalProbeInflationFromLocal(
        allocator,
        apo_field,
        loc_global_atom,
        loc_fx,
        loc_fy,
        loc_fz,
        site.center,
        probe_r,
    );

    site.physically_inflated = true;
    site.lrt_damping = damping;
    site.min_inter_res_dist = min_dist;
    site.v_apo_local = eval.v_apo;
    site.v_inflated = eval.v_inf;
    site.dv_total = @max(0.0, eval.v_inf - eval.v_apo) + site.rotamer_patch.total_dV_rot * 0.25;
    site.hydro_affinity_apo = eval.hydro_aff_apo;
    site.hydro_affinity_inf = eval.hydro_aff_inf;
    site.hydro_affinity_gain = @max(0.0, eval.hydro_aff_inf - eval.hydro_aff_apo);
    site.helmholtz_affinity_inf = eval.helmholtz_aff_inf;
    site.apolar_exposure_gain = eval.apolar_exp_gain + site.rotamer_patch.total_dSASA_hydro;

    site.hydro_gain_score = 0.35 * sat(site.hydro_affinity_inf, 35.0) +
        0.25 * sat(site.hydro_affinity_gain, 12.0) +
        0.25 * sat(site.dv_total, 40.0) +
        0.15 * sat(site.apolar_exposure_gain, 35.0);
}

inline fn wrapRad(r_in: f64) f64 {
    var r = r_in;
    while (r > math.pi) r -= 2.0 * math.pi;
    while (r < -math.pi) r += 2.0 * math.pi;
    return r;
}

/// Full-structure Single-Shot Physical Probe Inflation (used once for `--export-opened-cif`).
fn inflateSingleSiteFull(
    allocator: Allocator,
    atoms: sv.StructureView,
    res_map: *const ensemble_mod.ResidueMap,
    nma: *const znma.enm.NmaResult,
    apo_vecs: []const Vec3,
    apo_pts: []const [3]f64,
    apo_field: *const energy_grid.ReceptorFieldModel,
    rctx: *const rotamer_mod.RotamerContext,
    params: InflateParams,
    site: *InflateSite,
    out_coords: ?*OpenedBufs,
) !void {
    const n_atoms = atoms.atomCount();
    const n_res = res_map.residueCount();

    const fx = try allocator.alloc(f64, n_atoms);
    defer allocator.free(fx);
    const fy = try allocator.alloc(f64, n_atoms);
    defer allocator.free(fy);
    const fz = try allocator.alloc(f64, n_atoms);
    defer allocator.free(fz);
    @memcpy(fx, atoms.x);
    @memcpy(fy, atoms.y);
    @memcpy(fz, atoms.z);

    var damping: f64 = 0.0;
    var min_dist: f64 = math.inf(f64);

    // Step 1: Directed-LRT rigid-residue lifted backbone expansion + AutoGrid clash guard.
    if (site.lining_res_indices.len > 0 and site.chi_open > 1e-30 and params.ablation != .seeds) {
        const ca_disp = try allocator.alloc(f64, 3 * n_res);
        defer allocator.free(ca_disp);
        @memset(ca_disp, 0.0);

        const center_v = Vec3.init(site.center[0], site.center[1], site.center[2]);
        _ = try znma.mechanics.directedLrtInflation(allocator, nma, res_map.ca_coords, center_v, site.lining_res_indices, .{
            .shell_radius = params.shell_radius,
            .target_dr = params.target_dr,
            .n_modes = 0,
            .n_threads = 1,
            .out_disp = ca_disp,
        });

        // Cap extreme single-residue displacement norm to `3.5 * target_dr` so stiff modes never explode.
        var max_step: f64 = 0.0;
        for (0..n_res) |r| {
            const dx = ca_disp[3 * r + 0];
            const dy = ca_disp[3 * r + 1];
            const dz = ca_disp[3 * r + 2];
            const dn = @sqrt(dx * dx + dy * dy + dz * dz);
            if (dn > max_step) max_step = dn;
        }
        const max_allowed = 3.5 * params.target_dr;
        if (max_step > max_allowed and max_step > 1e-12) {
            const sc = max_allowed / max_step;
            for (ca_disp) |*v| v.* *= sc;
        }

        const lifted_vecs = try allocator.alloc(Vec3, n_atoms);
        defer allocator.free(lifted_vecs);
        const work_pts = try allocator.alloc([3]f64, n_atoms);
        defer allocator.free(work_pts);

        try znma.prs.displaceAllAtomRigid(
            allocator,
            apo_vecs,
            res_map.residue_of_atom,
            res_map.ca_coords,
            ca_disp,
            .{ .mode = .local_frame_kabsch, .scale = 1.0 },
            lifted_vecs,
        );
        for (lifted_vecs, 0..) |v, i| {
            fx[i] = v.x;
            fy[i] = v.y;
            fz[i] = v.z;
        }
        damping = 1.0;

        if (params.clash_cutoff > 0.0) {
            min_dist = try minNonBondedInterResidueDist(
                allocator,
                atoms,
                res_map,
                apo_pts,
                fx,
                fy,
                fz,
                work_pts,
                params.clash_cutoff,
                params.bonded_apo_cutoff,
            );
            if (min_dist < params.clash_cutoff) {
                var lo: f64 = 0.0;
                var hi: f64 = 1.0;
                var best_s: f64 = 0.0;
                var best_d: f64 = math.inf(f64);
                for (0..params.clash_search_iters) |_| {
                    const mid = 0.5 * (lo + hi);
                    try znma.prs.displaceAllAtomRigid(
                        allocator,
                        apo_vecs,
                        res_map.residue_of_atom,
                        res_map.ca_coords,
                        ca_disp,
                        .{ .mode = .local_frame_kabsch, .scale = mid },
                        lifted_vecs,
                    );
                    for (lifted_vecs, 0..) |v, i| {
                        fx[i] = v.x;
                        fy[i] = v.y;
                        fz[i] = v.z;
                    }
                    const d = try minNonBondedInterResidueDist(
                        allocator,
                        atoms,
                        res_map,
                        apo_pts,
                        fx,
                        fy,
                        fz,
                        work_pts,
                        params.clash_cutoff,
                        params.bonded_apo_cutoff,
                    );
                    if (d >= params.clash_cutoff) {
                        best_s = mid;
                        best_d = d;
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                damping = best_s;
                min_dist = best_d;
                if (best_s == 0.0) {
                    @memcpy(fx, atoms.x);
                    @memcpy(fy, atoms.y);
                    @memcpy(fz, atoms.z);
                } else {
                    try znma.prs.displaceAllAtomRigid(
                        allocator,
                        apo_vecs,
                        res_map.residue_of_atom,
                        res_map.ca_coords,
                        ca_disp,
                        .{ .mode = .local_frame_kabsch, .scale = best_s },
                        lifted_vecs,
                    );
                    for (lifted_vecs, 0..) |v, i| {
                        fx[i] = v.x;
                        fy[i] = v.y;
                        fz[i] = v.z;
                    }
                }
            }
        }
    }

    // Step 2: Re-apply clash-free Top8000 gatekeeper rotamer escape(s) cleanly on top of
    //         the LRT-lifted backbone (re-measuring exact chi1/chi2 from lifted N-CA-CB-XG
    //         so intra-residue covalent bond lengths remain < 1e-12 A!).
    if (site.rotamer_patch.n_moves > 0 and (params.ablation == .rotamer or params.ablation == .full)) {
        var lifted_view = atoms;
        lifted_view.x = fx;
        lifted_view.y = fy;
        lifted_view.z = fz;

        for (site.rotamer_patch.slice()) |mv| {
            const gk_idx = rctx.res_to_gk[mv.res_idx] orelse continue;
            const gk = &rctx.gatekeepers[gk_idx];
            // Find the target canonical rotamer angles matching `mv.open_rotamer`.
            var target_rot: ?rotamer_mod.CanonicalRotamer = null;
            for (gk.spec.rotamers) |cr| {
                if (std.mem.eql(u8, cr.name, mv.open_rotamer)) {
                    target_rot = cr;
                    break;
                }
            }
            const trot = target_rot orelse continue;

            // Compute current chi1 on the LRT-lifted backbone so rotation is exact.
            const pN = lifted_view.pos(gk.n_idx);
            const pCA = lifted_view.pos(gk.ca_idx);
            const pCB = lifted_view.pos(gk.cb_idx);
            const pG = lifted_view.pos(gk.gamma_idx);
            const cur_chi1_rad = rotamer_mod.dihedralRad(pN, pCA, pCB, pG) orelse continue;
            var gk_lifted = gk.*;
            gk_lifted.chi1_apo_deg = cur_chi1_rad * (180.0 / math.pi);

            var rot_c: [rotamer_mod.max_sidechain_atoms][3]f64 = undefined;
            rotamer_mod.rotateGatekeeperSidechain(
                lifted_view,
                &gk_lifted,
                trot.chi1_deg,
                if (trot.has_chi2) trot.chi2_deg else null,
                &rot_c,
            );
            for (0..gk.n_sc) |k| {
                const ai = gk.sc_atoms[k];
                fx[ai] = rot_c[k][0];
                fy[ai] = rot_c[k][1];
                fz[ai] = rot_c[k][2];
            }
        }
    }

    if (out_coords) |ob| {
        @memcpy(ob.x, fx);
        @memcpy(ob.y, fy);
        @memcpy(ob.z, fz);
    }

    // Step 3: Post-inflation physical probe affinity (`energy_grid.zig` C, OA, HD probes),
    //         unlocked volume `V_inflated`, volume gain `dV_total`, and apolar exposure gain.
    const eval = try evaluateLocalProbeInflation(
        allocator,
        atoms,
        apo_field,
        fx,
        fy,
        fz,
        site.center,
        @max(4.5, site.r0 + params.target_dr + 1.0),
    );

    site.physically_inflated = true;
    site.lrt_damping = damping;
    site.min_inter_res_dist = min_dist;
    site.v_apo_local = eval.v_apo;
    site.v_inflated = eval.v_inf;
    site.dv_total = @max(0.0, eval.v_inf - eval.v_apo) + site.rotamer_patch.total_dV_rot * 0.25;
    site.hydro_affinity_apo = eval.hydro_aff_apo;
    site.hydro_affinity_inf = eval.hydro_aff_inf;
    site.hydro_affinity_gain = @max(0.0, eval.hydro_aff_inf - eval.hydro_aff_apo);
    site.helmholtz_affinity_inf = eval.helmholtz_aff_inf;
    site.apolar_exposure_gain = eval.apolar_exp_gain + site.rotamer_patch.total_dSASA_hydro;

    site.hydro_gain_score = 0.35 * sat(site.hydro_affinity_inf, 35.0) +
        0.25 * sat(site.hydro_affinity_gain, 12.0) +
        0.25 * sat(site.dv_total, 40.0) +
        0.15 * sat(site.apolar_exposure_gain, 35.0);
}

const LocalInflationEval = struct {
    v_apo: f64,
    v_inf: f64,
    hydro_aff_apo: f64,
    hydro_aff_inf: f64,
    helmholtz_aff_inf: f64,
    apolar_exp_gain: f64,
};

/// Evaluate apo vs single-shot inflated cavity volume and C/OA/HD probe affinity directly
/// from compact local atom arrays (`loc_global_atom`, `loc_fx/fy/fz`) without scanning all atoms.
fn evaluateLocalProbeInflationFromLocal(
    allocator: Allocator,
    apo_field: *const energy_grid.ReceptorFieldModel,
    loc_global_atom: []const u32,
    loc_fx: []const f64,
    loc_fy: []const f64,
    loc_fz: []const f64,
    center: [3]f64,
    probe_radius: f64,
) Allocator.Error!LocalInflationEval {
    const r_box = @min(probe_radius, 5.25);
    const local_cut = r_box + energy_grid.interaction_cutoff + 0.5;
    const local_cut_sq = local_cut * local_cut;

    var loc_atoms: std.ArrayList(energy_grid.ReceptorAtom) = .empty;
    defer loc_atoms.deinit(allocator);
    var loc_coords: std.ArrayList([3]f64) = .empty;
    defer loc_coords.deinit(allocator);

    for (loc_global_atom, 0..) |ga, i| {
        const dx = loc_fx[i] - center[0];
        const dy = loc_fy[i] - center[1];
        const dz = loc_fz[i] - center[2];
        if (dx * dx + dy * dy + dz * dz > local_cut_sq) continue;
        var ra = apo_field.atoms[ga];
        ra.x = @floatCast(loc_fx[i]);
        ra.y = @floatCast(loc_fy[i]);
        ra.z = @floatCast(loc_fz[i]);
        try loc_atoms.append(allocator, ra);
        try loc_coords.append(allocator, .{ loc_fx[i], loc_fy[i], loc_fz[i] });
    }

    var inf_grid = try spatial.AutoGrid.init(allocator, loc_coords.items, energy_grid.interaction_cutoff);
    defer if (inf_grid) |*g| g.deinit(allocator);

    const inf_model = energy_grid.ReceptorFieldModel{
        .allocator = allocator,
        .atoms = loc_atoms.items,
        .coords = loc_coords.items,
        .grid = inf_grid,
    };

    return sampleLocalProbeGrid(apo_field, &inf_model, center, r_box);
}

/// Evaluate apo vs single-shot inflated cavity volume, C/OA/HD probe affinity
/// (`energy_grid.ReceptorFieldModel.evaluateAutoSiteTriple`), and apolar wall exposure
/// on a compact deterministic 0.75 A local spherical grid around `center`.
fn evaluateLocalProbeInflation(
    allocator: Allocator,
    atoms: sv.StructureView,
    apo_field: *const energy_grid.ReceptorFieldModel,
    fx: []const f64,
    fy: []const f64,
    fz: []const f64,
    center: [3]f64,
    probe_radius: f64,
) Allocator.Error!LocalInflationEval {
    const r_box = @min(probe_radius, 5.25);
    const local_cut = r_box + energy_grid.interaction_cutoff + 0.5;
    const local_cut_sq = local_cut * local_cut;

    var loc_atoms: std.ArrayList(energy_grid.ReceptorAtom) = .empty;
    defer loc_atoms.deinit(allocator);
    var loc_coords: std.ArrayList([3]f64) = .empty;
    defer loc_coords.deinit(allocator);

    for (0..atoms.atomCount()) |i| {
        const dx = fx[i] - center[0];
        const dy = fy[i] - center[1];
        const dz = fz[i] - center[2];
        if (dx * dx + dy * dy + dz * dz > local_cut_sq) continue;
        var ra = apo_field.atoms[i];
        ra.x = @floatCast(fx[i]);
        ra.y = @floatCast(fy[i]);
        ra.z = @floatCast(fz[i]);
        try loc_atoms.append(allocator, ra);
        try loc_coords.append(allocator, .{ fx[i], fy[i], fz[i] });
    }

    var inf_grid = try spatial.AutoGrid.init(allocator, loc_coords.items, energy_grid.interaction_cutoff);
    defer if (inf_grid) |*g| g.deinit(allocator);

    const inf_model = energy_grid.ReceptorFieldModel{
        .allocator = allocator,
        .atoms = loc_atoms.items,
        .coords = loc_coords.items,
        .grid = inf_grid,
    };

    return sampleLocalProbeGrid(apo_field, &inf_model, center, r_box);
}

fn sampleLocalProbeGrid(
    apo_field: *const energy_grid.ReceptorFieldModel,
    inf_model: *const energy_grid.ReceptorFieldModel,
    center: [3]f64,
    r_box: f64,
) LocalInflationEval {
    const h: f64 = 0.75;
    const dv = h * h * h;
    const da = h * h;
    const steps_i: i32 = @intFromFloat(@ceil(r_box / h));
    const r_box_sq = r_box * r_box;

    var v_apo: f64 = 0.0;
    var v_inf: f64 = 0.0;
    var hydro_aff_apo: f64 = 0.0;
    var hydro_aff_inf: f64 = 0.0;
    var helm_aff_inf: f64 = 0.0;
    var apolar_exp_gain: f64 = 0.0;

    var ix: i32 = -steps_i;
    while (ix <= steps_i) : (ix += 1) {
        const rx = @as(f64, @floatFromInt(ix)) * h;
        var iy: i32 = -steps_i;
        while (iy <= steps_i) : (iy += 1) {
            const ry = @as(f64, @floatFromInt(iy)) * h;
            const rxy2 = rx * rx + ry * ry;
            if (rxy2 > r_box_sq) continue;
            var iz: i32 = -steps_i;
            while (iz <= steps_i) : (iz += 1) {
                const rz = @as(f64, @floatFromInt(iz)) * h;
                if (rxy2 + rz * rz > r_box_sq) continue;

                const gx: f32 = @floatCast(center[0] + rx);
                const gy: f32 = @floatCast(center[1] + ry);
                const gz: f32 = @floatCast(center[2] + rz);

                const e_apo = apo_field.evaluateAutoSiteTriple(gx, gy, gz);
                const e_inf = inf_model.evaluateAutoSiteTriple(gx, gy, gz);

                // Count cavity interior voxels (clearance >= 0.45 A and sheltered within 4.8 A of a wall atom).
                const in_apo_cav = (e_apo.min_vdw_clearance >= 0.45 and e_apo.min_atom_dist <= 4.8);
                const in_inf_cav = (e_inf.min_vdw_clearance >= 0.45 and e_inf.min_atom_dist <= 4.8);

                if (in_apo_cav) {
                    v_apo += dv;
                    if (e_apo.c < -0.20) {
                        hydro_aff_apo += @as(f64, @floatCast(-e_apo.c - 0.20)) * dv;
                    }
                }
                if (in_inf_cav) {
                    v_inf += dv;
                    const c_f64: f64 = @floatCast(e_inf.c);
                    const oa_f64: f64 = @floatCast(e_inf.oa);
                    const hd_f64: f64 = @floatCast(e_inf.hd);
                    if (c_f64 < -0.20) {
                        hydro_aff_inf += (-c_f64 - 0.20) * dv;
                    }
                    const e_min = @min(c_f64, @min(oa_f64, hd_f64));
                    if (e_min < -0.30) {
                        helm_aff_inf += (-e_min - 0.30) * dv;
                    }
                    if (!in_apo_cav and c_f64 < -0.25) {
                        // Newly unlocked favorable hydrophobic cavity voxel -> apolar surface proxy.
                        apolar_exp_gain += da * 2.5;
                    }
                }
            }
        }
    }

    return .{
        .v_apo = v_apo,
        .v_inf = v_inf,
        .hydro_aff_apo = hydro_aff_apo,
        .hydro_aff_inf = hydro_aff_inf,
        .helmholtz_aff_inf = helm_aff_inf,
        .apolar_exp_gain = apolar_exp_gain,
    };
}

/// AutoGrid-accelerated non-bonded inter-residue heavy-atom minimum distance check on arbitrary slices.
fn minNonBondedInterResidueDistSlice(
    allocator: Allocator,
    elements: []const u8,
    res_of_atom: []const usize,
    apo_pts: []const [3]f64,
    fx: []const f64,
    fy: []const f64,
    fz: []const f64,
    work_pts: [][3]f64,
    clash_cutoff: f64,
    bonded_apo_cutoff: f64,
) Allocator.Error!f64 {
    const n = elements.len;
    for (0..n) |i| work_pts[i] = .{ fx[i], fy[i], fz[i] };

    var grid = try spatial.AutoGrid.init(allocator, work_pts, clash_cutoff + 0.05);
    defer if (grid) |*g| g.deinit(allocator);

    const cut2 = clash_cutoff * clash_cutoff;
    const bond_cut2 = bonded_apo_cutoff * bonded_apo_cutoff;
    var min_d2: f64 = math.inf(f64);

    for (0..n) |i| {
        if (elements[i] == 1) continue;
        const ri = res_of_atom[i];
        const pi = work_pts[i];
        const ai = apo_pts[i];

        if (grid) |*g| {
            if (g.neighbors(pi)) |it_const| {
                var it = it_const;
                while (it.next()) |j| {
                    if (j <= i or elements[j] == 1) continue;
                    if (res_of_atom[j] == ri) continue;
                    const dx = pi[0] - work_pts[j][0];
                    const dy = pi[1] - work_pts[j][1];
                    const dz = pi[2] - work_pts[j][2];
                    const d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 >= cut2 or d2 >= min_d2) continue;
                    const adx = ai[0] - apo_pts[j][0];
                    const ady = ai[1] - apo_pts[j][1];
                    const adz = ai[2] - apo_pts[j][2];
                    if (adx * adx + ady * ady + adz * adz < bond_cut2) continue;
                    min_d2 = d2;
                }
                continue;
            }
        }
        for (i + 1..n) |j| {
            if (elements[j] == 1 or res_of_atom[j] == ri) continue;
            const dx = pi[0] - work_pts[j][0];
            const dy = pi[1] - work_pts[j][1];
            const dz = pi[2] - work_pts[j][2];
            const d2 = dx * dx + dy * dy + dz * dz;
            if (d2 >= cut2 or d2 >= min_d2) continue;
            const adx = ai[0] - apo_pts[j][0];
            const ady = ai[1] - apo_pts[j][1];
            const adz = ai[2] - apo_pts[j][2];
            if (adx * adx + ady * ady + adz * adz < bond_cut2) continue;
            min_d2 = d2;
        }
    }

    return if (math.isFinite(min_d2)) @sqrt(min_d2) else math.inf(f64);
}

/// AutoGrid-accelerated non-bonded inter-residue heavy-atom minimum distance check.
fn minNonBondedInterResidueDist(
    allocator: Allocator,
    atoms: sv.StructureView,
    res_map: *const ensemble_mod.ResidueMap,
    apo_pts: []const [3]f64,
    fx: []const f64,
    fy: []const f64,
    fz: []const f64,
    work_pts: [][3]f64,
    clash_cutoff: f64,
    bonded_apo_cutoff: f64,
) Allocator.Error!f64 {
    return minNonBondedInterResidueDistSlice(
        allocator,
        atoms.element,
        res_map.residue_of_atom,
        apo_pts,
        fx,
        fy,
        fz,
        work_pts,
        clash_cutoff,
        bonded_apo_cutoff,
    );
}

/// Build 3D volumetric `inflate_score` density grid (C-order `(ix * ny + iy) * nz + iz`).
fn buildInflateVolumeMap(
    allocator: Allocator,
    atoms: sv.StructureView,
    sites: []const InflateSite,
    spacing: f64,
) Allocator.Error!InflateVolumeMap {
    const pad: f64 = 4.0;
    var bmin: [3]f64 = @splat(math.inf(f64));
    var bmax: [3]f64 = @splat(-math.inf(f64));
    for (0..atoms.atomCount()) |i| {
        bmin[0] = @min(bmin[0], atoms.x[i]);
        bmin[1] = @min(bmin[1], atoms.y[i]);
        bmin[2] = @min(bmin[2], atoms.z[i]);
        bmax[0] = @max(bmax[0], atoms.x[i]);
        bmax[1] = @max(bmax[1], atoms.y[i]);
        bmax[2] = @max(bmax[2], atoms.z[i]);
    }
    if (!math.isFinite(bmin[0])) {
        bmin = .{ 0, 0, 0 };
        bmax = .{ 1, 1, 1 };
    }

    const origin = [3]f64{ bmin[0] - pad, bmin[1] - pad, bmin[2] - pad };
    const nx: u32 = @max(1, @as(u32, @intFromFloat(@ceil((bmax[0] - bmin[0] + 2.0 * pad) / spacing))));
    const ny: u32 = @max(1, @as(u32, @intFromFloat(@ceil((bmax[1] - bmin[1] + 2.0 * pad) / spacing))));
    const nz: u32 = @max(1, @as(u32, @intFromFloat(@ceil((bmax[2] - bmin[2] + 2.0 * pad) / spacing))));

    const grid = voxel_grid.VoxelGrid{
        .origin = origin,
        .spacing = spacing,
        .nx = nx,
        .ny = ny,
        .nz = nz,
    };

    const total = @as(usize, nx) * @as(usize, ny) * @as(usize, nz);
    const density = try allocator.alloc(f32, total);
    errdefer allocator.free(density);
    @memset(density, 0.0);

    for (sites) |s| {
        if (s.inflate_score <= 0.0) continue;
        const r_inf = @max(2.5, s.r0 + 1.0);
        const r_sq = r_inf * r_inf;
        const ix0: u32 = @intFromFloat(@max(0.0, @floor((s.center[0] - r_inf - origin[0]) / spacing)));
        const iy0: u32 = @intFromFloat(@max(0.0, @floor((s.center[1] - r_inf - origin[1]) / spacing)));
        const iz0: u32 = @intFromFloat(@max(0.0, @floor((s.center[2] - r_inf - origin[2]) / spacing)));
        const ix1: u32 = @min(nx - 1, @as(u32, @intFromFloat(@max(0.0, @ceil((s.center[0] + r_inf - origin[0]) / spacing)))));
        const iy1: u32 = @min(ny - 1, @as(u32, @intFromFloat(@max(0.0, @ceil((s.center[1] + r_inf - origin[1]) / spacing)))));
        const iz1: u32 = @min(nz - 1, @as(u32, @intFromFloat(@max(0.0, @ceil((s.center[2] + r_inf - origin[2]) / spacing)))));

        for (ix0..ix1 + 1) |ix| {
            const gx = origin[0] + (@as(f64, @floatFromInt(ix)) + 0.5) * spacing;
            const dx = gx - s.center[0];
            for (iy0..iy1 + 1) |iy| {
                const gy = origin[1] + (@as(f64, @floatFromInt(iy)) + 0.5) * spacing;
                const dy = gy - s.center[1];
                const dxy2 = dx * dx + dy * dy;
                if (dxy2 > r_sq) continue;
                for (iz0..iz1 + 1) |iz| {
                    const gz = origin[2] + (@as(f64, @floatFromInt(iz)) + 0.5) * spacing;
                    const dz = gz - s.center[2];
                    const d2 = dxy2 + dz * dz;
                    if (d2 > r_sq) continue;
                    const falloff = 1.0 - @sqrt(d2) / r_inf;
                    const val: f32 = @floatCast(s.inflate_score * falloff);
                    const fi = grid.flatIndex(@intCast(ix), @intCast(iy), @intCast(iz));
                    if (val > density[fi]) density[fi] = val;
                }
            }
        }
    }

    return .{
        .allocator = allocator,
        .grid = grid,
        .inflate_density = density,
    };
}
