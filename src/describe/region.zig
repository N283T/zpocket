//! Ligand-Anchored, Residue-Anchored & De-Novo Multi-Physics Pocket Region Profiler
//! and Boundary-Free SAS Probability-Weighted Point Cloud Exporter (`zot fgw`).
//!
//! Computes a shared per-protein `ProteinProfileContext` ONCE (SASA grids, protein SASA,
//! SAS surface + 40-feature matrix, optional `ztopo.flow`/`tunnels`, optional `znma`
//! ENM mechanics/PRS/MSF + within-protein baselines, optional `sasrank`, optional
//! `inflate`), then profiles any number of regions (ligand 4.5 A / 6.0 A, explicit
//! residues, or de-novo `PocketCandidate`) in milliseconds with zero redundant work.

const std = @import("std");
const math = std.math;
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const thread = commons.thread;
const ztopo = @import("ztopo");
const znma = @import("znma");
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const desc_mod = @import("../model/descriptors.zig");
const amino_acid = @import("../chem/amino_acid.zig");
const sasa = @import("../geom/pocket_sasa.zig");
const shape_curv = @import("../geom/shape_curvature.zig");
const ensemble_mod = @import("../dyn/ensemble.zig");
const sasrank = @import("../sasrank/root.zig");
const inflate_mod = @import("../inflate/root.zig");

/// Explicit residue selector (matches `auth_asym_id` + `auth_seq_id`, with `label_*` fallback).
pub const ResidueSpec = struct {
    chain: []const u8,
    seq: i32,
    ins_code: u8 = 0,
};

/// Target pocket region specification.
pub const RegionTarget = union(enum) {
    /// 3D coordinates of ligand heavy atoms + lining cutoff (e.g. 4.5 A or 6.0 A).
    ligand_coords: struct {
        coords: []const [3]f64,
        cutoff: f64 = 4.5,
    },
    /// Explicit residue list (e.g. apo cryptic site or non-binding decoy patch).
    residues: []const ResidueSpec,
    /// Existing de-novo `PocketCandidate` (preserving its geometry, mouths, and tunnels).
    candidate: struct {
        pocket: *const candidate.PocketCandidate,
        spheres: []const candidate.AlphaSphere = &.{},
    },
};

/// Options controlling which physics modules are precomputed in `ProteinProfileContext`.
pub const ContextOptions = struct {
    enable_topo: bool = true,
    enable_tunnels: bool = true,
    enable_nma: bool = false,
    enable_sasrank: bool = true,
    enable_inflate: bool = false,
    /// Enable the 6 ENM/rotamer physics channels inside `sasrank` feature extraction.
    sasrank_physics: bool = false,
    /// SAS surface sampling density (default: 24 Fibonacci points per heavy atom).
    sas_points_per_atom: u32 = 24,
    /// ENM model (`auto`: `pfanm <= 600 res`, `rtb > 600 res`).
    enm_kind: ensemble_mod.EnmKind = .auto,
    rtb_threshold: u32 = 600,
    /// Compute device for `znma` (`auto|metal|cuda|cpu`).
    device: znma.enm.DeviceKind = .auto,
    /// Worker thread count (1 = sequential, deterministic for all N).
    n_threads: u32 = 1,
};

/// Topological & exit-tunnel metrics matched to a pocket region (`ztopo.flow` + `ztopo.tunnels`).
pub const TopoSummary = struct {
    matched: bool = false,
    is_void: bool = false,
    flow_sa_volume: f64 = 0.0,
    flow_sa_area: f64 = 0.0,
    mouth_count: u32 = 0,
    mouth_area: f64 = 0.0,
    h2_birth: ?f64 = null,
    h2_death: ?f64 = null,
    h2_persistence: ?f64 = null,
    tunnel_bottleneck: ?f64 = null,
    tunnel_length: ?f64 = null,
    tunnel_curvature: ?f64 = null,
};

/// ff14SB 4-probe interaction energies evaluated over pocket-lining SAS points.
pub const ProbeSummary = struct {
    n_points: u32 = 0,
    e_c_min: f64 = 0.0,
    e_c_mean: f64 = 0.0,
    e_oa_min: f64 = 0.0,
    e_oa_mean: f64 = 0.0,
    e_hd_min: f64 = 0.0,
    e_hd_mean: f64 = 0.0,
    e_elec_mean: f64 = 0.0,
    e_elec_min: f64 = 0.0,
    e_elec_max: f64 = 0.0,
    helmholtz_min: f64 = 0.0,
    helmholtz_mean: f64 = 0.0,
    helmholtz_sum: f64 = 0.0,
};

/// ENM mechanics & allostery summary (`znma`) reporting BOTH raw values AND
/// within-protein Z-score & percentile rank `[0, 1]`.
pub const NmaSummary = struct {
    computed: bool = false,
    force_constant_mean: f64 = 0.0,
    force_constant_z: f64 = 0.0,
    force_constant_rank: f64 = 0.5,
    /// Coefficient of variation `std(k_i) / mean(k_i)` of mechanical rigidity across pocket walls.
    rigidity_cv: f64 = 0.0,
    binding_leverage_unit: f64 = 0.0,
    binding_leverage_thermal: f64 = 0.0,
    binding_leverage_z: f64 = 0.0,
    binding_leverage_rank: f64 = 0.5,
    fast_dpa_entropy: f64 = 0.0,
    fast_dpa_z: f64 = 0.0,
    fast_dpa_rank: f64 = 0.5,
    prs_effectiveness_mean: f64 = 0.0,
    prs_effectiveness_z: f64 = 0.0,
    prs_effectiveness_rank: f64 = 0.5,
    prs_sensitivity_mean: f64 = 0.0,
    prs_sensitivity_z: f64 = 0.0,
    prs_sensitivity_rank: f64 = 0.5,
    msf_mean: f64 = 0.0,
    msf_z: f64 = 0.0,
    msf_rank: f64 = 0.5,
    lrt_chi_open: f64 = 0.0,
    lrt_coop_ratio: f64 = 0.0,
    lrt_local_strain_ratio: f64 = 0.0,
};

/// Cryptic & ligandability potential summary (`sasrank` + `inflate`).
pub const CrypticSummary = struct {
    sasrank_computed: bool = false,
    sasrank_ligand_max: f64 = 0.0,
    sasrank_ligand_mean: f64 = 0.0,
    sasrank_ligand_sum_p2: f64 = 0.0,
    sasrank_cryptic_max: f64 = 0.0,
    sasrank_cryptic_mean: f64 = 0.0,
    sasrank_cryptic_sum_p2: f64 = 0.0,
    inflate_computed: bool = false,
    inflate_score_max: f64 = 0.0,
    inflate_score_mean: f64 = 0.0,
    inflate_lrt_chi_open: f64 = 0.0,
    inflate_rotamer_gain: f64 = 0.0,
    inflate_dv_total: f64 = 0.0,
};

/// Complete multi-physics profile for a single pocket region.
pub const RegionProfile = struct {
    allocator: Allocator,
    centroid: [3]f64 = .{ 0, 0, 0 },
    aabb_min: [3]f64 = .{ 0, 0, 0 },
    aabb_max: [3]f64 = .{ 0, 0, 0 },
    bounding_radius: f64 = 0.0,
    n_lining_atoms: u32 = 0,
    n_lining_residues: u32 = 0,
    /// Number of distinct polymer chains lining the pocket (`>= 2` = quaternary interface).
    n_chains: u32 = 0,
    /// Lining atom indices into `StructureView`.
    lining_atoms: []u32 = &.{},
    /// Dual-numbered lining residues.
    lining_residues: []candidate.ResidueRef = &.{},
    /// Lining residue indices into `ResidueMap` (`0..n_res-1`).
    lining_res_indices: []usize = &.{},
    /// SAS surface point indices (`0..sas_surface.points.len-1`) belonging to this pocket.
    sas_point_indices: []u32 = &.{},
    /// Within-protein Z-score of lining atom B-factors.
    bfactor_z_mean: f64 = 0.0,
    aromatic_res_frac: f64 = 0.0,
    charged_res_frac: f64 = 0.0,
    hydrophobic_res_frac: f64 = 0.0,
    /// Count of classic metal-coordinating lining residues (HIS/CYS/ASP/GLU).
    metal_coord_res_count: u32 = 0,

    descriptors: desc_mod.PocketDescriptors = .{},
    topo: TopoSummary = .{},
    probes: ProbeSummary = .{},
    nma: NmaSummary = .{},
    cryptic: CrypticSummary = .{},

    pub fn deinit(self: *RegionProfile) void {
        if (self.lining_atoms.len > 0) self.allocator.free(self.lining_atoms);
        if (self.lining_residues.len > 0) self.allocator.free(self.lining_residues);
        if (self.lining_res_indices.len > 0) self.allocator.free(self.lining_res_indices);
        if (self.sas_point_indices.len > 0) self.allocator.free(self.sas_point_indices);
        self.* = undefined;
    }
};

/// Cached topological flow basin for fast region matching.
const CachedFlowBasin = struct {
    atoms: []u32,
    centroid: [3]f64,
    sa_volume: f64,
    sa_area: f64,
    is_void: bool,
    mouth_count: u32,
    mouth_area: f64,
    h2_birth: ?f64,
    h2_death: ?f64,
    tunnel_bottleneck: ?f64,
    tunnel_length: ?f64,
    tunnel_curvature: ?f64,

    fn deinit(self: *CachedFlowBasin, allocator: Allocator) void {
        if (self.atoms.len > 0) allocator.free(self.atoms);
    }
};

const CachedNma = struct {
    allocator: Allocator,
    nma: znma.enm.NmaResult,
    force_constants: []f64,
    prs_effectiveness: []f64,
    prs_sensitivity: []f64,
    msf: []f64,
    leverage_baseline: []f64,
    fast_dpa_baseline: []f64,

    fn deinit(self: *CachedNma) void {
        self.nma.deinit();
        self.allocator.free(self.force_constants);
        self.allocator.free(self.prs_effectiveness);
        self.allocator.free(self.prs_sensitivity);
        self.allocator.free(self.msf);
        self.allocator.free(self.leverage_baseline);
        self.allocator.free(self.fast_dpa_baseline);
        self.* = undefined;
    }
};

/// Shared per-protein precomputed context reused across all regions profiled on the same structure.
pub const ProteinProfileContext = struct {
    allocator: Allocator,
    atoms: sv.StructureView,
    sasa_atoms: sv.StructureView,
    opts: ContextOptions,

    res_map: ensemble_mod.ResidueMap,
    n_protein_res: u32,
    protein_sasa: f64,
    bfactor_mean: f64,
    bfactor_std: f64,

    sasa_grid: ?spatial.Grid = null,
    ray_grid: ?spatial.Grid = null,
    self_index: []u32,

    sas_surface: sasrank.SasSurface,
    sas_grid: ?spatial.AutoGrid = null,
    sas_features: sasrank.FeatureMatrix,
    sas_ligand_probs: ?[]f64 = null,
    sas_cryptic_probs: ?[]f64 = null,

    flow_basins: []CachedFlowBasin = &.{},
    nma_ctx: ?CachedNma = null,
    inflate_res: ?inflate_mod.InflateResult = null,

    pub fn init(
        allocator: Allocator,
        atoms: sv.StructureView,
        sasa_atoms: sv.StructureView,
        opts: ContextOptions,
    ) !ProteinProfileContext {
        atoms.validate();
        sasa_atoms.validate();

        var res_map = try ensemble_mod.extractResidueMap(allocator, atoms);
        errdefer res_map.deinit();

        var sasa_grid = try sasa.buildGridWithReach(allocator, sasa_atoms, 8.0);
        errdefer if (sasa_grid) |*g| g.deinit(allocator);

        const self_index = try sasa.selfIndex(allocator, atoms, sasa_atoms);
        errdefer allocator.free(self_index);

        var ray_grid = try sasa.buildGridWithReach(allocator, atoms, desc_mod.enclosure_grid_reach);
        errdefer if (ray_grid) |*rg| rg.deinit(allocator);

        const sasa_struct: sasa.Structure = .{
            .atoms = atoms,
            .sasa_atoms = sasa_atoms,
            .sasa_grid = if (sasa_grid) |*g| g else null,
            .self_index = self_index,
        };
        const protein_sasa = try sasa.calcProteinSasa(allocator, sasa_struct, opts.n_threads);
        const n_protein_res = try sasa.countUniqueResidues(allocator, atoms);

        // Protein-wide B-factor mean & std for within-protein Z-score.
        var bf_sum: f64 = 0.0;
        var bf_cnt: usize = 0;
        for (0..atoms.atomCount()) |i| {
            if (atoms.element[i] == 1) continue;
            const b = atoms.bfactor[i];
            if (math.isFinite(b)) {
                bf_sum += b;
                bf_cnt += 1;
            }
        }
        const bf_mean = if (bf_cnt > 0) bf_sum / @as(f64, @floatFromInt(bf_cnt)) else 0.0;
        var bf_var: f64 = 0.0;
        for (0..atoms.atomCount()) |i| {
            if (atoms.element[i] == 1) continue;
            const b = atoms.bfactor[i];
            if (math.isFinite(b)) {
                const d = b - bf_mean;
                bf_var += d * d;
            }
        }
        const bf_std = if (bf_cnt > 1) @sqrt(bf_var / @as(f64, @floatFromInt(bf_cnt))) else 0.0;

        // SAS surface + 40-feature matrix (34 static + optional 6 physics).
        var sas_surface = try sasrank.surface.generateSurface(allocator, atoms, &res_map, .{
            .probe_radius = 1.4,
            .points_per_atom = opts.sas_points_per_atom,
            .n_threads = opts.n_threads,
        });
        errdefer sas_surface.deinit();

        var sas_grid: ?spatial.AutoGrid = null;
        errdefer if (sas_grid) |*g| g.deinit(allocator);
        if (sas_surface.points.len >= 6) {
            const sc = try allocator.alloc([3]f64, sas_surface.points.len);
            defer allocator.free(sc);
            for (sas_surface.points, sc) |pt, *dst| dst.* = pt.pos();
            sas_grid = try spatial.AutoGrid.init(allocator, sc, 4.6);
        }

        var sas_features = try sasrank.features.extractFeatures(allocator, atoms, &res_map, &sas_surface, .{
            .enable_physics = opts.sasrank_physics,
            .enm_kind = opts.enm_kind,
            .rtb_threshold = opts.rtb_threshold,
            .device = opts.device,
            .n_threads = opts.n_threads,
        });
        errdefer sas_features.deinit();

        // Optional SASRank ligand & cryptic probabilities on the shared feature matrix.
        var sas_ligand_probs: ?[]f64 = null;
        errdefer if (sas_ligand_probs) |p| allocator.free(p);
        var sas_cryptic_probs: ?[]f64 = null;
        errdefer if (sas_cryptic_probs) |p| allocator.free(p);

        if (opts.enable_sasrank and sas_surface.points.len > 0) {
            const n_pts = sas_surface.points.len;
            const lprobs = try allocator.alloc(f64, n_pts);
            errdefer allocator.free(lprobs);
            const cprobs = try allocator.alloc(f64, n_pts);
            errdefer allocator.free(cprobs);

            const lig_mdl = sasrank.models.selectEmbedded(.ligand, false);
            const cry_mdl = sasrank.models.selectEmbedded(.cryptic, opts.sasrank_physics);

            const EvalCtx = struct {
                lig_mdl: sasrank.gbdt.Model,
                cry_mdl: sasrank.gbdt.Model,
                feats: *const sasrank.FeatureMatrix,
                lprobs: []f64,
                cprobs: []f64,

                fn run(c: @This(), start: usize, end: usize) void {
                    for (start..end) |pi| {
                        const row = c.feats.row(pi);
                        c.lprobs[pi] = sasrank.gbdt.predictProbability(c.lig_mdl, row);
                        c.cprobs[pi] = sasrank.gbdt.predictProbability(c.cry_mdl, row);
                    }
                }
            };

            try thread.parallelForRange(allocator, n_pts, .{
                .n_threads = @max(1, opts.n_threads),
                .min_items_per_thread = 64,
            }, EvalCtx{
                .lig_mdl = lig_mdl,
                .cry_mdl = cry_mdl,
                .feats = &sas_features,
                .lprobs = lprobs,
                .cprobs = cprobs,
            }, EvalCtx.run);

            sas_ligand_probs = lprobs;
            sas_cryptic_probs = cprobs;
        }

        // Optional ztopo.flow + ztopo.tunnels precomputation.
        var flow_basins: []CachedFlowBasin = &.{};
        errdefer {
            for (flow_basins) |*fb| fb.deinit(allocator);
            if (flow_basins.len > 0) allocator.free(flow_basins);
        }
        if (opts.enable_topo and atoms.atomCount() >= 4) {
            flow_basins = try buildFlowBasins(allocator, atoms, opts.enable_tunnels);
        }

        // Optional znma ENM mechanics + within-protein baselines.
        var nma_ctx: ?CachedNma = null;
        errdefer if (nma_ctx) |*nc| nc.deinit();
        if (opts.enable_nma and res_map.residueCount() >= 6) {
            nma_ctx = try buildNmaContext(allocator, &res_map, opts);
        }

        // Optional ProbeInflate run.
        var inflate_res: ?inflate_mod.InflateResult = null;
        errdefer if (inflate_res) |*ir| ir.deinit();
        if (opts.enable_inflate and res_map.residueCount() >= 6) {
            inflate_res = inflate_mod.runInflate(allocator, atoms, .{
                .enm_kind = opts.enm_kind,
                .rtb_threshold = opts.rtb_threshold,
                .device = opts.device,
                .n_threads = @max(1, opts.n_threads),
                .compute_opened_conformation = false,
                .compute_volume_map = false,
            }) catch null;
        }

        return .{
            .allocator = allocator,
            .atoms = atoms,
            .sasa_atoms = sasa_atoms,
            .opts = opts,
            .res_map = res_map,
            .n_protein_res = n_protein_res,
            .protein_sasa = protein_sasa,
            .bfactor_mean = bf_mean,
            .bfactor_std = bf_std,
            .sasa_grid = sasa_grid,
            .ray_grid = ray_grid,
            .self_index = self_index,
            .sas_surface = sas_surface,
            .sas_grid = sas_grid,
            .sas_features = sas_features,
            .sas_ligand_probs = sas_ligand_probs,
            .sas_cryptic_probs = sas_cryptic_probs,
            .flow_basins = flow_basins,
            .nma_ctx = nma_ctx,
            .inflate_res = inflate_res,
        };
    }

    pub fn deinit(self: *ProteinProfileContext) void {
        self.res_map.deinit();
        if (self.sasa_grid) |*g| g.deinit(self.allocator);
        if (self.ray_grid) |*g| g.deinit(self.allocator);
        self.allocator.free(self.self_index);
        self.sas_surface.deinit();
        if (self.sas_grid) |*g| g.deinit(self.allocator);
        self.sas_features.deinit();
        if (self.sas_ligand_probs) |p| self.allocator.free(p);
        if (self.sas_cryptic_probs) |p| self.allocator.free(p);
        for (self.flow_basins) |*fb| fb.deinit(self.allocator);
        if (self.flow_basins.len > 0) self.allocator.free(self.flow_basins);
        if (self.nma_ctx) |*nc| nc.deinit();
        if (self.inflate_res) |*ir| ir.deinit();
        self.* = undefined;
    }
};

fn buildFlowBasins(allocator: Allocator, atoms: sv.StructureView, compute_tunnels: bool) ![]CachedFlowBasin {
    const n = atoms.atomCount();
    const points = try allocator.alloc(ztopo.Vec3, n);
    defer allocator.free(points);
    const vdw = try allocator.alloc(f64, n);
    defer allocator.free(vdw);
    const weights = try allocator.alloc(f64, n);
    defer allocator.free(weights);

    for (0..n) |i| {
        const px = atoms.x[i];
        const py = atoms.y[i];
        const pz = atoms.z[i];
        const r = if (atoms.vdw_radius[i] > 0.0 and math.isFinite(atoms.vdw_radius[i])) atoms.vdw_radius[i] else 1.7;
        if (!math.isFinite(px) or !math.isFinite(py) or !math.isFinite(pz)) return &.{};
        points[i] = .{ px, py, pz };
        vdw[i] = r;
        const rr = r + 1.4;
        weights[i] = rr * rr;
    }

    var an = ztopo.flow.analyzeBalls(allocator, points, vdw, 1.4, .{
        .compute_persistence = true,
    }) catch return &.{};
    defer an.deinit(allocator);

    var tunnel_res_opt: ?ztopo.tunnels.Result = null;
    defer if (tunnel_res_opt) |*tr| tr.deinit(allocator);
    if (compute_tunnels and an.result.items.len > 0) {
        tunnel_res_opt = ztopo.tunnels.findPocketTunnels(
            allocator,
            points,
            weights,
            vdw,
            an.filtration.simplices,
            an.result,
            0.0,
            .{ .cost_model = .caver, .min_radius = 0.8 },
        ) catch null;
    }

    var out: std.ArrayList(CachedFlowBasin) = .empty;
    errdefer {
        for (out.items) |*fb| fb.deinit(allocator);
        out.deinit(allocator);
    }

    for (an.result.items, 0..) |fp, idx| {
        const atom_copy = try allocator.dupe(u32, fp.atoms);
        errdefer allocator.free(atom_copy);
        std.mem.sort(u32, atom_copy, {}, std.sort.asc(u32));

        var cx: f64 = 0.0;
        var cy: f64 = 0.0;
        var cz: f64 = 0.0;
        if (atom_copy.len > 0) {
            for (atom_copy) |ai| {
                cx += atoms.x[ai];
                cy += atoms.y[ai];
                cz += atoms.z[ai];
            }
            const inv = 1.0 / @as(f64, @floatFromInt(atom_copy.len));
            cx *= inv;
            cy *= inv;
            cz *= inv;
        }

        var mouth_area: f64 = 0.0;
        for (fp.mouths) |m| mouth_area += m.area;

        var t_bn: ?f64 = null;
        var t_len: ?f64 = null;
        var t_curv: ?f64 = null;
        if (tunnel_res_opt) |tr| {
            if (idx < tr.items.len) {
                if (tr.items[idx]) |tun| {
                    t_bn = tun.bottleneck_radius;
                    t_len = tun.length;
                    t_curv = tun.curvature;
                }
            }
        }

        try out.append(allocator, .{
            .atoms = atom_copy,
            .centroid = fp.centroid,
            .sa_volume = fp.sa_volume,
            .sa_area = fp.sa_area,
            .is_void = (fp.kind == .void),
            .mouth_count = @intCast(fp.mouths.len),
            .mouth_area = mouth_area,
            .h2_birth = if (math.isFinite(fp.birth)) fp.birth else null,
            .h2_death = if (math.isFinite(fp.death)) fp.death else null,
            .tunnel_bottleneck = t_bn,
            .tunnel_length = t_len,
            .tunnel_curvature = t_curv,
        });
    }

    return out.toOwnedSlice(allocator);
}

fn buildNmaContext(
    allocator: Allocator,
    res_map: *const ensemble_mod.ResidueMap,
    opts: ContextOptions,
) !?CachedNma {
    const n_res = res_map.residueCount();
    if (n_res < 6) return null;

    const resolved_enm = opts.enm_kind.resolve(n_res, opts.rtb_threshold);
    const max_modes: usize = 3 * n_res -| 6;
    if (max_modes == 0) return null;
    const req_modes: usize = @min(@as(usize, 20), max_modes);
    const solver_kind: znma.enm.SolverKind = switch (resolved_enm) {
        .rtb => .dense,
        .auto, .pfanm => if (n_res <= 350) .dense else .lanczos,
        .anm => if (n_res <= 220) .dense else .lanczos,
    };

    var nma = znma.enm.solve(allocator, res_map.ca_coords, .{
        .model = resolved_enm.toZnmaModel(),
        .solver = solver_kind,
        .device = opts.device,
        .n_modes = req_modes,
        .cutoff = -1.0,
        .gamma = 1.0,
        .block_size = 5,
    }) catch return null;
    errdefer nma.deinit();
    if (nma.n_modes == 0) {
        nma.deinit();
        return null;
    }

    var fc = try znma.mechanics.residueForceConstants(allocator, &nma, res_map.ca_coords, .{
        .n_modes = 0,
        .n_threads = opts.n_threads,
    });
    defer fc.deinit();

    var prs = try znma.prs.calcPrs(allocator, &nma, .{
        .n_modes = 0,
        .normalization = .row_prody,
        .n_threads = opts.n_threads,
    });
    defer prs.deinit();

    const msf = try znma.analysis.calcMsf(allocator, &nma, nma.n_modes);
    errdefer allocator.free(msf);

    const force_constants = try allocator.dupe(f64, fc.force_constants);
    errdefer allocator.free(force_constants);
    const prs_eff = try allocator.dupe(f64, prs.effectiveness);
    errdefer allocator.free(prs_eff);
    const prs_sens = try allocator.dupe(f64, prs.sensitivity);
    errdefer allocator.free(prs_sens);

    // Deterministic within-protein baseline distribution for Binding Leverage & Fast-DPA
    // evaluated over up to 64 evenly strided local residue patches across the protein.
    const max_base: usize = 64;
    const stride: usize = if (n_res <= max_base) 1 else (n_res + max_base - 1) / max_base;
    const n_base: usize = (n_res + stride - 1) / stride;
    const lev_base = try allocator.alloc(f64, n_base);
    errdefer allocator.free(lev_base);
    const dpa_base = try allocator.alloc(f64, n_base);
    errdefer allocator.free(dpa_base);
    @memset(lev_base, 0.0);
    @memset(dpa_base, 0.0);

    const n_modes_mech: usize = @min(@as(usize, 10), nma.n_modes);
    const BaseCtx = struct {
        allocator: Allocator,
        nma: *const znma.enm.NmaResult,
        ca: []const znma.enm.Vec3,
        stride: usize,
        n_modes_mech: usize,
        lev_base: []f64,
        dpa_base: []f64,

        fn run(ctx: @This(), start: usize, end: usize) void {
            var patch_buf: [128]usize = undefined;
            for (start..end) |bi| {
                const anchor = bi * ctx.stride;
                const center = ctx.ca[anchor];
                const probes = [_]znma.enm.Vec3{center};

                if (znma.mechanics.bindingLeverage(ctx.allocator, ctx.nma, ctx.ca, &probes, .{
                    .occl_dist = 3.5,
                    .pair_cutoff = 15.0,
                    .weighting = .thermal,
                    .n_modes = ctx.n_modes_mech,
                    .n_threads = 1,
                })) |lr_val| {
                    var lr = lr_val;
                    ctx.lev_base[bi] = lr.leverage;
                    lr.deinit();
                } else |_| {}

                // Local 8.0 A residue neighborhood around anchor for Fast-DPA baseline.
                var plen: usize = 0;
                for (ctx.ca, 0..) |pos, r| {
                    if (pos.distSq(center) <= 64.0 and plen < patch_buf.len) {
                        patch_buf[plen] = r;
                        plen += 1;
                    }
                }
                if (plen >= 2) {
                    if (znma.mechanics.fastDpaEntropy(ctx.allocator, ctx.nma, ctx.ca, patch_buf[0..plen], .{
                        .delta_k = 1.0,
                        .rc = 15.0,
                        .n_modes = ctx.n_modes_mech,
                        .n_threads = 1,
                    })) |dr| {
                        ctx.dpa_base[bi] = dr.entropy;
                    } else |_| {}
                }
            }
        }
    };

    try thread.parallelForRange(allocator, n_base, .{
        .n_threads = @max(1, opts.n_threads),
        .min_items_per_thread = 4,
    }, BaseCtx{
        .allocator = allocator,
        .nma = &nma,
        .ca = res_map.ca_coords,
        .stride = stride,
        .n_modes_mech = n_modes_mech,
        .lev_base = lev_base,
        .dpa_base = dpa_base,
    }, BaseCtx.run);

    return .{
        .allocator = allocator,
        .nma = nma,
        .force_constants = force_constants,
        .prs_effectiveness = prs_eff,
        .prs_sensitivity = prs_sens,
        .msf = msf,
        .leverage_baseline = lev_base,
        .fast_dpa_baseline = dpa_base,
    };
}

// ===== Per-Region Multi-Physics Profiling =====

/// Profile a single pocket region (ligand-anchored, residue-anchored, or de-novo candidate)
/// reusing all precomputed protein-wide fields in `ctx`.
pub fn profileRegion(
    allocator: Allocator,
    ctx: *const ProteinProfileContext,
    target: RegionTarget,
) !RegionProfile {
    const atoms = ctx.atoms;

    // 1. Resolve lining atoms, cavity geometry points, and reference PocketCandidate.
    var raw_lining: std.ArrayList(u32) = .empty;
    defer raw_lining.deinit(allocator);

    var owned_voxel_pts: ?[][3]f64 = null;
    defer if (owned_voxel_pts) |pts| allocator.free(pts);

    var centroid: [3]f64 = .{ 0, 0, 0 };
    var aabb_min: [3]f64 = .{ math.inf(f64), math.inf(f64), math.inf(f64) };
    var aabb_max: [3]f64 = .{ -math.inf(f64), -math.inf(f64), -math.inf(f64) };

    var cand_ref: ?*const candidate.PocketCandidate = null;
    var cand_spheres: []const candidate.AlphaSphere = &.{};

    switch (target) {
        .ligand_coords => |lc| {
            const cut_sq = lc.cutoff * lc.cutoff;
            for (0..atoms.atomCount()) |ai| {
                if (atoms.element[ai] == 1) continue;
                const ax = atoms.x[ai];
                const ay = atoms.y[ai];
                const az = atoms.z[ai];
                for (lc.coords) |lp| {
                    const dx = ax - lp[0];
                    const dy = ay - lp[1];
                    const dz = az - lp[2];
                    if (dx * dx + dy * dy + dz * dz <= cut_sq) {
                        try raw_lining.append(allocator, @intCast(ai));
                        break;
                    }
                }
            }
            // Build local 1.0 A cavity voxel cloud around ligand heavy atoms (falling back to ligand coords).
            owned_voxel_pts = try buildLigandCavityVoxels(allocator, lc.coords, atoms, if (ctx.sasa_grid) |*g| g else null);
            computeBounds(owned_voxel_pts.?, &centroid, &aabb_min, &aabb_max);
        },
        .residues => |specs| {
            for (0..atoms.atomCount()) |ai| {
                if (atoms.element[ai] == 1) continue;
                for (specs) |sp| {
                    const chain_match = std.mem.eql(u8, atoms.auth_asym_id[ai], sp.chain) or
                        std.mem.eql(u8, atoms.label_asym_id[ai], sp.chain);
                    if (!chain_match) continue;
                    const seq_match = (atoms.auth_seq_id[ai] == sp.seq) or
                        (atoms.label_seq_id[ai] != sv.null_seq_id and atoms.label_seq_id[ai] == sp.seq);
                    if (!seq_match) continue;
                    if (sp.ins_code != 0 and atoms.ins_code[ai] != sp.ins_code) continue;
                    try raw_lining.append(allocator, @intCast(ai));
                    break;
                }
            }
            owned_voxel_pts = try buildResidueCavityVoxels(allocator, raw_lining.items, atoms, &ctx.sas_surface, if (ctx.sasa_grid) |*g| g else null);
            computeBounds(owned_voxel_pts.?, &centroid, &aabb_min, &aabb_max);
        },
        .candidate => |c| {
            cand_ref = c.pocket;
            cand_spheres = c.spheres;
            try raw_lining.appendSlice(allocator, c.pocket.lining_atoms);
            centroid = c.pocket.centroid;
            aabb_min = c.pocket.aabb_min;
            aabb_max = c.pocket.aabb_max;
        },
    }

    const lining = try candidate.populateLining(allocator, atoms, raw_lining.items);
    errdefer {
        if (lining.atoms.len > 0) allocator.free(lining.atoms);
        if (lining.residues.len > 0) allocator.free(lining.residues);
    }

    // Count distinct polymer chains & residue chemistry classes.
    const n_chains = try countDistinctChains(allocator, lining.residues);
    var n_aro: u32 = 0;
    var n_chg: u32 = 0;
    var n_hyd: u32 = 0;
    var n_metal_coord: u32 = 0;
    for (lining.residues) |r| {
        const comp = r.comp_id.slice();
        if (std.mem.eql(u8, comp, "PHE") or std.mem.eql(u8, comp, "TYR") or std.mem.eql(u8, comp, "TRP") or std.mem.eql(u8, comp, "HIS")) n_aro += 1;
        if (std.mem.eql(u8, comp, "ASP") or std.mem.eql(u8, comp, "GLU") or std.mem.eql(u8, comp, "LYS") or std.mem.eql(u8, comp, "ARG")) n_chg += 1;
        if (std.mem.eql(u8, comp, "HIS") or std.mem.eql(u8, comp, "CYS") or std.mem.eql(u8, comp, "ASP") or std.mem.eql(u8, comp, "GLU")) n_metal_coord += 1;
        if (amino_acid.getByName(comp)) |aa| {
            if (aa.hydrophobicity > 1.5) n_hyd += 1;
        }
    }
    const n_res_f: f64 = if (lining.residues.len > 0) @floatFromInt(lining.residues.len) else 1.0;

    // Within-protein B-factor Z-score over lining atoms.
    var bf_z_sum: f64 = 0.0;
    var bf_z_cnt: usize = 0;
    for (lining.atoms) |ai| {
        const b = atoms.bfactor[ai];
        if (math.isFinite(b) and ctx.bfactor_std > 1e-6) {
            bf_z_sum += (b - ctx.bfactor_mean) / ctx.bfactor_std;
            bf_z_cnt += 1;
        }
    }
    const bf_z_mean = if (bf_z_cnt > 0) bf_z_sum / @as(f64, @floatFromInt(bf_z_cnt)) else 0.0;

    // Map lining atoms to unique sorted ResidueMap indices (for znma / inflate).
    const lining_res_indices = try extractLiningResIndices(allocator, lining.atoms, &ctx.res_map);
    errdefer if (lining_res_indices.len > 0) allocator.free(lining_res_indices);

    // Collect SAS points belonging to the pocket's lining atoms.
    const sas_point_indices = try collectPocketSasPoints(allocator, lining.atoms, &ctx.sas_surface, target, centroid);
    errdefer if (sas_point_indices.len > 0) allocator.free(sas_point_indices);

    // 2. Compute unified PocketDescriptors (including shape tensor, sphericity, rugosity,
    //    Koenderink Shape Index / Curvedness, and size-normalized metrics).
    const desc_ctx: desc_mod.Context = .{
        .structure = .{
            .atoms = atoms,
            .sasa_atoms = ctx.sasa_atoms,
            .sasa_grid = if (ctx.sasa_grid) |*g| g else null,
            .self_index = ctx.self_index,
        },
        .params = .{ .n_threads = 1 },
        .ray_grid = if (ctx.ray_grid) |*rg| rg else null,
        .protein_sasa = ctx.protein_sasa,
        .n_protein_res = ctx.n_protein_res,
        .sas_surface = &ctx.sas_surface,
        .sas_grid = if (ctx.sas_grid) |*sg| sg else null,
    };

    var descriptors: desc_mod.PocketDescriptors = .{};
    var bounding_radius: f64 = 0.0;

    if (cand_ref) |cp| {
        bounding_radius = cp.bounding_radius;
        descriptors = try desc_mod.calculateBasic(allocator, desc_ctx, cp.*, cand_spheres, null);
        try desc_mod.addExpensive(allocator, desc_ctx, cp.*, cand_spheres, &descriptors, null, null);
    } else {
        const vpts = owned_voxel_pts.?;
        for (vpts) |pt| {
            const dx = pt[0] - centroid[0];
            const dy = pt[1] - centroid[1];
            const dz = pt[2] - centroid[2];
            const d = @sqrt(dx * dx + dy * dy + dz * dz);
            if (d > bounding_radius) bounding_radius = d;
        }
        const synth_cand: candidate.PocketCandidate = .{
            .id = 1,
            .detector = .kvfinder,
            .geometry = .{ .voxels = .{ .points = vpts, .voxel_size = 1.0 } },
            .lining_atoms = lining.atoms,
            .lining_residues = lining.residues,
            .centroid = centroid,
            .aabb_min = aabb_min,
            .aabb_max = aabb_max,
            .bounding_radius = bounding_radius,
        };
        descriptors = try desc_mod.calculateBasic(allocator, desc_ctx, synth_cand, &.{}, null);
        try desc_mod.addExpensive(allocator, desc_ctx, synth_cand, &.{}, &descriptors, null, null);
    }

    // 3. Topology & exit tunnels (Axis 2).
    const topo = matchFlowBasin(ctx.flow_basins, lining.atoms, centroid);

    // 4. ff14SB 4-probe energetics from SAS feature matrix indices 29..33 (Axis 3).
    const probes = summarizeProbes(&ctx.sas_features, sas_point_indices);

    // 5. ENM mechanics & allostery — raw + within-protein Z-score & percentile rank (Axis 5).
    const nma_sum = if (ctx.nma_ctx) |*nc|
        try summarizeNma(allocator, nc, &ctx.res_map, lining_res_indices, centroid, owned_voxel_pts, cand_ref, cand_spheres)
    else
        NmaSummary{};

    // 6. Cryptic potential — sasrank + inflate (Axis 6).
    const cryptic_sum = summarizeCryptic(ctx, sas_point_indices, lining_res_indices, centroid);

    return .{
        .allocator = allocator,
        .centroid = centroid,
        .aabb_min = aabb_min,
        .aabb_max = aabb_max,
        .bounding_radius = bounding_radius,
        .n_lining_atoms = @intCast(lining.atoms.len),
        .n_lining_residues = @intCast(lining.residues.len),
        .n_chains = n_chains,
        .lining_atoms = lining.atoms,
        .lining_residues = lining.residues,
        .lining_res_indices = lining_res_indices,
        .sas_point_indices = sas_point_indices,
        .bfactor_z_mean = bf_z_mean,
        .aromatic_res_frac = if (lining.residues.len > 0) @as(f64, @floatFromInt(n_aro)) / n_res_f else 0.0,
        .charged_res_frac = if (lining.residues.len > 0) @as(f64, @floatFromInt(n_chg)) / n_res_f else 0.0,
        .hydrophobic_res_frac = if (lining.residues.len > 0) @as(f64, @floatFromInt(n_hyd)) / n_res_f else 0.0,
        .metal_coord_res_count = n_metal_coord,
        .descriptors = descriptors,
        .topo = topo,
        .probes = probes,
        .nma = nma_sum,
        .cryptic = cryptic_sum,
    };
}

// ===== Boundary-Free SAS Probability-Weighted Point Cloud Exporter (`zot fgw`) =====

/// Standardization scales (fixed global physical units) for the 34 static SAS features
/// so feature vectors are O(1) dimensionless and directly comparable across distinct proteins
/// (critical for cross-fold P6 and shape-twin P3 discrimination in `zot fgw`).
const static_feature_scales: [sasrank.features.N_STATIC_FEATURES]f64 = .{
    25.0, // protrusion_6
    50.0, // protrusion_8
    90.0, // protrusion_10
    140.0, // protrusion_12
    200.0, // protrusion_14
    8.0, // density_w6
    25.0, // density_w10
    1.0, // enclosure_42 [0,1]
    4.0, // apolar_c_wsum
    1.0, // apolar_c_frac [0,1]
    2.0, // aromatic_wsum
    2.0, // hbd_wsum
    2.0, // hba_wsum
    1.5, // pos_charge_wsum
    1.5, // neg_charge_wsum
    1.0, // polar_no_frac [0,1]
    1.0, // sulfur_wsum
    1.0, // sidechain_frac [0,1]
    2.0, // bfactor_z_mean
    12.0, // elem_c_count
    5.0, // elem_n_count
    5.0, // elem_o_count
    1.0, // mean_electroneg (~2.5-3.4; shifted by -2.8 below)
    4.0, // min_atom_dist
    4.5, // res_hydrophobicity
    1.0, // res_polarity
    1.0, // res_charge
    1.0, // res_volume
    1.0, // gatekeeper_frac
    2.0, // probe_e_c
    2.0, // probe_e_oa
    2.0, // probe_e_hd
    5.0, // probe_e_elec
    2.0, // probe_helmholtz
};

pub const FgwCloudOptions = struct {
    /// Maximum SAS points emitted per pocket cloud (top-K by probability weight; default: 128).
    max_points: usize = 128,
    /// Optional per-residue extra standardized biophysical features (e.g. `born_radius_z`
    /// from `zgbsa` in `zbiokit`), indexed by `ResidueMap` residue index.
    extra_res_feature_names: []const []const u8 = &.{},
    extra_res_features: []const []const f64 = &.{},
    /// Include the 6 ENM/rotamer physics features if enabled in `ctx.sas_features`.
    include_physics_features: bool = false,
};

/// Export a boundary-free SAS probability-weighted point cloud CSV directly consumable
/// by `zot fgw --p1 a.csv --p2 b.csv`:
///   - Header: `x,y,z,<34 static features>,shape_index,curvedness[,<6 physics>][,<extra>]`
///   - Columns `0..2`: 3D SAS coordinates in Angstroms
///   - Columns `3..`: pure standardized O(1) physicochemical + curvature + biophysical features
///     (no `weight` column in CSV, matching `zot fgw` specification).
pub fn writeFgwCloudCsv(
    allocator: Allocator,
    writer: *std.Io.Writer,
    ctx: *const ProteinProfileContext,
    profile: *const RegionProfile,
    opts: FgwCloudOptions,
) !usize {
    const sel = try selectCloudPoints(allocator, ctx, profile, opts.max_points);
    defer allocator.free(sel);

    // Header
    try writer.writeAll("x,y,z");
    for (0..sasrank.features.N_STATIC_FEATURES) |fi| {
        try writer.print(",{s}", .{sasrank.FEATURE_NAMES[fi]});
    }
    try writer.writeAll(",shape_index,curvedness");
    const want_phys = opts.include_physics_features and ctx.sas_features.physics_enabled;
    if (want_phys) {
        for (sasrank.features.N_STATIC_FEATURES..sasrank.N_FEATURES) |fi| {
            try writer.print(",{s}", .{sasrank.FEATURE_NAMES[fi]});
        }
    }
    for (opts.extra_res_feature_names) |ename| {
        try writer.print(",{s}", .{ename});
    }
    try writer.writeByte('\n');

    if (sel.len == 0) return 0;

    // Compute per-point Koenderink Shape Index & Curvedness for selected SAS points.
    const curvs = try allocator.alloc(shape_curv.PointCurvature, sel.len);
    defer allocator.free(curvs);
    _ = try shape_curv.computeSasCurvatureSummary(
        allocator,
        ctx.sas_surface.points,
        if (ctx.sas_grid) |*g| g else null,
        sel,
        4.5,
        curvs,
    );

    for (sel, curvs) |pi, cv| {
        const pt = ctx.sas_surface.points[pi];
        const row = ctx.sas_features.row(pi);

        try writer.print("{d:.4},{d:.4},{d:.4}", .{ pt.x, pt.y, pt.z });
        for (0..sasrank.features.N_STATIC_FEATURES) |fi| {
            var v: f64 = @floatCast(row[fi]);
            if (!math.isFinite(v)) v = 0.0;
            if (fi == 22) v -= 2.8; // center Pauling electronegativity near 0
            const scaled = math.clamp(v / static_feature_scales[fi], -5.0, 5.0);
            try writer.print(",{d:.5}", .{scaled});
        }
        const si_val = if (cv.valid) cv.shape_index else 0.0;
        const c_val = if (cv.valid) math.clamp(cv.curvedness / 0.5, 0.0, 5.0) else 0.0;
        try writer.print(",{d:.5},{d:.5}", .{ si_val, c_val });

        if (want_phys) {
            for (sasrank.features.N_STATIC_FEATURES..sasrank.N_FEATURES) |fi| {
                var v: f64 = @floatCast(row[fi]);
                if (!math.isFinite(v)) v = 0.0;
                try writer.print(",{d:.5}", .{math.clamp(v, -5.0, 5.0)});
            }
        }

        const r_idx: usize = pt.owner_res;
        for (opts.extra_res_features) |col| {
            const ev: f64 = if (r_idx < col.len and math.isFinite(col[r_idx]))
                math.clamp(col[r_idx], -5.0, 5.0)
            else
                0.0;
            try writer.print(",{d:.5}", .{ev});
        }
        try writer.writeByte('\n');
    }

    return sel.len;
}

/// Export probability-weighted JSONL point cloud (one JSON object per SAS point with
/// normalized `"weight"` summing to 1.0, `"x","y","z"`, and `"features"`).
pub fn writeFgwCloudJsonl(
    allocator: Allocator,
    writer: *std.Io.Writer,
    ctx: *const ProteinProfileContext,
    profile: *const RegionProfile,
    opts: FgwCloudOptions,
) !usize {
    const sel = try selectCloudPoints(allocator, ctx, profile, opts.max_points);
    defer allocator.free(sel);
    if (sel.len == 0) return 0;

    const curvs = try allocator.alloc(shape_curv.PointCurvature, sel.len);
    defer allocator.free(curvs);
    _ = try shape_curv.computeSasCurvatureSummary(
        allocator,
        ctx.sas_surface.points,
        if (ctx.sas_grid) |*g| g else null,
        sel,
        4.5,
        curvs,
    );

    const weights = try allocator.alloc(f64, sel.len);
    defer allocator.free(weights);
    var w_sum: f64 = 0.0;
    for (sel, weights) |pi, *w| {
        const p = if (ctx.sas_ligand_probs) |lp| lp[pi] else 0.5;
        w.* = @max(p, 0.05);
        w_sum += w.*;
    }
    const inv_w = if (w_sum > 0.0) 1.0 / w_sum else 1.0 / @as(f64, @floatFromInt(sel.len));
    for (weights) |*w| w.* *= inv_w;

    const want_phys = opts.include_physics_features and ctx.sas_features.physics_enabled;
    var jw = commons.io.jsonl.JsonWriter.init(writer);
    for (sel, curvs, weights) |pi, cv, w| {
        const pt = ctx.sas_surface.points[pi];
        const row = ctx.sas_features.row(pi);
        try jw.beginObject();
        try jw.fieldFloat("x", pt.x);
        try jw.fieldFloat("y", pt.y);
        try jw.fieldFloat("z", pt.z);
        try jw.fieldFloat("weight", w);
        try jw.fieldKey("features");
        try jw.beginArray();
        for (0..sasrank.features.N_STATIC_FEATURES) |fi| {
            var v: f64 = @floatCast(row[fi]);
            if (!math.isFinite(v)) v = 0.0;
            if (fi == 22) v -= 2.8;
            try jw.writeFloat(math.clamp(v / static_feature_scales[fi], -5.0, 5.0));
        }
        try jw.writeFloat(if (cv.valid) cv.shape_index else 0.0);
        try jw.writeFloat(if (cv.valid) math.clamp(cv.curvedness / 0.5, 0.0, 5.0) else 0.0);
        if (want_phys) {
            for (sasrank.features.N_STATIC_FEATURES..sasrank.N_FEATURES) |fi| {
                var v: f64 = @floatCast(row[fi]);
                if (!math.isFinite(v)) v = 0.0;
                try jw.writeFloat(math.clamp(v, -5.0, 5.0));
            }
        }
        const r_idx: usize = pt.owner_res;
        for (opts.extra_res_features) |col| {
            const ev: f64 = if (r_idx < col.len and math.isFinite(col[r_idx]))
                math.clamp(col[r_idx], -5.0, 5.0)
            else
                0.0;
            try jw.writeFloat(ev);
        }
        try jw.endArray();
        try jw.endObject();
        try jw.endLine();
    }
    return sel.len;
}

fn selectCloudPoints(
    allocator: Allocator,
    ctx: *const ProteinProfileContext,
    profile: *const RegionProfile,
    max_points: usize,
) Allocator.Error![]u32 {
    const src = profile.sas_point_indices;
    if (src.len == 0 or max_points == 0) return allocator.alloc(u32, 0);
    if (src.len <= max_points) return allocator.dupe(u32, src);

    const Ranked = struct { idx: u32, w: f64 };
    const ranked = try allocator.alloc(Ranked, src.len);
    defer allocator.free(ranked);
    for (src, ranked) |pi, *dst| {
        const w = if (ctx.sas_ligand_probs) |lp| lp[pi] else blk: {
            // Distance-weighted proximity to pocket centroid when sasrank is off.
            const pt = ctx.sas_surface.points[pi];
            const dx = pt.x - profile.centroid[0];
            const dy = pt.y - profile.centroid[1];
            const dz = pt.z - profile.centroid[2];
            break :blk 1.0 / (1.0 + dx * dx + dy * dy + dz * dz);
        };
        dst.* = .{ .idx = pi, .w = w };
    }
    std.mem.sort(Ranked, ranked, {}, struct {
        fn lt(_: void, a: Ranked, b: Ranked) bool {
            if (a.w != b.w) return a.w > b.w;
            return a.idx < b.idx;
        }
    }.lt);

    const out = try allocator.alloc(u32, max_points);
    for (0..max_points) |i| out[i] = ranked[i].idx;
    std.mem.sort(u32, out, {}, std.sort.asc(u32));
    return out;
}

// ===== Internal Helpers =====

fn buildLigandCavityVoxels(
    allocator: Allocator,
    ligand_coords: []const [3]f64,
    atoms: sv.StructureView,
    sasa_grid: ?*const spatial.Grid,
) Allocator.Error![][3]f64 {
    if (ligand_coords.len == 0) return allocator.alloc([3]f64, 0);

    var bmin = [3]f64{ math.inf(f64), math.inf(f64), math.inf(f64) };
    var bmax = [3]f64{ -math.inf(f64), -math.inf(f64), -math.inf(f64) };
    for (ligand_coords) |lp| {
        for (0..3) |d| {
            bmin[d] = @min(bmin[d], lp[d] - 2.0);
            bmax[d] = @max(bmax[d], lp[d] + 2.0);
        }
    }

    var pts: std.ArrayList([3]f64) = .empty;
    errdefer pts.deinit(allocator);

    const x0: i32 = @intFromFloat(@floor(bmin[0]));
    const x1: i32 = @intFromFloat(@ceil(bmax[0]));
    const y0: i32 = @intFromFloat(@floor(bmin[1]));
    const y1: i32 = @intFromFloat(@ceil(bmax[1]));
    const z0: i32 = @intFromFloat(@floor(bmin[2]));
    const z1: i32 = @intFromFloat(@ceil(bmax[2]));

    // Guard against huge diffuse coordinate sets.
    const span_x = @max(1, x1 - x0 + 1);
    const span_y = @max(1, y1 - y0 + 1);
    const span_z = @max(1, z1 - z0 + 1);
    const total_cells: i64 = @as(i64, span_x) * @as(i64, span_y) * @as(i64, span_z);
    const step: i32 = if (total_cells > 200_000) 2 else 1;

    var gx = x0;
    while (gx <= x1) : (gx += step) {
        const fx: f64 = @floatFromInt(gx);
        var gy = y0;
        while (gy <= y1) : (gy += step) {
            const fy: f64 = @floatFromInt(gy);
            var gz = z0;
            while (gz <= z1) : (gz += step) {
                const fz: f64 = @floatFromInt(gz);
                const gp = [3]f64{ fx, fy, fz };

                // Must lie within 2.2 A of at least one ligand heavy atom.
                var near_lig = false;
                for (ligand_coords) |lp| {
                    const dx = fx - lp[0];
                    const dy = fy - lp[1];
                    const dz = fz - lp[2];
                    if (dx * dx + dy * dy + dz * dz <= 2.2 * 2.2) {
                        near_lig = true;
                        break;
                    }
                }
                if (!near_lig) continue;

                // Must not clash inside receptor heavy-atom vdW core.
                if (!isPointClashing(gp, atoms, sasa_grid, 0.4)) {
                    try pts.append(allocator, gp);
                }
            }
        }
    }

    if (pts.items.len == 0) {
        try pts.appendSlice(allocator, ligand_coords);
    }
    return pts.toOwnedSlice(allocator);
}

fn buildResidueCavityVoxels(
    allocator: Allocator,
    lining_atoms: []const u32,
    atoms: sv.StructureView,
    surf: *const sasrank.SasSurface,
    sasa_grid: ?*const spatial.Grid,
) Allocator.Error![][3]f64 {
    if (lining_atoms.len == 0) return allocator.alloc([3]f64, 0);

    var lining_set: std.AutoHashMapUnmanaged(u32, void) = .empty;
    defer lining_set.deinit(allocator);
    try lining_set.ensureTotalCapacity(allocator, @intCast(lining_atoms.len));
    for (lining_atoms) |ai| lining_set.putAssumeCapacity(ai, {});

    // Collect SAS points owned by lining atoms first (always well-defined & non-clashing).
    var sas_pts: std.ArrayList([3]f64) = .empty;
    defer sas_pts.deinit(allocator);
    for (surf.points) |pt| {
        if (lining_set.contains(pt.owner_atom)) {
            try sas_pts.append(allocator, pt.pos());
        }
    }

    var bmin = [3]f64{ math.inf(f64), math.inf(f64), math.inf(f64) };
    var bmax = [3]f64{ -math.inf(f64), -math.inf(f64), -math.inf(f64) };
    for (lining_atoms) |ai| {
        if (ai >= atoms.atomCount()) continue;
        bmin[0] = @min(bmin[0], atoms.x[ai]);
        bmin[1] = @min(bmin[1], atoms.y[ai]);
        bmin[2] = @min(bmin[2], atoms.z[ai]);
        bmax[0] = @max(bmax[0], atoms.x[ai]);
        bmax[1] = @max(bmax[1], atoms.y[ai]);
        bmax[2] = @max(bmax[2], atoms.z[ai]);
    }

    var pts: std.ArrayList([3]f64) = .empty;
    errdefer pts.deinit(allocator);

    const x0: i32 = @intFromFloat(@floor(bmin[0]));
    const x1: i32 = @intFromFloat(@ceil(bmax[0]));
    const y0: i32 = @intFromFloat(@floor(bmin[1]));
    const y1: i32 = @intFromFloat(@ceil(bmax[1]));
    const z0: i32 = @intFromFloat(@floor(bmin[2]));
    const z1: i32 = @intFromFloat(@ceil(bmax[2]));

    const span_x = @max(1, x1 - x0 + 1);
    const span_y = @max(1, y1 - y0 + 1);
    const span_z = @max(1, z1 - z0 + 1);
    const total_cells: i64 = @as(i64, span_x) * @as(i64, span_y) * @as(i64, span_z);
    const step: i32 = if (total_cells > 120_000) 2 else 1;

    var gx = x0;
    while (gx <= x1) : (gx += step) {
        const fx: f64 = @floatFromInt(gx);
        var gy = y0;
        while (gy <= y1) : (gy += step) {
            const fy: f64 = @floatFromInt(gy);
            var gz = z0;
            while (gz <= z1) : (gz += step) {
                const fz: f64 = @floatFromInt(gz);
                const gp = [3]f64{ fx, fy, fz };

                // Require proximity (<= 4.5 A) to at least 2 distinct lining atoms and solvent-accessible clearance.
                var near_cnt: u32 = 0;
                for (lining_atoms) |ai| {
                    const dx = fx - atoms.x[ai];
                    const dy = fy - atoms.y[ai];
                    const dz = fz - atoms.z[ai];
                    if (dx * dx + dy * dy + dz * dz <= 4.5 * 4.5) {
                        near_cnt += 1;
                        if (near_cnt >= 3) break;
                    }
                }
                if (near_cnt < 3) continue;
                if (!isPointClashing(gp, atoms, sasa_grid, 0.5)) {
                    try pts.append(allocator, gp);
                }
            }
        }
    }

    if (pts.items.len >= 4) return pts.toOwnedSlice(allocator);
    pts.clearRetainingCapacity();
    if (sas_pts.items.len > 0) {
        try pts.appendSlice(allocator, sas_pts.items);
    } else {
        for (lining_atoms) |ai| try pts.append(allocator, atoms.pos(ai));
    }
    return pts.toOwnedSlice(allocator);
}

fn isPointClashing(
    p: [3]f64,
    atoms: sv.StructureView,
    grid: ?*const spatial.Grid,
    margin: f64,
) bool {
    if (grid) |g| {
        if (g.neighbors(p)) |it_const| {
            var it = it_const;
            while (it.next()) |ai| {
                if (ai >= atoms.atomCount() or atoms.element[ai] == 1) continue;
                const r = atoms.vdw_radius[ai] + margin;
                const dx = p[0] - atoms.x[ai];
                const dy = p[1] - atoms.y[ai];
                const dz = p[2] - atoms.z[ai];
                if (dx * dx + dy * dy + dz * dz < r * r) return true;
            }
            return false;
        }
    }
    for (0..atoms.atomCount()) |ai| {
        if (atoms.element[ai] == 1) continue;
        const r = atoms.vdw_radius[ai] + margin;
        const dx = p[0] - atoms.x[ai];
        const dy = p[1] - atoms.y[ai];
        const dz = p[2] - atoms.z[ai];
        if (dx * dx + dy * dy + dz * dz < r * r) return true;
    }
    return false;
}

fn computeBounds(pts: []const [3]f64, centroid: *[3]f64, bmin: *[3]f64, bmax: *[3]f64) void {
    if (pts.len == 0) {
        centroid.* = .{ 0, 0, 0 };
        bmin.* = .{ 0, 0, 0 };
        bmax.* = .{ 0, 0, 0 };
        return;
    }
    var sum = [3]f64{ 0, 0, 0 };
    var lo = [3]f64{ math.inf(f64), math.inf(f64), math.inf(f64) };
    var hi = [3]f64{ -math.inf(f64), -math.inf(f64), -math.inf(f64) };
    for (pts) |p| {
        for (0..3) |d| {
            sum[d] += p[d];
            lo[d] = @min(lo[d], p[d]);
            hi[d] = @max(hi[d], p[d]);
        }
    }
    const inv = 1.0 / @as(f64, @floatFromInt(pts.len));
    centroid.* = .{ sum[0] * inv, sum[1] * inv, sum[2] * inv };
    bmin.* = lo;
    bmax.* = hi;
}

fn countDistinctChains(allocator: Allocator, residues: []const candidate.ResidueRef) Allocator.Error!u32 {
    if (residues.len == 0) return 0;
    var seen: std.AutoHashMapUnmanaged([8]u8, void) = .empty;
    defer seen.deinit(allocator);
    for (residues) |r| {
        try seen.put(allocator, r.auth_asym_id.data, {});
    }
    return @intCast(seen.count());
}

fn extractLiningResIndices(
    allocator: Allocator,
    lining_atoms: []const u32,
    res_map: *const ensemble_mod.ResidueMap,
) Allocator.Error![]usize {
    if (lining_atoms.len == 0 or res_map.residueCount() == 0) return allocator.alloc(usize, 0);
    var seen: std.AutoHashMapUnmanaged(usize, void) = .empty;
    defer seen.deinit(allocator);
    var out: std.ArrayList(usize) = .empty;
    errdefer out.deinit(allocator);

    for (lining_atoms) |ai| {
        if (ai >= res_map.residue_of_atom.len) continue;
        const ri = res_map.residue_of_atom[ai];
        if (ri >= res_map.residueCount()) continue;
        const gop = try seen.getOrPut(allocator, ri);
        if (!gop.found_existing) try out.append(allocator, ri);
    }
    std.mem.sort(usize, out.items, {}, std.sort.asc(usize));
    return out.toOwnedSlice(allocator);
}

fn collectPocketSasPoints(
    allocator: Allocator,
    lining_atoms: []const u32,
    surf: *const sasrank.SasSurface,
    target: RegionTarget,
    centroid: [3]f64,
) Allocator.Error![]u32 {
    if (surf.points.len == 0) return allocator.alloc(u32, 0);

    var lining_set: std.AutoHashMapUnmanaged(u32, void) = .empty;
    defer lining_set.deinit(allocator);
    try lining_set.ensureTotalCapacity(allocator, @intCast(lining_atoms.len));
    for (lining_atoms) |ai| lining_set.putAssumeCapacity(ai, {});

    var out: std.ArrayList(u32) = .empty;
    errdefer out.deinit(allocator);

    switch (target) {
        .ligand_coords => |lc| {
            const cut = @max(lc.cutoff, 4.5);
            const cut_sq = cut * cut;
            for (surf.points, 0..) |pt, pi| {
                // Keep SAS points owned by lining atoms that face within cutoff of ligand.
                if (!lining_set.contains(pt.owner_atom)) continue;
                var near = false;
                for (lc.coords) |lp| {
                    const dx = pt.x - lp[0];
                    const dy = pt.y - lp[1];
                    const dz = pt.z - lp[2];
                    if (dx * dx + dy * dy + dz * dz <= cut_sq) {
                        near = true;
                        break;
                    }
                }
                if (near) try out.append(allocator, @intCast(pi));
            }
        },
        else => {
            for (surf.points, 0..) |pt, pi| {
                if (lining_set.contains(pt.owner_atom)) {
                    try out.append(allocator, @intCast(pi));
                }
            }
        },
    }

    // Fallback: if strict ligand-facing filter yielded < 8 points, include all lining-atom SAS points.
    if (out.items.len < 8 and lining_atoms.len > 0) {
        out.clearRetainingCapacity();
        for (surf.points, 0..) |pt, pi| {
            if (lining_set.contains(pt.owner_atom)) {
                try out.append(allocator, @intCast(pi));
            }
        }
    }
    // Second fallback: nearest SAS points within 8 A of centroid.
    if (out.items.len == 0) {
        for (surf.points, 0..) |pt, pi| {
            const dx = pt.x - centroid[0];
            const dy = pt.y - centroid[1];
            const dz = pt.z - centroid[2];
            if (dx * dx + dy * dy + dz * dz <= 64.0) {
                try out.append(allocator, @intCast(pi));
            }
        }
    }

    return out.toOwnedSlice(allocator);
}

fn matchFlowBasin(
    basins: []const CachedFlowBasin,
    lining_atoms: []const u32,
    centroid: [3]f64,
) TopoSummary {
    if (basins.len == 0 or lining_atoms.len == 0) return .{};

    var best_idx: ?usize = null;
    var best_overlap: usize = 0;
    var best_dist_sq: f64 = math.inf(f64);

    for (basins, 0..) |b, bi| {
        // Count intersection of two sorted u32 slices in O(n + m).
        var i: usize = 0;
        var j: usize = 0;
        var ov: usize = 0;
        while (i < lining_atoms.len and j < b.atoms.len) {
            if (lining_atoms[i] == b.atoms[j]) {
                ov += 1;
                i += 1;
                j += 1;
            } else if (lining_atoms[i] < b.atoms[j]) {
                i += 1;
            } else {
                j += 1;
            }
        }
        const dx = b.centroid[0] - centroid[0];
        const dy = b.centroid[1] - centroid[1];
        const dz = b.centroid[2] - centroid[2];
        const d2 = dx * dx + dy * dy + dz * dz;
        if (ov >= 3 and (ov > best_overlap or (ov == best_overlap and d2 < best_dist_sq))) {
            best_overlap = ov;
            best_dist_sq = d2;
            best_idx = bi;
        }
    }

    const bi = best_idx orelse return .{};
    const b = basins[bi];
    return .{
        .matched = true,
        .is_void = b.is_void,
        .flow_sa_volume = b.sa_volume,
        .flow_sa_area = b.sa_area,
        .mouth_count = b.mouth_count,
        .mouth_area = b.mouth_area,
        .h2_birth = b.h2_birth,
        .h2_death = b.h2_death,
        .h2_persistence = if (b.h2_birth != null and b.h2_death != null) b.h2_death.? - b.h2_birth.? else null,
        .tunnel_bottleneck = b.tunnel_bottleneck,
        .tunnel_length = b.tunnel_length,
        .tunnel_curvature = b.tunnel_curvature,
    };
}

fn summarizeProbes(feats: *const sasrank.FeatureMatrix, sas_indices: []const u32) ProbeSummary {
    if (sas_indices.len == 0 or feats.n_points == 0) return .{};

    var e_c_min: f64 = math.inf(f64);
    var e_c_sum: f64 = 0.0;
    var e_oa_min: f64 = math.inf(f64);
    var e_oa_sum: f64 = 0.0;
    var e_hd_min: f64 = math.inf(f64);
    var e_hd_sum: f64 = 0.0;
    var e_el_min: f64 = math.inf(f64);
    var e_el_max: f64 = -math.inf(f64);
    var e_el_sum: f64 = 0.0;
    var h_min: f64 = math.inf(f64);
    var h_sum: f64 = 0.0;
    var cnt: u32 = 0;

    for (sas_indices) |pi| {
        if (pi >= feats.n_points) continue;
        const row = feats.row(pi);
        const ec: f64 = @floatCast(row[29]);
        const eoa: f64 = @floatCast(row[30]);
        const ehd: f64 = @floatCast(row[31]);
        const eel: f64 = @floatCast(row[32]);
        const elm: f64 = @floatCast(row[33]);

        if (ec < e_c_min) e_c_min = ec;
        e_c_sum += ec;
        if (eoa < e_oa_min) e_oa_min = eoa;
        e_oa_sum += eoa;
        if (ehd < e_hd_min) e_hd_min = ehd;
        e_hd_sum += ehd;
        if (eel < e_el_min) e_el_min = eel;
        if (eel > e_el_max) e_el_max = eel;
        e_el_sum += eel;
        if (elm < h_min) h_min = elm;
        h_sum += elm;
        cnt += 1;
    }
    if (cnt == 0) return .{};
    const nf: f64 = @floatFromInt(cnt);
    return .{
        .n_points = cnt,
        .e_c_min = e_c_min,
        .e_c_mean = e_c_sum / nf,
        .e_oa_min = e_oa_min,
        .e_oa_mean = e_oa_sum / nf,
        .e_hd_min = e_hd_min,
        .e_hd_mean = e_hd_sum / nf,
        .e_elec_mean = e_el_sum / nf,
        .e_elec_min = e_el_min,
        .e_elec_max = e_el_max,
        .helmholtz_min = h_min,
        .helmholtz_mean = h_sum / nf,
        .helmholtz_sum = h_sum,
    };
}

fn summarizeNma(
    allocator: Allocator,
    nc: *const CachedNma,
    res_map: *const ensemble_mod.ResidueMap,
    lining_res: []const usize,
    centroid: [3]f64,
    voxel_pts: ?[][3]f64,
    cand_ref: ?*const candidate.PocketCandidate,
    cand_spheres: []const candidate.AlphaSphere,
) !NmaSummary {
    if (lining_res.len == 0) return .{};

    const fc_stats = shape_curv.computeSubsetZScoreAndRank(nc.force_constants, lining_res);
    const eff_stats = shape_curv.computeSubsetZScoreAndRank(nc.prs_effectiveness, lining_res);
    const sens_stats = shape_curv.computeSubsetZScoreAndRank(nc.prs_sensitivity, lining_res);
    const msf_stats = shape_curv.computeSubsetZScoreAndRank(nc.msf, lining_res);

    // Wall rigidity coefficient of variation CV(k_i) across pocket-lining residues.
    var k_var: f64 = 0.0;
    for (lining_res) |ri| {
        const d = nc.force_constants[ri] - fc_stats.raw_mean;
        k_var += d * d;
    }
    const k_std = @sqrt(k_var / @as(f64, @floatFromInt(lining_res.len)));
    const rig_cv = if (fc_stats.raw_mean > 1e-12) k_std / fc_stats.raw_mean else 0.0;

    // Collect up to 16 strided probe points inside the pocket for Binding Leverage.
    var probes_buf: [16]znma.enm.Vec3 = undefined;
    var n_probes: usize = 0;
    if (voxel_pts) |vp| {
        const st = @max(1, (vp.len + 15) / 16);
        var idx: usize = 0;
        while (idx < vp.len and n_probes < 16) : (idx += st) {
            probes_buf[n_probes] = .{ .x = vp[idx][0], .y = vp[idx][1], .z = vp[idx][2] };
            n_probes += 1;
        }
    } else if (cand_ref) |cp| {
        switch (cp.geometry) {
            .alpha_spheres => |as| {
                const st = @max(1, (as.sphere_indices.len + 15) / 16);
                var idx: usize = 0;
                while (idx < as.sphere_indices.len and n_probes < 16) : (idx += st) {
                    const c = cand_spheres[as.sphere_indices[idx]].center;
                    probes_buf[n_probes] = .{ .x = c[0], .y = c[1], .z = c[2] };
                    n_probes += 1;
                }
            },
            .voxels => |vg| {
                const st = @max(1, (vg.points.len + 15) / 16);
                var idx: usize = 0;
                while (idx < vg.points.len and n_probes < 16) : (idx += st) {
                    probes_buf[n_probes] = .{ .x = vg.points[idx][0], .y = vg.points[idx][1], .z = vg.points[idx][2] };
                    n_probes += 1;
                }
            },
            .probe_points => |pg| {
                const st = @max(1, (pg.points.len + 15) / 16);
                var idx: usize = 0;
                while (idx < pg.points.len and n_probes < 16) : (idx += st) {
                    probes_buf[n_probes] = .{ .x = pg.points[idx][0], .y = pg.points[idx][1], .z = pg.points[idx][2] };
                    n_probes += 1;
                }
            },
            .tetrahedra => {},
        }
    }
    if (n_probes == 0) {
        probes_buf[0] = .{ .x = centroid[0], .y = centroid[1], .z = centroid[2] };
        n_probes = 1;
    }

    const n_modes_mech: usize = @min(@as(usize, 10), nc.nma.n_modes);

    var lev_unit: f64 = 0.0;
    if (znma.mechanics.bindingLeverage(allocator, &nc.nma, res_map.ca_coords, probes_buf[0..n_probes], .{
        .occl_dist = 3.5,
        .pair_cutoff = 15.0,
        .weighting = .unit,
        .n_modes = n_modes_mech,
        .n_threads = 1,
    })) |lr_val| {
        var lr = lr_val;
        lev_unit = lr.leverage;
        lr.deinit();
    } else |_| {}

    var lev_therm: f64 = 0.0;
    if (znma.mechanics.bindingLeverage(allocator, &nc.nma, res_map.ca_coords, probes_buf[0..n_probes], .{
        .occl_dist = 3.5,
        .pair_cutoff = 15.0,
        .weighting = .thermal,
        .n_modes = n_modes_mech,
        .n_threads = 1,
    })) |lr_val| {
        var lr = lr_val;
        lev_therm = lr.leverage;
        lr.deinit();
    } else |_| {}
    const lev_z = shape_curv.computeValueZScoreAndRank(nc.leverage_baseline, lev_therm);

    var dpa_val: f64 = 0.0;
    if (lining_res.len >= 2) {
        if (znma.mechanics.fastDpaEntropy(allocator, &nc.nma, res_map.ca_coords, lining_res, .{
            .delta_k = 1.0,
            .rc = 15.0,
            .n_modes = n_modes_mech,
            .n_threads = 1,
        })) |dr| {
            dpa_val = dr.entropy;
        } else |_| {}
    }
    const dpa_z = shape_curv.computeValueZScoreAndRank(nc.fast_dpa_baseline, dpa_val);

    var lrt_chi: f64 = 0.0;
    var lrt_coop: f64 = 0.0;
    var lrt_strain: f64 = 0.0;
    if (znma.mechanics.directedLrtInflation(
        allocator,
        &nc.nma,
        res_map.ca_coords,
        .{ .x = centroid[0], .y = centroid[1], .z = centroid[2] },
        lining_res,
        .{ .target_dr = 1.5, .shell_radius = 10.0, .n_modes = 0, .n_threads = 1 },
    )) |lrt| {
        lrt_chi = lrt.chi_open;
        lrt_coop = lrt.coop_ratio;
        lrt_strain = lrt.local_strain_ratio;
    } else |_| {}

    return .{
        .computed = true,
        .force_constant_mean = fc_stats.raw_mean,
        .force_constant_z = fc_stats.z_score,
        .force_constant_rank = fc_stats.percentile_rank,
        .rigidity_cv = rig_cv,
        .binding_leverage_unit = lev_unit,
        .binding_leverage_thermal = lev_therm,
        .binding_leverage_z = lev_z.z_score,
        .binding_leverage_rank = lev_z.percentile_rank,
        .fast_dpa_entropy = dpa_val,
        .fast_dpa_z = dpa_z.z_score,
        .fast_dpa_rank = dpa_z.percentile_rank,
        .prs_effectiveness_mean = eff_stats.raw_mean,
        .prs_effectiveness_z = eff_stats.z_score,
        .prs_effectiveness_rank = eff_stats.percentile_rank,
        .prs_sensitivity_mean = sens_stats.raw_mean,
        .prs_sensitivity_z = sens_stats.z_score,
        .prs_sensitivity_rank = sens_stats.percentile_rank,
        .msf_mean = msf_stats.raw_mean,
        .msf_z = msf_stats.z_score,
        .msf_rank = msf_stats.percentile_rank,
        .lrt_chi_open = lrt_chi,
        .lrt_coop_ratio = lrt_coop,
        .lrt_local_strain_ratio = lrt_strain,
    };
}

fn summarizeCryptic(
    ctx: *const ProteinProfileContext,
    sas_indices: []const u32,
    lining_res: []const usize,
    centroid: [3]f64,
) CrypticSummary {
    var out: CrypticSummary = .{};

    if (ctx.sas_ligand_probs != null and ctx.sas_cryptic_probs != null and sas_indices.len > 0) {
        out.sasrank_computed = true;
        const lprobs = ctx.sas_ligand_probs.?;
        const cprobs = ctx.sas_cryptic_probs.?;
        var l_sum: f64 = 0.0;
        var c_sum: f64 = 0.0;
        for (sas_indices) |pi| {
            const lp = lprobs[pi];
            const cp = cprobs[pi];
            if (lp > out.sasrank_ligand_max) out.sasrank_ligand_max = lp;
            if (cp > out.sasrank_cryptic_max) out.sasrank_cryptic_max = cp;
            l_sum += lp;
            c_sum += cp;
            out.sasrank_ligand_sum_p2 += lp * lp;
            out.sasrank_cryptic_sum_p2 += cp * cp;
        }
        const nf: f64 = @floatFromInt(sas_indices.len);
        out.sasrank_ligand_mean = l_sum / nf;
        out.sasrank_cryptic_mean = c_sum / nf;
    }

    if (ctx.inflate_res) |*ir| {
        out.inflate_computed = true;
        if (lining_res.len > 0) {
            var sum_sc: f64 = 0.0;
            var cnt: usize = 0;
            for (lining_res) |ri| {
                if (ri < ir.residues.len) {
                    const sc = ir.residues[ri].inflate_score;
                    if (sc > out.inflate_score_max) out.inflate_score_max = sc;
                    sum_sc += sc;
                    cnt += 1;
                }
            }
            if (cnt > 0) out.inflate_score_mean = sum_sc / @as(f64, @floatFromInt(cnt));
        }
        // Nearest ProbeInflate site within 8 A of pocket centroid for LRT / rotamer / dV breakdown.
        var best_d2: f64 = 64.0;
        for (ir.sites) |s| {
            const dx = s.center[0] - centroid[0];
            const dy = s.center[1] - centroid[1];
            const dz = s.center[2] - centroid[2];
            const d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < best_d2) {
                best_d2 = d2;
                out.inflate_lrt_chi_open = s.chi_open;
                out.inflate_rotamer_gain = s.rotamer_score;
                out.inflate_dv_total = s.dv_total;
            }
        }
    }

    return out;
}

// ===== Unit Tests =====

const loader = @import("../io/loader.zig");

test "region profiler: ligand-anchored, residue-anchored, and FGW cloud deterministic (threads 1 vs 8)" {
    const alloc = std.testing.allocator;
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    var ctx1 = try ProteinProfileContext.init(alloc, loaded.detectionView(), loaded.sasaView(), .{
        .enable_topo = true,
        .enable_tunnels = true,
        .enable_nma = true,
        .enable_sasrank = true,
        .enable_inflate = true,
        .device = .cpu,
        .n_threads = 1,
    });
    defer ctx1.deinit();

    var ctx8 = try ProteinProfileContext.init(alloc, loaded.detectionView(), loaded.sasaView(), .{
        .enable_topo = true,
        .enable_tunnels = true,
        .enable_nma = true,
        .enable_sasrank = true,
        .enable_inflate = true,
        .device = .cpu,
        .n_threads = 8,
    });
    defer ctx8.deinit();

    try std.testing.expect(ctx1.protein_sasa > 100.0);
    try std.testing.expectEqual(ctx1.protein_sasa, ctx8.protein_sasa);
    try std.testing.expectEqual(ctx1.n_protein_res, ctx8.n_protein_res);

    // Pick a synthetic ligand centered near the structure centroid.
    const dv = loaded.detectionView();
    var c = [3]f64{ 0, 0, 0 };
    for (0..dv.atomCount()) |i| {
        c[0] += dv.x[i];
        c[1] += dv.y[i];
        c[2] += dv.z[i];
    }
    const inv = 1.0 / @as(f64, @floatFromInt(dv.atomCount()));
    c[0] *= inv;
    c[1] *= inv;
    c[2] *= inv;

    const lig_coords = [_][3]f64{
        c,
        .{ c[0] + 1.5, c[1], c[2] },
        .{ c[0], c[1] + 1.5, c[2] },
    };

    var p1 = try profileRegion(alloc, &ctx1, .{ .ligand_coords = .{ .coords = &lig_coords, .cutoff = 6.0 } });
    defer p1.deinit();
    var p8 = try profileRegion(alloc, &ctx8, .{ .ligand_coords = .{ .coords = &lig_coords, .cutoff = 6.0 } });
    defer p8.deinit();

    try std.testing.expect(p1.n_lining_atoms > 0);
    try std.testing.expect(p1.n_lining_residues > 0);
    try std.testing.expectEqual(p1.n_lining_atoms, p8.n_lining_atoms);
    try std.testing.expectEqual(p1.descriptors.volume, p8.descriptors.volume);
    try std.testing.expectEqual(p1.descriptors.sphericity, p8.descriptors.sphericity);
    try std.testing.expectEqual(p1.descriptors.elongation, p8.descriptors.elongation);
    try std.testing.expectEqual(p1.descriptors.flatness, p8.descriptors.flatness);
    try std.testing.expectEqual(p1.descriptors.anisotropy, p8.descriptors.anisotropy);
    try std.testing.expectEqual(p1.descriptors.shape_index_mean, p8.descriptors.shape_index_mean);
    try std.testing.expectEqual(p1.nma.force_constant_z, p8.nma.force_constant_z);
    try std.testing.expectEqual(p1.nma.binding_leverage_z, p8.nma.binding_leverage_z);
    try std.testing.expectEqual(p1.cryptic.sasrank_ligand_max, p8.cryptic.sasrank_ligand_max);

    try std.testing.expect(p1.descriptors.elongation >= 0.0 and p1.descriptors.elongation <= 1.0);
    try std.testing.expect(p1.descriptors.flatness >= 0.0 and p1.descriptors.flatness <= 1.0);
    try std.testing.expect(p1.descriptors.anisotropy >= 0.0 and p1.descriptors.anisotropy <= 1.0);
    try std.testing.expect(p1.descriptors.shape_index_mean >= -1.0 and p1.descriptors.shape_index_mean <= 1.0);
    try std.testing.expect(p1.descriptors.curvedness_mean >= 0.0);
    try std.testing.expect(p1.nma.computed);
    try std.testing.expect(p1.cryptic.sasrank_computed);
    try std.testing.expect(p1.cryptic.inflate_computed);

    // Export boundary-free FGW CSV cloud and verify header + 39 columns (3 coords + 34 static + 2 curvature).
    var csv_aw: std.Io.Writer.Allocating = .init(alloc);
    defer csv_aw.deinit();
    const n_written = try writeFgwCloudCsv(alloc, &csv_aw.writer, &ctx1, &p1, .{ .max_points = 32 });
    try std.testing.expect(n_written > 0 and n_written <= 32);
    const csv_text = csv_aw.written();
    try std.testing.expect(std.mem.startsWith(u8, csv_text, "x,y,z,protrusion_6,"));
    var line_it = std.mem.splitScalar(u8, std.mem.trimEnd(u8, csv_text, "\n"), '\n');
    const hdr = line_it.next().?;
    var col_cnt: usize = 1;
    for (hdr) |ch| if (ch == ',') {
        col_cnt += 1;
    };
    try std.testing.expectEqual(@as(usize, 3 + 34 + 2), col_cnt);
}
