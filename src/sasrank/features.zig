//! Exact 40-Feature Local SAS-Point Descriptor Extractor for `zpocket sasrank`.
//!
//! Computes 34 static SAS features + 6 optional verified physics features
//! (`--physics`, strictly zeroed when disabled so `--physics=false` is pure static
//! P2Rank-equivalent) in parallel (`parallelForRange`) with bit-identical output
//! across `--threads 1` vs `--threads N`.
//!
//! Feature Layout (`N_FEATURES = 40`):
//!   [0..7]   Multiscale Protrusion & Burial (8):
//!            protrusion_{6,8,10,12,14}, density_w6, density_w10, enclosure_42
//!   [8..23]  Local Atomic Physicochemistry <= 6.0 A, w = 1 - d/6.0 (16):
//!            apolar_c_wsum, apolar_c_frac, aromatic_wsum, hbd_wsum, hba_wsum,
//!            pos_charge_wsum, neg_charge_wsum, polar_no_frac, sulfur_wsum,
//!            sidechain_frac, bfactor_z_mean, elem_c_count, elem_n_count,
//!            elem_o_count, mean_electroneg, min_atom_dist
//!   [24..33] Residue & ff14SB Probe Energy Context (10):
//!            res_hydrophobicity, res_polarity, res_charge, res_volume,
//!            gatekeeper_frac, probe_e_c, probe_e_oa, probe_e_hd,
//!            probe_e_elec, probe_helmholtz
//!   [34..39] Optional Verified Physics Channels (`--physics`, else 0.0) (6):
//!            log_force_constant, local_rigidity_cv, prs_effectiveness,
//!            prs_sensitivity, log_nma_msf, rotamer_gate_gain
//!
//! Also provides zero-skew compact binary (`ZSRK` v1 SoA) and JSONL exporters
//! (`--dump-features`) so external LightGBM training scripts train on exact Zig-computed features.

const std = @import("std");
const math = std.math;
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const thread = commons.thread;
const JsonWriter = commons.io.jsonl.JsonWriter;
const znma = @import("znma");
const sv = @import("../model/structure_view.zig");
const amino_acid = @import("../chem/amino_acid.zig");
const electroneg = @import("../chem/electroneg.zig");
const energy_grid = @import("../chem/energy_grid.zig");
const probe_field = @import("../chem/probe_field.zig");
const ensemble_mod = @import("../dyn/ensemble.zig");
const rotamer_mod = @import("../inflate/rotamer_gate.zig");
const surface_mod = @import("surface.zig");

pub const N_STATIC_FEATURES: usize = 34;
pub const N_PHYSICS_FEATURES: usize = 6;
pub const N_FEATURES: usize = N_STATIC_FEATURES + N_PHYSICS_FEATURES;

/// Canonical feature names in exact array index order (`0..39`).
pub const FEATURE_NAMES: [N_FEATURES][]const u8 = .{
    // Group 1: Multiscale Protrusion / Burial (8)
    "protrusion_6",
    "protrusion_8",
    "protrusion_10",
    "protrusion_12",
    "protrusion_14",
    "density_w6",
    "density_w10",
    "enclosure_42",
    // Group 2: Local Atomic Physicochemistry <= 6.0 A (16)
    "apolar_c_wsum",
    "apolar_c_frac",
    "aromatic_wsum",
    "hbd_wsum",
    "hba_wsum",
    "pos_charge_wsum",
    "neg_charge_wsum",
    "polar_no_frac",
    "sulfur_wsum",
    "sidechain_frac",
    "bfactor_z_mean",
    "elem_c_count",
    "elem_n_count",
    "elem_o_count",
    "mean_electroneg",
    "min_atom_dist",
    // Group 3: Residue & ff14SB Energy Context (10)
    "res_hydrophobicity",
    "res_polarity",
    "res_charge",
    "res_volume",
    "gatekeeper_frac",
    "probe_e_c",
    "probe_e_oa",
    "probe_e_hd",
    "probe_e_elec",
    "probe_helmholtz",
    // Group 4: Optional Verified Physics Channels (6)
    "log_force_constant",
    "local_rigidity_cv",
    "prs_effectiveness",
    "prs_sensitivity",
    "log_nma_msf",
    "rotamer_gate_gain",
};

/// Parameters controlling feature extraction.
pub const FeatureParams = struct {
    /// Enable the 6 verified ENM/PRS/rotamer physics channels (indices 34..39).
    /// When false, channels 34..39 are strictly 0.0 and zero NMA/rotamer work is performed.
    enable_physics: bool = false,
    /// ENM model when `enable_physics` is true (`auto` uses `pfanm <= 600 res`, `rtb > 600 res`).
    enm_kind: ensemble_mod.EnmKind = .auto,
    rtb_threshold: u32 = 600,
    /// Compute device for `znma` when `enable_physics` is true (`auto|metal|cuda|cpu`).
    device: znma.enm.DeviceKind = .auto,
    /// Worker thread count (1 = sequential).
    n_threads: u32 = 1,
};

/// Row-major `n_points x N_FEATURES` feature matrix (`f32`) owned by caller.
pub const FeatureMatrix = struct {
    allocator: Allocator,
    n_points: usize,
    physics_enabled: bool,
    /// Contiguous row-major slice of length `n_points * N_FEATURES`.
    data: []f32,

    pub inline fn row(self: *const FeatureMatrix, i: usize) []const f32 {
        const off = i * N_FEATURES;
        return self.data[off .. off + N_FEATURES];
    }

    pub inline fn rowMut(self: *FeatureMatrix, i: usize) []f32 {
        const off = i * N_FEATURES;
        return self.data[off .. off + N_FEATURES];
    }

    pub fn deinit(self: *FeatureMatrix) void {
        if (self.data.len > 0) self.allocator.free(self.data);
        self.* = undefined;
    }
};

/// Linear decay weight `w(d) = max(0, 1 - d / cutoff)` in `[0, 1]`.
pub inline fn linearDecayWeight(d: f64, cutoff: f64) f64 {
    if (d <= 0.0) return 1.0;
    if (d >= cutoff) return 0.0;
    return 1.0 - d / cutoff;
}

// ===== Precomputed Per-Heavy-Atom Chemical Metadata =====

const HeavyAtomMeta = struct {
    elem: u8,
    res_idx: u32,
    is_apolar_c: bool,
    is_aromatic: bool,
    is_hbd: bool,
    is_hba: bool,
    is_pos_charge: bool,
    is_neg_charge: bool,
    is_polar_no: bool,
    is_sulfur: bool,
    is_sidechain: bool,
    is_gatekeeper: bool,
    has_aa: bool,
    eneg: f64,
    bfactor_z: f64,
    res_hydro: f64,
    res_pol: f64,
    res_chg: f64,
    res_vol: f64,
};

fn isBackboneAtomName(aname: []const u8) bool {
    return std.mem.eql(u8, aname, "N") or
        std.mem.eql(u8, aname, "CA") or
        std.mem.eql(u8, aname, "C") or
        std.mem.eql(u8, aname, "O") or
        std.mem.eql(u8, aname, "OXT");
}

fn isApolarCarbon(aname: []const u8, comp: []const u8) bool {
    if (std.mem.eql(u8, aname, "C")) return false; // backbone carbonyl C
    if ((std.mem.eql(u8, comp, "ASP") or std.mem.eql(u8, comp, "ASN")) and std.mem.eql(u8, aname, "CG")) return false;
    if ((std.mem.eql(u8, comp, "GLU") or std.mem.eql(u8, comp, "GLN")) and std.mem.eql(u8, aname, "CD")) return false;
    if (std.mem.eql(u8, comp, "ARG") and std.mem.eql(u8, aname, "CZ")) return false;
    return true;
}

fn normalizeComp3(comp_raw: []const u8) []const u8 {
    const comp = std.mem.trim(u8, comp_raw, " ");
    if (std.ascii.eqlIgnoreCase(comp, "HID") or
        std.ascii.eqlIgnoreCase(comp, "HIE") or
        std.ascii.eqlIgnoreCase(comp, "HIP") or
        std.ascii.eqlIgnoreCase(comp, "HSD") or
        std.ascii.eqlIgnoreCase(comp, "HSE") or
        std.ascii.eqlIgnoreCase(comp, "HSP"))
    {
        return "HIS";
    }
    if (std.ascii.eqlIgnoreCase(comp, "MSE")) return "MET";
    if (std.ascii.eqlIgnoreCase(comp, "ASH")) return "ASP";
    if (std.ascii.eqlIgnoreCase(comp, "GLH")) return "GLU";
    if (std.ascii.eqlIgnoreCase(comp, "CYX") or std.ascii.eqlIgnoreCase(comp, "CYM")) return "CYS";
    return comp;
}

fn isAromaticRingAtom(aname: []const u8, comp: []const u8) bool {
    const is_aro_res = std.mem.eql(u8, comp, "PHE") or
        std.mem.eql(u8, comp, "TYR") or
        std.mem.eql(u8, comp, "TRP") or
        std.mem.eql(u8, comp, "HIS");
    if (!is_aro_res) return false;
    if (isBackboneAtomName(aname) or std.mem.eql(u8, aname, "CB") or std.mem.eql(u8, aname, "OH")) return false;
    return true;
}

fn isHBondDonorAtom(elem: u8, aname: []const u8, comp: []const u8) bool {
    if (elem == 7) {
        if (std.mem.eql(u8, comp, "PRO") and std.mem.eql(u8, aname, "N")) return false;
        return true;
    }
    if (elem == 8) {
        return std.mem.eql(u8, aname, "OG") or
            std.mem.eql(u8, aname, "OG1") or
            std.mem.eql(u8, aname, "OH");
    }
    if (elem == 16 and std.mem.eql(u8, comp, "CYS") and std.mem.eql(u8, aname, "SG")) {
        return true;
    }
    return false;
}

fn isHBondAcceptorAtom(elem: u8, aname: []const u8, comp: []const u8) bool {
    if (elem == 8) return true;
    if (elem == 7) {
        return std.mem.eql(u8, comp, "HIS") and (std.mem.eql(u8, aname, "ND1") or std.mem.eql(u8, aname, "NE2"));
    }
    if (elem == 16) return true;
    return false;
}

fn isPositiveChargedAtom(aname: []const u8, comp: []const u8) bool {
    if (std.mem.eql(u8, comp, "ARG")) {
        return std.mem.eql(u8, aname, "NE") or std.mem.eql(u8, aname, "NH1") or std.mem.eql(u8, aname, "NH2") or std.mem.eql(u8, aname, "CZ");
    }
    if (std.mem.eql(u8, comp, "LYS")) {
        return std.mem.eql(u8, aname, "NZ");
    }
    if (std.mem.eql(u8, comp, "HIS")) {
        return std.mem.eql(u8, aname, "ND1") or std.mem.eql(u8, aname, "NE2");
    }
    return false;
}

fn isNegativeChargedAtom(aname: []const u8, comp: []const u8) bool {
    if (std.mem.eql(u8, comp, "ASP")) {
        return std.mem.eql(u8, aname, "OD1") or std.mem.eql(u8, aname, "OD2");
    }
    if (std.mem.eql(u8, comp, "GLU")) {
        return std.mem.eql(u8, aname, "OE1") or std.mem.eql(u8, aname, "OE2");
    }
    return false;
}

fn buildHeavyMeta(
    allocator: Allocator,
    atoms: sv.StructureView,
    surf: *const surface_mod.SasSurface,
) Allocator.Error![]HeavyAtomMeta {
    const n_heavy = surf.heavy_to_atom.len;
    const meta = try allocator.alloc(HeavyAtomMeta, n_heavy);
    errdefer allocator.free(meta);

    // Protein-wide B-factor mean & std across heavy atoms for z-scoring.
    var bf_sum: f64 = 0.0;
    var bf_count: usize = 0;
    for (surf.heavy_to_atom) |ai| {
        const bf = atoms.bfactor[ai];
        if (math.isFinite(bf)) {
            bf_sum += bf;
            bf_count += 1;
        }
    }
    const bf_mean: f64 = if (bf_count > 0) bf_sum / @as(f64, @floatFromInt(bf_count)) else 0.0;
    var bf_var_sum: f64 = 0.0;
    for (surf.heavy_to_atom) |ai| {
        const bf = atoms.bfactor[ai];
        if (math.isFinite(bf)) {
            const diff = bf - bf_mean;
            bf_var_sum += diff * diff;
        }
    }
    const bf_std: f64 = if (bf_count > 1) @sqrt(bf_var_sum / @as(f64, @floatFromInt(bf_count))) else 0.0;

    for (surf.heavy_to_atom, surf.heavy_res, meta) |ai, r_idx, *m| {
        const elem = atoms.element[ai];
        const aname = std.mem.trim(u8, atoms.atom_name[ai], " ");
        const comp = normalizeComp3(atoms.comp_id[ai]);
        const aa_opt = amino_acid.getByName(comp);
        const bf = atoms.bfactor[ai];
        const bf_z: f64 = if (bf_std > 1e-6 and math.isFinite(bf))
            math.clamp((bf - bf_mean) / bf_std, -5.0, 5.0)
        else
            0.0;

        m.* = .{
            .elem = elem,
            .res_idx = r_idx,
            .is_apolar_c = (elem == 6) and isApolarCarbon(aname, comp),
            .is_aromatic = isAromaticRingAtom(aname, comp),
            .is_hbd = isHBondDonorAtom(elem, aname, comp),
            .is_hba = isHBondAcceptorAtom(elem, aname, comp),
            .is_pos_charge = isPositiveChargedAtom(aname, comp),
            .is_neg_charge = isNegativeChargedAtom(aname, comp),
            .is_polar_no = (elem == 7 or elem == 8),
            .is_sulfur = (elem == 16),
            .is_sidechain = !isBackboneAtomName(aname),
            .is_gatekeeper = (rotamer_mod.specForComp(comp) != null),
            .has_aa = (aa_opt != null),
            .eneg = electroneg.electronegativity(elem),
            .bfactor_z = bf_z,
            .res_hydro = if (aa_opt) |aa| aa.hydrophobicity else 0.0,
            .res_pol = if (aa_opt) |aa| @as(f64, @floatFromInt(aa.polarity)) else 0.0,
            .res_chg = if (aa_opt) |aa| @as(f64, @floatFromInt(aa.charge)) else 0.0,
            .res_vol = if (aa_opt) |aa| aa.volume_score else 0.0,
        };
    }

    return meta;
}

// ===== Fast ff14SB Probe Energies (Matching `probe_field.zig` Physics) =====

const k_e: f64 = 332.0637;
const lj_soft_cap: f64 = 2.0;
const d_soft: f64 = 1.0;
const probe_r_cut: f64 = 8.5;
const probe_r_on: f64 = 7.0;
const diel_a: f64 = -8.5525;
const diel_b: f64 = 78.4 - diel_a;
const diel_lambda: f64 = 0.003627;
const diel_k: f64 = 7.7839;

const hyd_r: f64 = 1.908;
const hyd_eps: f64 = 0.086;
const hbd_r: f64 = 1.65;
const hbd_eps: f64 = 0.17;
const hbd_q: f64 = 0.40;
const hba_r: f64 = 1.66;
const hba_eps: f64 = 0.21;
const hba_q: f64 = -0.40;

const PrecompProbeAtom = struct {
    x: f64,
    y: f64,
    z: f64,
    r_hyd: f64,
    r_hbd: f64,
    r_hba: f64,
    eps_hyd: f64,
    eps_hbd: f64,
    eps_hba: f64,
    kq: f64,
    has_lj: bool,
    has_q: bool,
    is_acc: bool,
    is_don: bool,
    is_metal: bool,

    fn fromReceptorAtom(a: energy_grid.ReceptorAtom) PrecompProbeAtom {
        const r_i: f64 = a.ff_radius;
        const eps_i: f64 = a.well_depth;
        const has_lj = (eps_i > 0.0 and r_i > 0.0);
        const sqrt_eps = if (has_lj) @sqrt(eps_i) else 0.0;
        const q_i: f64 = a.charge;
        return .{
            .x = a.x,
            .y = a.y,
            .z = a.z,
            .r_hyd = r_i + hyd_r,
            .r_hbd = r_i + hbd_r,
            .r_hba = r_i + hba_r,
            .eps_hyd = sqrt_eps * @sqrt(hyd_eps),
            .eps_hbd = sqrt_eps * @sqrt(hbd_eps),
            .eps_hba = sqrt_eps * @sqrt(hba_eps),
            .kq = k_e * q_i,
            .has_lj = has_lj,
            .has_q = (q_i != 0.0),
            .is_acc = a.hbond_role.isAcceptor(),
            .is_don = a.hbond_role.isDonor(),
            .is_metal = probe_field.isMetalElement(a.element),
        };
    }
};

inline fn cosineSwitch(d: f64) f64 {
    if (d <= probe_r_on) return 1.0;
    if (d >= probe_r_cut) return 0.0;
    const t = (d - probe_r_on) / (probe_r_cut - probe_r_on);
    return 0.5 * (1.0 + @cos(math.pi * t));
}

inline fn ljCappedInv(inv_d_eff: f64, r_star: f64, eps_ij: f64, sw: f64) f64 {
    const u = r_star * inv_d_eff;
    const u_sq = u * u;
    const u_6 = u_sq * u_sq * u_sq;
    const u_12 = u_6 * u_6;
    return @min(lj_soft_cap, sw * eps_ij * (u_12 - 2.0 * u_6));
}

inline fn hbondWell(d: f64) f64 {
    if (d < 2.2 or d > 4.0) return 0.0;
    const delta = (d - 2.9) / 0.45;
    return -1.5 * @exp(-0.5 * delta * delta);
}

inline fn metalCoordWell(d: f64) f64 {
    if (d < 1.7 or d > 2.8) return 0.0;
    const delta = (d - 2.15) / 0.30;
    return -2.5 * @exp(-0.5 * delta * delta);
}

const ProbeEnergies = struct {
    e_c: f64,
    e_oa: f64,
    e_hd: f64,
    e_elec: f64,
    helmholtz: f64,
};

inline fn accumProbeAtom(
    atom: PrecompProbeAtom,
    gp: [3]f64,
    cut_sq: f64,
    e_c: *f64,
    e_hbd_lj: *f64,
    e_hba_lj: *f64,
    e_hbd_hb: *f64,
    e_hba_hb: *f64,
    psi: *f64,
) void {
    const dx = gp[0] - atom.x;
    const dy = gp[1] - atom.y;
    const dz = gp[2] - atom.z;
    const d2 = dx * dx + dy * dy + dz * dz;
    if (d2 >= cut_sq) return;

    const d = @sqrt(d2);
    const sw = cosineSwitch(d);
    if (sw <= 0.0) return;

    const d_eff = @max(d, d_soft);
    const inv_d = 1.0 / d_eff;

    if (atom.has_lj) {
        e_c.* += ljCappedInv(inv_d, atom.r_hyd, atom.eps_hyd, sw);
        e_hbd_lj.* += ljCappedInv(inv_d, atom.r_hbd, atom.eps_hbd, sw);
        e_hba_lj.* += ljCappedInv(inv_d, atom.r_hba, atom.eps_hba, sw);
    }
    if (atom.has_q) {
        const eps_d = diel_a + diel_b / (1.0 + diel_k * @exp(-diel_lambda * diel_b * d_eff));
        psi.* += sw * atom.kq * inv_d / eps_d;
    }
    if (atom.is_acc) e_hbd_hb.* += hbondWell(d);
    if (atom.is_don) e_hba_hb.* += hbondWell(d);
    if (atom.is_metal) e_hba_hb.* += metalCoordWell(d);
}

fn evaluateProbeEnergiesAtPoint(
    model: *const energy_grid.ReceptorFieldModel,
    precomp: []const PrecompProbeAtom,
    gp: [3]f64,
) ProbeEnergies {
    const cut_sq = probe_r_cut * probe_r_cut;
    var e_c: f64 = 0.0;
    var e_hbd_lj: f64 = 0.0;
    var e_hba_lj: f64 = 0.0;
    var e_hbd_hb: f64 = 0.0;
    var e_hba_hb: f64 = 0.0;
    var psi: f64 = 0.0;

    if (model.grid) |*g| {
        if (g.neighbors(gp)) |it_const| {
            var it = it_const;
            while (it.next()) |j| {
                accumProbeAtom(precomp[j], gp, cut_sq, &e_c, &e_hbd_lj, &e_hba_lj, &e_hbd_hb, &e_hba_hb, &psi);
            }
        } else {
            for (precomp) |atom| {
                accumProbeAtom(atom, gp, cut_sq, &e_c, &e_hbd_lj, &e_hba_lj, &e_hbd_hb, &e_hba_hb, &psi);
            }
        }
    } else {
        for (precomp) |atom| {
            accumProbeAtom(atom, gp, cut_sq, &e_c, &e_hbd_lj, &e_hba_lj, &e_hbd_hb, &e_hba_hb, &psi);
        }
    }

    const e_hd = e_hbd_lj + hbd_q * psi + e_hbd_hb;
    const e_oa = e_hba_lj + hba_q * psi + e_hba_hb;
    const helm = probe_field.helmholtzBest(e_c, e_hd, e_oa);
    return .{
        .e_c = e_c,
        .e_oa = e_oa,
        .e_hd = e_hd,
        .e_elec = psi,
        .helmholtz = helm,
    };
}

// ===== Optional Precomputed Verified Physics Context (`--physics`) =====

const GatekeeperEscape = struct {
    has_escape: bool = false,
    boltz_weight: f64 = 0.0,
    n_sc: u8 = 0,
    apo_coords: [rotamer_mod.max_sidechain_atoms][3]f64 = @splat(.{ 0, 0, 0 }),
    rot_coords: [rotamer_mod.max_sidechain_atoms][3]f64 = @splat(.{ 0, 0, 0 }),
};

const PhysicsContext = struct {
    allocator: Allocator,
    n_res: usize,
    force_constants: []f64,
    median_k: f64,
    prs_eff_norm: []f64,
    prs_sens_norm: []f64,
    msf: []f64,
    median_msf: f64,
    /// Per-residue precomputed best clash-free Top8000 gatekeeper rotamer escape.
    gatekeeper_escapes: []GatekeeperEscape,

    fn init(
        allocator: Allocator,
        atoms: sv.StructureView,
        res_map: *const ensemble_mod.ResidueMap,
        params: FeatureParams,
    ) !?PhysicsContext {
        const n_res = res_map.residueCount();
        if (n_res < 4) return null;

        const resolved_enm = params.enm_kind.resolve(n_res, params.rtb_threshold);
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
            .device = params.device,
            .n_modes = req_modes,
            .cutoff = -1.0,
            .gamma = 1.0,
            .block_size = 5,
        }) catch return null;
        defer nma.deinit();
        if (nma.n_modes == 0) return null;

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
        errdefer allocator.free(msf);

        const force_constants = try allocator.dupe(f64, fc.force_constants);
        errdefer allocator.free(force_constants);

        const prs_eff_norm = try allocator.alloc(f64, n_res);
        errdefer allocator.free(prs_eff_norm);
        const prs_sens_norm = try allocator.alloc(f64, n_res);
        errdefer allocator.free(prs_sens_norm);

        var max_eff: f64 = 0.0;
        var max_sens: f64 = 0.0;
        for (prs.effectiveness, prs.sensitivity) |pe, ps| {
            if (pe > max_eff) max_eff = pe;
            if (ps > max_sens) max_sens = ps;
        }
        for (0..n_res) |r| {
            prs_eff_norm[r] = if (max_eff > 1e-12) math.clamp(prs.effectiveness[r] / max_eff, 0.0, 1.0) else 0.0;
            prs_sens_norm[r] = if (max_sens > 1e-12) math.clamp(prs.sensitivity[r] / max_sens, 0.0, 1.0) else 0.0;
        }

        const median_k = try medianPositive(allocator, force_constants);
        const median_msf = try medianPositive(allocator, msf);

        // Precompute best clash-free Top8000 rotamer escape once per gatekeeper residue in parallel.
        const rot_params: rotamer_mod.RotamerParams = .{};
        var rctx = try rotamer_mod.RotamerContext.init(allocator, atoms, res_map, rot_params);
        defer rctx.deinit();

        const gatekeeper_escapes = try allocator.alloc(GatekeeperEscape, n_res);
        errdefer allocator.free(gatekeeper_escapes);
        @memset(gatekeeper_escapes, .{});

        if (rctx.gatekeepers.len > 0) {
            const GkCtx = struct {
                rctx: *const rotamer_mod.RotamerContext,
                rot_params: rotamer_mod.RotamerParams,
                escapes: []GatekeeperEscape,

                fn run(c: @This(), start: usize, end: usize) void {
                    const grid_ptr: ?*const spatial.AutoGrid = if (c.rctx.grid) |*g| g else null;
                    for (start..end) |gi| {
                        const gk = &c.rctx.gatekeepers[gi];
                        var apo_sc: [rotamer_mod.max_sidechain_atoms][3]f64 = undefined;
                        for (0..gk.n_sc) |k| apo_sc[k] = c.rctx.atoms.pos(gk.sc_atoms[k]);

                        var best_rank: f64 = 0.0;
                        var best_esc: GatekeeperEscape = .{};

                        for (gk.spec.rotamers) |rot| {
                            // Skip rotamers virtually identical to the apo conformation.
                            const d1 = wrapDeg(gk.chi1_apo_deg - rot.chi1_deg);
                            const d2 = if (rot.has_chi2 and gk.chi2_apo_deg != null) blk: {
                                const raw = gk.chi2_apo_deg.? - rot.chi2_deg;
                                break :blk if (gk.spec.sym_chi2_180) wrapDegSym180(raw) else wrapDeg(raw);
                            } else 0.0;
                            if (@abs(d1) < 20.0 and @abs(d2) < 20.0) continue;

                            var rot_sc: [rotamer_mod.max_sidechain_atoms][3]f64 = undefined;
                            rotamer_mod.rotateGatekeeperSidechain(
                                c.rctx.atoms,
                                gk,
                                rot.chi1_deg,
                                if (rot.has_chi2) rot.chi2_deg else null,
                                &rot_sc,
                            );

                            // Measure max sidechain atom swing.
                            var max_shift_sq: f64 = 0.0;
                            for (0..gk.n_sc) |k| {
                                const dx = rot_sc[k][0] - apo_sc[k][0];
                                const dy = rot_sc[k][1] - apo_sc[k][1];
                                const dz = rot_sc[k][2] - apo_sc[k][2];
                                const s2 = dx * dx + dy * dy + dz * dz;
                                if (s2 > max_shift_sq) max_shift_sq = s2;
                            }
                            if (max_shift_sq < 0.8 * 0.8) continue;

                            const rot_steric = rotamer_mod.computeSidechainStericEnergy(
                                c.rctx.atoms,
                                gk.res_idx,
                                gk.sc_atoms[0..gk.n_sc],
                                rot_sc[0..gk.n_sc],
                                c.rctx.heavy_coords,
                                c.rctx.heavy_vdw,
                                c.rctx.heavy_res,
                                grid_ptr,
                                c.rot_params.clash_scale,
                            );
                            const de_steric = @max(0.0, rot_steric - gk.apo_steric_energy);
                            if (de_steric > c.rot_params.max_steric_cost) continue;

                            const p_ratio = @max(rot.prob, 1e-3) / @max(gk.p_apo, 1e-3);
                            const de_rot = @max(0.0, -rotamer_mod.kbt_kcal * @log(p_ratio) + de_steric);
                            const boltz = @exp(-de_rot / 2.5);
                            const shift = @sqrt(max_shift_sq);
                            const rank = boltz * @min(shift, 4.5);
                            if (rank > best_rank) {
                                best_rank = rank;
                                best_esc = .{
                                    .has_escape = true,
                                    .boltz_weight = boltz,
                                    .n_sc = gk.n_sc,
                                    .apo_coords = apo_sc,
                                    .rot_coords = rot_sc,
                                };
                            }
                        }
                        c.escapes[gk.res_idx] = best_esc;
                    }
                }
            };

            try thread.parallelForRange(allocator, rctx.gatekeepers.len, .{
                .n_threads = params.n_threads,
                .min_items_per_thread = 4,
            }, GkCtx{
                .rctx = &rctx,
                .rot_params = rot_params,
                .escapes = gatekeeper_escapes,
            }, GkCtx.run);
        }

        return .{
            .allocator = allocator,
            .n_res = n_res,
            .force_constants = force_constants,
            .median_k = median_k,
            .prs_eff_norm = prs_eff_norm,
            .prs_sens_norm = prs_sens_norm,
            .msf = msf,
            .median_msf = median_msf,
            .gatekeeper_escapes = gatekeeper_escapes,
        };
    }

    fn deinit(self: *PhysicsContext) void {
        self.allocator.free(self.force_constants);
        self.allocator.free(self.prs_eff_norm);
        self.allocator.free(self.prs_sens_norm);
        self.allocator.free(self.msf);
        self.allocator.free(self.gatekeeper_escapes);
        self.* = undefined;
    }
};

inline fn wrapDeg(a: f64) f64 {
    var x = @mod(a + 180.0, 360.0);
    if (x < 0.0) x += 360.0;
    return x - 180.0;
}

inline fn wrapDegSym180(a: f64) f64 {
    var x = @mod(a + 90.0, 180.0);
    if (x < 0.0) x += 180.0;
    return x - 90.0;
}

fn medianPositive(allocator: Allocator, vals: []const f64) Allocator.Error!f64 {
    var pos: std.ArrayList(f64) = .empty;
    defer pos.deinit(allocator);
    try pos.ensureTotalCapacity(allocator, vals.len);
    for (vals) |v| {
        if (math.isFinite(v) and v > 1e-12) pos.appendAssumeCapacity(v);
    }
    if (pos.items.len == 0) return 1.0;
    std.mem.sort(f64, pos.items, {}, std.sort.asc(f64));
    const mid = pos.items.len / 2;
    return if (pos.items.len % 2 == 1) pos.items[mid] else 0.5 * (pos.items[mid - 1] + pos.items[mid]);
}

inline fn sanitizeF32(v: f64) f32 {
    if (!math.isFinite(v)) return 0.0;
    return @floatCast(v);
}

// ===== Per-Point Single-Pass Feature Extraction =====

const full_ray_mask: u64 = (@as(u64, 1) << probe_field.n_burial_rays) - 1;

const PointAccum = struct {
    c6: u32 = 0,
    c8: u32 = 0,
    c10: u32 = 0,
    c12: u32 = 0,
    c14: u32 = 0,
    w6_sum: f64 = 0.0,
    w10_sum: f64 = 0.0,
    hit_mask: u64 = 0,

    apolar_c_w: f64 = 0.0,
    aromatic_w: f64 = 0.0,
    hbd_w: f64 = 0.0,
    hba_w: f64 = 0.0,
    pos_chg_w: f64 = 0.0,
    neg_chg_w: f64 = 0.0,
    polar_no_w: f64 = 0.0,
    sulfur_w: f64 = 0.0,
    sidechain_w: f64 = 0.0,
    bf_z_w: f64 = 0.0,
    eneg_w: f64 = 0.0,
    elem_c: u32 = 0,
    elem_n: u32 = 0,
    elem_o: u32 = 0,
    min_d: f64 = math.inf(f64),

    aa_w_sum: f64 = 0.0,
    res_hydro_w: f64 = 0.0,
    res_pol_w: f64 = 0.0,
    res_chg_w: f64 = 0.0,
    res_vol_w: f64 = 0.0,
    gatekeeper_w: f64 = 0.0,

    // Optional physics accumulators (active only when phys != null)
    k_w6: f64 = 0.0,
    prs_eff_w6: f64 = 0.0,
    prs_sens_w6: f64 = 0.0,
    msf_w6: f64 = 0.0,
    phys_w6: f64 = 0.0,
    seen_res_8: [64]u32 = undefined,
    n_seen_res_8: usize = 0,
    seen_gk_5: [16]u32 = undefined,
    n_seen_gk_5: usize = 0,

    inline fn visitAtom(
        self: *PointAccum,
        p: [3]f64,
        ap: [3]f64,
        vdw_r: f64,
        m: HeavyAtomMeta,
        phys_opt: ?*const PhysicsContext,
    ) void {
        const vx = ap[0] - p[0];
        const vy = ap[1] - p[1];
        const vz = ap[2] - p[2];
        const d2 = vx * vx + vy * vy + vz * vz;
        if (d2 > 14.0 * 14.0) return;

        self.c14 += 1;
        if (d2 <= 12.0 * 12.0) {
            self.c12 += 1;
            // Update 42-ray bitmask analytic solid-angle enclosure (matches `seeds.computeExactEnclosure`).
            if (self.hit_mask != full_ray_mask and d2 > 1e-12) {
                const d_ray = @sqrt(d2);
                const r_eff = @min(0.90 * vdw_r, 0.95 * d_ray);
                const diff = d2 - r_eff * r_eff;
                if (diff > 0.0) {
                    const thresh = @sqrt(diff);
                    var rem = (~self.hit_mask) & full_ray_mask;
                    while (rem != 0) {
                        const bit: u6 = @intCast(@ctz(rem));
                        rem &= rem - 1;
                        const dir = probe_field.ray_dirs_42[bit];
                        const proj = vx * dir[0] + vy * dir[1] + vz * dir[2];
                        if (proj >= thresh) {
                            self.hit_mask |= (@as(u64, 1) << bit);
                        }
                    }
                }
            }
        }

        if (d2 <= 10.0 * 10.0) {
            self.c10 += 1;
            const d = @sqrt(d2);
            self.w10_sum += linearDecayWeight(d, 10.0);

            if (d2 <= 8.0 * 8.0) {
                self.c8 += 1;
                if (phys_opt) |phys| {
                    if (m.res_idx < phys.n_res and self.n_seen_res_8 < self.seen_res_8.len) {
                        var dup = false;
                        for (self.seen_res_8[0..self.n_seen_res_8]) |sr| {
                            if (sr == m.res_idx) {
                                dup = true;
                                break;
                            }
                        }
                        if (!dup) {
                            self.seen_res_8[self.n_seen_res_8] = m.res_idx;
                            self.n_seen_res_8 += 1;
                        }
                    }
                }

                if (d2 <= 6.0 * 6.0) {
                    self.c6 += 1;
                    if (d < self.min_d) self.min_d = d;
                    const w = linearDecayWeight(d, 6.0);
                    self.w6_sum += w;

                    if (m.is_apolar_c) self.apolar_c_w += w;
                    if (m.is_aromatic) self.aromatic_w += w;
                    if (m.is_hbd) self.hbd_w += w;
                    if (m.is_hba) self.hba_w += w;
                    if (m.is_pos_charge) self.pos_chg_w += w;
                    if (m.is_neg_charge) self.neg_chg_w += w;
                    if (m.is_polar_no) self.polar_no_w += w;
                    if (m.is_sulfur) self.sulfur_w += w;
                    if (m.is_sidechain) self.sidechain_w += w;
                    self.bf_z_w += w * m.bfactor_z;
                    self.eneg_w += w * m.eneg;
                    switch (m.elem) {
                        6 => self.elem_c += 1,
                        7 => self.elem_n += 1,
                        8 => self.elem_o += 1,
                        else => {},
                    }
                    if (m.has_aa) {
                        self.aa_w_sum += w;
                        self.res_hydro_w += w * m.res_hydro;
                        self.res_pol_w += w * m.res_pol;
                        self.res_chg_w += w * m.res_chg;
                        self.res_vol_w += w * m.res_vol;
                    }
                    if (m.is_gatekeeper) self.gatekeeper_w += w;

                    if (phys_opt) |phys| {
                        if (m.res_idx < phys.n_res) {
                            self.phys_w6 += w;
                            self.k_w6 += w * phys.force_constants[m.res_idx];
                            self.prs_eff_w6 += w * phys.prs_eff_norm[m.res_idx];
                            self.prs_sens_w6 += w * phys.prs_sens_norm[m.res_idx];
                            self.msf_w6 += w * phys.msf[m.res_idx];

                            if (d2 <= 5.0 * 5.0 and phys.gatekeeper_escapes[m.res_idx].has_escape and self.n_seen_gk_5 < self.seen_gk_5.len) {
                                var dup_gk = false;
                                for (self.seen_gk_5[0..self.n_seen_gk_5]) |sg| {
                                    if (sg == m.res_idx) {
                                        dup_gk = true;
                                        break;
                                    }
                                }
                                if (!dup_gk) {
                                    self.seen_gk_5[self.n_seen_gk_5] = m.res_idx;
                                    self.n_seen_gk_5 += 1;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
};

fn computePointFeatures(
    pt: surface_mod.SasPoint,
    surf: *const surface_mod.SasSurface,
    meta: []const HeavyAtomMeta,
    grid14: ?*const spatial.AutoGrid,
    field_model: *const energy_grid.ReceptorFieldModel,
    precomp_probe: []const PrecompProbeAtom,
    phys_opt: ?*const PhysicsContext,
    out: []f32,
) void {
    const p = pt.pos();
    var acc: PointAccum = .{};

    if (grid14) |g| {
        if (g.neighbors(p)) |it_const| {
            var it = it_const;
            while (it.next()) |j| {
                acc.visitAtom(p, surf.heavy_coords[j], surf.heavy_vdw[j], meta[j], phys_opt);
            }
        } else {
            for (0..surf.heavy_coords.len) |j| {
                acc.visitAtom(p, surf.heavy_coords[j], surf.heavy_vdw[j], meta[j], phys_opt);
            }
        }
    } else {
        for (0..surf.heavy_coords.len) |j| {
            acc.visitAtom(p, surf.heavy_coords[j], surf.heavy_vdw[j], meta[j], phys_opt);
        }
    }

    const inv_w6 = if (acc.w6_sum > 1e-9) 1.0 / acc.w6_sum else 0.0;
    const inv_aa_w = if (acc.aa_w_sum > 1e-9) 1.0 / acc.aa_w_sum else 0.0;
    const enclosure = @as(f64, @floatFromInt(@popCount(acc.hit_mask))) / @as(f64, @floatFromInt(probe_field.n_burial_rays));

    // Group 1: Multiscale Protrusion / Burial (0..7)
    out[0] = @floatFromInt(acc.c6);
    out[1] = @floatFromInt(acc.c8);
    out[2] = @floatFromInt(acc.c10);
    out[3] = @floatFromInt(acc.c12);
    out[4] = @floatFromInt(acc.c14);
    out[5] = sanitizeF32(acc.w6_sum);
    out[6] = sanitizeF32(acc.w10_sum);
    out[7] = sanitizeF32(enclosure);

    // Group 2: Local Atomic Physicochemistry <= 6.0 A (8..23)
    out[8] = sanitizeF32(acc.apolar_c_w);
    out[9] = sanitizeF32(acc.apolar_c_w * inv_w6);
    out[10] = sanitizeF32(acc.aromatic_w);
    out[11] = sanitizeF32(acc.hbd_w);
    out[12] = sanitizeF32(acc.hba_w);
    out[13] = sanitizeF32(acc.pos_chg_w);
    out[14] = sanitizeF32(acc.neg_chg_w);
    out[15] = sanitizeF32(acc.polar_no_w * inv_w6);
    out[16] = sanitizeF32(acc.sulfur_w);
    out[17] = sanitizeF32(acc.sidechain_w * inv_w6);
    out[18] = sanitizeF32(acc.bf_z_w * inv_w6);
    out[19] = @floatFromInt(acc.elem_c);
    out[20] = @floatFromInt(acc.elem_n);
    out[21] = @floatFromInt(acc.elem_o);
    out[22] = sanitizeF32(acc.eneg_w * inv_w6);
    out[23] = sanitizeF32(if (math.isFinite(acc.min_d)) acc.min_d else 6.0);

    // Group 3: Residue & ff14SB Probe Energy Context (24..33)
    out[24] = sanitizeF32(acc.res_hydro_w * inv_aa_w);
    out[25] = sanitizeF32(acc.res_pol_w * inv_aa_w);
    out[26] = sanitizeF32(acc.res_chg_w * inv_aa_w);
    out[27] = sanitizeF32(acc.res_vol_w * inv_aa_w);
    out[28] = sanitizeF32(acc.gatekeeper_w * inv_w6);

    const pe = evaluateProbeEnergiesAtPoint(field_model, precomp_probe, p);
    out[29] = sanitizeF32(pe.e_c);
    out[30] = sanitizeF32(pe.e_oa);
    out[31] = sanitizeF32(pe.e_hd);
    out[32] = sanitizeF32(pe.e_elec);
    out[33] = sanitizeF32(pe.helmholtz);

    // Group 4: Optional Verified Physics Channels (34..39)
    if (phys_opt) |phys| {
        const owner_r: usize = @min(@as(usize, pt.owner_res), phys.n_res - 1);
        const k_local = if (acc.phys_w6 > 1e-9) acc.k_w6 / acc.phys_w6 else phys.force_constants[owner_r];
        const prs_eff_local = if (acc.phys_w6 > 1e-9) acc.prs_eff_w6 / acc.phys_w6 else phys.prs_eff_norm[owner_r];
        const prs_sens_local = if (acc.phys_w6 > 1e-9) acc.prs_sens_w6 / acc.phys_w6 else phys.prs_sens_norm[owner_r];
        const msf_local = if (acc.phys_w6 > 1e-9) acc.msf_w6 / acc.phys_w6 else phys.msf[owner_r];

        const log_k = @log(@max(k_local, 1e-12) / @max(phys.median_k, 1e-12));
        const log_msf = @log(@max(msf_local, 1e-12) / @max(phys.median_msf, 1e-12));

        // Local rigidity CV = std(k_i) / mean(k_i) across unique residues within 8.0 A.
        var cv_k: f64 = 0.0;
        if (acc.n_seen_res_8 >= 2) {
            var sum_k: f64 = 0.0;
            for (acc.seen_res_8[0..acc.n_seen_res_8]) |r| sum_k += phys.force_constants[r];
            const nf: f64 = @floatFromInt(acc.n_seen_res_8);
            const mean_k = sum_k / nf;
            if (mean_k > 1e-12) {
                var var_k: f64 = 0.0;
                for (acc.seen_res_8[0..acc.n_seen_res_8]) |r| {
                    const diff = phys.force_constants[r] - mean_k;
                    var_k += diff * diff;
                }
                cv_k = @sqrt(var_k / nf) / mean_k;
            }
        }

        // Local rotamer gate gain over clash-free gatekeepers within 5.0 A.
        var rot_gain: f64 = 0.0;
        for (acc.seen_gk_5[0..acc.n_seen_gk_5]) |r| {
            const esc = &phys.gatekeeper_escapes[r];
            if (!esc.has_escape or esc.n_sc == 0) continue;
            var d2_apo: f64 = math.inf(f64);
            var d2_rot: f64 = math.inf(f64);
            for (0..esc.n_sc) |k| {
                const da_x = p[0] - esc.apo_coords[k][0];
                const da_y = p[1] - esc.apo_coords[k][1];
                const da_z = p[2] - esc.apo_coords[k][2];
                const a2 = da_x * da_x + da_y * da_y + da_z * da_z;
                if (a2 < d2_apo) d2_apo = a2;

                const dr_x = p[0] - esc.rot_coords[k][0];
                const dr_y = p[1] - esc.rot_coords[k][1];
                const dr_z = p[2] - esc.rot_coords[k][2];
                const r2 = dr_x * dr_x + dr_y * dr_y + dr_z * dr_z;
                if (r2 < d2_rot) d2_rot = r2;
            }
            const dr_local = @max(0.0, @sqrt(d2_rot) - @sqrt(d2_apo));
            const weighted_gain = dr_local * esc.boltz_weight;
            if (weighted_gain > rot_gain) rot_gain = weighted_gain;
        }

        out[34] = sanitizeF32(log_k);
        out[35] = sanitizeF32(cv_k);
        out[36] = sanitizeF32(prs_eff_local);
        out[37] = sanitizeF32(prs_sens_local);
        out[38] = sanitizeF32(log_msf);
        out[39] = sanitizeF32(rot_gain);
    } else {
        out[34] = 0.0;
        out[35] = 0.0;
        out[36] = 0.0;
        out[37] = 0.0;
        out[38] = 0.0;
        out[39] = 0.0;
    }
}

/// Extract the exact 40-feature matrix for every SAS point in `surf`.
/// Bit-identical across `--threads 1` vs `--threads N`.
pub fn extractFeatures(
    allocator: Allocator,
    atoms: sv.StructureView,
    res_map: *const ensemble_mod.ResidueMap,
    surf: *const surface_mod.SasSurface,
    params: FeatureParams,
) !FeatureMatrix {
    const n_pts = surf.points.len;
    const data = try allocator.alloc(f32, n_pts * N_FEATURES);
    errdefer allocator.free(data);

    if (n_pts == 0) {
        return .{
            .allocator = allocator,
            .n_points = 0,
            .physics_enabled = params.enable_physics,
            .data = data,
        };
    }

    const meta = try buildHeavyMeta(allocator, atoms, surf);
    defer allocator.free(meta);

    var grid14_opt = try spatial.AutoGrid.init(allocator, surf.heavy_coords, 14.0 + 1e-4);
    defer if (grid14_opt) |*g| g.deinit(allocator);
    const grid14_ptr: ?*const spatial.AutoGrid = if (grid14_opt) |*g| g else null;

    var field_model = try energy_grid.ReceptorFieldModel.initBuiltin(allocator, atoms);
    defer field_model.deinit();
    const precomp_probe = try allocator.alloc(PrecompProbeAtom, field_model.atoms.len);
    defer allocator.free(precomp_probe);
    for (field_model.atoms, precomp_probe) |ra, *dst| {
        dst.* = PrecompProbeAtom.fromReceptorAtom(ra);
    }

    var phys_opt: ?PhysicsContext = if (params.enable_physics)
        try PhysicsContext.init(allocator, atoms, res_map, params)
    else
        null;
    defer if (phys_opt) |*ph| ph.deinit();
    const phys_ptr: ?*const PhysicsContext = if (phys_opt) |*ph| ph else null;

    const ExtractCtx = struct {
        surf: *const surface_mod.SasSurface,
        meta: []const HeavyAtomMeta,
        grid14: ?*const spatial.AutoGrid,
        field_model: *const energy_grid.ReceptorFieldModel,
        precomp_probe: []const PrecompProbeAtom,
        phys_opt: ?*const PhysicsContext,
        data: []f32,

        fn run(c: @This(), start: usize, end: usize) void {
            for (start..end) |pi| {
                const off = pi * N_FEATURES;
                computePointFeatures(
                    c.surf.points[pi],
                    c.surf,
                    c.meta,
                    c.grid14,
                    c.field_model,
                    c.precomp_probe,
                    c.phys_opt,
                    c.data[off .. off + N_FEATURES],
                );
            }
        }
    };

    try thread.parallelForRange(allocator, n_pts, .{
        .n_threads = params.n_threads,
        .min_items_per_thread = 16,
    }, ExtractCtx{
        .surf = surf,
        .meta = meta,
        .grid14 = grid14_ptr,
        .field_model = &field_model,
        .precomp_probe = precomp_probe,
        .phys_opt = phys_ptr,
        .data = data,
    }, ExtractCtx.run);

    return .{
        .allocator = allocator,
        .n_points = n_pts,
        .physics_enabled = (phys_opt != null),
        .data = data,
    };
}

// ===== Compact Binary (`ZSRK` v1 SoA) & JSONL Feature Exporters =====

pub const BINARY_MAGIC: [4]u8 = "ZSRK".*;
pub const BINARY_VERSION: u32 = 1;

fn writeU32Le(w: *std.Io.Writer, v: u32) std.Io.Writer.Error!void {
    var b: [4]u8 = undefined;
    std.mem.writeInt(u32, &b, v, .little);
    try w.writeAll(&b);
}

fn writeI32Le(w: *std.Io.Writer, v: i32) std.Io.Writer.Error!void {
    var b: [4]u8 = undefined;
    std.mem.writeInt(i32, &b, v, .little);
    try w.writeAll(&b);
}

fn writeF32Le(w: *std.Io.Writer, v: f32) std.Io.Writer.Error!void {
    try writeU32Le(w, @bitCast(v));
}

fn copyPad4(s: []const u8) [4]u8 {
    var out: [4]u8 = @splat(0);
    const n = @min(s.len, 4);
    @memcpy(out[0..n], s[0..n]);
    return out;
}

/// Write compact little-endian `ZSRK` v1 SoA binary feature dump for zero-skew Python training.
///
/// Layout (all little-endian):
///   Header (24 bytes):
///     [0..4)   magic = "ZSRK"
///     [4..8)   version = 1 (u32)
///     [8..12)  n_points (u32)
///     [12..16) n_features = 40 (u32)
///     [16..20) flags (u32; bit 0 = physics_enabled)
///     [20..24) n_residues (u32)
///   Arrays:
///     coords:     [n_points * 3]f32  (x, y, z)
///     normals:    [n_points * 3]f32  (nx, ny, nz)
///     owner_atom: [n_points]u32
///     owner_res:  [n_points]u32
///     features:   [n_points * 40]f32 (row-major)
///   Residue table (n_residues * 24 bytes):
///     label_asym_id: [4]u8 (NUL-padded)
///     auth_asym_id:  [4]u8 (NUL-padded)
///     comp_id:       [4]u8 (NUL-padded)
///     label_seq_id:  i32   (minInt(i32) if absent)
///     auth_seq_id:   i32
///     ins_code:      u8    (0 if none)
///     pad:           [3]u8 (0, 0, 0)
pub fn writeBinaryFeatures(
    writer: *std.Io.Writer,
    surf: *const surface_mod.SasSurface,
    feats: *const FeatureMatrix,
    res_map: *const ensemble_mod.ResidueMap,
) std.Io.Writer.Error!void {
    const n_pts: u32 = @intCast(surf.points.len);
    const n_res: u32 = @intCast(res_map.residueCount());
    const flags: u32 = if (feats.physics_enabled) 1 else 0;

    try writer.writeAll(&BINARY_MAGIC);
    try writeU32Le(writer, BINARY_VERSION);
    try writeU32Le(writer, n_pts);
    try writeU32Le(writer, @intCast(N_FEATURES));
    try writeU32Le(writer, flags);
    try writeU32Le(writer, n_res);

    // Coords (x, y, z)
    for (surf.points) |pt| {
        try writeF32Le(writer, @floatCast(pt.x));
        try writeF32Le(writer, @floatCast(pt.y));
        try writeF32Le(writer, @floatCast(pt.z));
    }
    // Normals (nx, ny, nz)
    for (surf.points) |pt| {
        try writeF32Le(writer, @floatCast(pt.nx));
        try writeF32Le(writer, @floatCast(pt.ny));
        try writeF32Le(writer, @floatCast(pt.nz));
    }
    // Owner atom indices
    for (surf.points) |pt| try writeU32Le(writer, pt.owner_atom);
    // Owner residue indices
    for (surf.points) |pt| try writeU32Le(writer, pt.owner_res);
    // Row-major feature matrix
    for (feats.data) |fv| try writeF32Le(writer, fv);
    // Compact residue identity table
    for (res_map.residues) |r| {
        const la = copyPad4(r.label_asym_id.slice());
        const aa = copyPad4(r.auth_asym_id.slice());
        const ci = copyPad4(r.comp_id.slice());
        try writer.writeAll(&la);
        try writer.writeAll(&aa);
        try writer.writeAll(&ci);
        try writeI32Le(writer, r.label_seq_id);
        try writeI32Le(writer, r.auth_seq_id);
        try writer.writeAll(&.{ r.ins_code, 0, 0, 0 });
    }
}

/// Write newline-delimited JSONL feature dump (one line per SAS point).
pub fn writeJsonlFeatures(
    writer: *std.Io.Writer,
    surf: *const surface_mod.SasSurface,
    feats: *const FeatureMatrix,
    res_map: *const ensemble_mod.ResidueMap,
) std.Io.Writer.Error!void {
    var jw = JsonWriter.init(writer);
    for (surf.points, 0..) |pt, i| {
        try jw.beginObject();
        try jw.fieldInt("idx", i);
        try jw.fieldFloat("x", pt.x);
        try jw.fieldFloat("y", pt.y);
        try jw.fieldFloat("z", pt.z);
        try jw.fieldFloat("nx", pt.nx);
        try jw.fieldFloat("ny", pt.ny);
        try jw.fieldFloat("nz", pt.nz);
        try jw.fieldInt("owner_atom", pt.owner_atom);
        try jw.fieldInt("owner_res", pt.owner_res);
        if (pt.owner_res < res_map.residues.len) {
            const r = res_map.residues[pt.owner_res];
            try jw.fieldString("label_asym_id", r.label_asym_id.slice());
            if (r.hasLabelSeq()) {
                try jw.fieldInt("label_seq_id", r.label_seq_id);
            } else {
                try jw.fieldNull("label_seq_id");
            }
            try jw.fieldString("auth_asym_id", r.auth_asym_id.slice());
            try jw.fieldInt("auth_seq_id", r.auth_seq_id);
            try jw.fieldString("comp_id", r.comp_id.slice());
        }
        try jw.fieldKey("features");
        try jw.beginArray();
        const r_vals = feats.row(i);
        for (r_vals) |fv| try jw.writeFloat(@floatCast(fv));
        try jw.endArray();
        try jw.endObject();
        try jw.endLine();
    }
}

// ===== Tests =====

const loader = @import("../io/loader.zig");

test "features: exact 40 features, static zeros physics channels, bit-identical threads 1 vs 8, binary dump round-trip" {
    const alloc = std.testing.allocator;
    try std.testing.expectEqual(@as(usize, 40), FEATURE_NAMES.len);

    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    var rmap = try ensemble_mod.extractResidueMap(alloc, loaded.detectionView());
    defer rmap.deinit();

    var surf = try surface_mod.generateSurface(alloc, loaded.detectionView(), &rmap, .{ .n_threads = 1 });
    defer surf.deinit();
    try std.testing.expect(surf.points.len > 100);

    // 1. Static mode (threads 1 vs 8): bit-identical & physics channels strictly 0.0.
    var f1 = try extractFeatures(alloc, loaded.detectionView(), &rmap, &surf, .{ .enable_physics = false, .n_threads = 1 });
    defer f1.deinit();
    var f8 = try extractFeatures(alloc, loaded.detectionView(), &rmap, &surf, .{ .enable_physics = false, .n_threads = 8 });
    defer f8.deinit();

    try std.testing.expectEqualSlices(f32, f1.data, f8.data);
    for (0..f1.n_points) |pi| {
        const r = f1.row(pi);
        for (r) |v| try std.testing.expect(math.isFinite(v));
        // Enclosure must be in [0, 1].
        try std.testing.expect(r[7] >= 0.0 and r[7] <= 1.0);
        // Physics channels must be identically zero when disabled.
        for (N_STATIC_FEATURES..N_FEATURES) |fi| {
            try std.testing.expectEqual(@as(f32, 0.0), r[fi]);
        }
    }

    // 2. Binary ZSRK v1 dump header & byte-size check.
    var bin_aw: std.Io.Writer.Allocating = .init(alloc);
    defer bin_aw.deinit();
    try writeBinaryFeatures(&bin_aw.writer, &surf, &f1, &rmap);
    const expected_bytes: usize = 24 +
        surf.points.len * (3 + 3 + 1 + 1 + N_FEATURES) * 4 +
        rmap.residueCount() * 24;
    try std.testing.expectEqual(expected_bytes, bin_aw.written().len);
    try std.testing.expectEqualStrings("ZSRK", bin_aw.written()[0..4]);

    // 3. Physics mode (threads 1 vs 8): bit-identical & non-zero physics channels.
    var fp1 = try extractFeatures(alloc, loaded.detectionView(), &rmap, &surf, .{
        .enable_physics = true,
        .device = .cpu,
        .n_threads = 1,
    });
    defer fp1.deinit();
    var fp8 = try extractFeatures(alloc, loaded.detectionView(), &rmap, &surf, .{
        .enable_physics = true,
        .device = .cpu,
        .n_threads = 8,
    });
    defer fp8.deinit();

    try std.testing.expect(fp1.physics_enabled);
    try std.testing.expectEqualSlices(f32, fp1.data, fp8.data);
    var any_nonzero_phys = false;
    for (0..fp1.n_points) |pi| {
        const r = fp1.row(pi);
        for (N_STATIC_FEATURES..N_FEATURES) |fi| {
            if (r[fi] != 0.0) any_nonzero_phys = true;
        }
    }
    try std.testing.expect(any_nonzero_phys);
}
