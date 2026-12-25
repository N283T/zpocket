//! Deterministic Normal Mode Analysis (NMA) Conformational Ensemble Generator
//! for `zpocket dyn` (`DynPocket`).
//!
//! Pipeline:
//!   1. Extract receptor residue table (`ResidueMap`) with dual `label_*`/`auth_*`
//!      IDs and Cα node coordinates (falling back to C4' or heavy-atom centroid
//!      for non-standard / synthetic residues).
//!   2. Solve low-frequency collective modes via `znma.enm` (`pfANM` default,
//!      plus `ANM` 15 Å and `RTB` for large complexes; Apple Metal / CPU).
//!   3. Lift coarse-grained Cα displacements to all heavy atoms via
//!      `znma.prs.displaceAllAtomRigid` (local Kabsch rigid-residue isometries,
//!      strictly preserving every intra-residue covalent bond length `< 1e-12 Å`).
//!   4. Apply a deterministic `AutoGrid`-accelerated steric-clash damping guard
//!      (binary search on amplitude `s in [0, 1]` whenever any non-bonded
//!      inter-residue heavy-atom pair drops below `clash_cutoff`, default `1.8 Å`).
//!   5. Tag every frame with its exact harmonic mode energy
//!      `E_frame = 0.5 * sum_m lambda_m * q_eff[m]^2` and Boltzmann weight
//!      `w_frame = exp(-beta * E_frame)`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const znma = @import("znma");
const sv = @import("../model/structure_view.zig");
const candidate = @import("../model/candidate.zig");

pub const Vec3 = znma.enm.Vec3;
pub const DeviceKind = znma.enm.DeviceKind;
pub const RigidLiftMode = znma.prs.RigidLiftMode;

pub const Error = error{
    TooFewResidues,
    InvalidParams,
    NoNonTrivialModes,
} || Allocator.Error || znma.enm.Error || znma.analysis.Error || znma.prs.Error;

/// Elastic Network Model selector for `zpocket dyn`.
pub const EnmKind = enum {
    /// Automatic selection: `pfanm` when `n_residues <= rtb_threshold`, else `rtb`.
    auto,
    /// Parameter-free ANM (1/r^2 spring weights, no hard cutoff fragility).
    pfanm,
    /// Standard Anisotropic Network Model (default 15.0 Å cutoff).
    anm,
    /// Rotations-Translations of Blocks (fast Galerkin reduction for large complexes).
    rtb,

    pub fn name(self: EnmKind) []const u8 {
        return switch (self) {
            .auto => "auto",
            .pfanm => "pfanm",
            .anm => "anm",
            .rtb => "rtb",
        };
    }

    pub fn fromString(s: []const u8) ?EnmKind {
        if (std.ascii.eqlIgnoreCase(s, "auto")) return .auto;
        if (std.ascii.eqlIgnoreCase(s, "pfanm") or std.ascii.eqlIgnoreCase(s, "pf-anm") or std.ascii.eqlIgnoreCase(s, "pf_anm")) return .pfanm;
        if (std.ascii.eqlIgnoreCase(s, "anm")) return .anm;
        if (std.ascii.eqlIgnoreCase(s, "rtb")) return .rtb;
        return null;
    }

    /// Resolve `.auto` into a concrete ENM model based on residue count and `rtb_threshold`.
    pub fn resolve(self: EnmKind, n_residues: usize, rtb_threshold: u32) EnmKind {
        return switch (self) {
            .auto => if (n_residues <= @as(usize, rtb_threshold)) .pfanm else .rtb,
            else => self,
        };
    }

    pub fn toZnmaModel(self: EnmKind) znma.enm.ModelKind {
        return switch (self) {
            .auto, .pfanm => .pfanm,
            .anm => .anm,
            .rtb => .rtb,
        };
    }
};

/// Parameters controlling NMA ensemble generation.
pub const EnsembleParams = struct {
    enm_kind: EnmKind = .auto,
    /// Residue count threshold above which `--enm auto` switches from `pfanm` to `rtb` (default: 600).
    rtb_threshold: u32 = 600,
    /// Number of lowest non-trivial modes used for ensemble excursions (default: 8).
    n_modes: u32 = 8,
    /// Minimum modes solved for MSF & PRS Green's function (default: 20).
    prs_modes: u32 = 20,
    /// Target Cα RMSD excursion in Angstroms (default: 2.0 Å).
    rmsd: f64 = 2.0,
    /// Total ensemble frames including apo frame 0 (default: 17 = 1 + 2*8).
    /// Frames `1..2K` are single-mode `±rmsd` excursions; frames beyond `1+2K`
    /// are deterministic Halton multi-mode thermal combinations.
    n_samples: u32 = 17,
    /// Optional ENM cutoff override (`< 0` uses model default: 0 for pfANM, 15 A for ANM/RTB).
    cutoff: f64 = -1.0,
    /// Uniform spring constant scale `gamma` (cancels identically in dimensionless Boltzmann weights).
    gamma: f64 = 1.0,
    /// RTB block size in residues.
    block_size: u32 = 5,
    /// Compute device for `znma` (`auto`, `metal`, `cuda`, `cpu`).
    device: DeviceKind = .auto,
    /// Rigid-residue all-atom lifting strategy (`local_frame_kabsch` default).
    lift_mode: RigidLiftMode = .local_frame_kabsch,
    /// Minimum allowed non-bonded inter-residue heavy-atom distance in Angstroms (default: 1.8 Å).
    clash_cutoff: f64 = 1.8,
    /// Pairs closer than this in the apo reference (e.g. peptide C–N ~1.33 Å,
    /// disulfide S–S ~2.03 Å) are treated as bonded/pre-existing and excluded from
    /// steric-clash damping.
    bonded_apo_cutoff: f64 = 2.1,
    /// Enable steric-clash binary-search damping guard.
    enable_clash_guard: bool = true,
    /// Binary search iterations for clash damping (10 steps => ~0.001 precision).
    clash_search_iters: u32 = 10,

    pub fn validate(self: EnsembleParams) Error!void {
        if (self.rtb_threshold == 0) return error.InvalidParams;
        if (self.n_modes == 0) return error.InvalidParams;
        if (self.n_samples == 0) return error.InvalidParams;
        if (!std.math.isFinite(self.rmsd) or self.rmsd < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.gamma) or self.gamma <= 0.0) return error.InvalidParams;
        if (self.block_size == 0) return error.InvalidParams;
        if (!std.math.isFinite(self.clash_cutoff) or self.clash_cutoff < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.bonded_apo_cutoff) or self.bonded_apo_cutoff < 0.0) return error.InvalidParams;
    }
};

/// Mapping between receptor residues (NMA nodes) and all heavy atoms in `StructureView`.
pub const ResidueMap = struct {
    allocator: Allocator,
    /// Dual-numbered residue identity for each coarse-grained node `r in 0..n_residues`.
    residues: []candidate.ResidueRef,
    /// Cα (or fallback centroid) coordinates for each residue `r`.
    ca_coords: []Vec3,
    /// Per-atom residue index (`0..n_residues-1`), length `atoms.atomCount()`.
    residue_of_atom: []usize,
    /// CSR offsets into `atom_indices`, length `n_residues + 1`.
    atom_offsets: []u32,
    /// CSR atom indices grouped by residue, length `atoms.atomCount()`.
    atom_indices: []u32,

    pub fn residueCount(self: *const ResidueMap) usize {
        return self.residues.len;
    }

    pub fn residueAtoms(self: *const ResidueMap, res_idx: usize) []const u32 {
        return self.atom_indices[self.atom_offsets[res_idx]..self.atom_offsets[res_idx + 1]];
    }

    pub fn deinit(self: *ResidueMap) void {
        self.allocator.free(self.residues);
        self.allocator.free(self.ca_coords);
        self.allocator.free(self.residue_of_atom);
        self.allocator.free(self.atom_offsets);
        self.allocator.free(self.atom_indices);
        self.* = undefined;
    }
};

/// Extract receptor residues and Cα coordinates deterministically from `StructureView`.
pub fn extractResidueMap(allocator: Allocator, atoms: sv.StructureView) Allocator.Error!ResidueMap {
    atoms.validate();
    const n_atoms = atoms.atomCount();
    const residue_of_atom = try allocator.alloc(usize, n_atoms);
    errdefer allocator.free(residue_of_atom);

    const ResKey = struct {
        auth_chain: [8]u8,
        auth_seq: i32,
        ins_code: u8,
    };

    var key_to_idx: std.AutoHashMapUnmanaged(ResKey, usize) = .empty;
    defer key_to_idx.deinit(allocator);

    var residues_list: std.ArrayList(candidate.ResidueRef) = .empty;
    errdefer residues_list.deinit(allocator);

    var counts: std.ArrayList(u32) = .empty;
    defer counts.deinit(allocator);

    for (0..n_atoms) |ai| {
        const ach = candidate.ShortStr.fromSlice(atoms.auth_asym_id[ai]);
        const key: ResKey = .{
            .auth_chain = ach.data,
            .auth_seq = atoms.auth_seq_id[ai],
            .ins_code = atoms.ins_code[ai],
        };
        const gop = try key_to_idx.getOrPut(allocator, key);
        if (!gop.found_existing) {
            const r_idx = residues_list.items.len;
            gop.value_ptr.* = r_idx;
            try residues_list.append(allocator, .{
                .label_asym_id = candidate.ShortStr.fromSlice(atoms.label_asym_id[ai]),
                .label_seq_id = atoms.label_seq_id[ai],
                .auth_asym_id = ach,
                .auth_seq_id = atoms.auth_seq_id[ai],
                .ins_code = atoms.ins_code[ai],
                .comp_id = candidate.ShortStr.fromSlice(atoms.comp_id[ai]),
            });
            try counts.append(allocator, 0);
        }
        const r_idx = gop.value_ptr.*;
        residue_of_atom[ai] = r_idx;
        counts.items[r_idx] += 1;
    }

    const n_res = residues_list.items.len;
    const atom_offsets = try allocator.alloc(u32, n_res + 1);
    errdefer allocator.free(atom_offsets);
    var acc: u32 = 0;
    for (0..n_res) |r| {
        atom_offsets[r] = acc;
        acc += counts.items[r];
    }
    atom_offsets[n_res] = acc;

    const atom_indices = try allocator.alloc(u32, n_atoms);
    errdefer allocator.free(atom_indices);
    const cursor = try allocator.dupe(u32, atom_offsets[0..n_res]);
    defer allocator.free(cursor);

    for (0..n_atoms) |ai| {
        const r = residue_of_atom[ai];
        atom_indices[cursor[r]] = @intCast(ai);
        cursor[r] += 1;
    }

    const ca_coords = try allocator.alloc(Vec3, n_res);
    errdefer allocator.free(ca_coords);

    for (0..n_res) |r| {
        const members = atom_indices[atom_offsets[r]..atom_offsets[r + 1]];
        var found_ca: ?usize = null;
        var found_c4p: ?usize = null;
        for (members) |ai| {
            const an = std.mem.trim(u8, atoms.atom_name[ai], " ");
            if (std.mem.eql(u8, an, "CA")) {
                found_ca = ai;
                break;
            }
            if (found_c4p == null and (std.mem.eql(u8, an, "C4'") or std.mem.eql(u8, an, "C4*"))) {
                found_c4p = ai;
            }
        }
        if (found_ca orelse found_c4p) |pick| {
            ca_coords[r] = Vec3.init(atoms.x[pick], atoms.y[pick], atoms.z[pick]);
        } else {
            var sx: f64 = 0.0;
            var sy: f64 = 0.0;
            var sz: f64 = 0.0;
            var cnt: usize = 0;
            for (members) |ai| {
                if (atoms.element[ai] == 1) continue;
                sx += atoms.x[ai];
                sy += atoms.y[ai];
                sz += atoms.z[ai];
                cnt += 1;
            }
            if (cnt == 0) {
                for (members) |ai| {
                    sx += atoms.x[ai];
                    sy += atoms.y[ai];
                    sz += atoms.z[ai];
                    cnt += 1;
                }
            }
            const inv = 1.0 / @as(f64, @floatFromInt(@max(cnt, 1)));
            ca_coords[r] = Vec3.init(sx * inv, sy * inv, sz * inv);
        }
    }

    return .{
        .allocator = allocator,
        .residues = try residues_list.toOwnedSlice(allocator),
        .ca_coords = ca_coords,
        .residue_of_atom = residue_of_atom,
        .atom_offsets = atom_offsets,
        .atom_indices = atom_indices,
    };
}

pub const FrameKind = enum {
    apo,
    mode_plus,
    mode_minus,
    halton_combo,

    pub fn name(self: FrameKind) []const u8 {
        return switch (self) {
            .apo => "apo",
            .mode_plus => "mode_plus",
            .mode_minus => "mode_minus",
            .halton_combo => "halton_combo",
        };
    }
};

/// Single generated conformational frame with exact harmonic energy & Boltzmann weight.
pub const EnsembleFrame = struct {
    frame_idx: u32,
    kind: FrameKind,
    /// Primary 0-based NMA mode index (`null` for apo frame 0).
    primary_mode: ?u32 = null,
    /// Excursion sign (`+1`, `-1`, or `0` for apo / multi-mode).
    sign: i8 = 0,
    /// Realized normal-mode amplitudes `q_eff[0..n_modes_active]` after clash damping.
    mode_coords: []f64,
    /// Exact harmonic energy `E_frame = 0.5 * sum_m lambda_m * q_eff[m]^2`.
    energy: f64 = 0.0,
    /// Boltzmann weight `w_frame = exp(-beta * E_frame) in (0, 1]`.
    boltzmann_weight: f64 = 1.0,
    /// Amplitude damping scale `s_safe in [0, 1]` from steric-clash guard (`1.0` = undamped).
    damping_factor: f64 = 1.0,
    /// Realized Cα RMSD from apo reference in Angstroms.
    realized_ca_rmsd: f64 = 0.0,
    /// Minimum non-bonded inter-residue heavy-atom distance observed within clash cutoff (`inf` if none).
    min_inter_res_dist: f64 = std.math.inf(f64),
    /// All-atom Cartesian coordinates (same length as input `StructureView`).
    x: []f64,
    y: []f64,
    z: []f64,

    pub fn view(self: *const EnsembleFrame, base: sv.StructureView) sv.StructureView {
        var v = base;
        v.x = self.x;
        v.y = self.y;
        v.z = self.z;
        return v;
    }

    pub fn deinit(self: *EnsembleFrame, allocator: Allocator) void {
        if (self.mode_coords.len > 0) allocator.free(self.mode_coords);
        allocator.free(self.x);
        allocator.free(self.y);
        allocator.free(self.z);
        self.* = undefined;
    }
};

/// Owned conformational ensemble produced by NMA + `znma.prs` rigid-residue lifting + clash guard.
pub const Ensemble = struct {
    allocator: Allocator,
    enm_kind: EnmKind,
    device_used: DeviceKind,
    res_map: ResidueMap,
    nma: znma.enm.NmaResult,
    /// Number of lowest modes actively sampled for conformational excursions.
    n_modes_active: usize,
    /// Bruschweiler collectivity `kappa_m in [1/N, 1]` for each solved mode.
    collectivities: []f64,
    /// Per-residue NMA Mean-Square Fluctuation `MSF_r`.
    msf: []f64,
    /// Inverse effective temperature `beta = 1 / E_1_ref` (dimensionless scaling).
    beta: f64,
    /// Partition function `Z = sum_f w_f > 0`.
    partition_z: f64,
    /// Ensemble frames (`frames[0]` is always the unmodified static apo reference).
    frames: []EnsembleFrame,

    pub fn deinit(self: *Ensemble) void {
        self.res_map.deinit();
        self.nma.deinit();
        self.allocator.free(self.collectivities);
        self.allocator.free(self.msf);
        for (self.frames) |*f| f.deinit(self.allocator);
        self.allocator.free(self.frames);
        self.* = undefined;
    }
};

/// Generate a deterministic Boltzmann-weighted NMA conformational ensemble from `atoms`.
pub fn generateEnsemble(
    allocator: Allocator,
    atoms: sv.StructureView,
    params: EnsembleParams,
) Error!Ensemble {
    atoms.validate();
    try params.validate();

    var res_map = try extractResidueMap(allocator, atoms);
    errdefer res_map.deinit();

    const n_res = res_map.residueCount();
    if (n_res < 4) return error.TooFewResidues;

    const max_avail_modes = if (3 * n_res > 6) 3 * n_res - 6 else 0;
    if (max_avail_modes == 0) return error.NoNonTrivialModes;

    const resolved_enm = params.enm_kind.resolve(n_res, params.rtb_threshold);
    const req_solve_modes: usize = @min(max_avail_modes, @max(@as(usize, params.n_modes), @as(usize, params.prs_modes)));
    const solver_kind: znma.enm.SolverKind = switch (resolved_enm) {
        .rtb => .dense,
        .auto, .pfanm => if (n_res <= 350) .dense else .lanczos,
        .anm => if (n_res <= 220) .dense else .lanczos,
    };

    var nma = try znma.enm.solve(allocator, res_map.ca_coords, .{
        .model = resolved_enm.toZnmaModel(),
        .solver = solver_kind,
        .device = params.device,
        .n_modes = req_solve_modes,
        .cutoff = params.cutoff,
        .gamma = params.gamma,
        .block_size = params.block_size,
    });
    errdefer nma.deinit();

    if (nma.n_modes == 0) return error.NoNonTrivialModes;

    const collectivities = try allocator.alloc(f64, nma.n_modes);
    errdefer allocator.free(collectivities);
    for (0..nma.n_modes) |m| {
        collectivities[m] = try znma.analysis.calcCollectivity(&nma, m);
    }

    const msf = try znma.analysis.calcMsf(allocator, &nma, nma.n_modes);
    errdefer allocator.free(msf);

    // Count positive non-trivial modes for excursions.
    var active_modes: usize = 0;
    const max_active = @min(@as(usize, params.n_modes), nma.n_modes);
    for (0..max_active) |m| {
        if (nma.eigenvalues[m] > 1e-10) {
            active_modes = m + 1;
        }
    }
    if (active_modes == 0) active_modes = max_active;

    // Reference thermal energy scale E_1_ref = 0.5 * lambda_0 * (rmsd * sqrt(N_res))^2.
    // Setting beta = 1 / E_1_ref makes beta * E_frame dimensionless and invariant to gamma & N_res.
    const lam0 = findFirstPositiveEigenvalue(nma.eigenvalues[0..active_modes]);
    const q_ref = params.rmsd * @sqrt(@as(f64, @floatFromInt(n_res)));
    const e_ref = 0.5 * lam0 * q_ref * q_ref;
    const beta: f64 = if (e_ref > 1e-18 and std.math.isFinite(e_ref)) 1.0 / e_ref else 0.0;

    // Build apo reference coordinate buffers once for `znma.prs.displaceAllAtomRigid` and clash checks.
    const n_atoms = atoms.atomCount();
    const apo_vecs = try allocator.alloc(Vec3, n_atoms);
    defer allocator.free(apo_vecs);
    const apo_pts = try allocator.alloc([3]f64, n_atoms);
    defer allocator.free(apo_pts);
    for (0..n_atoms) |ai| {
        apo_vecs[ai] = Vec3.init(atoms.x[ai], atoms.y[ai], atoms.z[ai]);
        apo_pts[ai] = .{ atoms.x[ai], atoms.y[ai], atoms.z[ai] };
    }

    const n_frames: usize = @intCast(params.n_samples);
    const frames = try allocator.alloc(EnsembleFrame, n_frames);
    var initialized_frames: usize = 0;
    errdefer {
        for (frames[0..initialized_frames]) |*f| f.deinit(allocator);
        allocator.free(frames);
    }

    const ca_disp = try allocator.alloc(f64, 3 * n_res);
    defer allocator.free(ca_disp);
    const q_target = try allocator.alloc(f64, active_modes);
    defer allocator.free(q_target);
    const lifted_vecs = try allocator.alloc(Vec3, n_atoms);
    defer allocator.free(lifted_vecs);
    const work_pts = try allocator.alloc([3]f64, n_atoms);
    defer allocator.free(work_pts);

    var partition_z: f64 = 0.0;

    for (0..n_frames) |fi| {
        @memset(q_target, 0.0);
        var kind: FrameKind = .apo;
        var primary_mode: ?u32 = null;
        var sign: i8 = 0;

        if (fi == 0) {
            kind = .apo;
        } else if (fi <= 2 * active_modes) {
            const m_idx = (fi - 1) / 2;
            const s_val: f64 = if ((fi - 1) % 2 == 0) 1.0 else -1.0;
            kind = if (s_val > 0.0) .mode_plus else .mode_minus;
            primary_mode = @intCast(m_idx);
            sign = if (s_val > 0.0) 1 else -1;
            q_target[m_idx] = s_val * q_ref;
        } else {
            // Deterministic Halton quasi-random thermal multi-mode combination.
            kind = .halton_combo;
            const h_idx = fi - 2 * active_modes;
            fillHaltonThermalCoords(h_idx, nma.eigenvalues[0..active_modes], lam0, q_ref, q_target);
            var best_m: usize = 0;
            var best_e: f64 = -1.0;
            for (0..active_modes) |m| {
                const em = @max(0.0, nma.eigenvalues[m]) * q_target[m] * q_target[m];
                if (em > best_e) {
                    best_e = em;
                    best_m = m;
                }
            }
            primary_mode = @intCast(best_m);
        }

        const fx = try allocator.alloc(f64, n_atoms);
        errdefer allocator.free(fx);
        const fy = try allocator.alloc(f64, n_atoms);
        errdefer allocator.free(fy);
        const fz = try allocator.alloc(f64, n_atoms);
        errdefer allocator.free(fz);
        const mode_coords = try allocator.alloc(f64, active_modes);
        errdefer allocator.free(mode_coords);

        var damping_factor: f64 = 1.0;
        var min_dist: f64 = std.math.inf(f64);

        if (fi == 0 or params.rmsd == 0.0) {
            @memcpy(fx, atoms.x);
            @memcpy(fy, atoms.y);
            @memcpy(fz, atoms.z);
            @memset(mode_coords, 0.0);
        } else {
            // Build target Cα displacement vector: sum_m q_target[m] * u_m via `znma.prs`.
            try znma.prs.combineModesInto(&nma, q_target, ca_disp);

            // Lift to all heavy atoms via `znma.prs.displaceAllAtomRigid` at full scale s = 1.0.
            try znma.prs.displaceAllAtomRigid(
                allocator,
                apo_vecs,
                res_map.residue_of_atom,
                res_map.ca_coords,
                ca_disp,
                .{ .mode = params.lift_mode, .scale = 1.0 },
                lifted_vecs,
            );
            unpackVecs(lifted_vecs, fx, fy, fz);

            if (params.enable_clash_guard and params.clash_cutoff > 0.0) {
                min_dist = try minNonBondedInterResidueDist(
                    allocator,
                    atoms,
                    &res_map,
                    apo_pts,
                    fx,
                    fy,
                    fz,
                    work_pts,
                    params.clash_cutoff,
                    params.bonded_apo_cutoff,
                );
                if (min_dist < params.clash_cutoff) {
                    // Deterministic binary search for maximum clash-free scale s in [0, 1].
                    var lo: f64 = 0.0;
                    var hi: f64 = 1.0;
                    var best_s: f64 = 0.0;
                    var best_d: f64 = std.math.inf(f64);
                    for (0..params.clash_search_iters) |_| {
                        const mid = 0.5 * (lo + hi);
                        try znma.prs.displaceAllAtomRigid(
                            allocator,
                            apo_vecs,
                            res_map.residue_of_atom,
                            res_map.ca_coords,
                            ca_disp,
                            .{ .mode = params.lift_mode, .scale = mid },
                            lifted_vecs,
                        );
                        unpackVecs(lifted_vecs, fx, fy, fz);
                        const d = try minNonBondedInterResidueDist(
                            allocator,
                            atoms,
                            &res_map,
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
                    damping_factor = best_s;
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
                            .{ .mode = params.lift_mode, .scale = best_s },
                            lifted_vecs,
                        );
                        unpackVecs(lifted_vecs, fx, fy, fz);
                    }
                }
            }

            for (0..active_modes) |m| {
                mode_coords[m] = q_target[m] * damping_factor;
            }
        }

        // Compute exact harmonic mode energy and realized Cα RMSD.
        var energy: f64 = 0.0;
        var sum_q2: f64 = 0.0;
        for (0..active_modes) |m| {
            const qm = mode_coords[m];
            const lam = @max(0.0, nma.eigenvalues[m]);
            energy += 0.5 * lam * qm * qm;
            sum_q2 += qm * qm;
        }
        const weight = @exp(-beta * energy);
        const realized_rmsd = @sqrt(sum_q2 / @as(f64, @floatFromInt(n_res)));
        partition_z += weight;

        frames[fi] = .{
            .frame_idx = @intCast(fi),
            .kind = kind,
            .primary_mode = primary_mode,
            .sign = sign,
            .mode_coords = mode_coords,
            .energy = energy,
            .boltzmann_weight = weight,
            .damping_factor = damping_factor,
            .realized_ca_rmsd = realized_rmsd,
            .min_inter_res_dist = min_dist,
            .x = fx,
            .y = fy,
            .z = fz,
        };
        initialized_frames += 1;
    }

    return .{
        .allocator = allocator,
        .enm_kind = resolved_enm,
        .device_used = nma.device_used,
        .res_map = res_map,
        .nma = nma,
        .n_modes_active = active_modes,
        .collectivities = collectivities,
        .msf = msf,
        .beta = beta,
        .partition_z = partition_z,
        .frames = frames,
    };
}

inline fn unpackVecs(src: []const Vec3, out_x: []f64, out_y: []f64, out_z: []f64) void {
    for (src, 0..) |v, i| {
        out_x[i] = v.x;
        out_y[i] = v.y;
        out_z[i] = v.z;
    }
}

fn findFirstPositiveEigenvalue(eigs: []const f64) f64 {
    for (eigs) |lam| {
        if (lam > 1e-10 and std.math.isFinite(lam)) return lam;
    }
    return 1.0;
}

/// Deterministic radical-inverse (Van der Corput / Halton) sequence in `(0, 1)`.
pub fn halton(index: usize, base: u32) f64 {
    var f: f64 = 1.0;
    var r: f64 = 0.0;
    var i: usize = index;
    const bf: f64 = @floatFromInt(base);
    while (i > 0) {
        f /= bf;
        r += f * @as(f64, @floatFromInt(i % base));
        i /= base;
    }
    return r;
}

/// Rational inverse standard normal CDF (Acklam's approximation, max rel error < 1.15e-9).
fn invNormCdf(p_in: f64) f64 {
    const p = std.math.clamp(p_in, 1e-9, 1.0 - 1e-9);
    const a = [_]f64{
        -3.969683028665376e+01,
        2.209460984245205e+02,
        -2.759285104469687e+02,
        1.383577518672690e+02,
        -3.066479806614716e+01,
        2.506628277459239e+00,
    };
    const b = [_]f64{
        -5.447609879822406e+01,
        1.615858368580409e+02,
        -1.556989798598866e+02,
        6.680131188771972e+01,
        -1.328068155288572e+01,
    };
    const c = [_]f64{
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e+00,
        -2.549732539343734e+00,
        4.374664141464968e+00,
        2.938163982698783e+00,
    };
    const d = [_]f64{
        7.784695709041462e-03,
        3.224671290700398e-01,
        2.445134137142996e+00,
        3.754408661907416e+00,
    };

    const p_low: f64 = 0.02425;
    const p_high: f64 = 1.0 - p_low;

    if (p < p_low) {
        const q = @sqrt(-2.0 * @log(p));
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    } else if (p <= p_high) {
        const q = p - 0.5;
        const r = q * q;
        return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /
            (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0);
    } else {
        const q = @sqrt(-2.0 * @log(1.0 - p));
        return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /
            ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0);
    }
}

const small_primes = [_]u32{
    2,  3,  5,  7,  11, 13, 17, 19, 23, 29,  31,  37,  41,  43,  47,  53,
    59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131,
};

fn fillHaltonThermalCoords(
    sample_idx: usize,
    eigs: []const f64,
    lam0: f64,
    q_ref: f64,
    out_q: []f64,
) void {
    var norm_sq: f64 = 0.0;
    for (0..out_q.len) |m| {
        const prime = small_primes[m % small_primes.len];
        const u = halton(sample_idx, prime);
        const z = invNormCdf(u);
        const lam = @max(eigs[m], 1e-10);
        const therm = @sqrt(lam0 / lam);
        out_q[m] = z * therm;
        norm_sq += out_q[m] * out_q[m];
    }
    if (norm_sq > 1e-18) {
        const scale = q_ref / @sqrt(norm_sq);
        for (out_q) |*q| q.* *= scale;
    } else {
        @memset(out_q, 0.0);
    }
}

/// Compute minimum distance among non-bonded inter-residue heavy-atom pairs within
/// `clash_cutoff` using `zbiokit_commons.spatial.AutoGrid`.
/// Returns `inf` when no non-bonded inter-residue pair is closer than `clash_cutoff`.
fn minNonBondedInterResidueDist(
    allocator: Allocator,
    atoms: sv.StructureView,
    res_map: *const ResidueMap,
    apo_pts: []const [3]f64,
    fx: []const f64,
    fy: []const f64,
    fz: []const f64,
    work_pts: [][3]f64,
    clash_cutoff: f64,
    bonded_apo_cutoff: f64,
) Allocator.Error!f64 {
    const n = atoms.atomCount();
    for (0..n) |i| {
        work_pts[i] = .{ fx[i], fy[i], fz[i] };
    }

    var grid = try spatial.AutoGrid.init(allocator, work_pts, clash_cutoff + 0.05);
    defer if (grid) |*g| g.deinit(allocator);

    const cut2 = clash_cutoff * clash_cutoff;
    const bond_cut2 = bonded_apo_cutoff * bonded_apo_cutoff;
    var min_d2: f64 = std.math.inf(f64);

    for (0..n) |i| {
        if (atoms.element[i] == 1) continue; // heavy atoms only
        const ri = res_map.residue_of_atom[i];
        const pi = work_pts[i];
        const ai = apo_pts[i];

        if (grid) |*g| {
            if (g.neighbors(pi)) |it_const| {
                var it = it_const;
                while (it.next()) |j| {
                    if (j <= i) continue;
                    if (atoms.element[j] == 1) continue;
                    if (res_map.residue_of_atom[j] == ri) continue;

                    const pj = work_pts[j];
                    const dx = pi[0] - pj[0];
                    const dy = pi[1] - pj[1];
                    const dz = pi[2] - pj[2];
                    const d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 >= cut2 or d2 >= min_d2) continue;

                    // Skip pairs that were already covalently bonded or clashing in apo.
                    const aj = apo_pts[j];
                    const adx = ai[0] - aj[0];
                    const ady = ai[1] - aj[1];
                    const adz = ai[2] - aj[2];
                    if (adx * adx + ady * ady + adz * adz < bond_cut2) continue;

                    min_d2 = d2;
                }
                continue;
            }
        }
        for (i + 1..n) |j| {
            if (atoms.element[j] == 1) continue;
            if (res_map.residue_of_atom[j] == ri) continue;

            const pj = work_pts[j];
            const dx = pi[0] - pj[0];
            const dy = pi[1] - pj[1];
            const dz = pi[2] - pj[2];
            const d2 = dx * dx + dy * dy + dz * dz;
            if (d2 >= cut2 or d2 >= min_d2) continue;

            const aj = apo_pts[j];
            const adx = ai[0] - aj[0];
            const ady = ai[1] - aj[1];
            const adz = ai[2] - aj[2];
            if (adx * adx + ady * ady + adz * adz < bond_cut2) continue;

            min_d2 = d2;
        }
    }

    return if (std.math.isFinite(min_d2)) @sqrt(min_d2) else std.math.inf(f64);
}

/// Measure maximum absolute intra-residue inter-atomic distance change between
/// apo `atoms` and deformed `frame` (guaranteed `< 1e-12 Å` under `znma.prs` rigid lifting).
pub fn maxIntraResidueBondError(
    atoms: sv.StructureView,
    res_map: *const ResidueMap,
    frame: *const EnsembleFrame,
) f64 {
    var max_err: f64 = 0.0;
    for (0..res_map.residueCount()) |r| {
        const members = res_map.residueAtoms(r);
        for (0..members.len) |a_idx| {
            const a = members[a_idx];
            for (a_idx + 1..members.len) |b_idx| {
                const b = members[b_idx];
                const d0 = @sqrt(
                    (atoms.x[a] - atoms.x[b]) * (atoms.x[a] - atoms.x[b]) +
                        (atoms.y[a] - atoms.y[b]) * (atoms.y[a] - atoms.y[b]) +
                        (atoms.z[a] - atoms.z[b]) * (atoms.z[a] - atoms.z[b]),
                );
                const d1 = @sqrt(
                    (frame.x[a] - frame.x[b]) * (frame.x[a] - frame.x[b]) +
                        (frame.y[a] - frame.y[b]) * (frame.y[a] - frame.y[b]) +
                        (frame.z[a] - frame.z[b]) * (frame.z[a] - frame.z[b]),
                );
                max_err = @max(max_err, @abs(d1 - d0));
            }
        }
    }
    return max_err;
}

// ===== Tests =====

test "ensemble: znma.prs rigid-residue lifting preserves intra-residue bond lengths < 1e-12 A" {
    const alloc = std.testing.allocator;
    var builder: sv.OwnedAtomsBuilder = .{};
    defer builder.deinit(alloc);

    for (0..10) |r| {
        const rf: f64 = @floatFromInt(r);
        const angle = rf * 1.75;
        const cx = 2.3 * @cos(angle);
        const cy = 2.3 * @sin(angle);
        const cz = rf * 1.5;
        const seq: i32 = @intCast(r + 1);
        try builder.append(alloc, .{
            .x = cx,
            .y = cy,
            .z = cz,
            .vdw_radius = 1.7,
            .element = 6,
            .is_polar = false,
            .atom_name = "CA",
            .comp_id = "ALA",
            .label_asym_id = "A",
            .label_seq_id = seq,
            .auth_asym_id = "A",
            .auth_seq_id = seq,
        });
        try builder.append(alloc, .{
            .x = cx + 1.52,
            .y = cy,
            .z = cz + 0.1,
            .vdw_radius = 1.7,
            .element = 6,
            .is_polar = false,
            .atom_name = "CB",
            .comp_id = "ALA",
            .label_asym_id = "A",
            .label_seq_id = seq,
            .auth_asym_id = "A",
            .auth_seq_id = seq,
        });
        try builder.append(alloc, .{
            .x = cx - 0.7,
            .y = cy + 1.2,
            .z = cz - 0.4,
            .vdw_radius = 1.55,
            .element = 7,
            .is_polar = true,
            .atom_name = "N",
            .comp_id = "ALA",
            .label_asym_id = "A",
            .label_seq_id = seq,
            .auth_asym_id = "A",
            .auth_seq_id = seq,
        });
        try builder.append(alloc, .{
            .x = cx + 0.4,
            .y = cy - 1.3,
            .z = cz + 0.6,
            .vdw_radius = 1.52,
            .element = 8,
            .is_polar = true,
            .atom_name = "O",
            .comp_id = "ALA",
            .label_asym_id = "A",
            .label_seq_id = seq,
            .auth_asym_id = "A",
            .auth_seq_id = seq,
        });
    }

    var owned = try builder.toOwned(alloc);
    defer owned.deinit();
    const view = owned.view();

    var ens = try generateEnsemble(alloc, view, .{
        .enm_kind = .pfanm,
        .n_modes = 4,
        .rmsd = 2.0,
        .n_samples = 11,
        .device = .cpu,
    });
    defer ens.deinit();

    try std.testing.expectEqual(@as(usize, 11), ens.frames.len);
    try std.testing.expectEqual(@as(f64, 0.0), ens.frames[0].energy);
    try std.testing.expectEqual(@as(f64, 1.0), ens.frames[0].boltzmann_weight);

    for (ens.frames) |*fr| {
        const err = maxIntraResidueBondError(view, &ens.res_map, fr);
        try std.testing.expect(err < 1e-12);
        try std.testing.expect(fr.boltzmann_weight > 0.0 and fr.boltzmann_weight <= 1.0);
        try std.testing.expect(fr.energy >= 0.0);
        try std.testing.expect(fr.min_inter_res_dist >= 1.8);
    }
}
