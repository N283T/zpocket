//! Multi-probe physical interaction field and 42-ray DDA solid-angle burial
//! evaluated sparsely on the active cavity domain `D` (Stage 3 of `TopoField`).
//!
//! Physics specification:
//! 1. **Solid-Angle Burial `B_Omega(g) in [0, 1]`**: Fraction of 42 Fibonacci
//!    rays (length `L_burial = 12.0 A`) hitting `M_prot` via exact 3D
//!    Amanatides-Woo grid DDA.
//! 2. **Screened Electrostatic Potential `psi(g)` [kcal/(mol*e)]**:
//!    Mehler-Solmajer sigmoidal dielectric `eps(d)` with exact
//!    `k_e = 332.0637 kcal*A/(mol*e^2)`, C^1 cosine switching over `[7.0, 8.5] A`,
//!    and soft distance floor `d_soft = 1.0 A`.
//! 3. **Three Drug-Fragment Probes** (AMBER R_min combining rules, soft-capped at +2.0 kcal/mol):
//!    - `HYD` (0): `r_p = 1.908 A, eps_p = 0.086`, LJ only.
//!    - `HBD` (1): `q = +0.40 e, r_p = 1.65 A, eps_p = 0.17`, LJ + q*psi + HBA well.
//!    - `HBA` (2): `q = -0.40 e, r_p = 1.66 A, eps_p = 0.21`, LJ + q*psi + HBD well + Metal coord.
//! 4. **Helmholtz Free-Energy Density (`k_B T = 0.596 kcal/mol`)**:
//!    `E_best(g) = -kT * ln(exp(-E_C/kT) + exp(-E_HBD/kT) + exp(-E_HBA/kT))`
//!    `a(g) = max(0, -E_best(g) - E_ref)` (`E_ref = 0.5 kcal/mol`),
//!    `phi(g) = B_Omega(g)^2 * a(g)`.
//!
//! Parallelized deterministically via `parallelForRange` over `0..|D|` with
//! disjoint writes and ascending `AutoGrid` neighbor order (bit-identical across threads).

const std = @import("std");
const Allocator = std.mem.Allocator;
const sv = @import("../model/structure_view.zig");
const vg = @import("../geom/voxel_grid.zig");
const energy_grid = @import("energy_grid.zig");

/// Dominant pharmacophore probe class at a cavity voxel.
pub const DominantProbe = enum(u8) {
    hyd = 0,
    hbd = 1,
    hba = 2,
};

pub const FieldParams = struct {
    /// 42-ray DDA burial horizon length in Angstroms.
    l_burial: f64 = 12.0,
    /// Nonbonded interaction cutoff in Angstroms (C^1 switch over [r_cut - 1.5, r_cut]).
    r_cut: f64 = 8.5,
    /// Include isotropic metal coordination well in HBA probe.
    enable_metals: bool = true,
    /// Compute full physical Helmholtz field (if false, computes burial only and leaves `a_phys = 0`).
    enable_physics: bool = true,
};

pub const DomainField = struct {
    allocator: Allocator,
    /// Solid-angle burial `B_Omega(g) in [0, 1]` for each voxel in `D`.
    burial: []f64,
    /// Helmholtz free-energy affinity `a(g) = max(0, -E_best(g) - E_ref) >= 0`.
    affinity: []f64,
    /// Weighted physical density `phi(g) = B_Omega(g)^2 * a(g)`.
    phi: []f64,
    /// Dominant probe type (`@intFromEnum(DominantProbe)`).
    dominant_probe: []u8,

    pub fn deinit(self: *DomainField) void {
        if (self.burial.len > 0) self.allocator.free(self.burial);
        if (self.affinity.len > 0) self.allocator.free(self.affinity);
        if (self.phi.len > 0) self.allocator.free(self.phi);
        if (self.dominant_probe.len > 0) self.allocator.free(self.dominant_probe);
        self.* = undefined;
    }
};

// ===== Physical Constants =====
const k_e: f64 = 332.0637; // kcal * A / (mol * e^2)
const kbt: f64 = 0.596; // kcal / mol at 300 K
const e_ref: f64 = 0.5; // reference affinity offset (kcal/mol)
const lj_soft_cap: f64 = 2.0; // kcal/mol repulsive soft cap
const d_soft: f64 = 1.0; // soft distance floor (A)

// Mehler-Solmajer sigmoidal dielectric constants.
const diel_a: f64 = -8.5525;
const diel_b: f64 = 78.4 - diel_a; // 86.9525
const diel_lambda: f64 = 0.003627;
const diel_k: f64 = 7.7839;

// Three drug-fragment probe constants (AMBER R_min/2 and epsilon).
const hyd_r: f64 = 1.908;
const hyd_eps: f64 = 0.086;

const hbd_r: f64 = 1.65;
const hbd_eps: f64 = 0.17;
const hbd_q: f64 = 0.40;

const hba_r: f64 = 1.66;
const hba_eps: f64 = 0.21;
const hba_q: f64 = -0.40;

/// 42 isotropic unit ray directions on S^2 via Fibonacci spiral.
pub const n_burial_rays: usize = 42;
pub const ray_dirs_42: [n_burial_rays][3]f64 = blk: {
    @setEvalBranchQuota(10_000);
    const golden_angle: f64 = std.math.pi * (3.0 - @sqrt(5.0));
    var dirs: [n_burial_rays][3]f64 = undefined;
    for (0..n_burial_rays) |k| {
        const kf: f64 = @floatFromInt(k);
        const nf: f64 = @floatFromInt(n_burial_rays);
        const z = 1.0 - (2.0 * kf + 1.0) / nf;
        const r = @sqrt(@max(0.0, 1.0 - z * z));
        const theta = kf * golden_angle;
        dirs[k] = .{ r * @cos(theta), r * @sin(theta), z };
    }
    break :blk dirs;
};

/// True if atomic number `z` is a biological/catalytic metal ion.
pub inline fn isMetalElement(z: u8) bool {
    return switch (z) {
        11, 12, 19, 20, 23, 24, 25, 26, 27, 28, 29, 30, 42, 48, 74 => true,
        else => false,
    };
}

/// C^1 cosine switching function over `[r_on, r_off]`.
inline fn cosineSwitch(d: f64, r_on: f64, r_off: f64) f64 {
    if (d <= r_on) return 1.0;
    if (d >= r_off) return 0.0;
    const t = (d - r_on) / (r_off - r_on);
    return 0.5 * (1.0 + @cos(std.math.pi * t));
}

/// Mehler-Solmajer sigmoidal dielectric `eps(d)`.
inline fn mehlerSolmajerDielectric(d: f64) f64 {
    return diel_a + diel_b / (1.0 + diel_k * @exp(-diel_lambda * diel_b * d));
}

/// Soft-capped AMBER R_min Lennard-Jones 12-6 term using precomputed `inv_d_eff = 1 / d_eff`.
inline fn ljCappedInv(inv_d_eff: f64, r_star: f64, eps_ij: f64, sw: f64) f64 {
    const u = r_star * inv_d_eff;
    const u_sq = u * u;
    const u_6 = u_sq * u_sq * u_sq;
    const u_12 = u_6 * u_6;
    const raw = sw * eps_ij * (u_12 - 2.0 * u_6);
    return @min(lj_soft_cap, raw);
}

/// Precomputed per-atom interaction constants for `probe_field` (avoids per-pair `@sqrt` and `f32->f64` casts).
const PrecompAtom = struct {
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

    fn fromReceptorAtom(a: energy_grid.ReceptorAtom, enable_metals: bool) PrecompAtom {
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
            .is_metal = enable_metals and isMetalElement(a.element),
        };
    }
};

/// Isotropic heavy-atom H-bond Gaussian well: `-1.5 * exp(-(d - 2.9)^2 / (2 * 0.45^2))` for `d in [2.2, 4.0]`.
inline fn hbondWell(d: f64) f64 {
    if (d < 2.2 or d > 4.0) return 0.0;
    const delta = (d - 2.9) / 0.45;
    return -1.5 * @exp(-0.5 * delta * delta);
}

/// Isotropic metal coordination Gaussian well: `-2.5 * exp(-(d - 2.15)^2 / (2 * 0.30^2))` for `d in [1.7, 2.8]`.
inline fn metalCoordWell(d: f64) f64 {
    if (d < 1.7 or d > 2.8) return 0.0;
    const delta = (d - 2.15) / 0.30;
    return -2.5 * @exp(-0.5 * delta * delta);
}

/// Numerically stable Helmholtz free energy over 3 probe energies at `kT = 0.596 kcal/mol`.
pub inline fn helmholtzBest(e_c: f64, e_hbd: f64, e_hba: f64) f64 {
    const e_min = @min(e_c, @min(e_hbd, e_hba));
    const sum_exp = @exp(-(e_c - e_min) / kbt) +
        @exp(-(e_hbd - e_min) / kbt) +
        @exp(-(e_hba - e_min) / kbt);
    return e_min - kbt * @log(sum_exp);
}

/// Fast 3D Amanatides-Woo DDA raycast against binary protein mask `m_prot` from
/// voxel `(ix0, iy0, iz0)` along unit ray `dir` up to distance `max_steps` (in voxel units).
/// Uses incremental flat-index arithmetic (zero multiplies per step).
fn ddaHitsMask(
    grid: vg.VoxelGrid,
    m_prot: []const u8,
    ix0: u32,
    iy0: u32,
    iz0: u32,
    dir: [3]f64,
    max_steps: f64,
) bool {
    var ix: i64 = @intCast(ix0);
    var iy: i64 = @intCast(iy0);
    var iz: i64 = @intCast(iz0);
    const nx: i64 = @intCast(grid.nx);
    const ny: i64 = @intCast(grid.ny);
    const nz: i64 = @intCast(grid.nz);
    const nyz: isize = @intCast(@as(usize, grid.ny) * @as(usize, grid.nz));
    const nz_s: isize = @intCast(grid.nz);

    const eps = 1e-12;
    const step_x: i64 = if (dir[0] > eps) 1 else if (dir[0] < -eps) -1 else 0;
    const step_y: i64 = if (dir[1] > eps) 1 else if (dir[1] < -eps) -1 else 0;
    const step_z: i64 = if (dir[2] > eps) 1 else if (dir[2] < -eps) -1 else 0;

    const dfi_x: isize = @as(isize, @intCast(step_x)) * nyz;
    const dfi_y: isize = @as(isize, @intCast(step_y)) * nz_s;
    const dfi_z: isize = @intCast(step_z);

    const t_delta_x: f64 = if (step_x != 0) 1.0 / @abs(dir[0]) else std.math.inf(f64);
    const t_delta_y: f64 = if (step_y != 0) 1.0 / @abs(dir[1]) else std.math.inf(f64);
    const t_delta_z: f64 = if (step_z != 0) 1.0 / @abs(dir[2]) else std.math.inf(f64);

    // Start at the center of `(ix0, iy0, iz0)`, so first face crossing is 0.5 voxels away.
    var t_max_x: f64 = 0.5 * t_delta_x;
    var t_max_y: f64 = 0.5 * t_delta_y;
    var t_max_z: f64 = 0.5 * t_delta_z;
    var fi: isize = @intCast(grid.flatIndex(ix0, iy0, iz0));

    var t: f64 = 0.0;
    while (t <= max_steps) {
        if (t_max_x <= t_max_y and t_max_x <= t_max_z) {
            t = t_max_x;
            t_max_x += t_delta_x;
            ix += step_x;
            fi += dfi_x;
        } else if (t_max_y <= t_max_z) {
            t = t_max_y;
            t_max_y += t_delta_y;
            iy += step_y;
            fi += dfi_y;
        } else {
            t = t_max_z;
            t_max_z += t_delta_z;
            iz += step_z;
            fi += dfi_z;
        }
        if (t > max_steps) break;
        if (ix < 0 or ix >= nx or iy < 0 or iy >= ny or iz < 0 or iz >= nz) return false;
        if (m_prot[@intCast(fi)] != 0) return true;
    }
    return false;
}

/// Compute 42-ray DDA solid-angle burial `B_Omega in [0, 1]` at voxel `(ix, iy, iz)`.
pub fn computeBurialAtVoxel(
    grid: vg.VoxelGrid,
    m_prot: []const u8,
    ix: u32,
    iy: u32,
    iz: u32,
    l_burial: f64,
) f64 {
    const max_steps = l_burial / grid.spacing;
    var hits: u32 = 0;
    for (ray_dirs_42) |dir| {
        if (ddaHitsMask(grid, m_prot, ix, iy, iz, dir, max_steps)) {
            hits += 1;
        }
    }
    return @as(f64, @floatFromInt(hits)) / @as(f64, @floatFromInt(n_burial_rays));
}

pub const PointProbeEval = struct {
    e_c: f64,
    e_hbd: f64,
    e_hba: f64,
    e_best: f64,
    affinity: f64,
    dominant: DominantProbe,
};

inline fn accumPrecompStep(
    atom: PrecompAtom,
    p: [3]f64,
    c_sq: f64,
    ron: f64,
    roff: f64,
    ec: *f64,
    ehbd_lj: *f64,
    ehba_lj: *f64,
    ehbd_hb: *f64,
    ehba_hb: *f64,
    psi_out: *f64,
) void {
    const dx = p[0] - atom.x;
    const dy = p[1] - atom.y;
    const dz = p[2] - atom.z;
    const d2 = dx * dx + dy * dy + dz * dz;
    if (d2 >= c_sq) return;

    const d = @sqrt(d2);
    const sw = cosineSwitch(d, ron, roff);
    if (sw <= 0.0) return;

    const d_eff = @max(d, d_soft);
    const inv_d_eff = 1.0 / d_eff;

    if (atom.has_lj) {
        ec.* += ljCappedInv(inv_d_eff, atom.r_hyd, atom.eps_hyd, sw);
        ehbd_lj.* += ljCappedInv(inv_d_eff, atom.r_hbd, atom.eps_hbd, sw);
        ehba_lj.* += ljCappedInv(inv_d_eff, atom.r_hba, atom.eps_hba, sw);
    }

    if (atom.has_q) {
        const eps_d = mehlerSolmajerDielectric(d_eff);
        psi_out.* += sw * atom.kq * inv_d_eff / eps_d;
    }

    if (atom.is_acc) {
        ehbd_hb.* += hbondWell(d);
    }
    if (atom.is_don) {
        ehba_hb.* += hbondWell(d);
    }
    if (atom.is_metal) {
        ehba_hb.* += metalCoordWell(d);
    }
}

fn evaluatePointPrecomp(
    model: *const energy_grid.ReceptorFieldModel,
    precomp: []const PrecompAtom,
    gp: [3]f64,
    r_cut: f64,
) PointProbeEval {
    const r_on = @max(0.0, r_cut - 1.5);
    const cut_sq = r_cut * r_cut;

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
                accumPrecompStep(precomp[j], gp, cut_sq, r_on, r_cut, &e_c, &e_hbd_lj, &e_hba_lj, &e_hbd_hb, &e_hba_hb, &psi);
            }
        } else {
            for (precomp) |atom| {
                accumPrecompStep(atom, gp, cut_sq, r_on, r_cut, &e_c, &e_hbd_lj, &e_hba_lj, &e_hbd_hb, &e_hba_hb, &psi);
            }
        }
    } else {
        for (precomp) |atom| {
            accumPrecompStep(atom, gp, cut_sq, r_on, r_cut, &e_c, &e_hbd_lj, &e_hba_lj, &e_hbd_hb, &e_hba_hb, &psi);
        }
    }

    const e_hbd = e_hbd_lj + hbd_q * psi + e_hbd_hb;
    const e_hba = e_hba_lj + hba_q * psi + e_hba_hb;
    const e_best = helmholtzBest(e_c, e_hbd, e_hba);
    const affinity = @max(0.0, -e_best - e_ref);

    var dom: DominantProbe = .hyd;
    var best_e = e_c;
    if (e_hbd < best_e) {
        best_e = e_hbd;
        dom = .hbd;
    }
    if (e_hba < best_e) {
        dom = .hba;
    }

    return .{
        .e_c = e_c,
        .e_hbd = e_hbd,
        .e_hba = e_hba,
        .e_best = e_best,
        .affinity = affinity,
        .dominant = dom,
    };
}

/// Evaluate all three drug-fragment probes and Helmholtz affinity at world point `gp`.
pub fn evaluatePoint(
    model: *const energy_grid.ReceptorFieldModel,
    gp: [3]f64,
    r_cut: f64,
    enable_metals: bool,
) PointProbeEval {
    const r_on = @max(0.0, r_cut - 1.5);
    const cut_sq = r_cut * r_cut;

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
                accumPrecompStep(PrecompAtom.fromReceptorAtom(model.atoms[j], enable_metals), gp, cut_sq, r_on, r_cut, &e_c, &e_hbd_lj, &e_hba_lj, &e_hbd_hb, &e_hba_hb, &psi);
            }
        } else {
            for (model.atoms) |atom| {
                accumPrecompStep(PrecompAtom.fromReceptorAtom(atom, enable_metals), gp, cut_sq, r_on, r_cut, &e_c, &e_hbd_lj, &e_hba_lj, &e_hbd_hb, &e_hba_hb, &psi);
            }
        }
    } else {
        for (model.atoms) |atom| {
            accumPrecompStep(PrecompAtom.fromReceptorAtom(atom, enable_metals), gp, cut_sq, r_on, r_cut, &e_c, &e_hbd_lj, &e_hba_lj, &e_hbd_hb, &e_hba_hb, &psi);
        }
    }

    const e_hbd = e_hbd_lj + hbd_q * psi + e_hbd_hb;
    const e_hba = e_hba_lj + hba_q * psi + e_hba_hb;
    const e_best = helmholtzBest(e_c, e_hbd, e_hba);
    const affinity = @max(0.0, -e_best - e_ref);

    var dom: DominantProbe = .hyd;
    var best_e = e_c;
    if (e_hbd < best_e) {
        best_e = e_hbd;
        dom = .hbd;
    }
    if (e_hba < best_e) {
        dom = .hba;
    }

    return .{
        .e_c = e_c,
        .e_hbd = e_hbd,
        .e_hba = e_hba,
        .e_best = e_best,
        .affinity = affinity,
        .dominant = dom,
    };
}

/// Evaluate burial and physical interaction field across all voxels in `domain_voxels`.
/// Deterministic and bit-identical across `--threads 1` vs `--threads N`.
pub fn evaluateDomain(
    allocator: Allocator,
    grid: vg.VoxelGrid,
    m_prot: []const u8,
    atoms: sv.StructureView,
    domain_voxels: []const u32,
    params: FieldParams,
    n_threads: u32,
) Allocator.Error!DomainField {
    const m = domain_voxels.len;
    const burial = try allocator.alloc(f64, m);
    errdefer allocator.free(burial);
    const affinity = try allocator.alloc(f64, m);
    errdefer allocator.free(affinity);
    const phi = try allocator.alloc(f64, m);
    errdefer allocator.free(phi);
    const dominant_probe = try allocator.alloc(u8, m);
    errdefer allocator.free(dominant_probe);

    if (m == 0) {
        return .{
            .allocator = allocator,
            .burial = burial,
            .affinity = affinity,
            .phi = phi,
            .dominant_probe = dominant_probe,
        };
    }

    var model_opt: ?energy_grid.ReceptorFieldModel = null;
    defer if (model_opt) |*mdl| mdl.deinit();
    var precomp: []PrecompAtom = &.{};
    defer if (precomp.len > 0) allocator.free(precomp);
    if (params.enable_physics) {
        model_opt = try energy_grid.ReceptorFieldModel.initBuiltin(allocator, atoms);
        const mdl = &model_opt.?;
        precomp = try allocator.alloc(PrecompAtom, mdl.atoms.len);
        for (mdl.atoms, precomp) |ra, *dst| {
            dst.* = PrecompAtom.fromReceptorAtom(ra, params.enable_metals);
        }
    }

    const Ctx = struct {
        grid: vg.VoxelGrid,
        m_prot: []const u8,
        domain_voxels: []const u32,
        model: ?*const energy_grid.ReceptorFieldModel,
        precomp: []const PrecompAtom,
        params: FieldParams,
        burial: []f64,
        affinity: []f64,
        phi: []f64,
        dominant_probe: []u8,

        fn run(c: @This(), start: usize, end: usize) void {
            for (start..end) |di| {
                const gidx = c.domain_voxels[di];
                const coords = c.grid.coordsFromIndex(gidx);
                const b = computeBurialAtVoxel(c.grid, c.m_prot, coords[0], coords[1], coords[2], c.params.l_burial);
                c.burial[di] = b;

                if (c.model) |mdl| {
                    const gp = c.grid.voxelCenter(coords[0], coords[1], coords[2]);
                    const ev = evaluatePointPrecomp(mdl, c.precomp, gp, c.params.r_cut);
                    c.affinity[di] = ev.affinity;
                    c.phi[di] = (b * b) * ev.affinity;
                    c.dominant_probe[di] = @backingInt(ev.dominant);
                } else {
                    c.affinity[di] = 0.0;
                    c.phi[di] = 0.0;
                    c.dominant_probe[di] = @backingInt(DominantProbe.hyd);
                }
            }
        }
    };

    try vg.runParallel(allocator, m, n_threads, Ctx{
        .grid = grid,
        .m_prot = m_prot,
        .domain_voxels = domain_voxels,
        .model = if (model_opt) |*mdl| mdl else null,
        .precomp = precomp,
        .params = params,
        .burial = burial,
        .affinity = affinity,
        .phi = phi,
        .dominant_probe = dominant_probe,
    }, Ctx.run);

    return .{
        .allocator = allocator,
        .burial = burial,
        .affinity = affinity,
        .phi = phi,
        .dominant_probe = dominant_probe,
    };
}

// ===== Tests =====

test "probe_field: Helmholtz bounds hold strictly" {
    const cases = [_][3]f64{
        .{ -1.0, -2.5, -0.5 },
        .{ -3.0, -3.0, -3.0 },
        .{ 0.5, 1.0, 2.0 },
        .{ -10.0, 5.0, 0.0 },
    };
    const max_gap = kbt * @log(@as(f64, 3.0));
    for (cases) |c| {
        const eb = helmholtzBest(c[0], c[1], c[2]);
        const emin = @min(c[0], @min(c[1], c[2]));
        try std.testing.expect(eb <= emin + 1e-12);
        try std.testing.expect(eb >= emin - max_gap - 1e-12);
    }
}

test "probe_field: O-lined cavity prefers HBD and N-lined cavity prefers HBA" {
    const alloc = std.testing.allocator;

    const buildRing = struct {
        fn make(a: Allocator, elem: u8, aname: []const u8, comp: []const u8) !sv.OwnedAtoms {
            var b: sv.OwnedAtomsBuilder = .{};
            defer b.deinit(a);
            const n: usize = 8;
            for (0..n) |i| {
                const th = 2.0 * std.math.pi * @as(f64, @floatFromInt(i)) / @as(f64, @floatFromInt(n));
                try b.append(a, .{
                    .x = 2.9 * @cos(th),
                    .y = 2.9 * @sin(th),
                    .z = 0.0,
                    .vdw_radius = 1.55,
                    .element = elem,
                    .is_polar = true,
                    .atom_name = aname,
                    .comp_id = comp,
                    .label_asym_id = "A",
                    .label_seq_id = @intCast(i + 1),
                    .auth_asym_id = "A",
                    .auth_seq_id = @intCast(i + 1),
                });
            }
            return b.toOwned(a);
        }
    }.make;

    var o_cav = try buildRing(alloc, 8, "O", "ALA");
    defer o_cav.deinit();
    var o_mdl = try energy_grid.ReceptorFieldModel.initBuiltin(alloc, o_cav.view());
    defer o_mdl.deinit();
    const o_eval = evaluatePoint(&o_mdl, .{ 0, 0, 0 }, 8.5, true);
    try std.testing.expectEqual(DominantProbe.hbd, o_eval.dominant);

    var n_cav = try buildRing(alloc, 7, "N", "ALA");
    defer n_cav.deinit();
    var n_mdl = try energy_grid.ReceptorFieldModel.initBuiltin(alloc, n_cav.view());
    defer n_mdl.deinit();
    const n_eval = evaluatePoint(&n_mdl, .{ 0, 0, 0 }, 8.5, true);
    try std.testing.expectEqual(DominantProbe.hba, n_eval.dominant);
}
