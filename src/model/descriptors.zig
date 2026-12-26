//! Unified detector-agnostic pocket descriptors and parallel descriptor calculator.
//!
//! Computes geometric, surface, depth/enclosure, chemical/H-bond, and (when
//! applicable) alpha-sphere descriptors for any `PocketCandidate`.
//! Parallelized deterministically via `zbiokit_commons.thread.parallelForRange`
//! with ordered `AtomSasaLog` replay so results are bit-identical across thread counts.

const std = @import("std");
const ztopo = @import("ztopo");
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const thread = commons.thread;
const sv = @import("structure_view.zig");
const params_mod = @import("params.zig");
const candidate = @import("candidate.zig");
const amino_acid = @import("../chem/amino_acid.zig");
const ff_params = @import("../chem/ff_params.zig");
const sasa = @import("../geom/pocket_sasa.zig");
const convex_hull = @import("../geom/convex_hull.zig");
const shape_curv = @import("../geom/shape_curvature.zig");
const surface_mod = @import("../sasrank/surface.zig");
const simd_mod = @import("../geom/simd.zig");
const timing_mod = @import("../timing.zig");

/// Unified descriptor set characterizing any detected pocket.
pub const PocketDescriptors = struct {
    // --- Volume & surface ---
    volume: f64 = 0.0,
    volume_method: params_mod.VolumeMethod = .exact,
    /// Pocket surface area in A^2 (SASA 1.4 or exact union-of-balls surface).
    surface_area: f64 = 0.0,
    convex_hull_volume: f64 = 0.0,
    surf_pol_vdw22: f64 = 0.0,
    surf_apol_vdw22: f64 = 0.0,
    surf_vdw22: f64 = 0.0,
    surf_pol_vdw14: f64 = 0.0,
    surf_apol_vdw14: f64 = 0.0,
    surf_vdw14: f64 = 0.0,
    n_abpa: u32 = 0,

    // --- Shape, depth & enclosure ---
    depth_max: f64 = 0.0,
    depth_mean: f64 = 0.0,
    /// Isotropic 110-ray enclosure fraction in [0, 1] (SiteMap `e`; higher = more deeply enclosed).
    enclosure: f64 = 0.0,
    /// AutoSite shell buriedness fraction in [0, 1] (external 26-neighbor shell points within r_vdw + 1.0 A).
    buriedness: f64 = 0.0,
    /// Radius of gyration of pocket geometry elements in Angstroms.
    radius_gyration: f64 = 0.0,
    /// Wadell sphericity `pi^(1/3) * (6V)^(2/3) / A in (0, 1]`.
    sphericity: f64 = 0.0,
    /// Principal-axes elongation `1 - sqrt(lambda2 / lambda1) in [0, 1]`.
    elongation: f64 = 0.0,
    /// Principal-axes flatness `1 - sqrt(lambda3 / lambda2) in [0, 1]`.
    flatness: f64 = 0.0,
    /// Principal-axes fractional anisotropy `(lambda1 - lambda3) / (lambda1 + lambda2 + lambda3) in [0, 1]`.
    anisotropy: f64 = 0.0,
    /// Surface rugosity (`surface_area / convex_hull_surface_area`, or `1 + normal_roughness` fallback).
    rugosity: f64 = 0.0,
    /// Mean Koenderink Shape Index `S in [-1, 1]` on pocket-lining SAS points (`-1` = cup, `+1` = cap).
    shape_index_mean: f64 = 0.0,
    /// 10th percentile Koenderink Shape Index (concavity tail).
    shape_index_p10: f64 = 0.0,
    /// Mean Koenderink Curvedness `C >= 0` (in A^-1) on pocket-lining SAS points.
    curvedness_mean: f64 = 0.0,
    /// Size-normalized pocket volume `volume / protein_sasa` (A).
    vol_norm_sasa: f64 = 0.0,
    /// Size-normalized pocket surface area `surface_area / protein_sasa` (dimensionless).
    area_norm_sasa: f64 = 0.0,
    /// Total number of unique residues in the parent protein structure.
    n_protein_res: u32 = 0,
    mouth_count: u32 = 0,
    mouth_area: f64 = 0.0,

    // --- Chemical / lining properties ---
    hydrophobicity_score: f64 = 0.0,
    volume_score: f64 = 0.0,
    polarity_score: i32 = 0,
    charge_score: i32 = 0,
    prop_polar_atoms: f64 = 0.0,
    /// Approximate count of H-bond donor heavy atoms (N/O with polar H potential) lining the pocket.
    n_hbd: u32 = 0,
    /// Approximate count of H-bond acceptor heavy atoms (O/N/S) lining the pocket.
    n_hba: u32 = 0,
    /// Raw mean B-factor of pocket-lining atoms.
    mean_bfactor: f64 = 0.0,
    /// Normalized flexibility (min-max across pockets when fpocket scorer runs).
    flexibility: f64 = 0.0,
    aa_composition: [20]u32 = @splat(0),

    // --- Alpha-sphere specific stats (0 for non-alpha-sphere detectors) ---
    mean_alpha_radius: f64 = 0.0,
    alpha_density: f64 = 0.0,
    max_alpha_distance: f64 = 0.0,
    mean_local_hyd_density: f64 = 0.0,
    prop_apolar_alpha: f64 = 0.0,
    mean_asph_solv_access: f64 = 0.0,
    nas_norm: f64 = 0.0,
    prop_asapol_norm: f64 = 0.0,
    mean_loc_hyd_dens_norm: f64 = 0.0,
    as_density_norm: f64 = 0.0,
    as_max_dst_norm: f64 = 0.0,
    polarity_score_norm: f64 = 0.0,

    // --- Optional physics & topological persistence stats ---
    energy_vdw_min: ?f64 = null,
    energy_vdw_mean: ?f64 = null,
    energy_elec_min: ?f64 = null,
    energy_elec_mean: ?f64 = null,
    /// Total probe interaction energy sum across probe points (kcal/mol; Q-SiteFinder / AutoSite).
    probe_energy_sum: ?f64 = null,
    /// Per-probe point counts for multi-probe detectors (AutoSite / SiteMap).
    n_probe_c: u32 = 0,
    n_probe_oa: u32 = 0,
    n_probe_hd: u32 = 0,
    h2_birth: ?f64 = null,
    h2_death: ?f64 = null,
    h2_persistence: ?f64 = null,
    /// Optional GHECOM multiscale morphological descriptors.
    r_inaccess_min: ?f64 = null,
    r_inaccess_mean: ?f64 = null,
    pocketness: ?f64 = null,
    /// Optional TopoField clearance, burial, flow SA volume, and portal/tunnel summaries.
    r_clear_max: ?f64 = null,
    burial_mean: ?f64 = null,
    flow_sa_volume: ?f64 = null,
    tunnel_bottleneck: ?f64 = null,
    tunnel_length: ?f64 = null,
    tunnel_curvature: ?f64 = null,
    n_portals: u32 = 0,
};

pub const Context = struct {
    structure: sasa.Structure,
    params: params_mod.PipelineParams,
    /// Optional 12.5 A `spatial.Grid` over `structure.atoms` accelerating 110-ray enclosure.
    ray_grid: ?*const spatial.Grid = null,
    /// Optional total protein SASA (1.4 A probe, A^2) for size-normalized extensive metrics.
    protein_sasa: f64 = 0.0,
    /// Optional total residue count of the parent protein.
    n_protein_res: u32 = 0,
    /// Optional precomputed SAS surface + spatial grid for Koenderink Shape Index & Curvedness.
    sas_surface: ?*const surface_mod.SasSurface = null,
    sas_grid: ?*const spatial.AutoGrid = null,
};

// ===== Internal helpers =====

const BoundingBox = struct {
    min: [3]f64,
    max: [3]f64,

    fn volume(self: BoundingBox) f64 {
        return (self.max[0] - self.min[0]) *
            (self.max[1] - self.min[1]) *
            (self.max[2] - self.min[2]);
    }
};

const volume_correction: f64 = -1.6;

fn computeBoundingBox(spheres: []const candidate.AlphaSphere, indices: []const u32, correction: f64) BoundingBox {
    std.debug.assert(indices.len > 0);
    var bb: BoundingBox = .{ .min = @splat(std.math.inf(f64)), .max = @splat(-std.math.inf(f64)) };
    for (indices) |idx| {
        const s = &spheres[idx];
        const r = @abs(s.radius + correction);
        for (0..3) |d| {
            bb.min[d] = @min(bb.min[d], s.center[d] - r);
            bb.max[d] = @max(bb.max[d], s.center[d] + r);
        }
    }
    return bb;
}

fn monteCarloSeed(spheres: []const candidate.AlphaSphere, indices: []const u32) u64 {
    var h = std.hash.Wyhash.init(0);
    for (indices) |idx| {
        const s = &spheres[idx];
        for (s.center) |c| h.update(std.mem.asBytes(&c));
        h.update(std.mem.asBytes(&s.radius));
    }
    return h.final();
}

fn isInsidePocket(
    p: [3]f64,
    spheres: []const candidate.AlphaSphere,
    indices: []const u32,
    correction: f64,
) bool {
    const n = indices.len;
    var i: usize = 0;

    while (i + 4 <= n) : (i += 4) {
        const s0 = spheres[indices[i]];
        const s1 = spheres[indices[i + 1]];
        const s2 = spheres[indices[i + 2]];
        const s3 = spheres[indices[i + 3]];
        const targets = [4][3]f64{ s0.center, s1.center, s2.center, s3.center };
        const dist_v: @Vector(4, f64) = simd_mod.distanceSquaredBatch4(p, targets);
        const r0 = s0.radius + correction;
        const r1 = s1.radius + correction;
        const r2 = s2.radius + correction;
        const r3 = s3.radius + correction;
        const thresholds = @Vector(4, f64){ r0 * r0, r1 * r1, r2 * r2, r3 * r3 };
        if (@reduce(.Or, dist_v < thresholds)) return true;
    }

    while (i < n) : (i += 1) {
        const s = spheres[indices[i]];
        const eff_r = s.radius + correction;
        const dx = s.center[0] - p[0];
        const dy = s.center[1] - p[1];
        const dz = s.center[2] - p[2];
        if (eff_r * eff_r > dx * dx + dy * dy + dz * dz) return true;
    }
    return false;
}

pub fn calcVolumeExact(
    allocator: std.mem.Allocator,
    spheres: []const candidate.AlphaSphere,
    indices: []const u32,
) error{OutOfMemory}!?f64 {
    if (indices.len == 0) return 0.0;
    const points = try allocator.alloc([3]f64, indices.len);
    defer allocator.free(points);
    const weights = try allocator.alloc(f64, indices.len);
    defer allocator.free(weights);
    for (indices, points, weights) |idx, *p, *w| {
        const r = spheres[idx].radius + volume_correction;
        p.* = spheres[idx].center;
        w.* = r * r;
    }

    var m = ztopo.measure.unionOfBallsOf(allocator, points, weights) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.Unreliable,
        error.InvalidInput,
        error.InsufficientPoints,
        error.DegenerateInput,
        error.NonFiniteInput,
        error.InputOutOfRange,
        => return null,
    };
    defer m.deinit(allocator);
    if (!std.math.isFinite(m.volume) or m.volume < 0.0) return null;
    return m.volume;
}

fn calcVolumeMC(
    spheres: []const candidate.AlphaSphere,
    indices: []const u32,
    mc_iterations: u32,
) f64 {
    if (indices.len == 0) return 0.0;
    const bb = computeBoundingBox(spheres, indices, volume_correction);
    const bb_vol = bb.volume();
    if (bb_vol <= 0.0) return 0.0;

    const nreps: u32 = 100;
    var prng = std.Random.DefaultPrng.init(monteCarloSeed(spheres, indices));
    const rng = prng.random();

    var sum_volume: f64 = 0.0;
    for (0..nreps) |_| {
        var nb_in: u32 = 0;
        for (0..mc_iterations) |_| {
            const p = [3]f64{
                bb.min[0] + rng.float(f64) * (bb.max[0] - bb.min[0]),
                bb.min[1] + rng.float(f64) * (bb.max[1] - bb.min[1]),
                bb.min[2] + rng.float(f64) * (bb.max[2] - bb.min[2]),
            };
            if (isInsidePocket(p, spheres, indices, volume_correction)) nb_in += 1;
        }
        sum_volume += @as(f64, @floatFromInt(nb_in)) / @as(f64, @floatFromInt(mc_iterations)) * bb_vol;
    }
    return sum_volume / @as(f64, @floatFromInt(nreps));
}

fn calcMeanAlphaRadius(spheres: []const candidate.AlphaSphere, indices: []const u32) f64 {
    if (indices.len == 0) return 0.0;
    var sum: f64 = 0.0;
    for (indices) |idx| sum += spheres[idx].radius;
    return sum / @as(f64, @floatFromInt(indices.len));
}

const PairwiseStats = struct { density: f64, max_dist: f64 };

fn calcPairwiseStats(spheres: []const candidate.AlphaSphere, indices: []const u32) PairwiseStats {
    const n = indices.len;
    if (n < 2) return .{ .density = 0.0, .max_dist = 0.0 };

    var sum: f64 = 0.0;
    var max_d: f64 = 0.0;
    for (0..n) |i| {
        const ci = spheres[indices[i]].center;
        var j: usize = i + 1;
        while (j + 4 <= n) : (j += 4) {
            const targets = [4][3]f64{
                spheres[indices[j]].center,
                spheres[indices[j + 1]].center,
                spheres[indices[j + 2]].center,
                spheres[indices[j + 3]].center,
            };
            const dist_sq = simd_mod.distanceSquaredBatch4(ci, targets);
            inline for (0..4) |k| {
                const d = @sqrt(dist_sq[k]);
                sum += d;
                if (d > max_d) max_d = d;
            }
        }
        while (j < n) : (j += 1) {
            const cj = spheres[indices[j]].center;
            const dx = ci[0] - cj[0];
            const dy = ci[1] - cj[1];
            const dz = ci[2] - cj[2];
            const d = @sqrt(dx * dx + dy * dy + dz * dz);
            sum += d;
            if (d > max_d) max_d = d;
        }
    }
    const n_pairs = @as(f64, @floatFromInt(n * (n - 1))) * 0.5;
    return .{ .density = sum / n_pairs, .max_dist = max_d };
}

fn calcMeanLocalHydDensity(spheres: []const candidate.AlphaSphere, indices: []const u32) f64 {
    const n = indices.len;
    var total_neighbors: f64 = 0.0;
    var n_apolar: f64 = 0.0;

    for (0..n) |i| {
        const si = spheres[indices[i]];
        if (!si.is_apolar) continue;
        var neighbors: u32 = 0;
        var j: usize = 0;
        while (j + 4 <= n) : (j += 4) {
            const targets = [4][3]f64{
                spheres[indices[j]].center,
                spheres[indices[j + 1]].center,
                spheres[indices[j + 2]].center,
                spheres[indices[j + 3]].center,
            };
            const dist_sq = simd_mod.distanceSquaredBatch4(si.center, targets);
            inline for (0..4) |k| {
                const jk = j + k;
                if (jk != i) {
                    const sj = spheres[indices[jk]];
                    if (sj.is_apolar) {
                        const sum_r = si.radius + sj.radius;
                        if (dist_sq[k] <= sum_r * sum_r) neighbors += 1;
                    }
                }
            }
        }
        while (j < n) : (j += 1) {
            if (j == i) continue;
            const sj = spheres[indices[j]];
            if (!sj.is_apolar) continue;
            const dx = si.center[0] - sj.center[0];
            const dy = si.center[1] - sj.center[1];
            const dz = si.center[2] - sj.center[2];
            const sum_r = si.radius + sj.radius;
            if (dx * dx + dy * dy + dz * dz <= sum_r * sum_r) neighbors += 1;
        }
        total_neighbors += @as(f64, @floatFromInt(neighbors));
        n_apolar += 1.0;
    }
    return if (n_apolar == 0.0) 0.0 else total_neighbors / n_apolar;
}

fn calcMeanAsphSolvAccess(
    spheres: []const candidate.AlphaSphere,
    indices: []const u32,
    atoms: sv.StructureView,
) f64 {
    if (indices.len == 0) return 0.0;
    var sum: f64 = 0.0;
    for (indices) |idx| {
        const s = &spheres[idx];
        var bx: f64 = 0.0;
        var by: f64 = 0.0;
        var bz: f64 = 0.0;
        for (s.neighbor_atoms) |ai| {
            std.debug.assert(ai < atoms.atomCount());
            bx += atoms.x[ai];
            by += atoms.y[ai];
            bz += atoms.z[ai];
        }
        bx *= 0.25;
        by *= 0.25;
        bz *= 0.25;
        const dx = s.center[0] - bx;
        const dy = s.center[1] - by;
        const dz = s.center[2] - bz;
        if (s.radius > 0.0) sum += @sqrt(dx * dx + dy * dy + dz * dz) / s.radius;
    }
    return sum / @as(f64, @floatFromInt(indices.len));
}

/// Approximate H-bond donor/acceptor classification for protein heavy atoms.
fn isHBondDonor(elem: u8, atom_name: []const u8, comp_id: []const u8) bool {
    if (elem == 7) {
        // Proline backbone N has no amide hydrogen.
        if (std.mem.eql(u8, comp_id, "PRO") and std.mem.eql(u8, atom_name, "N")) return false;
        return true;
    }
    if (elem == 8) {
        // Hydroxyl oxygens (SER OG, THR OG1, TYR OH).
        return std.mem.eql(u8, atom_name, "OG") or
            std.mem.eql(u8, atom_name, "OG1") or
            std.mem.eql(u8, atom_name, "OH");
    }
    if (elem == 16 and std.mem.eql(u8, comp_id, "CYS") and std.mem.eql(u8, atom_name, "SG")) {
        return true;
    }
    return false;
}

fn isHBondAcceptor(elem: u8, atom_name: []const u8, comp_id: []const u8) bool {
    if (elem == 8) return true;
    if (elem == 7) {
        // Imidazole / unprotonated ring nitrogens & sidechain N acceptors.
        return std.mem.eql(u8, comp_id, "HIS") and (std.mem.eql(u8, atom_name, "ND1") or std.mem.eql(u8, atom_name, "NE2"));
    }
    if (elem == 16) return true;
    return false;
}

/// Number of isotropic Fibonacci-sphere ray directions (Halgren 2009 SiteMap standard).
pub const n_isotropic_rays: usize = 110;
/// Maximum ray-cast distance for isotropic enclosure (Angstroms, Halgren 2009).
pub const enclosure_ray_distance: f64 = 10.0;
/// Spatial grid reach required for `enclosure_ray_distance` + max heavy-atom vdW radius.
pub const enclosure_grid_reach: f64 = 12.5;
/// Receptor vdW inflation for ray-sphere intersection (prevents sub-water cracks leaking).
const enclosure_vdw_inflate: f64 = 0.5;

/// 110 unit ray directions distributed uniformly over S^2 via a Fibonacci spiral.
pub const ray_dirs_110: [n_isotropic_rays][3]f64 = blk: {
    @setEvalBranchQuota(10_000);
    const golden_angle: f64 = std.math.pi * (3.0 - @sqrt(5.0));
    var dirs: [n_isotropic_rays][3]f64 = undefined;
    for (0..n_isotropic_rays) |k| {
        const kf: f64 = @floatFromInt(k);
        const nf: f64 = @floatFromInt(n_isotropic_rays);
        const z = 1.0 - (2.0 * kf + 1.0) / nf;
        const r = @sqrt(@max(0.0, 1.0 - z * z));
        const theta = kf * golden_angle;
        dirs[k] = .{ r * @cos(theta), r * @sin(theta), z };
    }
    break :blk dirs;
};

/// Compute 110-ray isotropic enclosure fraction in [0, 1] at a single `origin` point.
/// Fraction of rays hitting any receptor atom sphere (`r_vdw + 0.5 A`) within `max_ray_dist` A.
/// Uses `ray_grid` (when provided with reach >= max_ray_dist + max_vdw) with automatic brute-force fallback.
pub fn rayEnclosureAtPoint(
    origin: [3]f64,
    atoms: sv.StructureView,
    ray_grid: ?*const spatial.Grid,
    max_ray_dist: f64,
) f64 {
    const n_atoms = atoms.atomCount();
    if (n_atoms == 0) return 0.0;

    // Collect local candidate atoms within `max_ray_dist + r_hit` onto a stack buffer (overflow falls back).
    const LocalAtom = struct {
        vx: f64,
        vy: f64,
        vz: f64,
        v2: f64,
        rad_sq: f64,
        max_proj: f64,
    };
    var stack_buf: [512]LocalAtom = undefined;
    var local_len: usize = 0;
    var overflow = false;

    const addCandidate = struct {
        inline fn apply(
            ai: usize,
            orig: [3]f64,
            view: sv.StructureView,
            max_d: f64,
            buf: *[512]LocalAtom,
            len: *usize,
            ovf: *bool,
        ) void {
            const vx = view.x[ai] - orig[0];
            const vy = view.y[ai] - orig[1];
            const vz = view.z[ai] - orig[2];
            const rad = view.vdw_radius[ai] + enclosure_vdw_inflate;
            const limit = max_d + rad;
            const v2 = vx * vx + vy * vy + vz * vz;
            if (v2 > limit * limit) return;
            if (len.* < buf.len) {
                buf[len.*] = .{
                    .vx = vx,
                    .vy = vy,
                    .vz = vz,
                    .v2 = v2,
                    .rad_sq = rad * rad,
                    .max_proj = limit,
                };
                len.* += 1;
            } else {
                ovf.* = true;
            }
        }
    }.apply;

    if (ray_grid) |g| {
        if (g.neighbors(origin)) |it_const| {
            var it = it_const;
            while (it.next()) |ai| {
                addCandidate(ai, origin, atoms, max_ray_dist, &stack_buf, &local_len, &overflow);
            }
        } else {
            for (0..n_atoms) |ai| {
                addCandidate(ai, origin, atoms, max_ray_dist, &stack_buf, &local_len, &overflow);
            }
        }
    } else {
        for (0..n_atoms) |ai| {
            addCandidate(ai, origin, atoms, max_ray_dist, &stack_buf, &local_len, &overflow);
        }
    }

    if (local_len == 0) return 0.0;

    var hit_count: u32 = 0;
    if (!overflow) {
        const locals = stack_buf[0..local_len];
        for (ray_dirs_110) |dir| {
            const hit = for (locals) |a| {
                // Origin already inside expanded atom sphere -> hits immediately.
                if (a.v2 <= a.rad_sq) break true;
                const proj = a.vx * dir[0] + a.vy * dir[1] + a.vz * dir[2];
                if (proj <= 0.0 or proj > a.max_proj) continue;
                const perp_sq = a.v2 - proj * proj;
                if (perp_sq <= a.rad_sq) {
                    const t_hit = proj - @sqrt(a.rad_sq - perp_sq);
                    if (t_hit <= max_ray_dist) break true;
                }
            } else false;
            if (hit) hit_count += 1;
        }
    } else {
        // Rare ultra-dense fallback: scan atoms directly.
        for (ray_dirs_110) |dir| {
            const hit = for (0..n_atoms) |ai| {
                const vx = atoms.x[ai] - origin[0];
                const vy = atoms.y[ai] - origin[1];
                const vz = atoms.z[ai] - origin[2];
                const rad = atoms.vdw_radius[ai] + enclosure_vdw_inflate;
                const rad_sq = rad * rad;
                const v2 = vx * vx + vy * vy + vz * vz;
                if (v2 <= rad_sq) break true;
                const limit = max_ray_dist + rad;
                if (v2 > limit * limit) continue;
                const proj = vx * dir[0] + vy * dir[1] + vz * dir[2];
                if (proj <= 0.0 or proj > limit) continue;
                const perp_sq = v2 - proj * proj;
                if (perp_sq <= rad_sq) {
                    const t_hit = proj - @sqrt(rad_sq - perp_sq);
                    if (t_hit <= max_ray_dist) break true;
                }
            } else false;
            if (hit) hit_count += 1;
        }
    }

    return @as(f64, @floatFromInt(hit_count)) / @as(f64, @floatFromInt(n_isotropic_rays));
}

/// Average 110-ray isotropic enclosure across a pocket's geometry points (deterministically strided
/// to at most 64 representative points for speed on large pockets).
pub fn calcPocketEnclosure(
    points: []const [3]f64,
    atoms: sv.StructureView,
    ray_grid: ?*const spatial.Grid,
) f64 {
    if (points.len == 0 or atoms.atomCount() == 0) return 0.0;
    const max_samples: usize = 64;
    const stride: usize = if (points.len <= max_samples) 1 else (points.len + max_samples - 1) / max_samples;
    var sum: f64 = 0.0;
    var count: usize = 0;
    var idx: usize = 0;
    while (idx < points.len) : (idx += stride) {
        sum += rayEnclosureAtPoint(points[idx], atoms, ray_grid, enclosure_ray_distance);
        count += 1;
    }
    return if (count > 0) sum / @as(f64, @floatFromInt(count)) else 0.0;
}

/// AutoSite shell buriedness in [0, 1] (Ravindranath & Sanner 2016):
/// Quantizes pocket points onto a `spacing`-A grid, collects all unique 26-connected external
/// boundary shell points not in the fill, and returns the fraction of shell points lying within
/// `r_vdw + 1.0 A` of at least one receptor atom.
pub fn calcShellBuriedness(
    allocator: std.mem.Allocator,
    points: []const [3]f64,
    spacing: f64,
    atoms: sv.StructureView,
    sasa_grid: ?*const spatial.Grid,
) !f64 {
    if (points.len == 0 or atoms.atomCount() == 0 or spacing <= 0.0) return 0.0;
    const inv_h = 1.0 / spacing;
    const GridKey = [3]i32;

    var fill_set: std.AutoHashMapUnmanaged(GridKey, void) = .empty;
    defer fill_set.deinit(allocator);
    try fill_set.ensureTotalCapacity(allocator, @intCast(points.len));

    for (points) |p| {
        const key: GridKey = .{
            @intFromFloat(@round(p[0] * inv_h)),
            @intFromFloat(@round(p[1] * inv_h)),
            @intFromFloat(@round(p[2] * inv_h)),
        };
        try fill_set.put(allocator, key, {});
    }
    return evalShellBuriednessFromFill(allocator, &fill_set, spacing, atoms, sasa_grid);
}

/// Shell buriedness for alpha-sphere pockets by rasterizing each sphere's cavity ball
/// (`max(0.5, r - 1.6) A`) onto a 1.0 A lattice and evaluating the 26-neighbor external shell.
pub fn calcAlphaSphereShellBuriedness(
    allocator: std.mem.Allocator,
    spheres: []const candidate.AlphaSphere,
    indices: []const u32,
    atoms: sv.StructureView,
    sasa_grid: ?*const spatial.Grid,
) !f64 {
    if (indices.len == 0 or atoms.atomCount() == 0) return 0.0;
    const GridKey = [3]i32;
    var fill_set: std.AutoHashMapUnmanaged(GridKey, void) = .empty;
    defer fill_set.deinit(allocator);

    for (indices) |si| {
        const sp = spheres[si];
        const r_cav = @max(0.5, sp.radius + volume_correction);
        const r2 = r_cav * r_cav;
        const x0: i32 = @intFromFloat(@floor(sp.center[0] - r_cav));
        const x1: i32 = @intFromFloat(@ceil(sp.center[0] + r_cav));
        const y0: i32 = @intFromFloat(@floor(sp.center[1] - r_cav));
        const y1: i32 = @intFromFloat(@ceil(sp.center[1] + r_cav));
        const z0: i32 = @intFromFloat(@floor(sp.center[2] - r_cav));
        const z1: i32 = @intFromFloat(@ceil(sp.center[2] + r_cav));
        var gx = x0;
        while (gx <= x1) : (gx += 1) {
            const dx = @as(f64, @floatFromInt(gx)) - sp.center[0];
            var gy = y0;
            while (gy <= y1) : (gy += 1) {
                const dy = @as(f64, @floatFromInt(gy)) - sp.center[1];
                if (dx * dx + dy * dy > r2) continue;
                var gz = z0;
                while (gz <= z1) : (gz += 1) {
                    const dz = @as(f64, @floatFromInt(gz)) - sp.center[2];
                    if (dx * dx + dy * dy + dz * dz <= r2) {
                        try fill_set.put(allocator, .{ gx, gy, gz }, {});
                    }
                }
            }
        }
    }
    return evalShellBuriednessFromFill(allocator, &fill_set, 1.0, atoms, sasa_grid);
}

fn evalShellBuriednessFromFill(
    allocator: std.mem.Allocator,
    fill_set: *const std.AutoHashMapUnmanaged([3]i32, void),
    spacing: f64,
    atoms: sv.StructureView,
    sasa_grid: ?*const spatial.Grid,
) !f64 {
    if (fill_set.count() == 0) return 0.0;
    const GridKey = [3]i32;

    var shell_set: std.AutoHashMapUnmanaged(GridKey, void) = .empty;
    defer shell_set.deinit(allocator);

    var fit = fill_set.keyIterator();
    while (fit.next()) |k| {
        const cx = k[0];
        const cy = k[1];
        const cz = k[2];
        var dx: i32 = -1;
        while (dx <= 1) : (dx += 1) {
            var dy: i32 = -1;
            while (dy <= 1) : (dy += 1) {
                var dz: i32 = -1;
                while (dz <= 1) : (dz += 1) {
                    if (dx == 0 and dy == 0 and dz == 0) continue;
                    const nb: GridKey = .{ cx + dx, cy + dy, cz + dz };
                    if (!fill_set.contains(nb)) {
                        try shell_set.put(allocator, nb, {});
                    }
                }
            }
        }
    }

    const total_shell = shell_set.count();
    if (total_shell == 0) return 0.0;

    var buried_count: usize = 0;
    var sit = shell_set.keyIterator();
    while (sit.next()) |sk| {
        const pt = [3]f64{
            @as(f64, @floatFromInt(sk[0])) * spacing,
            @as(f64, @floatFromInt(sk[1])) * spacing,
            @as(f64, @floatFromInt(sk[2])) * spacing,
        };
        if (isWithinReceptorShell(pt, atoms, sasa_grid)) buried_count += 1;
    }

    return @as(f64, @floatFromInt(buried_count)) / @as(f64, @floatFromInt(total_shell));
}

/// True if `pt` lies within `r_vdw + 1.0 A` of at least one receptor atom.
fn isWithinReceptorShell(
    pt: [3]f64,
    atoms: sv.StructureView,
    sasa_grid: ?*const spatial.Grid,
) bool {
    if (sasa_grid) |g| {
        if (g.neighbors(pt)) |it_const| {
            var it = it_const;
            while (it.next()) |ai| {
                const dx = pt[0] - atoms.x[ai];
                const dy = pt[1] - atoms.y[ai];
                const dz = pt[2] - atoms.z[ai];
                const thresh = atoms.vdw_radius[ai] + 1.0;
                if (dx * dx + dy * dy + dz * dz <= thresh * thresh) return true;
            }
            return false;
        }
    }
    for (0..atoms.atomCount()) |ai| {
        const dx = pt[0] - atoms.x[ai];
        const dy = pt[1] - atoms.y[ai];
        const dz = pt[2] - atoms.z[ai];
        const thresh = atoms.vdw_radius[ai] + 1.0;
        if (dx * dx + dy * dy + dz * dz <= thresh * thresh) return true;
    }
    return false;
}

/// Compute radius of gyration and depth estimates from a set of pocket points.
fn calcShapeMetrics(
    centroid: [3]f64,
    points: []const [3]f64,
    mouths: []const candidate.Mouth,
    lining_atoms: []const u32,
    atoms: sv.StructureView,
    ray_grid: ?*const spatial.Grid,
) struct { rg: f64, depth_max: f64, depth_mean: f64, enclosure: f64 } {
    if (points.len == 0) return .{ .rg = 0, .depth_max = 0, .depth_mean = 0, .enclosure = 0 };

    var rg_sum: f64 = 0.0;
    for (points) |p| {
        const dx = p[0] - centroid[0];
        const dy = p[1] - centroid[1];
        const dz = p[2] - centroid[2];
        rg_sum += dx * dx + dy * dy + dz * dz;
    }
    const rg = @sqrt(rg_sum / @as(f64, @floatFromInt(points.len)));

    var depth_max: f64 = 0.0;
    var depth_sum: f64 = 0.0;
    if (mouths.len > 0) {
        for (points) |p| {
            var dmin_sq: f64 = std.math.inf(f64);
            for (mouths) |m| {
                const dx = p[0] - m.center[0];
                const dy = p[1] - m.center[1];
                const dz = p[2] - m.center[2];
                dmin_sq = @min(dmin_sq, dx * dx + dy * dy + dz * dz);
            }
            const dmin = @sqrt(dmin_sq);
            depth_max = @max(depth_max, dmin);
            depth_sum += dmin;
        }
    } else if (lining_atoms.len > 0) {
        for (points) |p| {
            var dmin_sq: f64 = std.math.inf(f64);
            for (lining_atoms) |ai| {
                const dx = p[0] - atoms.x[ai];
                const dy = p[1] - atoms.y[ai];
                const dz = p[2] - atoms.z[ai];
                dmin_sq = @min(dmin_sq, dx * dx + dy * dy + dz * dz);
            }
            if (std.math.isFinite(dmin_sq)) {
                const dmin = @sqrt(dmin_sq);
                depth_max = @max(depth_max, dmin);
                depth_sum += dmin;
            }
        }
    }

    const depth_mean = depth_sum / @as(f64, @floatFromInt(points.len));
    // Fast centroid 110-ray estimate for basic pass; `addExpensive` refines over multi-point pocket.
    const enclosure = rayEnclosureAtPoint(centroid, atoms, ray_grid, enclosure_ray_distance);
    return .{ .rg = rg, .depth_max = depth_max, .depth_mean = depth_mean, .enclosure = enclosure };
}

// ===== Public API =====

/// Compute cheap descriptors required before quality filtering and cross-pocket
/// normalization (all chemical, lining, pairwise, and alpha-sphere basic stats).
/// Note: matches fpocket's residue deduplication key (auth_chain, auth_seq) for
/// exact fpocket parity on alpha-sphere pockets.
pub fn calculateBasic(
    allocator: std.mem.Allocator,
    ctx: Context,
    p: candidate.PocketCandidate,
    spheres: []const candidate.AlphaSphere,
    timing: ?*timing_mod.Timing,
) !PocketDescriptors {
    const atoms = ctx.structure.atoms;
    var lap = timing_mod.Lap.start(timing);
    var desc: PocketDescriptors = .{};
    desc.n_protein_res = ctx.n_protein_res;

    // Mouth, portal, and tunnel summaries.
    desc.mouth_count = @intCast(p.mouths.len);
    for (p.mouths) |m| desc.mouth_area += m.area;
    desc.n_portals = @intCast(p.portals.len);
    if (p.tunnels.len > 0) {
        var best_b = -std.math.inf(f64);
        for (p.tunnels) |t| {
            if (t.bottleneck_radius > best_b) {
                best_b = t.bottleneck_radius;
                desc.tunnel_bottleneck = t.bottleneck_radius;
                desc.tunnel_length = t.length;
                desc.tunnel_curvature = t.curvature;
            }
        }
    }

    // Chemical / atom contact descriptors from lining_atoms.
    if (p.lining_atoms.len > 0) {
        var bf_sum: f64 = 0.0;
        var n_polar: u32 = 0;
        var n_hbd: u32 = 0;
        var n_hba: u32 = 0;
        for (p.lining_atoms) |ai| {
            if (ai >= atoms.atomCount()) continue;
            bf_sum += atoms.bfactor[ai];
            if (atoms.is_polar[ai]) n_polar += 1;
            if (isHBondDonor(atoms.element[ai], atoms.atom_name[ai], atoms.comp_id[ai])) n_hbd += 1;
            if (isHBondAcceptor(atoms.element[ai], atoms.atom_name[ai], atoms.comp_id[ai])) n_hba += 1;
        }
        const nf: f64 = @floatFromInt(p.lining_atoms.len);
        desc.mean_bfactor = bf_sum / nf;
        desc.flexibility = desc.mean_bfactor;
        desc.prop_polar_atoms = @as(f64, @floatFromInt(n_polar)) / nf * 100.0;
        desc.n_hbd = n_hbd;
        desc.n_hba = n_hba;
    }

    // Residue-level chemical descriptors.
    // For fpocket parity, group by (auth_asym_id, auth_seq_id) ignoring ins_code.
    if (p.lining_atoms.len > 0) {
        const ResKey = struct { chain: [8]u8, seq: i32 };
        var seen: std.AutoHashMapUnmanaged(ResKey, void) = .empty;
        defer seen.deinit(allocator);
        var hydro_sum: f64 = 0.0;
        var hydro_n: usize = 0;
        var vol_sum: f64 = 0.0;
        var vol_n: usize = 0;
        var pol_score: i32 = 0;
        var chg_score: i32 = 0;
        var aa_comp: [20]u32 = @splat(0);

        for (p.lining_atoms) |ai| {
            if (ai >= atoms.atomCount()) continue;
            const key = ResKey{
                .chain = candidate.ShortStr.fromSlice(atoms.auth_asym_id[ai]).data,
                .seq = atoms.auth_seq_id[ai],
            };
            const gop = try seen.getOrPut(allocator, key);
            if (gop.found_existing) continue;
            const rname = atoms.comp_id[ai];
            if (amino_acid.getByName(rname)) |aa| {
                hydro_sum += aa.hydrophobicity;
                hydro_n += 1;
                vol_sum += aa.volume_score;
                vol_n += 1;
                if (aa.polarity == 1) pol_score += 1;
                chg_score += @as(i32, aa.charge);
            }
            if (amino_acid.getIndex(rname)) |idx| aa_comp[idx] += 1;
        }
        desc.hydrophobicity_score = if (hydro_n > 0) hydro_sum / @as(f64, @floatFromInt(hydro_n)) else 0.0;
        desc.volume_score = if (vol_n > 0) vol_sum / @as(f64, @floatFromInt(vol_n)) else 0.0;
        desc.polarity_score = pol_score;
        desc.charge_score = chg_score;
        desc.aa_composition = aa_comp;
    }

    switch (p.geometry) {
        .alpha_spheres => |as| {
            const indices = as.sphere_indices;
            if (indices.len > 0) {
                desc.mean_alpha_radius = calcMeanAlphaRadius(spheres, indices);
                const pw = calcPairwiseStats(spheres, indices);
                desc.alpha_density = pw.density;
                desc.max_alpha_distance = pw.max_dist;
                desc.mean_local_hyd_density = calcMeanLocalHydDensity(spheres, indices);
                lap.mark(.desc_pairwise);
                desc.prop_apolar_alpha = @as(f64, @floatFromInt(as.n_apolar)) / @as(f64, @floatFromInt(indices.len));
                desc.mean_asph_solv_access = calcMeanAsphSolvAccess(spheres, indices, atoms);

                const pts = try allocator.alloc([3]f64, indices.len);
                defer allocator.free(pts);
                for (indices, pts) |si, *dst| dst.* = spheres[si].center;
                const sh = calcShapeMetrics(p.centroid, pts, p.mouths, p.lining_atoms, atoms, ctx.ray_grid);
                desc.radius_gyration = sh.rg;
                desc.depth_max = sh.depth_max;
                desc.depth_mean = sh.depth_mean;
                desc.enclosure = sh.enclosure;
            }
        },
        .voxels => |vg| {
            const sh = calcShapeMetrics(p.centroid, vg.points, p.mouths, p.lining_atoms, atoms, ctx.ray_grid);
            desc.radius_gyration = sh.rg;
            desc.depth_max = sh.depth_max;
            desc.depth_mean = sh.depth_mean;
            desc.enclosure = sh.enclosure;
            if (vg.depths) |dps| {
                if (dps.len > 0) {
                    var dmax: f64 = 0.0;
                    var dsum: f64 = 0.0;
                    for (dps) |dv| {
                        dmax = @max(dmax, dv);
                        dsum += dv;
                    }
                    desc.depth_max = dmax;
                    desc.depth_mean = dsum / @as(f64, @floatFromInt(dps.len));
                }
            }
            if (vg.r_inaccess) |ris| {
                if (ris.len > 0) {
                    var rmin: f64 = std.math.inf(f64);
                    var rsum: f64 = 0.0;
                    for (ris) |rv| {
                        rmin = @min(rmin, rv);
                        rsum += rv;
                    }
                    desc.r_inaccess_min = rmin;
                    desc.r_inaccess_mean = rsum / @as(f64, @floatFromInt(ris.len));
                }
            }
            if (vg.pocketness) |pk| desc.pocketness = pk;
            if (vg.r_clear) |rcs| {
                if (rcs.len > 0) {
                    var rmax: f64 = 0.0;
                    for (rcs) |rv| rmax = @max(rmax, rv);
                    desc.r_clear_max = rmax;
                }
            }
            if (vg.burial) |bs| {
                if (bs.len > 0) {
                    var bsum: f64 = 0.0;
                    for (bs) |bv| bsum += bv;
                    desc.burial_mean = bsum / @as(f64, @floatFromInt(bs.len));
                }
            }
            if (vg.flow_sa_volume) |fvol| desc.flow_sa_volume = fvol;
            if (vg.probe_types) |pts| {
                var nc: u32 = 0;
                var nhbd: u32 = 0;
                var nhba: u32 = 0;
                for (pts) |pt| {
                    switch (pt) {
                        0 => nc += 1,
                        1 => nhbd += 1,
                        2 => nhba += 1,
                        else => {},
                    }
                }
                desc.n_probe_c = nc;
                desc.n_probe_hd = nhbd;
                desc.n_probe_oa = nhba;
            }
        },
        .probe_points => |pg| {
            const sh = calcShapeMetrics(p.centroid, pg.points, p.mouths, p.lining_atoms, atoms, ctx.ray_grid);
            desc.radius_gyration = sh.rg;
            desc.depth_max = sh.depth_max;
            desc.depth_mean = sh.depth_mean;
            desc.enclosure = sh.enclosure;
            populateProbeEnergyStats(pg, &desc);
        },
        .tetrahedra => |tg| {
            desc.enclosure = rayEnclosureAtPoint(p.centroid, atoms, ctx.ray_grid, enclosure_ray_distance);
            desc.h2_birth = tg.h2_birth;
            desc.h2_death = tg.h2_death;
            if (tg.h2_birth) |b| {
                if (tg.h2_death) |d_val| {
                    desc.h2_persistence = d_val - b;
                }
            }
        },
    }
    lap.mark(.desc_residues);
    return desc;
}

/// Summarize per-probe counts and interaction energies directly from `ProbePointGeometry`.
fn populateProbeEnergyStats(pg: candidate.Geometry.ProbePointGeometry, desc: *PocketDescriptors) void {
    if (pg.points.len == 0 or pg.energies.len != pg.points.len) return;
    var e_sum: f64 = 0.0;
    var vdw_min: f64 = std.math.inf(f64);
    var vdw_sum: f64 = 0.0;
    var vdw_n: usize = 0;
    var pol_min: f64 = std.math.inf(f64);
    var pol_sum: f64 = 0.0;
    var pol_n: usize = 0;
    var n_c: u32 = 0;
    var n_oa: u32 = 0;
    var n_hd: u32 = 0;

    for (pg.energies, 0..) |ef, i| {
        const e: f64 = @floatCast(ef);
        e_sum += e;
        const ptype: u8 = if (i < pg.probe_types.len) pg.probe_types[i] else @backingInt(ff_params.ProbeKind.C);
        switch (ptype) {
            @backingInt(ff_params.ProbeKind.C) => {
                n_c += 1;
                if (e < vdw_min) vdw_min = e;
                vdw_sum += e;
                vdw_n += 1;
            },
            @backingInt(ff_params.ProbeKind.OA) => {
                n_oa += 1;
                if (e < pol_min) pol_min = e;
                pol_sum += e;
                pol_n += 1;
            },
            @backingInt(ff_params.ProbeKind.HD) => {
                n_hd += 1;
                if (e < pol_min) pol_min = e;
                pol_sum += e;
                pol_n += 1;
            },
            @backingInt(ff_params.ProbeKind.CH3) => {
                n_c += 1;
                if (e < vdw_min) vdw_min = e;
                vdw_sum += e;
                vdw_n += 1;
            },
            else => {
                if (e < vdw_min) vdw_min = e;
                vdw_sum += e;
                vdw_n += 1;
            },
        }
    }

    desc.probe_energy_sum = e_sum;
    desc.n_probe_c = n_c;
    desc.n_probe_oa = n_oa;
    desc.n_probe_hd = n_hd;
    if (vdw_n > 0) {
        desc.energy_vdw_min = vdw_min;
        desc.energy_vdw_mean = vdw_sum / @as(f64, @floatFromInt(vdw_n));
    }
    if (pol_n > 0) {
        desc.energy_elec_min = pol_min;
        desc.energy_elec_mean = pol_sum / @as(f64, @floatFromInt(pol_n));
    }
}

/// Fill expensive descriptors (volume, convex hull, pocket-facing SASA, 110-ray enclosure,
/// and shell buriedness) for a kept pocket.
pub fn addExpensive(
    allocator: std.mem.Allocator,
    ctx: Context,
    p: candidate.PocketCandidate,
    spheres: []const candidate.AlphaSphere,
    desc: *PocketDescriptors,
    sasa_log: ?*sasa.AtomSasaLog,
    timing: ?*timing_mod.Timing,
) !void {
    var lap = timing_mod.Lap.start(timing);
    const atoms = ctx.structure.atoms;

    switch (p.geometry) {
        .alpha_spheres => |as| {
            const indices = as.sphere_indices;
            if (indices.len == 0) return;

            // Volume: exact union-of-balls via ztopo (MC fallback on any error/unreliable).
            if (ctx.params.alpha_sphere.volume_method == .exact) {
                if (try calcVolumeExact(allocator, spheres, indices)) |v| {
                    desc.volume = v;
                    desc.volume_method = .exact;
                } else {
                    desc.volume = calcVolumeMC(spheres, indices, ctx.params.alpha_sphere.mc_iterations);
                    desc.volume_method = .monte_carlo;
                }
            } else {
                desc.volume = calcVolumeMC(spheres, indices, ctx.params.alpha_sphere.mc_iterations);
                desc.volume_method = .monte_carlo;
            }
            lap.mark(.desc_volume);

            // Convex hull volume of alpha sphere centers.
            const pts = try allocator.alloc([3]f64, indices.len);
            defer allocator.free(pts);
            for (indices, pts) |idx, *pt| pt.* = spheres[idx].center;
            desc.convex_hull_volume = try convex_hull.convexHullVolume(allocator, pts);
            lap.mark(.desc_convex_hull);

            // Detector-agnostic 110-ray enclosure & shell buriedness.
            desc.enclosure = calcPocketEnclosure(pts, atoms, ctx.ray_grid);
            desc.buriedness = try calcAlphaSphereShellBuriedness(allocator, spheres, indices, ctx.structure.sasa_atoms, ctx.structure.sasa_grid);

            // Pocket-facing SASA at 1.4 A and 2.2 A probes.
            const sasa_res = try sasa.calcPocketSasaFull(allocator, ctx.structure, spheres, indices, sasa_log, timing);
            desc.surf_pol_vdw14 = sasa_res.sasa14.surf_pol;
            desc.surf_apol_vdw14 = sasa_res.sasa14.surf_apol;
            desc.surf_vdw14 = sasa_res.sasa14.surf_total;
            desc.surf_pol_vdw22 = sasa_res.sasa22.surf_pol;
            desc.surf_apol_vdw22 = sasa_res.sasa22.surf_apol;
            desc.surf_vdw22 = sasa_res.sasa22.surf_total;
            desc.surface_area = sasa_res.sasa14.surf_total;
            desc.n_abpa = sasa_res.n_abpa;

            const st = shape_curv.computeShapeTensor(pts);
            desc.elongation = st.elongation;
            desc.flatness = st.flatness;
            desc.anisotropy = st.anisotropy;
            const hull_area = try shape_curv.convexHullSurfaceArea(allocator, pts);
            try finalizeShapeAndNorm(allocator, ctx, p, desc, hull_area);
        },
        .tetrahedra => |tg| {
            desc.volume = if (tg.sa_volume > 0.0) tg.sa_volume else tg.tet_volume;
            desc.volume_method = .analytical_tet;
            desc.enclosure = rayEnclosureAtPoint(p.centroid, atoms, ctx.ray_grid, enclosure_ray_distance);
            desc.buriedness = try calcShellBuriedness(allocator, &.{p.centroid}, 1.0, ctx.structure.sasa_atoms, ctx.structure.sasa_grid);
            const sasa_res = try sasa.calcLiningSasaFull(allocator, ctx.structure, p.lining_atoms);
            desc.surf_pol_vdw14 = sasa_res.sasa14.surf_pol;
            desc.surf_apol_vdw14 = sasa_res.sasa14.surf_apol;
            desc.surf_vdw14 = sasa_res.sasa14.surf_total;
            desc.surf_pol_vdw22 = sasa_res.sasa22.surf_pol;
            desc.surf_apol_vdw22 = sasa_res.sasa22.surf_apol;
            desc.surf_vdw22 = sasa_res.sasa22.surf_total;
            desc.surface_area = if (tg.sa_area > 0.0) tg.sa_area else sasa_res.sasa14.surf_total;
            desc.n_abpa = sasa_res.n_abpa;

            const lpts = try collectLiningCoords(allocator, atoms, p.lining_atoms);
            defer allocator.free(lpts);
            const st = shape_curv.computeShapeTensor(lpts);
            desc.elongation = st.elongation;
            desc.flatness = st.flatness;
            desc.anisotropy = st.anisotropy;
            const hull_area = try shape_curv.convexHullSurfaceArea(allocator, lpts);
            try finalizeShapeAndNorm(allocator, ctx, p, desc, hull_area);
        },
        .voxels => |vg| {
            desc.volume = @as(f64, @floatFromInt(vg.points.len)) * vg.voxel_size * vg.voxel_size * vg.voxel_size;
            desc.volume_method = .voxel;
            desc.convex_hull_volume = try convex_hull.convexHullVolume(allocator, vg.points);
            desc.enclosure = calcPocketEnclosure(vg.points, atoms, ctx.ray_grid);
            desc.buriedness = try calcShellBuriedness(allocator, vg.points, vg.voxel_size, ctx.structure.sasa_atoms, ctx.structure.sasa_grid);
            const sasa_res = try sasa.calcLiningSasaFull(allocator, ctx.structure, p.lining_atoms);
            desc.surf_pol_vdw14 = sasa_res.sasa14.surf_pol;
            desc.surf_apol_vdw14 = sasa_res.sasa14.surf_apol;
            desc.surf_vdw14 = sasa_res.sasa14.surf_total;
            desc.surf_pol_vdw22 = sasa_res.sasa22.surf_pol;
            desc.surf_apol_vdw22 = sasa_res.sasa22.surf_apol;
            desc.surf_vdw22 = sasa_res.sasa22.surf_total;
            desc.surface_area = sasa_res.sasa14.surf_total;
            desc.n_abpa = sasa_res.n_abpa;

            const st = shape_curv.computeShapeTensor(vg.points);
            desc.elongation = st.elongation;
            desc.flatness = st.flatness;
            desc.anisotropy = st.anisotropy;
            const hull_area = try shape_curv.convexHullSurfaceArea(allocator, vg.points);
            try finalizeShapeAndNorm(allocator, ctx, p, desc, hull_area);
        },
        .probe_points => |pg| {
            const h = if (pg.grid_spacing > 0.0) pg.grid_spacing else 1.0;
            desc.volume = @as(f64, @floatFromInt(pg.points.len)) * h * h * h;
            desc.volume_method = .voxel;
            desc.convex_hull_volume = try convex_hull.convexHullVolume(allocator, pg.points);
            desc.enclosure = calcPocketEnclosure(pg.points, atoms, ctx.ray_grid);
            desc.buriedness = try calcShellBuriedness(allocator, pg.points, h, ctx.structure.sasa_atoms, ctx.structure.sasa_grid);
            const sasa_res = try sasa.calcLiningSasaFull(allocator, ctx.structure, p.lining_atoms);
            desc.surf_pol_vdw14 = sasa_res.sasa14.surf_pol;
            desc.surf_apol_vdw14 = sasa_res.sasa14.surf_apol;
            desc.surf_vdw14 = sasa_res.sasa14.surf_total;
            desc.surf_pol_vdw22 = sasa_res.sasa22.surf_pol;
            desc.surf_apol_vdw22 = sasa_res.sasa22.surf_apol;
            desc.surf_vdw22 = sasa_res.sasa22.surf_total;
            desc.surface_area = sasa_res.sasa14.surf_total;
            desc.n_abpa = sasa_res.n_abpa;

            const st = shape_curv.computeShapeTensor(pg.points);
            desc.elongation = st.elongation;
            desc.flatness = st.flatness;
            desc.anisotropy = st.anisotropy;
            const hull_area = try shape_curv.convexHullSurfaceArea(allocator, pg.points);
            try finalizeShapeAndNorm(allocator, ctx, p, desc, hull_area);
        },
    }
}

fn collectLiningCoords(allocator: std.mem.Allocator, atoms: sv.StructureView, lining_atoms: []const u32) ![][3]f64 {
    const out = try allocator.alloc([3]f64, lining_atoms.len);
    var k: usize = 0;
    for (lining_atoms) |ai| {
        if (ai < atoms.atomCount()) {
            out[k] = atoms.pos(ai);
            k += 1;
        }
    }
    return allocator.realloc(out, k);
}

fn finalizeShapeAndNorm(
    allocator: std.mem.Allocator,
    ctx: Context,
    p: candidate.PocketCandidate,
    desc: *PocketDescriptors,
    hull_area: f64,
) !void {
    desc.sphericity = shape_curv.calcSphericity(desc.volume, desc.surface_area);
    desc.n_protein_res = ctx.n_protein_res;
    if (ctx.protein_sasa > 1e-6) {
        desc.vol_norm_sasa = desc.volume / ctx.protein_sasa;
        desc.area_norm_sasa = desc.surface_area / ctx.protein_sasa;
    }

    var normal_roughness: f64 = 0.0;
    if (ctx.sas_surface) |surf| {
        if (surf.points.len >= 6 and p.lining_atoms.len > 0) {
            var lining_set: std.AutoHashMapUnmanaged(u32, void) = .empty;
            defer lining_set.deinit(allocator);
            try lining_set.ensureTotalCapacity(allocator, @intCast(p.lining_atoms.len));
            for (p.lining_atoms) |ai| lining_set.putAssumeCapacity(ai, {});

            var sel: std.ArrayList(u32) = .empty;
            defer sel.deinit(allocator);
            for (surf.points, 0..) |pt, pi| {
                if (lining_set.contains(pt.owner_atom)) {
                    try sel.append(allocator, @intCast(pi));
                }
            }
            if (sel.items.len > 0) {
                const curv = try shape_curv.computeSasCurvatureSummary(
                    allocator,
                    surf.points,
                    ctx.sas_grid,
                    sel.items,
                    4.5,
                    null,
                );
                desc.shape_index_mean = curv.shape_index_mean;
                desc.shape_index_p10 = curv.shape_index_p10;
                desc.curvedness_mean = curv.curvedness_mean;
                normal_roughness = curv.normal_roughness;
            }
        }
    }
    desc.rugosity = shape_curv.calcRugosity(desc.surface_area, hull_area, normal_roughness);
}

/// Compute expensive descriptors in parallel across `kept_indices` using
/// `zbiokit_commons.thread.parallelForRange`, replaying per-pocket SASA logs
/// in exact index order so results are bit-identical for any thread count.
pub fn addExpensiveParallel(
    allocator: std.mem.Allocator,
    ctx: Context,
    pockets: []candidate.PocketCandidate,
    kept_indices: []const u32,
    spheres: []const candidate.AlphaSphere,
    atom_sasa: []candidate.AtomSasa,
    n_threads: u32,
    timing: ?*timing_mod.Timing,
) !void {
    if (kept_indices.len == 0) return;

    const logs = try allocator.alloc(sasa.AtomSasaLog, kept_indices.len);
    @memset(logs, .{});
    defer {
        for (logs) |*l| l.deinit(allocator);
        allocator.free(logs);
    }

    const errs = try allocator.alloc(?anyerror, kept_indices.len);
    defer allocator.free(errs);
    @memset(errs, null);

    const timings = try allocator.alloc(timing_mod.Timing, if (timing != null) kept_indices.len else 0);
    defer allocator.free(timings);
    if (timing) |t| @memset(timings, .init(t.io));

    const Job = struct {
        allocator: std.mem.Allocator,
        ctx: Context,
        pockets: []candidate.PocketCandidate,
        kept: []const u32,
        spheres: []const candidate.AlphaSphere,
        logs: []sasa.AtomSasaLog,
        errs: []?anyerror,
        timings: []timing_mod.Timing,

        fn run(job: *const @This(), start: usize, end: usize) void {
            for (start..end) |k| {
                const p = &job.pockets[job.kept[k]];
                const t: ?*timing_mod.Timing = if (job.timings.len > 0) &job.timings[k] else null;
                addExpensive(job.allocator, job.ctx, p.*, job.spheres, &p.descriptors.?, &job.logs[k], t) catch |err| {
                    job.errs[k] = err;
                };
            }
        }
    };

    const job: Job = .{
        .allocator = allocator,
        .ctx = ctx,
        .pockets = pockets,
        .kept = kept_indices,
        .spheres = spheres,
        .logs = logs,
        .errs = errs,
        .timings = timings,
    };

    const t0 = if (timing) |t| std.Io.Clock.Timestamp.now(t.io, .awake) else undefined;
    const threads = @max(1, @min(n_threads, kept_indices.len));
    try thread.parallelForRange(
        allocator,
        kept_indices.len,
        .{ .n_threads = threads, .chunk_size = 1 },
        &job,
        Job.run,
    );

    for (errs) |maybe_err| {
        if (maybe_err) |err| return err;
    }

    if (timing) |t| {
        const wall = t0.durationTo(std.Io.Clock.Timestamp.now(t.io, .awake)).raw.nanoseconds;
        t.recordParallel(timings, threads, @intCast(@max(wall, 0)));
    }

    for (logs) |*l| l.apply(atom_sasa);
}

test "calcVolumeExact: single sphere matches 4/3 pi (r - 1.6)^3" {
    const alloc = std.testing.allocator;
    const spheres = [_]candidate.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 4.6, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = true },
    };
    const vol = (try calcVolumeExact(alloc, &spheres, &.{0})).?;
    const r = 4.6 - 1.6;
    const expected = (4.0 / 3.0) * std.math.pi * r * r * r;
    try std.testing.expectApproxEqRel(expected, vol, 1e-6);
}

test "110-ray Fibonacci enclosure and shell buriedness geometric invariants" {
    const alloc = std.testing.allocator;

    // 1. Verify all 110 Fibonacci directions are unit vectors with near-zero mean (isotropy).
    var mean: [3]f64 = .{ 0, 0, 0 };
    for (ray_dirs_110) |d| {
        const len = @sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        try std.testing.expectApproxEqAbs(@as(f64, 1.0), len, 1e-12);
        inline for (0..3) |ax| mean[ax] += d[ax];
    }
    inline for (0..3) |ax| {
        try std.testing.expect(@abs(mean[ax] / @as(f64, @floatFromInt(n_isotropic_rays))) < 0.05);
    }

    // 2. Closed spherical shell of atoms (radius 4.5 A) around origin -> enclosure == 1.0, buriedness == 1.0.
    var b_full: sv.OwnedAtomsBuilder = .{};
    defer b_full.deinit(alloc);
    var b_hemi: sv.OwnedAtomsBuilder = .{};
    defer b_hemi.deinit(alloc);

    const n_shell: usize = 40;
    const golden: f64 = std.math.pi * (3.0 - @sqrt(5.0));
    for (0..n_shell) |k| {
        const kf: f64 = @floatFromInt(k);
        const nf: f64 = @floatFromInt(n_shell);
        const z = 1.0 - (2.0 * kf + 1.0) / nf;
        const rr = @sqrt(@max(0.0, 1.0 - z * z));
        const th = kf * golden;
        const rec: sv.AtomRecord = .{
            .x = 4.5 * rr * @cos(th),
            .y = 4.5 * rr * @sin(th),
            .z = 4.5 * z,
            .vdw_radius = 1.7,
            .element = 6,
            .is_polar = false,
            .atom_name = "CA",
            .comp_id = "ALA",
            .label_asym_id = "A",
            .label_seq_id = @intCast(k + 1),
            .auth_asym_id = "A",
            .auth_seq_id = @intCast(k + 1),
        };
        try b_full.append(alloc, rec);
        if (z <= 0.0) try b_hemi.append(alloc, rec);
    }
    var owned_full = try b_full.toOwned(alloc);
    defer owned_full.deinit();
    var owned_hemi = try b_hemi.toOwned(alloc);
    defer owned_hemi.deinit();

    const enc_full = rayEnclosureAtPoint(.{ 0, 0, 0 }, owned_full.view(), null, enclosure_ray_distance);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), enc_full, 1e-12);

    const enc_far = rayEnclosureAtPoint(.{ 50, 50, 50 }, owned_full.view(), null, enclosure_ray_distance);
    try std.testing.expectEqual(@as(f64, 0.0), enc_far);

    const enc_hemi = rayEnclosureAtPoint(.{ 0, 0, 0 }, owned_hemi.view(), null, enclosure_ray_distance);
    try std.testing.expect(enc_hemi > 0.35 and enc_hemi < 0.75);

    // Interior fill points inside closed shell (radius <= 2.0 A -> 26-neighbor shell at ~2.5-3.0 A from origin,
    // which is within 2.7 A of the 4.5 A wall!) must have high shell buriedness (~1.0), whereas far points have 0.0.
    var inner_pts: std.ArrayList([3]f64) = .empty;
    defer inner_pts.deinit(alloc);
    var ix: i32 = -2;
    while (ix <= 2) : (ix += 1) {
        var iy: i32 = -2;
        while (iy <= 2) : (iy += 1) {
            var iz: i32 = -2;
            while (iz <= 2) : (iz += 1) {
                if (ix * ix + iy * iy + iz * iz <= 4) {
                    try inner_pts.append(alloc, .{ @floatFromInt(ix), @floatFromInt(iy), @floatFromInt(iz) });
                }
            }
        }
    }
    const bur_full = try calcShellBuriedness(alloc, inner_pts.items, 1.0, owned_full.view(), null);
    try std.testing.expect(bur_full > 0.90);
    const bur_hemi = try calcShellBuriedness(alloc, inner_pts.items, 1.0, owned_hemi.view(), null);
    try std.testing.expect(bur_hemi < bur_full);
    const bur_far = try calcShellBuriedness(alloc, &.{.{ 50, 50, 50 }}, 1.0, owned_full.view(), null);
    try std.testing.expectEqual(@as(f64, 0.0), bur_far);
}
