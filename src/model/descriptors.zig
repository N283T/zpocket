//! Unified detector-agnostic pocket descriptors and parallel descriptor calculator.
//!
//! Computes geometric, surface, depth/enclosure, chemical/H-bond, and (when
//! applicable) alpha-sphere descriptors for any `PocketCandidate`.
//! Parallelized deterministically via `zbiokit_commons.thread.parallelForRange`
//! with ordered `AtomSasaLog` replay so results are bit-identical across thread counts.

const std = @import("std");
const ztopo = @import("ztopo");
const thread = @import("zbiokit_commons").thread;
const sv = @import("structure_view.zig");
const params_mod = @import("params.zig");
const candidate = @import("candidate.zig");
const amino_acid = @import("../chem/amino_acid.zig");
const sasa = @import("../geom/pocket_sasa.zig");
const convex_hull = @import("../geom/convex_hull.zig");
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
    /// Buriedness / enclosure fraction in [0, 1] (higher = more deeply buried).
    enclosure: f64 = 0.0,
    /// Radius of gyration of pocket geometry elements in Angstroms.
    radius_gyration: f64 = 0.0,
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
    h2_birth: ?f64 = null,
    h2_death: ?f64 = null,
    h2_persistence: ?f64 = null,
    /// Optional GHECOM multiscale morphological descriptors.
    r_inaccess_min: ?f64 = null,
    r_inaccess_mean: ?f64 = null,
    pocketness: ?f64 = null,
};

pub const Context = struct {
    structure: sasa.Structure,
    params: params_mod.PipelineParams,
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

/// 14 canonical ray directions (6 axial + 8 body diagonals) for enclosure/buriedness.
const inv_sqrt3: f64 = 1.0 / @sqrt(3.0);
const ray_dirs_14 = [14][3]f64{
    .{ 1, 0, 0 },                           .{ -1, 0, 0 },
    .{ 0, 1, 0 },                           .{ 0, -1, 0 },
    .{ 0, 0, 1 },                           .{ 0, 0, -1 },
    .{ inv_sqrt3, inv_sqrt3, inv_sqrt3 },   .{ inv_sqrt3, inv_sqrt3, -inv_sqrt3 },
    .{ inv_sqrt3, -inv_sqrt3, inv_sqrt3 },  .{ inv_sqrt3, -inv_sqrt3, -inv_sqrt3 },
    .{ -inv_sqrt3, inv_sqrt3, inv_sqrt3 },  .{ -inv_sqrt3, inv_sqrt3, -inv_sqrt3 },
    .{ -inv_sqrt3, -inv_sqrt3, inv_sqrt3 }, .{ -inv_sqrt3, -inv_sqrt3, -inv_sqrt3 },
};

/// Compute ray-cast enclosure fraction [0, 1] at `origin` against `lining_atoms`:
/// fraction of 14 rays that intersect a lining atom sphere (radius = vdw + 1.4 A) within 15 A.
fn calcEnclosure(origin: [3]f64, lining_atoms: []const u32, atoms: sv.StructureView) f64 {
    if (lining_atoms.len == 0) return 0.0;
    var hit_count: u32 = 0;
    for (ray_dirs_14) |dir| {
        const hit = for (lining_atoms) |ai| {
            const p = atoms.pos(ai);
            const vx = p[0] - origin[0];
            const vy = p[1] - origin[1];
            const vz = p[2] - origin[2];
            const proj = vx * dir[0] + vy * dir[1] + vz * dir[2];
            if (proj <= 0.0 or proj > 15.0) continue;
            const perp_sq = (vx * vx + vy * vy + vz * vz) - proj * proj;
            const rad = atoms.vdw_radius[ai] + 1.4;
            if (perp_sq <= rad * rad) break true;
        } else false;
        if (hit) hit_count += 1;
    }
    return @as(f64, @floatFromInt(hit_count)) / 14.0;
}

/// Compute radius of gyration and depth estimates from a set of pocket points.
fn calcShapeMetrics(
    centroid: [3]f64,
    points: []const [3]f64,
    mouths: []const candidate.Mouth,
    lining_atoms: []const u32,
    atoms: sv.StructureView,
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

    // Depth: if explicit mouths exist, distance to nearest mouth center;
    // otherwise distance from each point to the closest solvent-exposed extremity
    // approximated by max-radius lining hull / centroid-to-point depth.
    var depth_max: f64 = 0.0;
    var depth_sum: f64 = 0.0;
    if (mouths.len > 0) {
        for (points) |p| {
            var dmin: f64 = std.math.inf(f64);
            for (mouths) |m| {
                const dx = p[0] - m.center[0];
                const dy = p[1] - m.center[1];
                const dz = p[2] - m.center[2];
                dmin = @min(dmin, @sqrt(dx * dx + dy * dy + dz * dz));
            }
            depth_max = @max(depth_max, dmin);
            depth_sum += dmin;
        }
    } else if (lining_atoms.len > 0) {
        // Estimate depth of each pocket point as distance to the nearest lining atom surface
        // plus enclosure-weighted radial depth.
        for (points) |p| {
            var dmin: f64 = std.math.inf(f64);
            for (lining_atoms) |ai| {
                const a = atoms.pos(ai);
                const dx = p[0] - a[0];
                const dy = p[1] - a[1];
                const dz = p[2] - a[2];
                dmin = @min(dmin, @sqrt(dx * dx + dy * dy + dz * dz));
            }
            if (std.math.isFinite(dmin)) {
                depth_max = @max(depth_max, dmin);
                depth_sum += dmin;
            }
        }
    }

    const depth_mean = depth_sum / @as(f64, @floatFromInt(points.len));
    const enclosure = calcEnclosure(centroid, lining_atoms, atoms);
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

    // Mouth summary.
    desc.mouth_count = @intCast(p.mouths.len);
    for (p.mouths) |m| desc.mouth_area += m.area;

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
                const sh = calcShapeMetrics(p.centroid, pts, p.mouths, p.lining_atoms, atoms);
                desc.radius_gyration = sh.rg;
                desc.depth_max = sh.depth_max;
                desc.depth_mean = sh.depth_mean;
                desc.enclosure = sh.enclosure;
            }
        },
        .voxels => |vg| {
            const sh = calcShapeMetrics(p.centroid, vg.points, p.mouths, p.lining_atoms, atoms);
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
        },
        .probe_points => |pg| {
            const sh = calcShapeMetrics(p.centroid, pg.points, p.mouths, p.lining_atoms, atoms);
            desc.radius_gyration = sh.rg;
            desc.depth_max = sh.depth_max;
            desc.depth_mean = sh.depth_mean;
            desc.enclosure = sh.enclosure;
        },
        .tetrahedra => {
            desc.enclosure = calcEnclosure(p.centroid, p.lining_atoms, atoms);
        },
    }
    lap.mark(.desc_residues);
    return desc;
}

/// Fill expensive descriptors (volume, convex hull, pocket-facing SASA) for a kept pocket.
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
        },
        .tetrahedra => |tg| {
            desc.volume = tg.tet_volume;
            desc.volume_method = .analytical_tet;
            const sasa_res = try sasa.calcLiningSasaFull(allocator, ctx.structure, p.lining_atoms);
            desc.surf_pol_vdw14 = sasa_res.sasa14.surf_pol;
            desc.surf_apol_vdw14 = sasa_res.sasa14.surf_apol;
            desc.surf_vdw14 = sasa_res.sasa14.surf_total;
            desc.surf_pol_vdw22 = sasa_res.sasa22.surf_pol;
            desc.surf_apol_vdw22 = sasa_res.sasa22.surf_apol;
            desc.surf_vdw22 = sasa_res.sasa22.surf_total;
            desc.surface_area = sasa_res.sasa14.surf_total;
            desc.n_abpa = sasa_res.n_abpa;
        },
        .voxels => |vg| {
            desc.volume = @as(f64, @floatFromInt(vg.points.len)) * vg.voxel_size * vg.voxel_size * vg.voxel_size;
            desc.volume_method = .voxel;
            desc.convex_hull_volume = try convex_hull.convexHullVolume(allocator, vg.points);
            const sasa_res = try sasa.calcLiningSasaFull(allocator, ctx.structure, p.lining_atoms);
            desc.surf_pol_vdw14 = sasa_res.sasa14.surf_pol;
            desc.surf_apol_vdw14 = sasa_res.sasa14.surf_apol;
            desc.surf_vdw14 = sasa_res.sasa14.surf_total;
            desc.surf_pol_vdw22 = sasa_res.sasa22.surf_pol;
            desc.surf_apol_vdw22 = sasa_res.sasa22.surf_apol;
            desc.surf_vdw22 = sasa_res.sasa22.surf_total;
            desc.surface_area = sasa_res.sasa14.surf_total;
            desc.n_abpa = sasa_res.n_abpa;
        },
        .probe_points => |pg| {
            desc.volume = try convex_hull.convexHullVolume(allocator, pg.points);
            desc.volume_method = .voxel;
            desc.convex_hull_volume = desc.volume;
            const sasa_res = try sasa.calcLiningSasaFull(allocator, ctx.structure, p.lining_atoms);
            desc.surf_pol_vdw14 = sasa_res.sasa14.surf_pol;
            desc.surf_apol_vdw14 = sasa_res.sasa14.surf_apol;
            desc.surf_vdw14 = sasa_res.sasa14.surf_total;
            desc.surf_pol_vdw22 = sasa_res.sasa22.surf_pol;
            desc.surf_apol_vdw22 = sasa_res.sasa22.surf_apol;
            desc.surf_vdw22 = sasa_res.sasa22.surf_total;
            desc.surface_area = sasa_res.sasa14.surf_total;
            desc.n_abpa = sasa_res.n_abpa;
        },
    }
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
