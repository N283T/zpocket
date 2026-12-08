//! Pocket descriptor calculation — dpocket equivalent.
//!
//! Computes geometric and chemical descriptors for a detected pocket,
//! following the descriptor set from fpocket's descriptors.c.

const std = @import("std");
const types = @import("types.zig");
const amino_acid = @import("amino_acid.zig");
const sasa = @import("sasa.zig");
const ztopo = @import("ztopo");
const convex_hull = @import("convex_hull.zig");
const simd_mod = @import("simd.zig");
const timing_mod = @import("timing.zig");

// ===== Internal Helpers =====

/// Bounding box for a set of alpha spheres (center ± radius).
const BoundingBox = struct {
    min: [3]f64,
    max: [3]f64,

    fn volume(self: BoundingBox) f64 {
        return (self.max[0] - self.min[0]) *
            (self.max[1] - self.min[1]) *
            (self.max[2] - self.min[2]);
    }
};

/// Bounding box of the corrected spheres: centre ± |radius + correction|
/// per axis, the region a point must lie in to pass `isInsidePocket`.
///
/// fpocket's box (voronoi.c:1166-1197) differs in two ways, both fixed here:
/// an else-if skips the max update whenever the min moved, which can cut off
/// part of the pocket, and the min is `c - r + correction`, 2|correction|
/// lower than needed.
fn computeBoundingBox(spheres: []const types.AlphaSphere, indices: []const u32, correction: f64) BoundingBox {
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

/// PRNG seed for a pocket's Monte Carlo volume, derived from its spheres so
/// that pockets do not share one sample set and the result does not depend
/// on thread count or pocket order.
fn monteCarloSeed(spheres: []const types.AlphaSphere, indices: []const u32) u64 {
    var h = std.hash.Wyhash.init(0);
    for (indices) |idx| {
        const s = &spheres[idx];
        for (s.center) |c| h.update(std.mem.asBytes(&c));
        h.update(std.mem.asBytes(&s.radius));
    }
    return h.final();
}

/// Return true if point p is inside any corrected sphere in the pocket.
///
/// fpocket checks (ray + correct)² > dist² (voronoi.c:1219), where
/// correct = -1.6 shrinks each sphere by 1.6 Å.
///
/// SIMD: batches 4 spheres at a time with per-sphere thresholds,
/// using @reduce(.Or) for early exit.
fn isInsidePocket(
    p: [3]f64,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    correction: f64,
) bool {
    const n = indices.len;
    var i: usize = 0;

    // SIMD batch: 4 spheres at a time with per-sphere thresholds.
    while (i + 4 <= n) : (i += 4) {
        const s0 = spheres[indices[i]];
        const s1 = spheres[indices[i + 1]];
        const s2 = spheres[indices[i + 2]];
        const s3 = spheres[indices[i + 3]];
        const targets = [4][3]f64{ s0.center, s1.center, s2.center, s3.center };
        const dist_sq = simd_mod.distanceSquaredBatch4(p, targets);
        const dist_v: @Vector(4, f64) = dist_sq;
        const r0 = s0.radius + correction;
        const r1 = s1.radius + correction;
        const r2 = s2.radius + correction;
        const r3 = s3.radius + correction;
        const thresholds = @Vector(4, f64){ r0 * r0, r1 * r1, r2 * r2, r3 * r3 };
        if (@reduce(.Or, dist_v < thresholds)) return true;
    }

    // Scalar tail for remaining spheres.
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

/// Compute mean alpha sphere radius.
fn calcMeanAlphaRadius(spheres: []const types.AlphaSphere, indices: []const u32) f64 {
    if (indices.len == 0) return 0.0;
    var sum: f64 = 0.0;
    for (indices) |idx| sum += spheres[idx].radius;
    return sum / @as(f64, @floatFromInt(indices.len));
}

/// Pairwise statistics: mean distance (alpha_density) and max distance.
const PairwiseStats = struct {
    density: f64,
    max_dist: f64,
};

/// Compute alpha sphere density and maximum pairwise distance.
/// density = sum_of_all_pairwise_distances / (n*(n-1)/2).
/// max_dist = maximum Euclidean distance between any two sphere centers.
///
/// SIMD: batches 4 j-targets at a time using distanceSquaredBatch4,
/// then takes sqrt per element for sum/max accumulation.
fn calcPairwiseStats(spheres: []const types.AlphaSphere, indices: []const u32) PairwiseStats {
    const n = indices.len;
    if (n < 2) return .{ .density = 0.0, .max_dist = 0.0 };

    var sum: f64 = 0.0;
    var max_d: f64 = 0.0;

    for (0..n) |i| {
        const ci = spheres[indices[i]].center;
        var j: usize = i + 1;

        // SIMD batch: 4 j-targets at a time.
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

        // Scalar tail for remaining j-indices.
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

/// Mean local hydrophobic density: for each apolar sphere, count how many
/// other apolar spheres overlap (distance between centers <= sum of radii),
/// then average over all apolar spheres.
///
/// SIMD: batches 4 j-targets at a time, eliminates sqrt by comparing
/// dist_sq <= (r_i + r_j)^2 (equivalent for non-negative values).
fn calcMeanLocalHydDensity(spheres: []const types.AlphaSphere, indices: []const u32) f64 {
    const n = indices.len;
    var total_neighbors: f64 = 0.0;
    var n_apolar: f64 = 0.0;

    for (0..n) |i| {
        const si = spheres[indices[i]];
        if (!si.is_apolar) continue;

        var neighbors: u32 = 0;
        var j: usize = 0;

        // SIMD batch: 4 j-targets at a time.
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
                        if (dist_sq[k] <= sum_r * sum_r) {
                            neighbors += 1;
                        }
                    }
                }
            }
        }

        // Scalar tail for remaining j-indices.
        while (j < n) : (j += 1) {
            if (j == i) continue;
            const sj = spheres[indices[j]];
            if (!sj.is_apolar) continue;
            const dx = si.center[0] - sj.center[0];
            const dy = si.center[1] - sj.center[1];
            const dz = si.center[2] - sj.center[2];
            const dist_sq_scalar = dx * dx + dy * dy + dz * dz;
            const sum_r = si.radius + sj.radius;
            if (dist_sq_scalar <= sum_r * sum_r) {
                neighbors += 1;
            }
        }
        total_neighbors += @as(f64, @floatFromInt(neighbors));
        n_apolar += 1.0;
    }

    if (n_apolar == 0.0) return 0.0;
    return total_neighbors / n_apolar;
}

/// Atom contact statistics: mean B-factor (flexibility) and proportion of
/// polar atoms, computed over the unique set of atoms contacting the pocket.
const AtomContactStats = struct {
    flexibility: f64,
    prop_polar_atoms: f64,
};

fn calcAtomContactStats(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    atoms: types.AtomData,
) !AtomContactStats {
    // Collect unique atom indices across all spheres in the pocket.
    var seen = std.AutoHashMap(u32, void).init(allocator);
    defer seen.deinit();

    for (indices) |sphere_idx| {
        const s = &spheres[sphere_idx];
        for (s.neighbor_atoms) |atom_idx| {
            if (atom_idx < atoms.atomCount()) {
                try seen.put(atom_idx, {});
            }
        }
    }

    const n_atoms = seen.count();
    if (n_atoms == 0) return .{ .flexibility = 0.0, .prop_polar_atoms = 0.0 };

    var bfactor_sum: f64 = 0.0;
    var n_polar: u32 = 0;
    var iter = seen.keyIterator();
    while (iter.next()) |key_ptr| {
        const idx = key_ptr.*;
        bfactor_sum += atoms.bfactor[idx];
        if (atoms.is_polar[idx]) n_polar += 1;
    }

    const n_f = @as(f64, @floatFromInt(n_atoms));
    return .{
        .flexibility = bfactor_sum / n_f,
        .prop_polar_atoms = @as(f64, @floatFromInt(n_polar)) / n_f * 100.0,
    };
}

/// fpocket shrinks each alpha sphere radius by 1.6 Å for the pocket volume.
const volume_correction: f64 = -1.6;

const Volume = struct { volume: f64, method: types.VolumeMethod };

/// Pocket volume by `params.volume_method`. The exact method falls back to
/// the Monte Carlo estimate only when ztopo cannot handle the input; the
/// returned `method` then says `.monte_carlo`.
fn calcVolume(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    params: types.PipelineParams,
) !Volume {
    if (params.volume_method == .exact) {
        if (try calcVolumeExact(allocator, spheres, indices)) |v| return .{ .volume = v, .method = .exact };
    }
    return .{ .volume = calcVolumeMC(spheres, indices, params.mc_iterations), .method = .monte_carlo };
}

/// Exact volume of the union of the pocket's alpha spheres with radius
/// `radius - 1.6`: the region fpocket's Monte Carlo estimate samples
/// (a point counts if `(radius - 1.6)^2 > dist^2` for some sphere, so a
/// sphere acts with radius `|radius - 1.6|`).
///
/// The union's volume comes from `ztopo.measure.unionOfBallsOf`: the dual
/// complex of the regular triangulation of the centres weighted by the
/// squared radii, with the weights perturbed by a relative 2^-27 per sphere
/// (relative volume bias about 4e-9). Null if ztopo rejects the input
/// (non-finite values, values outside the range of its exact predicates, or
/// a configuration it cannot triangulate) or flags the result as unreliable
/// (`error.Unreliable`); the caller then uses the Monte Carlo estimate and
/// reports `volume_method = monte_carlo`.
pub fn calcVolumeExact(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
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
        // ztopo could not vouch for the value (see `alpha.Filtration.uncertain`
        // and `measure.Measure.uncertain`): never report it as exact.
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

/// Estimate pocket volume via Monte Carlo sampling.
///
/// Follows fpocket's get_verts_volume_ptr (voronoi.c:1150-1233): each alpha
/// sphere radius is shrunk by 1.6 Å, and the result averages 100 repetitions
/// of mc_iterations samples each. Differences: the bounding box is the
/// corrected one (see `computeBoundingBox`), and the PRNG seed comes from
/// the pocket's spheres (fpocket uses time-seeded rand()).
fn calcVolumeMC(
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    mc_iterations: u32,
) f64 {
    if (indices.len == 0) return 0.0;

    const correction = volume_correction;

    const bb = computeBoundingBox(spheres, indices, correction);
    const bb_vol = bb.volume();
    if (bb_vol <= 0.0) return 0.0;

    // fpocket averages 100 repetitions (nreps=100 in voronoi.c:1161).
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
            if (isInsidePocket(p, spheres, indices, correction)) nb_in += 1;
        }
        sum_volume += @as(f64, @floatFromInt(nb_in)) / @as(f64, @floatFromInt(mc_iterations)) * bb_vol;
    }

    return sum_volume / @as(f64, @floatFromInt(nreps));
}

/// A unique residue key: (chain id, residue number). The chain id bytes are
/// zero-padded (`FixedString4`), so multi-character chains stay distinct.
/// Insertion codes are not read and do not separate residues.
const ResidueKey = struct {
    chain: [4]u8,
    residue_num: i32,
};

/// A contacting residue entry: name slice and identity key.
const ResidueEntry = struct { name: []const u8, key: ResidueKey };

/// Collect unique residues contacting the pocket (via sphere neighbor atoms).
/// Returns a list of ResidueEntry — caller frees the list.
fn collectUniqueResidues(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    atoms: types.AtomData,
) !std.ArrayListUnmanaged(ResidueEntry) {
    var result: std.ArrayListUnmanaged(ResidueEntry) = .empty;
    errdefer result.deinit(allocator);

    // Track seen (chain, residue_num) pairs to avoid duplicates.
    var seen = std.AutoHashMap(ResidueKey, void).init(allocator);
    defer seen.deinit();

    for (indices) |sphere_idx| {
        const s = &spheres[sphere_idx];
        for (s.neighbor_atoms) |atom_idx| {
            if (atom_idx >= atoms.atomCount()) continue;

            const key = ResidueKey{
                .chain = atoms.chain_id[atom_idx].data,
                .residue_num = atoms.residue_num[atom_idx],
            };
            const entry = try seen.getOrPut(key);
            if (!entry.found_existing) {
                const res_name = atoms.residue_name[atom_idx].slice();
                try result.append(allocator, .{ .name = res_name, .key = key });
            }
        }
    }

    return result;
}

/// Compute hydrophobicity score: mean hydrophobicity over unique residues.
fn calcHydrophobicity(residues: anytype) f64 {
    if (residues.items.len == 0) return 0.0;
    var sum: f64 = 0.0;
    var count: usize = 0;
    for (residues.items) |r| {
        if (amino_acid.getByName(r.name)) |aa| {
            sum += aa.hydrophobicity;
            count += 1;
        }
    }
    if (count == 0) return 0.0;
    return sum / @as(f64, @floatFromInt(count));
}

/// Compute polarity score: count of unique residues with polarity == 1.
fn calcPolarity(residues: anytype) i32 {
    var count: i32 = 0;
    for (residues.items) |r| {
        if (amino_acid.getByName(r.name)) |aa| {
            if (aa.polarity == 1) count += 1;
        }
    }
    return count;
}

/// Compute charge score: sum of charges of unique residues.
fn calcCharge(residues: anytype) i32 {
    var total: i32 = 0;
    for (residues.items) |r| {
        if (amino_acid.getByName(r.name)) |aa| {
            total += @as(i32, aa.charge);
        }
    }
    return total;
}

/// Compute volume_score: mean of per-residue volume values from the amino acid table.
fn calcVolumeScore(residues: anytype) f64 {
    if (residues.items.len == 0) return 0.0;
    var sum: f64 = 0.0;
    var count: usize = 0;
    for (residues.items) |r| {
        if (amino_acid.getByName(r.name)) |aa| {
            sum += aa.volume_score;
            count += 1;
        }
    }
    if (count == 0) return 0.0;
    return sum / @as(f64, @floatFromInt(count));
}

/// Mean alpha sphere solvent accessibility (fpocket descriptors.c:232-235).
/// For each sphere, compute the barycenter of its 4 neighbor atoms, then
/// dist(sphere_center, barycenter) / sphere_radius, averaged over all spheres.
/// Divides by total sphere count (not just radius > 0), matching fpocket.
/// In practice all alpha spheres have radius >= min_alpha_radius (3.4 Å).
fn calcMeanAsphSolvAccess(
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    atoms: types.AtomData,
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
        const dist = @sqrt(dx * dx + dy * dy + dz * dz);
        if (s.radius > 0.0) {
            sum += dist / s.radius;
        }
    }
    return sum / @as(f64, @floatFromInt(indices.len));
}

/// Compute amino acid composition: count per AA type (0-19 index).
fn calcAAComposition(residues: anytype) [20]u32 {
    var comp: [20]u32 = @splat(0);
    for (residues.items) |r| {
        if (amino_acid.getIndex(r.name)) |idx| {
            comp[idx] += 1;
        }
    }
    return comp;
}

// ===== Public API =====

/// Structure-wide inputs shared by the descriptor calculation of all
/// pockets. Owned by the pipeline (it also owns the grid).
pub const Context = struct {
    structure: sasa.Structure,
    params: types.PipelineParams,
};

/// Calculate all pocket descriptors: `calculateBasic` followed by
/// `addExpensive`.
///
/// Returns a Descriptors struct with all fields computed, including SASA-based
/// surface area descriptors at both 1.4 Å and 2.2 Å probe radii.
pub fn calculate(
    allocator: std.mem.Allocator,
    ctx: Context,
    pocket: types.Pocket,
    spheres: []const types.AlphaSphere,
    atom_sasa: ?[]types.AtomSasa,
    timing: ?*timing_mod.Timing,
) !types.Descriptors {
    var desc = try calculateBasic(allocator, ctx, pocket, spheres, timing);
    var log: sasa.AtomSasaLog = .{};
    defer log.deinit(allocator);
    try addExpensive(allocator, ctx, pocket, spheres, &desc, if (atom_sasa != null) &log else null, timing);
    if (atom_sasa) |a| log.apply(a);
    return desc;
}

/// The descriptors every cluster needs, whether or not it is kept as a
/// pocket: the quality filter uses `alpha_density`, and min-max
/// normalisation and the flexibility normalisation run over all clusters
/// (fpocket normalises before dropping). All of them are cheap. The
/// Monte Carlo volume, convex hull volume and SASA fields are left zero;
/// see `addExpensive`.
pub fn calculateBasic(
    allocator: std.mem.Allocator,
    ctx: Context,
    pocket: types.Pocket,
    spheres: []const types.AlphaSphere,
    timing: ?*timing_mod.Timing,
) !types.Descriptors {
    const atoms = ctx.structure.atoms;
    const indices = pocket.sphere_indices;
    var lap = timing_mod.Lap.start(timing);

    if (indices.len == 0) {
        return std.mem.zeroes(types.Descriptors);
    }

    const mean_r = calcMeanAlphaRadius(spheres, indices);
    const pairwise = calcPairwiseStats(spheres, indices);
    const mlhd = calcMeanLocalHydDensity(spheres, indices);
    lap.mark(.desc_pairwise);
    const contact = try calcAtomContactStats(allocator, spheres, indices, atoms);

    var residues = try collectUniqueResidues(allocator, spheres, indices, atoms);
    defer residues.deinit(allocator);

    const hydro = calcHydrophobicity(residues);
    const polarity = calcPolarity(residues);
    const charge = calcCharge(residues);
    const aa_comp = calcAAComposition(residues);

    // Mean alpha sphere solvent accessibility.
    const mean_solv_acc = calcMeanAsphSolvAccess(spheres, indices, atoms);

    // Proportion of apolar alpha spheres.
    const n_apol = @as(f64, @floatFromInt(pocket.n_alpha_apol));
    const n_total = @as(f64, @floatFromInt(indices.len));
    const prop_apolar = if (n_total > 0.0) n_apol / n_total else 0.0;
    lap.mark(.desc_residues);

    return types.Descriptors{
        .volume = 0.0,
        .mean_alpha_radius = mean_r,
        .alpha_density = pairwise.density,
        .max_alpha_distance = pairwise.max_dist,
        .mean_local_hyd_density = mlhd,
        .hydrophobicity_score = hydro,
        .volume_score = calcVolumeScore(residues),
        .polarity_score = polarity,
        .charge_score = charge,
        .prop_polar_atoms = contact.prop_polar_atoms,
        .prop_apolar_alpha = prop_apolar,
        .flexibility = contact.flexibility,
        .surf_pol_vdw22 = 0.0,
        .surf_apol_vdw22 = 0.0,
        .surf_vdw22 = 0.0,
        .surf_pol_vdw14 = 0.0,
        .surf_apol_vdw14 = 0.0,
        .surf_vdw14 = 0.0,
        .aa_composition = aa_comp,
        .convex_hull_volume = 0.0,
        .mean_asph_solv_access = mean_solv_acc,
        .n_abpa = 0,
    };
}

/// Fill in the expensive descriptors of a kept pocket: volume, convex hull
/// volume and the SASA fields. They only enter the scores of the pocket
/// itself, never the normalisation across pockets, so clusters the quality
/// filter drops do not need them.
///
/// If `log` is given, the per-atom SASA writes of this pocket are appended
/// to it (see `sasa.calcPocketSasaFull`). Pockets share nothing else, so
/// they can be computed concurrently.
pub fn addExpensive(
    allocator: std.mem.Allocator,
    ctx: Context,
    pocket: types.Pocket,
    spheres: []const types.AlphaSphere,
    desc: *types.Descriptors,
    log: ?*sasa.AtomSasaLog,
    timing: ?*timing_mod.Timing,
) !void {
    const indices = pocket.sphere_indices;
    if (indices.len == 0) return;
    var lap = timing_mod.Lap.start(timing);

    const vol = try calcVolume(allocator, spheres, indices, ctx.params);
    desc.volume = vol.volume;
    desc.volume_method = vol.method;
    lap.mark(.desc_volume);

    // Convex hull volume of alpha sphere centers (fpocket voronoi.c:1235-1291).
    const centers = try allocator.alloc([3]f64, indices.len);
    defer allocator.free(centers);
    for (indices, 0..) |idx, ci| {
        centers[ci] = spheres[idx].center;
    }
    desc.convex_hull_volume = try convex_hull.convexHullVolume(allocator, centers);
    lap.mark(.desc_convex_hull);

    // SASA with both probes (1.4 Å + 2.2 Å) and per-atom ABPA determination.
    const full_sasa = try sasa.calcPocketSasaFull(
        allocator,
        ctx.structure,
        spheres,
        indices,
        log,
        timing,
    );
    desc.surf_pol_vdw22 = full_sasa.sasa22.surf_pol;
    desc.surf_apol_vdw22 = full_sasa.sasa22.surf_apol;
    desc.surf_vdw22 = full_sasa.sasa22.surf_total;
    desc.surf_pol_vdw14 = full_sasa.sasa14.surf_pol;
    desc.surf_apol_vdw14 = full_sasa.sasa14.surf_apol;
    desc.surf_vdw14 = full_sasa.sasa14.surf_total;
    desc.n_abpa = full_sasa.n_abpa;
}

// ===== Tests =====

/// Build a minimal AtomData with n atoms, all sharing a single residue/chain.
fn makeAtomData(
    allocator: std.mem.Allocator,
    n: usize,
    res_name: []const u8,
    chain: []const u8,
    res_num: i32,
) !types.AtomData {
    var data = types.AtomData{
        .x = try allocator.alloc(f64, n),
        .y = try allocator.alloc(f64, n),
        .z = try allocator.alloc(f64, n),
        .vdw_radius = try allocator.alloc(f64, n),
        .bfactor = try allocator.alloc(f64, n),
        .atom_name = try allocator.alloc(types.FixedString4, n),
        .residue_name = try allocator.alloc(types.FixedString5, n),
        .chain_id = try allocator.alloc(types.FixedString4, n),
        .residue_num = try allocator.alloc(i32, n),
        .element = try allocator.alloc(u8, n),
        .is_polar = try allocator.alloc(bool, n),
        .allocator = allocator,
    };
    for (0..n) |i| {
        data.x[i] = 0.0;
        data.y[i] = 0.0;
        data.z[i] = 0.0;
        data.vdw_radius[i] = 1.5;
        data.bfactor[i] = 0.0;
        data.atom_name[i] = types.FixedString4.fromSlice("CA");
        data.residue_name[i] = types.FixedString5.fromSlice(res_name);
        data.chain_id[i] = types.FixedString4.fromSlice(chain);
        data.residue_num[i] = res_num;
        data.element[i] = 6;
        data.is_polar[i] = false;
    }
    return data;
}

/// Build a sphere whose 4 neighbor_atoms all point to atom_idx.
fn makeSphereWithAtom(cx: f64, cy: f64, cz: f64, r: f64, atom_idx: u32) types.AlphaSphere {
    return .{
        .center = .{ cx, cy, cz },
        .radius = r,
        .neighbor_atoms = .{ atom_idx, atom_idx, atom_idx, atom_idx },
        .is_apolar = true,
    };
}

test "mean_alpha_radius: three spheres" {
    const spheres = [_]types.AlphaSphere{
        makeSphereWithAtom(0, 0, 0, 4.0, 0),
        makeSphereWithAtom(1, 0, 0, 5.0, 0),
        makeSphereWithAtom(2, 0, 0, 6.0, 0),
    };
    const mean = calcMeanAlphaRadius(&spheres, &[_]u32{ 0, 1, 2 });
    try std.testing.expectApproxEqAbs(@as(f64, 5.0), mean, 1e-12);
}

test "volume MC: single sphere at origin (corrected radius)" {
    // With -1.6 correction, effective radius = 5.0 - 1.6 = 3.4 Å.
    // Expected volume ≈ (4/3)π (3.4)³ ≈ 164.6 Å³
    const r: f64 = 5.0;
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = r, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };
    const vol = calcVolumeMC(&spheres, &[_]u32{0}, 300);
    const eff_r: f64 = 5.0 - 1.6;
    const expected = (4.0 / 3.0) * std.math.pi * eff_r * eff_r * eff_r;
    // Allow 15 % tolerance for Monte Carlo variance (100 reps × 300 samples).
    const tol = expected * 0.15;
    try std.testing.expect(vol >= expected - tol);
    try std.testing.expect(vol <= expected + tol);
}

test "volume MC: bounding box covers every corrected sphere" {
    // The second sphere lowers the x min and raises the x max at once;
    // fpocket's else-if would skip the max update.
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 0.5, 0, 0 }, .radius = 5.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };
    const bb = computeBoundingBox(&spheres, &.{ 0, 1 }, volume_correction);
    try std.testing.expectApproxEqAbs(@as(f64, 0.5 - 3.4), bb.min[0], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.5 + 3.4), bb.max[0], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, -3.4), bb.min[1], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 3.4), bb.max[2], 1e-12);
}

test "volume MC: seed depends on the pocket's spheres" {
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 1, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };
    try std.testing.expectEqual(monteCarloSeed(&spheres, &.{0}), monteCarloSeed(&spheres, &.{0}));
    try std.testing.expect(monteCarloSeed(&spheres, &.{0}) != monteCarloSeed(&spheres, &.{1}));
}

test "hydrophobicity_score: ALA and PHE" {
    // ALA hydrophobicity = 41.0, PHE = 100.0  → mean = 70.5
    const allocator = std.testing.allocator;

    // 4 atoms: atoms 0-2 are ALA (res 1), atoms 3 is PHE (res 2).
    // Build atoms for two residues manually.
    var atoms = types.AtomData{
        .x = try allocator.alloc(f64, 4),
        .y = try allocator.alloc(f64, 4),
        .z = try allocator.alloc(f64, 4),
        .vdw_radius = try allocator.alloc(f64, 4),
        .bfactor = try allocator.alloc(f64, 4),
        .atom_name = try allocator.alloc(types.FixedString4, 4),
        .residue_name = try allocator.alloc(types.FixedString5, 4),
        .chain_id = try allocator.alloc(types.FixedString4, 4),
        .residue_num = try allocator.alloc(i32, 4),
        .element = try allocator.alloc(u8, 4),
        .is_polar = try allocator.alloc(bool, 4),
        .allocator = allocator,
    };
    defer atoms.deinit();

    for (0..4) |i| {
        atoms.x[i] = 0;
        atoms.y[i] = 0;
        atoms.z[i] = 0;
        atoms.vdw_radius[i] = 1.5;
        atoms.bfactor[i] = 0;
        atoms.atom_name[i] = types.FixedString4.fromSlice("CA");
        atoms.element[i] = 6;
        atoms.is_polar[i] = false;
    }
    // Residue 1: ALA (atoms 0-2)
    for (0..3) |i| {
        atoms.residue_name[i] = types.FixedString5.fromSlice("ALA");
        atoms.chain_id[i] = types.FixedString4.fromSlice("A");
        atoms.residue_num[i] = 1;
    }
    // Residue 2: PHE (atom 3)
    atoms.residue_name[3] = types.FixedString5.fromSlice("PHE");
    atoms.chain_id[3] = types.FixedString4.fromSlice("A");
    atoms.residue_num[3] = 2;

    // Sphere 0 sees atom 0 (ALA res 1), sphere 1 sees atom 3 (PHE res 2).
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 5, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 3, 3, 3, 3 }, .is_apolar = true },
    };

    var residues = try collectUniqueResidues(allocator, &spheres, &[_]u32{ 0, 1 }, atoms);
    defer residues.deinit(allocator);

    const score = calcHydrophobicity(residues);
    // (41.0 + 100.0) / 2 = 70.5
    try std.testing.expectApproxEqAbs(@as(f64, 70.5), score, 1e-10);
}

test "collectUniqueResidues: same number on two chains is two residues" {
    const allocator = std.testing.allocator;
    const chains = [_][]const u8{ "A", "B", "AA", "AB" };
    var atoms = types.AtomData{
        .x = try allocator.alloc(f64, 4),
        .y = try allocator.alloc(f64, 4),
        .z = try allocator.alloc(f64, 4),
        .vdw_radius = try allocator.alloc(f64, 4),
        .bfactor = try allocator.alloc(f64, 4),
        .atom_name = try allocator.alloc(types.FixedString4, 4),
        .residue_name = try allocator.alloc(types.FixedString5, 4),
        .chain_id = try allocator.alloc(types.FixedString4, 4),
        .residue_num = try allocator.alloc(i32, 4),
        .element = try allocator.alloc(u8, 4),
        .is_polar = try allocator.alloc(bool, 4),
        .allocator = allocator,
    };
    defer atoms.deinit();
    for (0..4) |i| {
        atoms.x[i] = 0;
        atoms.y[i] = 0;
        atoms.z[i] = 0;
        atoms.vdw_radius[i] = 1.5;
        atoms.bfactor[i] = 0;
        atoms.atom_name[i] = types.FixedString4.fromSlice("CA");
        atoms.residue_name[i] = types.FixedString5.fromSlice("ALA");
        atoms.chain_id[i] = types.FixedString4.fromSlice(chains[i]);
        atoms.residue_num[i] = 7;
        atoms.element[i] = 6;
        atoms.is_polar[i] = false;
    }
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = true },
    };
    var residues = try collectUniqueResidues(allocator, &spheres, &[_]u32{0}, atoms);
    defer residues.deinit(allocator);
    try std.testing.expectEqual(@as(usize, 4), residues.items.len);
}

test "polarity_score: ARG (polar) and ALA (apolar)" {
    const allocator = std.testing.allocator;

    var atoms = types.AtomData{
        .x = try allocator.alloc(f64, 2),
        .y = try allocator.alloc(f64, 2),
        .z = try allocator.alloc(f64, 2),
        .vdw_radius = try allocator.alloc(f64, 2),
        .bfactor = try allocator.alloc(f64, 2),
        .atom_name = try allocator.alloc(types.FixedString4, 2),
        .residue_name = try allocator.alloc(types.FixedString5, 2),
        .chain_id = try allocator.alloc(types.FixedString4, 2),
        .residue_num = try allocator.alloc(i32, 2),
        .element = try allocator.alloc(u8, 2),
        .is_polar = try allocator.alloc(bool, 2),
        .allocator = allocator,
    };
    defer atoms.deinit();

    for (0..2) |i| {
        atoms.x[i] = 0;
        atoms.y[i] = 0;
        atoms.z[i] = 0;
        atoms.vdw_radius[i] = 1.5;
        atoms.bfactor[i] = 0;
        atoms.atom_name[i] = types.FixedString4.fromSlice("CA");
        atoms.element[i] = 6;
        atoms.is_polar[i] = false;
        atoms.chain_id[i] = types.FixedString4.fromSlice("A");
        atoms.residue_num[i] = @intCast(i + 1);
    }
    atoms.residue_name[0] = types.FixedString5.fromSlice("ARG"); // polarity = 1
    atoms.residue_name[1] = types.FixedString5.fromSlice("ALA"); // polarity = 0

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = false },
        .{ .center = .{ 5, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 1, 1, 1, 1 }, .is_apolar = true },
    };

    var residues = try collectUniqueResidues(allocator, &spheres, &[_]u32{ 0, 1 }, atoms);
    defer residues.deinit(allocator);

    // ARG polarity=1, ALA polarity=0 → count = 1
    try std.testing.expectEqual(@as(i32, 1), calcPolarity(residues));
}

test "charge_score: ASP + ARG + ALA" {
    const allocator = std.testing.allocator;

    var atoms = types.AtomData{
        .x = try allocator.alloc(f64, 3),
        .y = try allocator.alloc(f64, 3),
        .z = try allocator.alloc(f64, 3),
        .vdw_radius = try allocator.alloc(f64, 3),
        .bfactor = try allocator.alloc(f64, 3),
        .atom_name = try allocator.alloc(types.FixedString4, 3),
        .residue_name = try allocator.alloc(types.FixedString5, 3),
        .chain_id = try allocator.alloc(types.FixedString4, 3),
        .residue_num = try allocator.alloc(i32, 3),
        .element = try allocator.alloc(u8, 3),
        .is_polar = try allocator.alloc(bool, 3),
        .allocator = allocator,
    };
    defer atoms.deinit();

    const names = [_][]const u8{ "ASP", "ARG", "ALA" };
    for (0..3) |i| {
        atoms.x[i] = 0;
        atoms.y[i] = 0;
        atoms.z[i] = 0;
        atoms.vdw_radius[i] = 1.5;
        atoms.bfactor[i] = 0;
        atoms.atom_name[i] = types.FixedString4.fromSlice("CA");
        atoms.residue_name[i] = types.FixedString5.fromSlice(names[i]);
        atoms.chain_id[i] = types.FixedString4.fromSlice("A");
        atoms.residue_num[i] = @intCast(i + 1);
        atoms.element[i] = 6;
        atoms.is_polar[i] = false;
    }

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = false },
        .{ .center = .{ 5, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 1, 1, 1, 1 }, .is_apolar = false },
        .{ .center = .{ 10, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 2, 2, 2, 2 }, .is_apolar = true },
    };

    var residues = try collectUniqueResidues(allocator, &spheres, &[_]u32{ 0, 1, 2 }, atoms);
    defer residues.deinit(allocator);

    // ASP charge=-1, ARG charge=1, ALA charge=0  → sum = 0
    try std.testing.expectEqual(@as(i32, 0), calcCharge(residues));
}

test "aa_composition: ALA, ARG, ALA counted correctly" {
    const allocator = std.testing.allocator;

    // 3 atoms: atom 0 = ALA res 1, atom 1 = ARG res 2, atom 2 = ALA res 3 (different residue).
    var atoms = types.AtomData{
        .x = try allocator.alloc(f64, 3),
        .y = try allocator.alloc(f64, 3),
        .z = try allocator.alloc(f64, 3),
        .vdw_radius = try allocator.alloc(f64, 3),
        .bfactor = try allocator.alloc(f64, 3),
        .atom_name = try allocator.alloc(types.FixedString4, 3),
        .residue_name = try allocator.alloc(types.FixedString5, 3),
        .chain_id = try allocator.alloc(types.FixedString4, 3),
        .residue_num = try allocator.alloc(i32, 3),
        .element = try allocator.alloc(u8, 3),
        .is_polar = try allocator.alloc(bool, 3),
        .allocator = allocator,
    };
    defer atoms.deinit();

    const names = [_][]const u8{ "ALA", "ARG", "ALA" };
    for (0..3) |i| {
        atoms.x[i] = 0;
        atoms.y[i] = 0;
        atoms.z[i] = 0;
        atoms.vdw_radius[i] = 1.5;
        atoms.bfactor[i] = 0;
        atoms.atom_name[i] = types.FixedString4.fromSlice("CA");
        atoms.residue_name[i] = types.FixedString5.fromSlice(names[i]);
        atoms.chain_id[i] = types.FixedString4.fromSlice("A");
        atoms.residue_num[i] = @intCast(i + 1); // res 1, 2, 3 — all unique
        atoms.element[i] = 6;
        atoms.is_polar[i] = false;
    }

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 5, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 1, 1, 1, 1 }, .is_apolar = false },
        .{ .center = .{ 10, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 2, 2, 2, 2 }, .is_apolar = true },
    };

    var residues = try collectUniqueResidues(allocator, &spheres, &[_]u32{ 0, 1, 2 }, atoms);
    defer residues.deinit(allocator);

    const comp = calcAAComposition(residues);
    // ALA index = 0: count 2, ARG index = 1: count 1.
    try std.testing.expectEqual(@as(u32, 2), comp[0]); // ALA
    try std.testing.expectEqual(@as(u32, 1), comp[1]); // ARG
    // All others should be 0.
    for (comp[2..]) |c| try std.testing.expectEqual(@as(u32, 0), c);
}

test "empty pocket: all zeros" {
    const allocator = std.testing.allocator;

    var atoms = try makeAtomData(allocator, 1, "ALA", "A", 1);
    defer atoms.deinit();

    const pocket = types.Pocket{
        .sphere_indices = &.{},
        .score = 0.0,
        .drug_score = 0.0,
        .center = .{ 0, 0, 0 },
        .n_alpha_apol = 0,
        .n_alpha_pol = 0,
        .descriptors = null,
    };

    const params = types.PipelineParams{};
    var grid = (try sasa.buildGrid(allocator, atoms, &.{})).?;
    defer grid.deinit(allocator);
    const self_index = try sasa.selfIndex(allocator, atoms, atoms);
    defer allocator.free(self_index);
    const ctx: Context = .{ .structure = .{ .atoms = atoms, .sasa_atoms = atoms, .sasa_grid = &grid, .self_index = self_index }, .params = params };
    const desc = try calculate(allocator, ctx, pocket, &.{}, null, null);

    try std.testing.expectEqual(@as(f64, 0.0), desc.volume);
    try std.testing.expectEqual(@as(f64, 0.0), desc.mean_alpha_radius);
    try std.testing.expectEqual(@as(f64, 0.0), desc.hydrophobicity_score);
    try std.testing.expectEqual(@as(i32, 0), desc.polarity_score);
    try std.testing.expectEqual(@as(i32, 0), desc.charge_score);
    for (desc.aa_composition) |c| try std.testing.expectEqual(@as(u32, 0), c);
}

test "calculate: full integration with known atoms" {
    const allocator = std.testing.allocator;

    // Two atoms: ALA (res 1) and ARG (res 2).
    var atoms = types.AtomData{
        .x = try allocator.alloc(f64, 2),
        .y = try allocator.alloc(f64, 2),
        .z = try allocator.alloc(f64, 2),
        .vdw_radius = try allocator.alloc(f64, 2),
        .bfactor = try allocator.alloc(f64, 2),
        .atom_name = try allocator.alloc(types.FixedString4, 2),
        .residue_name = try allocator.alloc(types.FixedString5, 2),
        .chain_id = try allocator.alloc(types.FixedString4, 2),
        .residue_num = try allocator.alloc(i32, 2),
        .element = try allocator.alloc(u8, 2),
        .is_polar = try allocator.alloc(bool, 2),
        .allocator = allocator,
    };
    defer atoms.deinit();

    for (0..2) |i| {
        atoms.x[i] = 0;
        atoms.y[i] = 0;
        atoms.z[i] = 0;
        atoms.vdw_radius[i] = 1.5;
        atoms.bfactor[i] = 0;
        atoms.atom_name[i] = types.FixedString4.fromSlice("CA");
        atoms.chain_id[i] = types.FixedString4.fromSlice("A");
        atoms.residue_num[i] = @intCast(i + 1);
        atoms.element[i] = 6;
        atoms.is_polar[i] = false;
    }
    atoms.residue_name[0] = types.FixedString5.fromSlice("ALA");
    atoms.residue_name[1] = types.FixedString5.fromSlice("ARG");

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 4.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 5, 0, 0 }, .radius = 5.0, .neighbor_atoms = .{ 1, 1, 1, 1 }, .is_apolar = false },
    };

    var sphere_indices = [_]u32{ 0, 1 };
    const pocket = types.Pocket{
        .sphere_indices = &sphere_indices,
        .score = 0.0,
        .drug_score = 0.0,
        .center = .{ 2.5, 0, 0 },
        .n_alpha_apol = 1,
        .n_alpha_pol = 1,
        .descriptors = null,
    };

    const params = types.PipelineParams{};
    var grid = (try sasa.buildGrid(allocator, atoms, &spheres)).?;
    defer grid.deinit(allocator);
    const self_index = try sasa.selfIndex(allocator, atoms, atoms);
    defer allocator.free(self_index);
    const ctx: Context = .{ .structure = .{ .atoms = atoms, .sasa_atoms = atoms, .sasa_grid = &grid, .self_index = self_index }, .params = params };
    const desc = try calculate(allocator, ctx, pocket, &spheres, null, null);

    // mean radius = (4 + 5) / 2 = 4.5
    try std.testing.expectApproxEqAbs(@as(f64, 4.5), desc.mean_alpha_radius, 1e-12);

    // Volume should be positive (two overlapping spheres).
    try std.testing.expect(desc.volume > 0.0);

    // hydrophobicity: (41.0 + (-14.0)) / 2 = 13.5
    try std.testing.expectApproxEqAbs(@as(f64, 13.5), desc.hydrophobicity_score, 1e-10);

    // polarity: ARG has polarity=1 → 1
    try std.testing.expectEqual(@as(i32, 1), desc.polarity_score);

    // charge: ALA=0 + ARG=1 = 1
    try std.testing.expectEqual(@as(i32, 1), desc.charge_score);

    // aa_composition: ALA[0]=1, ARG[1]=1
    try std.testing.expectEqual(@as(u32, 1), desc.aa_composition[0]);
    try std.testing.expectEqual(@as(u32, 1), desc.aa_composition[1]);

    // prop_apolar_alpha: 1 apolar / 2 total = 0.5
    try std.testing.expectApproxEqAbs(@as(f64, 0.5), desc.prop_apolar_alpha, 1e-12);
}

// ===== Tests for new descriptor helpers =====

test "calcPairwiseStats: two spheres at known distance" {
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 6, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };
    const result = calcPairwiseStats(&spheres, &[_]u32{ 0, 1 });
    // Only one pair, distance = 6.0.
    try std.testing.expectApproxEqAbs(@as(f64, 6.0), result.density, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 6.0), result.max_dist, 1e-12);
}

test "calcPairwiseStats: three spheres" {
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 3, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 6, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };
    const result = calcPairwiseStats(&spheres, &[_]u32{ 0, 1, 2 });
    // Pairs: (0,1)=3, (0,2)=6, (1,2)=3.  sum=12, n_pairs=3, density=4.0, max=6.0
    try std.testing.expectApproxEqAbs(@as(f64, 4.0), result.density, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 6.0), result.max_dist, 1e-12);
}

test "calcPairwiseStats: single sphere returns zeros" {
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };
    const result = calcPairwiseStats(&spheres, &[_]u32{0});
    try std.testing.expectEqual(@as(f64, 0.0), result.density);
    try std.testing.expectEqual(@as(f64, 0.0), result.max_dist);
}

test "calcMeanLocalHydDensity: overlapping apolar spheres" {
    // Two apolar spheres at distance 4, both with radius 3 → sum of radii = 6 > 4 → overlap.
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 4, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };
    const result = calcMeanLocalHydDensity(&spheres, &[_]u32{ 0, 1 });
    // Each apolar sphere has 1 apolar neighbor → mean = (1+1)/2 = 1.0
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), result, 1e-12);
}

test "calcMeanLocalHydDensity: no apolar spheres returns zero" {
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = false },
        .{ .center = .{ 4, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = false },
    };
    const result = calcMeanLocalHydDensity(&spheres, &[_]u32{ 0, 1 });
    try std.testing.expectEqual(@as(f64, 0.0), result);
}

test "calcMeanLocalHydDensity: non-overlapping apolar spheres" {
    // Two apolar spheres at distance 20, each radius 3 → sum of radii = 6 < 20 → no overlap.
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 20, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };
    const result = calcMeanLocalHydDensity(&spheres, &[_]u32{ 0, 1 });
    // No neighbors → mean = 0.0
    try std.testing.expectEqual(@as(f64, 0.0), result);
}

test "volume_score: ALA (2.0) and ARG (7.0) average to 4.5" {
    const allocator = std.testing.allocator;

    // 2 atoms, 2 residues: ALA (volume=2.0) and ARG (7.0)
    var atoms = try makeAtomData(allocator, 2, "ALA", "A", 1);
    defer atoms.deinit();
    atoms.residue_name[1] = types.FixedString5.fromSlice("ARG");
    atoms.residue_num[1] = 2;

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = false },
        .{ .center = .{ 1, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 1, 1, 1, 1 }, .is_apolar = false },
    };
    const params = types.PipelineParams{ .min_spheres_per_pocket = 1 };
    const pocket_val = types.Pocket{
        .sphere_indices = @constCast(&[_]u32{ 0, 1 }),
        .score = 0,
        .drug_score = 0,
        .center = .{ 0, 0, 0 },
        .n_alpha_apol = 0,
        .n_alpha_pol = 2,
        .descriptors = null,
    };

    var grid = (try sasa.buildGrid(allocator, atoms, &spheres)).?;
    defer grid.deinit(allocator);
    const self_index = try sasa.selfIndex(allocator, atoms, atoms);
    defer allocator.free(self_index);
    const ctx: Context = .{ .structure = .{ .atoms = atoms, .sasa_atoms = atoms, .sasa_grid = &grid, .self_index = self_index }, .params = params };
    const desc = try calculate(allocator, ctx, pocket_val, &spheres, null, null);
    // ALA=2.0, ARG=7.0 → average = 4.5
    try std.testing.expectApproxEqAbs(@as(f64, 4.5), desc.volume_score, 1e-10);
}

test "calcAtomContactStats: known atoms with mixed polarity" {
    const allocator = std.testing.allocator;

    // 3 atoms: atom 0 polar bfactor=10, atom 1 apolar bfactor=20, atom 2 polar bfactor=30.
    var atoms = types.AtomData{
        .x = try allocator.alloc(f64, 3),
        .y = try allocator.alloc(f64, 3),
        .z = try allocator.alloc(f64, 3),
        .vdw_radius = try allocator.alloc(f64, 3),
        .bfactor = try allocator.alloc(f64, 3),
        .atom_name = try allocator.alloc(types.FixedString4, 3),
        .residue_name = try allocator.alloc(types.FixedString5, 3),
        .chain_id = try allocator.alloc(types.FixedString4, 3),
        .residue_num = try allocator.alloc(i32, 3),
        .element = try allocator.alloc(u8, 3),
        .is_polar = try allocator.alloc(bool, 3),
        .allocator = allocator,
    };
    defer atoms.deinit();

    for (0..3) |i| {
        atoms.x[i] = 0;
        atoms.y[i] = 0;
        atoms.z[i] = 0;
        atoms.vdw_radius[i] = 1.5;
        atoms.atom_name[i] = types.FixedString4.fromSlice("CA");
        atoms.residue_name[i] = types.FixedString5.fromSlice("ALA");
        atoms.chain_id[i] = types.FixedString4.fromSlice("A");
        atoms.residue_num[i] = @intCast(i);
        atoms.element[i] = 6;
    }
    atoms.bfactor[0] = 10.0;
    atoms.bfactor[1] = 20.0;
    atoms.bfactor[2] = 30.0;
    atoms.is_polar[0] = true;
    atoms.is_polar[1] = false;
    atoms.is_polar[2] = true;

    // Sphere 0 touches atoms 0,1; Sphere 1 touches atoms 1,2.
    // Unique atoms: {0, 1, 2}.
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 1, 0, 1 }, .is_apolar = true },
        .{ .center = .{ 5, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 1, 2, 1, 2 }, .is_apolar = true },
    };

    const stats = try calcAtomContactStats(allocator, &spheres, &[_]u32{ 0, 1 }, atoms);

    // flexibility = mean bfactor = (10+20+30)/3 = 20.0
    try std.testing.expectApproxEqAbs(@as(f64, 20.0), stats.flexibility, 1e-12);
    // prop_polar_atoms = 2/3 * 100 = 66.666...%
    try std.testing.expectApproxEqAbs(@as(f64, 200.0 / 3.0), stats.prop_polar_atoms, 1e-10);
}

test "calcPairwiseStats: SIMD path with 6 spheres" {
    // 6 spheres along x-axis at 0,1,2,3,4,5.
    // For i=0, j starts at 1 and j+4=5 <= 6, so the SIMD batch loop is entered.
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 1, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 2, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 3, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 4, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 5, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };
    const result = calcPairwiseStats(&spheres, &[_]u32{ 0, 1, 2, 3, 4, 5 });
    // 15 pairs: (0,1)=1 (0,2)=2 (0,3)=3 (0,4)=4 (0,5)=5
    //           (1,2)=1 (1,3)=2 (1,4)=3 (1,5)=4
    //           (2,3)=1 (2,4)=2 (2,5)=3
    //           (3,4)=1 (3,5)=2
    //           (4,5)=1
    // sum = 5+4+3+2+1 + 4+3+2+1 + 3+2+1 + 2+1 + 1 = 35
    // density = 35 / 15 = 2.333...
    // max_dist = 5.0
    try std.testing.expectApproxEqAbs(@as(f64, 35.0 / 15.0), result.density, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 5.0), result.max_dist, 1e-12);
}

test "calcMeanLocalHydDensity: SIMD path with 5 apolar spheres" {
    // 5 apolar spheres at (0,0,0), (1,0,0), (2,0,0), (3,0,0), (4,0,0), radius=3.
    // For sphere 0: j starts at 0, j+4=4 <= 5, so SIMD batch is entered.
    // Each sphere overlaps its neighbors (radius sum = 6 > distance for all pairs within 6 apart).
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 1, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 2, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 3, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 4, 0, 0 }, .radius = 3.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };
    const result = calcMeanLocalHydDensity(&spheres, &[_]u32{ 0, 1, 2, 3, 4 });
    // For each sphere: all other 4 are apolar and overlap (sum_r=6, max dist=4 < 6).
    // Each sphere has 4 neighbors → mean = (4+4+4+4+4)/5 = 4.0
    try std.testing.expectApproxEqAbs(@as(f64, 4.0), result, 1e-12);
}

test "isInsidePocket: SIMD path with 5 spheres" {
    // 5 spheres ensure the SIMD batch loop (i + 4 <= n) is entered.
    // Sphere 0 at origin with radius 5.0 (corrected: 5.0 - 1.6 = 3.4).
    // Point (1,0,0) is inside corrected sphere 0: dist²=1 < 3.4²=11.56.
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = 5.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 20, 0, 0 }, .radius = 2.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 40, 0, 0 }, .radius = 2.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 60, 0, 0 }, .radius = 2.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 80, 0, 0 }, .radius = 2.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };

    // Point inside sphere 0 (after correction = -1.6).
    try std.testing.expect(isInsidePocket(
        .{ 1.0, 0.0, 0.0 },
        &spheres,
        &[_]u32{ 0, 1, 2, 3, 4 },
        -1.6,
    ));

    // Point far from all spheres.
    try std.testing.expect(!isInsidePocket(
        .{ -50.0, 0.0, 0.0 },
        &spheres,
        &[_]u32{ 0, 1, 2, 3, 4 },
        -1.6,
    ));
}

test "isInsidePocket: SIMD path hit in batch indices 2-3" {
    // Ensure the SIMD path correctly detects a hit in indices 2 or 3 of the 4-wide batch.
    // Spheres 0-3 far away, sphere 4 (scalar tail) also far. Place hit at sphere 2.
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 100, 0, 0 }, .radius = 2.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 200, 0, 0 }, .radius = 2.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 0, 0, 0 }, .radius = 5.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true }, // HIT
        .{ .center = .{ 300, 0, 0 }, .radius = 2.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
        .{ .center = .{ 400, 0, 0 }, .radius = 2.0, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };

    // Point (1,0,0) is inside sphere 2 (corrected radius = 5.0 - 1.6 = 3.4, dist = 1.0).
    try std.testing.expect(isInsidePocket(
        .{ 1.0, 0.0, 0.0 },
        &spheres,
        &[_]u32{ 0, 1, 2, 3, 4 },
        -1.6,
    ));
}

fn volumeTestSphere(c: [3]f64, r: f64) types.AlphaSphere {
    // `radius` is stored before the 1.6 A correction.
    return .{ .center = c, .radius = r - volume_correction, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = false };
}

/// Relative tolerance of the exact volume: `unionOfBallsOf` perturbs each
/// weight (squared radius) by at most a relative 2^-27, so a ball's volume
/// moves by at most 1.5 * 2^-27 (1.1e-8).
const volume_rel_tol = 1.5 * 0x1p-27;

fn ballVolume(r: f64) f64 {
    return 4.0 / 3.0 * std.math.pi * r * r * r;
}

test "calcVolumeExact: nearly flat tetrahedra (huge.pdb pocket)" {
    // Fifteen alpha spheres of a huge.pdb pocket whose centres include
    // nearly coplanar Voronoi vertices. ztopo before its certified
    // orthospheres put flat tetrahedra into the dual complex and reported
    // 184.389 A^3 (0.86% low). Reference: grid quadrature, h = 0.01 A.
    const spheres = [_]types.AlphaSphere{
        volumeTestSphere(.{ -78.93873583973719, -5.472896567137511, 5.785562938847011 }, 1.9467287582994572),
        volumeTestSphere(.{ -78.97116797942338, -5.516911392119571, 5.672343425713322 }, 2.0371339306368412),
        volumeTestSphere(.{ -79.43020675732976, -4.74643807984747, 4.797839385888192 }, 2.6138960721595565),
        volumeTestSphere(.{ -79.4291830140163, -4.75404045971654, 4.793246139261826 }, 2.617043804131455),
        volumeTestSphere(.{ -79.41659799867313, -4.797096177839374, 4.847833237686862 }, 2.5844348588083137),
        volumeTestSphere(.{ -79.42473853269895, -4.774197357751778, 4.819343996313224 }, 2.6025249844609015),
        volumeTestSphere(.{ -79.12316041809918, -5.8315643300984705, 5.78354147383076 }, 1.9403260300374252),
        volumeTestSphere(.{ -79.89980126058686, -4.529316592578626, 3.8249664058791093 }, 3.011751952269026),
        volumeTestSphere(.{ -79.4235656714264, -4.797379923509496, 4.843023476320546 }, 2.587009827779997),
        volumeTestSphere(.{ -79.45854236984746, -4.927360328541946, 4.908949091525336 }, 2.5123679419376663),
        volumeTestSphere(.{ -79.22510027314073, -5.804582800373888, 5.691360200824395 }, 1.9722899622163999),
        volumeTestSphere(.{ -79.79227773120822, -5.512998043260147, 4.92263927115941 }, 2.27266006400434),
        volumeTestSphere(.{ -79.86368977956376, -5.937150802077377, 5.109485854045207 }, 2.0848481950669178),
        volumeTestSphere(.{ -80.42374842348192, -6.924339390622948, 4.5864146594831965 }, 1.9294815639093872),
        volumeTestSphere(.{ -81.0360452793012, -6.686716947522887, 2.895173193635079 }, 2.711312690176873),
    };
    var idx: [spheres.len]u32 = undefined;
    for (&idx, 0..) |*i, k| i.* = @intCast(k);
    const v = (try calcVolumeExact(std.testing.allocator, &spheres, &idx)).?;
    try std.testing.expectApproxEqRel(185.99551, v, 1e-6);
}

test "calcVolumeExact: one ball" {
    const spheres = [_]types.AlphaSphere{volumeTestSphere(.{ 1, 2, 3 }, 2.0)};
    const v = (try calcVolumeExact(std.testing.allocator, &spheres, &.{0})).?;
    try std.testing.expectApproxEqRel(ballVolume(2.0), v, volume_rel_tol);
}

test "calcVolumeExact: two overlapping balls" {
    // Equal radii r at distance d: 2 V(r) - lens, lens = pi (4r + d)(2r - d)^2 / 12.
    const r: f64 = 2.0;
    const d: f64 = 1.5;
    const spheres = [_]types.AlphaSphere{ volumeTestSphere(.{ 0, 0, 0 }, r), volumeTestSphere(.{ d, 0, 0 }, r) };
    const v = (try calcVolumeExact(std.testing.allocator, &spheres, &.{ 0, 1 })).?;
    const lens = std.math.pi * (4.0 * r + d) * (2.0 * r - d) * (2.0 * r - d) / 12.0;
    try std.testing.expectApproxEqRel(2.0 * ballVolume(r) - lens, v, volume_rel_tol);

    // Unequal radii: V1 + V2 - lens with the general lens formula.
    const r1: f64 = 2.0;
    const r2: f64 = 1.4;
    const d2: f64 = 2.3;
    const s2 = [_]types.AlphaSphere{ volumeTestSphere(.{ 0, 0, 0 }, r1), volumeTestSphere(.{ 0, d2, 0 }, r2) };
    const v2 = (try calcVolumeExact(std.testing.allocator, &s2, &.{ 0, 1 })).?;
    const lens2 = std.math.pi * (r1 + r2 - d2) * (r1 + r2 - d2) *
        (d2 * d2 + 2.0 * d2 * r2 - 3.0 * r2 * r2 + 2.0 * d2 * r1 + 6.0 * r1 * r2 - 3.0 * r1 * r1) / (12.0 * d2);
    try std.testing.expectApproxEqRel(ballVolume(r1) + ballVolume(r2) - lens2, v2, volume_rel_tol);
}

test "calcVolumeExact: disjoint balls, one nested, duplicates, cospherical centres" {
    const allocator = std.testing.allocator;
    // Disjoint, in general position.
    const disjoint = [_]types.AlphaSphere{
        volumeTestSphere(.{ 0, 0, 0 }, 1.8),
        volumeTestSphere(.{ 10, 1, 0 }, 2.1),
        volumeTestSphere(.{ 3, 12, 1 }, 2.4),
        volumeTestSphere(.{ -4, 5, 9 }, 3.0),
        volumeTestSphere(.{ 6, -7, -5 }, 1.9),
    };
    const v = (try calcVolumeExact(allocator, &disjoint, &.{ 0, 1, 2, 3, 4 })).?;
    var expected: f64 = 0.0;
    for (disjoint) |sp| expected += ballVolume(sp.radius + volume_correction);
    try std.testing.expectApproxEqRel(expected, v, volume_rel_tol);

    // A ball inside another adds nothing; so does an exact duplicate.
    const nested = [_]types.AlphaSphere{
        volumeTestSphere(.{ 0, 0, 0 }, 3.0),
        volumeTestSphere(.{ 0.5, 0.2, 0 }, 1.0),
        volumeTestSphere(.{ 0, 0, 0 }, 3.0),
        volumeTestSphere(.{ 20, 0, 0 }, 2.0),
    };
    const vn = (try calcVolumeExact(allocator, &nested, &.{ 0, 1, 2, 3 })).?;
    try std.testing.expectApproxEqRel(ballVolume(3.0) + ballVolume(2.0), vn, volume_rel_tol);

    // Eight disjoint equal balls at the corners of a cube: all centres
    // cospherical (the triangulation is not unique).
    var cube: [8]types.AlphaSphere = undefined;
    for (&cube, 0..) |*sp, i| sp.* = volumeTestSphere(.{
        @floatFromInt(10 * (i & 1)),
        @floatFromInt(10 * ((i >> 1) & 1)),
        @floatFromInt(10 * ((i >> 2) & 1)),
    }, 2.0);
    const vc = (try calcVolumeExact(allocator, &cube, &.{ 0, 1, 2, 3, 4, 5, 6, 7 })).?;
    try std.testing.expectApproxEqRel(8.0 * ballVolume(2.0), vc, volume_rel_tol);

    // Coplanar centres (a lower-dimensional triangulation), disjoint.
    const flat = [_]types.AlphaSphere{
        volumeTestSphere(.{ 0, 0, 0 }, 2.0),
        volumeTestSphere(.{ 10, 0, 0 }, 2.0),
        volumeTestSphere(.{ 0, 10, 0 }, 2.0),
        volumeTestSphere(.{ 7, 9, 0 }, 2.0),
    };
    const vf = (try calcVolumeExact(allocator, &flat, &.{ 0, 1, 2, 3 })).?;
    try std.testing.expectApproxEqRel(4.0 * ballVolume(2.0), vf, volume_rel_tol);
}

test "calcVolumeExact agrees with the Monte Carlo estimate" {
    var prng = std.Random.DefaultPrng.init(3);
    const rng = prng.random();
    var spheres: [40]types.AlphaSphere = undefined;
    for (&spheres) |*sp| sp.* = .{
        .center = .{ rng.float(f64) * 8.0, rng.float(f64) * 8.0, rng.float(f64) * 8.0 },
        .radius = 3.4 + rng.float(f64) * 1.5,
        .neighbor_atoms = .{ 0, 0, 0, 0 },
        .is_apolar = false,
    };
    var indices: [40]u32 = undefined;
    for (&indices, 0..) |*x, i| x.* = @intCast(i);
    const exact = (try calcVolumeExact(std.testing.allocator, &spheres, &indices)).?;
    const mc = calcVolumeMC(&spheres, &indices, 3000);
    try std.testing.expectApproxEqRel(exact, mc, 0.02);
}

test "calcVolume: explicit method and fallback flag" {
    const spheres = [_]types.AlphaSphere{volumeTestSphere(.{ 0, 0, 0 }, 2.0)};
    const exact = try calcVolume(std.testing.allocator, &spheres, &.{0}, .{});
    try std.testing.expectEqual(types.VolumeMethod.exact, exact.method);
    const mc = try calcVolume(std.testing.allocator, &spheres, &.{0}, .{ .volume_method = .monte_carlo });
    try std.testing.expectEqual(types.VolumeMethod.monte_carlo, mc.method);

    // ztopo rejects a non-finite centre: the Monte Carlo estimate is used
    // and flagged.
    const bad = [_]types.AlphaSphere{ volumeTestSphere(.{ 0, 0, 0 }, 2.0), volumeTestSphere(.{ std.math.inf(f64), 0, 0 }, 2.0) };
    try std.testing.expect((try calcVolumeExact(std.testing.allocator, &bad, &.{ 0, 1 })) == null);
    const fb = try calcVolume(std.testing.allocator, &bad, &.{ 0, 1 }, .{ .mc_iterations = 10 });
    try std.testing.expectEqual(types.VolumeMethod.monte_carlo, fb.method);

    // So is a finite centre beyond the range of ztopo's exact predicates.
    const far = [_]types.AlphaSphere{ volumeTestSphere(.{ 0, 0, 0 }, 2.0), volumeTestSphere(.{ 1e200, 0, 0 }, 2.0) };
    try std.testing.expect((try calcVolumeExact(std.testing.allocator, &far, &.{ 0, 1 })) == null);
    const fb_far = try calcVolume(std.testing.allocator, &far, &.{ 0, 1 }, .{ .mc_iterations = 10 });
    try std.testing.expectEqual(types.VolumeMethod.monte_carlo, fb_far.method);
}
