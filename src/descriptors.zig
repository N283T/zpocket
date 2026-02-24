//! Pocket descriptor calculation — dpocket equivalent.
//!
//! Computes geometric and chemical descriptors for a detected pocket,
//! following the descriptor set from fpocket's descriptors.c.

const std = @import("std");
const types = @import("types.zig");
const amino_acid = @import("amino_acid.zig");
const sasa = @import("sasa.zig");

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

/// Compute bounding box that encompasses all sphere centers ± their radii.
fn computeBoundingBox(spheres: []const types.AlphaSphere, indices: []const u32) BoundingBox {
    var bb = BoundingBox{
        .min = .{ std.math.inf(f64), std.math.inf(f64), std.math.inf(f64) },
        .max = .{ -std.math.inf(f64), -std.math.inf(f64), -std.math.inf(f64) },
    };
    for (indices) |idx| {
        const s = &spheres[idx];
        for (0..3) |d| {
            bb.min[d] = @min(bb.min[d], s.center[d] - s.radius);
            bb.max[d] = @max(bb.max[d], s.center[d] + s.radius);
        }
    }
    return bb;
}

/// Return true if point p is inside any sphere in the pocket.
fn isInsidePocket(
    p: [3]f64,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
) bool {
    for (indices) |idx| {
        const s = &spheres[idx];
        var dist2: f64 = 0;
        for (0..3) |d| {
            const diff = p[d] - s.center[d];
            dist2 += diff * diff;
        }
        if (dist2 <= s.radius * s.radius) return true;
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
fn calcPairwiseStats(spheres: []const types.AlphaSphere, indices: []const u32) PairwiseStats {
    const n = indices.len;
    if (n < 2) return .{ .density = 0.0, .max_dist = 0.0 };

    var sum: f64 = 0.0;
    var max_d: f64 = 0.0;

    for (0..n) |i| {
        const ci = spheres[indices[i]].center;
        for (i + 1..n) |j| {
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
fn calcMeanLocalHydDensity(spheres: []const types.AlphaSphere, indices: []const u32) f64 {
    const n = indices.len;
    var total_neighbors: f64 = 0.0;
    var n_apolar: f64 = 0.0;

    for (0..n) |i| {
        const si = spheres[indices[i]];
        if (!si.is_apolar) continue;

        var neighbors: u32 = 0;
        for (0..n) |j| {
            if (i == j) continue;
            const sj = spheres[indices[j]];
            if (!sj.is_apolar) continue;

            const dx = si.center[0] - sj.center[0];
            const dy = si.center[1] - sj.center[1];
            const dz = si.center[2] - sj.center[2];
            const d = @sqrt(dx * dx + dy * dy + dz * dz);
            if (d <= si.radius + sj.radius) {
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

/// Estimate pocket volume via Monte Carlo sampling.
/// Uses a fixed PRNG seed for reproducibility.
fn calcVolumeMC(
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    mc_iterations: u32,
) f64 {
    if (indices.len == 0) return 0.0;

    const bb = computeBoundingBox(spheres, indices);
    const bb_vol = bb.volume();
    if (bb_vol <= 0.0) return 0.0;

    // 300 samples per iteration gives ~5% relative error for typical pocket volumes.
    const samples_per_iteration: u64 = 300;
    const n_samples: u64 = @as(u64, mc_iterations) * samples_per_iteration;

    var prng = std.Random.DefaultPrng.init(42);
    const rng = prng.random();

    var inside: u64 = 0;
    for (0..n_samples) |_| {
        const p = [3]f64{
            bb.min[0] + rng.float(f64) * (bb.max[0] - bb.min[0]),
            bb.min[1] + rng.float(f64) * (bb.max[1] - bb.min[1]),
            bb.min[2] + rng.float(f64) * (bb.max[2] - bb.min[2]),
        };
        if (isInsidePocket(p, spheres, indices)) inside += 1;
    }

    return (@as(f64, @floatFromInt(inside)) / @as(f64, @floatFromInt(n_samples))) * bb_vol;
}

/// A unique residue key: (chain_id char, residue_num).
/// Uses chain_id[0] for compactness — sufficient for single-character PDB chains.
/// NOTE: multi-character mmCIF auth_asym_id values (e.g. "AA", "AB") will
/// collide to the same byte; this is acceptable for the current PDB-centric scope.
const ResidueKey = struct {
    chain_id_byte: u8,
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
    var result = std.ArrayListUnmanaged(ResidueEntry){};
    errdefer result.deinit(allocator);

    // Track seen (chain_id_byte, residue_num) pairs to avoid duplicates.
    var seen = std.AutoHashMap(ResidueKey, void).init(allocator);
    defer seen.deinit();

    for (indices) |sphere_idx| {
        const s = &spheres[sphere_idx];
        for (s.neighbor_atoms) |atom_idx| {
            if (atom_idx >= atoms.atomCount()) continue;

            const chain = atoms.chain_id[atom_idx].slice();
            const chain_byte: u8 = if (chain.len > 0) chain[0] else 0;
            const res_num = atoms.residue_num[atom_idx];

            const key = ResidueKey{ .chain_id_byte = chain_byte, .residue_num = res_num };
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

/// Compute amino acid composition: count per AA type (0-19 index).
fn calcAAComposition(residues: anytype) [20]u32 {
    var comp = [_]u32{0} ** 20;
    for (residues.items) |r| {
        if (amino_acid.getIndex(r.name)) |idx| {
            comp[idx] += 1;
        }
    }
    return comp;
}

// ===== Public API =====

/// Calculate all pocket descriptors.
///
/// Returns a Descriptors struct with all fields computed, including SASA-based
/// surface area descriptors (surf_pol_vdw22, surf_apol_vdw22, surf_vdw22).
pub fn calculate(
    allocator: std.mem.Allocator,
    pocket: types.Pocket,
    spheres: []const types.AlphaSphere,
    atoms: types.AtomData,
    params: types.PipelineParams,
) !types.Descriptors {
    const indices = pocket.sphere_indices;

    if (indices.len == 0) {
        return std.mem.zeroes(types.Descriptors);
    }

    const mean_r = calcMeanAlphaRadius(spheres, indices);
    const volume = calcVolumeMC(spheres, indices, params.mc_iterations);
    const pairwise = calcPairwiseStats(spheres, indices);
    const mlhd = calcMeanLocalHydDensity(spheres, indices);
    const contact = try calcAtomContactStats(allocator, spheres, indices, atoms);

    var residues = try collectUniqueResidues(allocator, spheres, indices, atoms);
    defer residues.deinit(allocator);

    const hydro = calcHydrophobicity(residues);
    const polarity = calcPolarity(residues);
    const charge = calcCharge(residues);
    const aa_comp = calcAAComposition(residues);

    // Proportion of apolar alpha spheres.
    const n_apol = @as(f64, @floatFromInt(pocket.n_alpha_apol));
    const n_total = @as(f64, @floatFromInt(indices.len));
    const prop_apolar = if (n_total > 0.0) n_apol / n_total else 0.0;

    // Collect unique atom indices surrounding this pocket for SASA.
    var atom_set = std.AutoHashMap(u32, void).init(allocator);
    defer atom_set.deinit();
    for (indices) |sphere_idx| {
        const s = &spheres[sphere_idx];
        for (s.neighbor_atoms) |atom_idx| {
            if (atom_idx < atoms.atomCount()) {
                try atom_set.put(atom_idx, {});
            }
        }
    }

    // Build position array for SASA calculation.
    const n_atoms = atoms.atomCount();
    const positions = try allocator.alloc([3]f64, n_atoms);
    defer allocator.free(positions);
    for (0..n_atoms) |i| {
        positions[i] = .{ atoms.x[i], atoms.y[i], atoms.z[i] };
    }

    // Convert atom set to slice.
    const sasa_atoms = try allocator.alloc(u32, atom_set.count());
    defer allocator.free(sasa_atoms);
    {
        var iter = atom_set.keyIterator();
        var idx: usize = 0;
        while (iter.next()) |key_ptr| {
            sasa_atoms[idx] = key_ptr.*;
            idx += 1;
        }
    }

    // Build a broader neighbor set for SASA: all atoms within cutoff of any pocket atom.
    // Each pocket atom's SASA test points can be occluded by any nearby protein atom,
    // not just other pocket atoms.
    const cutoff: f64 = 2.0 * (2.0 + 2.2); // 2 * (max_vdw + probe)
    const cutoff_sq = cutoff * cutoff;
    var neighbor_set = std.AutoHashMap(u32, void).init(allocator);
    defer neighbor_set.deinit();

    // First, add all pocket atoms.
    for (sasa_atoms) |ai| {
        try neighbor_set.put(ai, {});
    }

    // Then, add all protein atoms within cutoff of any pocket atom.
    for (sasa_atoms) |ai| {
        const px = positions[ai][0];
        const py = positions[ai][1];
        const pz = positions[ai][2];
        for (0..n_atoms) |j| {
            if (neighbor_set.contains(@intCast(j))) continue;
            const dx = px - positions[j][0];
            const dy = py - positions[j][1];
            const dz = pz - positions[j][2];
            if (dx * dx + dy * dy + dz * dz < cutoff_sq) {
                try neighbor_set.put(@intCast(j), {});
            }
        }
    }

    // Convert neighbor set to slice.
    const neighbor_atoms = try allocator.alloc(u32, neighbor_set.count());
    defer allocator.free(neighbor_atoms);
    {
        var niter = neighbor_set.keyIterator();
        var nidx: usize = 0;
        while (niter.next()) |key_ptr| {
            neighbor_atoms[nidx] = key_ptr.*;
            nidx += 1;
        }
    }

    const sasa_result = try sasa.calcPocketSasa(
        allocator,
        positions,
        atoms.vdw_radius,
        atoms.element,
        sasa_atoms,
        neighbor_atoms, // broader neighborhood for occlusion
        2.2, // fpocket M_PROBE_SIZE2
        100, // fpocket M_NSPIRAL
        params.apolar_electroneg_threshold,
    );

    return types.Descriptors{
        .volume = volume,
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
        .surf_pol_vdw22 = sasa_result.surf_pol,
        .surf_apol_vdw22 = sasa_result.surf_apol,
        .surf_vdw22 = sasa_result.surf_total,
        .aa_composition = aa_comp,
    };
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

test "volume MC: single sphere at origin" {
    // Expected volume ≈ (4/3)π r³ for r = 5.0 Å → ≈ 523.6 Å³
    const r: f64 = 5.0;
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 0, 0, 0 }, .radius = r, .neighbor_atoms = .{ 0, 0, 0, 0 }, .is_apolar = true },
    };
    const vol = calcVolumeMC(&spheres, &[_]u32{0}, 300);
    const expected = (4.0 / 3.0) * std.math.pi * r * r * r;
    // Allow 20 % tolerance for Monte Carlo variance.
    const tol = expected * 0.20;
    try std.testing.expect(vol >= expected - tol);
    try std.testing.expect(vol <= expected + tol);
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
    const desc = try calculate(allocator, pocket, &.{}, atoms, params);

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
    const desc = try calculate(allocator, pocket, &spheres, atoms, params);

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
        .score = 0, .drug_score = 0, .center = .{ 0, 0, 0 },
        .n_alpha_apol = 0, .n_alpha_pol = 2, .descriptors = null,
    };

    const desc = try calculate(allocator, pocket_val, &spheres, atoms, params);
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
