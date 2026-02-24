//! SASA (Solvent Accessible Surface Area) calculation — fpocket asa.c equivalent.
//!
//! Computes pocket-facing SASA for atoms neighboring alpha spheres.
//! Uses the fpocket algorithm:
//!   - Fibonacci spiral test points (100 per atom)
//!   - vrefburried filtering: only count surface facing the pocket cavity
//!   - Neighbor atom burial check with probe-expanded VdW spheres
//!   - Two probe sizes: 1.4 Å and 2.2 Å
//!
//! The algorithm closely follows fpocket's `set_ASA()` in asa.c.

const std = @import("std");
const types = @import("types.zig");

// ===== Constants (matching fpocket asa.h) =====

/// Number of test points on each atom's sphere surface.
const M_NSPIRAL: usize = 100;

/// Padding distance for surrounding-atom selection (Å).
const M_PADDING: f64 = 1.0;

// ===== Public Types =====

/// Result of SASA calculation for a single probe radius.
pub const SasaResult = struct {
    /// Polar van der Waals SASA (atoms where is_polar == true).
    surf_pol: f64,
    /// Apolar van der Waals SASA (atoms where is_polar == false).
    surf_apol: f64,
    /// Total SASA (surf_pol + surf_apol).
    surf_total: f64,
};

// ===== Test Point Generation =====

/// Generate M_NSPIRAL evenly-distributed points on the unit sphere
/// using a Fibonacci (golden section) spiral.
/// Computed at comptime for zero runtime cost.
fn getPointsOnSphere() [M_NSPIRAL][3]f64 {
    @setEvalBranchQuota(10_000);
    var pts: [M_NSPIRAL][3]f64 = undefined;
    const inc = std.math.pi * (3.0 - @sqrt(5.0));
    const off = 2.0 / @as(f64, @floatFromInt(M_NSPIRAL));

    for (0..M_NSPIRAL) |k| {
        const kf: f64 = @floatFromInt(k);
        const y = kf * off - 1.0 + (off / 2.0);
        const r = @sqrt(@max(0.0, 1.0 - y * y));
        const phi = kf * inc;
        pts[k] = .{ @cos(phi) * r, y, @sin(phi) * r };
    }
    return pts;
}

// ===== Public API =====

/// Compute pocket-facing SASA for a pocket.
///
/// This implements fpocket's `set_ASA()` algorithm:
///   1. Collect unique atoms (Delaunay neighbors of pocket alpha spheres).
///   2. Collect surrounding atoms (all heavy atoms within sphere.radius + 1.0 Å
///      of any pocket alpha sphere center).
///   3. For each unique atom, generate 100 test points on the probe-expanded sphere.
///   4. vrefburried filter: only consider test points that fall inside an alpha
///      sphere where the current atom is a Delaunay neighbor (pocket-facing surface).
///   5. Burial check: discard test points inside another atom's probe-expanded sphere.
///   6. Accumulate area by polarity (polar vs apolar).
///
/// `probe_radius`: 1.4 Å for vdw14, 2.2 Å for vdw22.
pub fn calcPocketSasa(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    atoms: types.AtomData,
    probe_radius: f64,
) !SasaResult {
    if (indices.len == 0) return .{ .surf_pol = 0.0, .surf_apol = 0.0, .surf_total = 0.0 };

    // Validate indices in debug/safe builds.
    if (std.debug.runtime_safety) {
        for (indices) |idx| {
            std.debug.assert(idx < spheres.len);
        }
    }

    const pts = comptime getPointsOnSphere();

    // Step 1: Collect unique atoms (Delaunay neighbors of pocket spheres).
    // fpocket: get_unique_atoms_DEPRECATED()
    var unique_set = std.AutoHashMap(u32, void).init(allocator);
    defer unique_set.deinit();

    for (indices) |idx| {
        for (spheres[idx].neighbor_atoms) |atom_idx| {
            std.debug.assert(atom_idx < atoms.atomCount());
            try unique_set.put(atom_idx, {});
        }
    }

    // Convert to sorted slice for deterministic iteration.
    const unique_atoms = try allocator.alloc(u32, unique_set.count());
    defer allocator.free(unique_atoms);
    {
        var iter = unique_set.keyIterator();
        var i: usize = 0;
        while (iter.next()) |key| {
            unique_atoms[i] = key.*;
            i += 1;
        }
    }
    std.mem.sort(u32, unique_atoms, {}, std.sort.asc(u32));

    // Step 2: Collect surrounding atoms (within sphere.radius + M_PADDING of any sphere).
    // fpocket: get_surrounding_atoms_idx()
    const sa_list = try collectSurroundingAtoms(allocator, spheres, indices, atoms);
    defer allocator.free(sa_list);

    // Step 3: SASA loop over unique atoms.
    var surf_pol: f64 = 0.0;
    var surf_apol: f64 = 0.0;

    for (unique_atoms) |atom_idx| {
        const ax = atoms.x[atom_idx];
        const ay = atoms.y[atom_idx];
        const az = atoms.z[atom_idx];
        const expanded_r = atoms.vdw_radius[atom_idx] + probe_radius;

        var nnexposed: u32 = 0;

        for (pts) |pt| {
            const tx = ax + pt[0] * expanded_r;
            const ty = ay + pt[1] * expanded_r;
            const tz = az + pt[2] * expanded_r;

            // vrefburried check (fpocket asa.c:305-312):
            // Start assuming point is NOT in pocket (vrefburried = true).
            // If it falls inside any alpha sphere where atom_idx is a Delaunay
            // neighbor, mark it as pocket-facing (vrefburried = false).
            var vrefburried: bool = true;
            for (indices) |sphere_idx| {
                const s = &spheres[sphere_idx];
                // Check if atom_idx is a neighbor of this sphere.
                var is_neighbor = false;
                for (s.neighbor_atoms) |n| {
                    if (n == atom_idx) {
                        is_neighbor = true;
                        break;
                    }
                }
                if (is_neighbor) {
                    const dx = tx - s.center[0];
                    const dy = ty - s.center[1];
                    const dz = tz - s.center[2];
                    const dsq = dx * dx + dy * dy + dz * dz;
                    if (dsq <= s.radius * s.radius) {
                        vrefburried = false;
                        break;
                    }
                }
            }

            // Skip points not facing the pocket cavity.
            if (vrefburried) continue;

            // Burial check (fpocket asa.c:314-327):
            // Test point must not be inside any surrounding atom's expanded sphere.
            var burried = false;
            for (sa_list) |sa_idx| {
                if (sa_idx == atom_idx) continue;
                const sa_expanded = atoms.vdw_radius[sa_idx] + probe_radius;
                const dx = tx - atoms.x[sa_idx];
                const dy = ty - atoms.y[sa_idx];
                const dz = tz - atoms.z[sa_idx];
                const dsq = dx * dx + dy * dy + dz * dz;
                if (dsq < sa_expanded * sa_expanded) {
                    burried = true;
                    break;
                }
            }

            if (!burried) nnexposed += 1;
        }

        // Area contribution: (4π r² / N_points) × exposed_count
        const area = (4.0 * std.math.pi * expanded_r * expanded_r /
            @as(f64, @floatFromInt(M_NSPIRAL))) * @as(f64, @floatFromInt(nnexposed));

        if (atoms.is_polar[atom_idx]) {
            surf_pol += area;
        } else {
            surf_apol += area;
        }
    }

    return .{
        .surf_pol = surf_pol,
        .surf_apol = surf_apol,
        .surf_total = surf_pol + surf_apol,
    };
}

// ===== Internal Helpers =====

/// Collect surrounding atoms: all heavy atoms within (sphere.radius + M_PADDING)
/// of any pocket alpha sphere center. Matches fpocket's get_surrounding_atoms_idx().
fn collectSurroundingAtoms(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    atoms: types.AtomData,
) ![]u32 {
    var surrounding = std.AutoHashMap(u32, void).init(allocator);
    defer surrounding.deinit();

    for (0..atoms.atomCount()) |ai| {
        // Skip hydrogen atoms (element 1).
        if (atoms.element[ai] == 1) continue;

        const ax = atoms.x[ai];
        const ay = atoms.y[ai];
        const az = atoms.z[ai];

        for (indices) |idx| {
            const s = &spheres[idx];
            const dx = ax - s.center[0];
            const dy = ay - s.center[1];
            const dz = az - s.center[2];
            const dsq = dx * dx + dy * dy + dz * dz;
            const threshold = s.radius + M_PADDING;
            if (dsq < threshold * threshold) {
                try surrounding.put(@intCast(ai), {});
                break; // atom already added, move to next
            }
        }
    }

    const result = try allocator.alloc(u32, surrounding.count());
    var iter = surrounding.keyIterator();
    var i: usize = 0;
    while (iter.next()) |key| {
        result[i] = key.*;
        i += 1;
    }
    // Sort for deterministic iteration order (matches unique_atoms sorting).
    std.mem.sort(u32, result, {}, std.sort.asc(u32));
    return result;
}

// ===== Tests =====

test "getPointsOnSphere: 100 points on unit sphere" {
    const pts = comptime getPointsOnSphere();

    // All points should have magnitude ≈ 1.0 (on unit sphere).
    for (pts) |p| {
        const mag = @sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        try std.testing.expectApproxEqAbs(@as(f64, 1.0), mag, 1e-12);
    }
}

test "calcPocketSasa: empty pocket returns zeros" {
    const allocator = std.testing.allocator;

    const atoms = makeSasaTestAtoms(allocator, 1) catch unreachable;
    defer @constCast(&atoms).deinit();

    const result = try calcPocketSasa(allocator, &.{}, &.{}, atoms, 1.4);
    try std.testing.expectEqual(@as(f64, 0.0), result.surf_pol);
    try std.testing.expectEqual(@as(f64, 0.0), result.surf_apol);
    try std.testing.expectEqual(@as(f64, 0.0), result.surf_total);
}

test "calcPocketSasa: single atom with large sphere has nonzero SASA" {
    const allocator = std.testing.allocator;

    // Single atom at origin, VDW radius 1.7.
    var atoms_mut = try makeSasaTestAtoms(allocator, 1);
    defer atoms_mut.deinit();
    atoms_mut.x[0] = 0.0;
    atoms_mut.y[0] = 0.0;
    atoms_mut.z[0] = 0.0;
    atoms_mut.vdw_radius[0] = 1.7;
    atoms_mut.element[0] = 6; // Carbon = apolar
    atoms_mut.is_polar[0] = false;

    // Alpha sphere centered at (3, 0, 0) with radius 5.0 — encompasses the atom's surface.
    // Atom 0 is a Delaunay neighbor.
    const spheres = [_]types.AlphaSphere{.{
        .center = .{ 3.0, 0.0, 0.0 },
        .radius = 5.0,
        .neighbor_atoms = .{ 0, 0, 0, 0 },
        .is_apolar = true,
    }};
    const indices = [_]u32{0};

    const result = try calcPocketSasa(allocator, &spheres, &indices, atoms_mut, 1.4);

    // With a large sphere covering the atom, many test points should be exposed.
    try std.testing.expect(result.surf_apol > 0.0);
    try std.testing.expect(result.surf_pol == 0.0); // Carbon is apolar.
    try std.testing.expect(result.surf_total == result.surf_apol);
}

test "calcPocketSasa: vrefburried filters points outside alpha spheres" {
    const allocator = std.testing.allocator;

    // Atom at origin with a small alpha sphere far away — most test points
    // won't fall inside the alpha sphere, so SASA should be much less than
    // the full theoretical area.
    var atoms_mut = try makeSasaTestAtoms(allocator, 1);
    defer atoms_mut.deinit();
    atoms_mut.x[0] = 0.0;
    atoms_mut.y[0] = 0.0;
    atoms_mut.z[0] = 0.0;
    atoms_mut.vdw_radius[0] = 1.7;
    atoms_mut.element[0] = 6;
    atoms_mut.is_polar[0] = false;

    // Small sphere far from atom — very few test points will be inside it.
    const spheres = [_]types.AlphaSphere{.{
        .center = .{ 10.0, 0.0, 0.0 },
        .radius = 3.5,
        .neighbor_atoms = .{ 0, 0, 0, 0 },
        .is_apolar = true,
    }};
    const indices = [_]u32{0};

    const result = try calcPocketSasa(allocator, &spheres, &indices, atoms_mut, 1.4);

    // Full sphere area = 4π(1.7+1.4)² ≈ 120.8 Å². With vrefburried,
    // only a small fraction of points should be exposed.
    const full_area = 4.0 * std.math.pi * 3.1 * 3.1;
    try std.testing.expect(result.surf_total < full_area * 0.5);
}

test "calcPocketSasa: polar atom accumulates surf_pol only" {
    const allocator = std.testing.allocator;

    // Single polar atom (Nitrogen, element=7) at origin.
    var atoms_mut = try makeSasaTestAtoms(allocator, 1);
    defer atoms_mut.deinit();
    atoms_mut.element[0] = 7; // Nitrogen
    atoms_mut.is_polar[0] = true;

    // Large alpha sphere encompassing the atom surface.
    const spheres = [_]types.AlphaSphere{.{
        .center = .{ 3.0, 0.0, 0.0 },
        .radius = 5.0,
        .neighbor_atoms = .{ 0, 0, 0, 0 },
        .is_apolar = false,
    }};
    const indices = [_]u32{0};

    const result = try calcPocketSasa(allocator, &spheres, &indices, atoms_mut, 1.4);

    try std.testing.expect(result.surf_pol > 0.0);
    try std.testing.expect(result.surf_apol == 0.0);
    try std.testing.expect(result.surf_total == result.surf_pol);
}

test "calcPocketSasa: burial check reduces SASA for nearby atoms" {
    const allocator = std.testing.allocator;

    // Two atoms close together: atom 0 at origin, atom 1 at (2.0, 0, 0).
    // Both have VDW radius 1.7. Their probe-expanded spheres overlap,
    // so each should bury some of the other's test points.
    var atoms_mut = try makeSasaTestAtoms(allocator, 2);
    defer atoms_mut.deinit();
    atoms_mut.x[0] = 0.0;
    atoms_mut.y[0] = 0.0;
    atoms_mut.z[0] = 0.0;
    atoms_mut.x[1] = 2.0;
    atoms_mut.y[1] = 0.0;
    atoms_mut.z[1] = 0.0;

    // Large alpha sphere that encompasses both atoms.
    // Both atoms are Delaunay neighbors.
    const spheres = [_]types.AlphaSphere{.{
        .center = .{ 1.0, 0.0, 0.0 },
        .radius = 8.0,
        .neighbor_atoms = .{ 0, 1, 0, 1 },
        .is_apolar = true,
    }};
    const indices = [_]u32{0};

    const result_pair = try calcPocketSasa(allocator, &spheres, &indices, atoms_mut, 1.4);

    // Now compute SASA for a single isolated atom with its own sphere.
    var atoms_single = try makeSasaTestAtoms(allocator, 1);
    defer atoms_single.deinit();
    const spheres_single = [_]types.AlphaSphere{.{
        .center = .{ 1.0, 0.0, 0.0 },
        .radius = 8.0,
        .neighbor_atoms = .{ 0, 0, 0, 0 },
        .is_apolar = true,
    }};
    const result_single = try calcPocketSasa(allocator, &spheres_single, &indices, atoms_single, 1.4);

    // The pair SASA should be less than 2x the single-atom SASA due to burial.
    try std.testing.expect(result_pair.surf_total < 2.0 * result_single.surf_total);
    // But still positive (some surface is exposed).
    try std.testing.expect(result_pair.surf_total > 0.0);
}

/// Helper: create minimal AtomData with n atoms for SASA tests.
fn makeSasaTestAtoms(allocator: std.mem.Allocator, n: usize) !types.AtomData {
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
        data.vdw_radius[i] = 1.7;
        data.bfactor[i] = 0.0;
        data.atom_name[i] = types.FixedString4.fromSlice("CA");
        data.residue_name[i] = types.FixedString5.fromSlice("ALA");
        data.chain_id[i] = types.FixedString4.fromSlice("A");
        data.residue_num[i] = @intCast(i);
        data.element[i] = 6;
        data.is_polar[i] = false;
    }
    return data;
}
