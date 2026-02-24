//! Solvent-Accessible Surface Area (SASA) calculation for pocket descriptors.
//!
//! Implements Shrake-Rupley SASA with a configurable probe radius,
//! matching fpocket's asa.c. Uses golden section spiral test points.

const std = @import("std");
const periodic_table = @import("periodic_table.zig");

/// A point on the unit sphere.
pub const SpherePoint = [3]f64;

/// Generate N evenly-distributed points on the unit sphere using the
/// golden section spiral (Fibonacci spiral).
///
/// Reference: fpocket asa.c get_points_on_sphere(), zsasa test_points.zig.
pub fn generateSpiralPoints(allocator: std.mem.Allocator, n: u32) ![]SpherePoint {
    if (n == 0) return try allocator.alloc(SpherePoint, 0);

    const points = try allocator.alloc(SpherePoint, n);
    errdefer allocator.free(points);

    const n_f = @as(f64, @floatFromInt(n));
    const golden_angle = std.math.pi * (3.0 - @sqrt(5.0));
    const dz = 2.0 / n_f;

    var z: f64 = 1.0 - dz / 2.0;
    var longitude: f64 = 0.0;

    for (points) |*p| {
        const r = @sqrt(1.0 - z * z);
        p.* = .{ @cos(longitude) * r, @sin(longitude) * r, z };
        z -= dz;
        longitude += golden_angle;
    }

    return points;
}

test "generateSpiralPoints: all points lie on the unit sphere" {
    const allocator = std.testing.allocator;
    const points = try generateSpiralPoints(allocator, 100);
    defer allocator.free(points);

    try std.testing.expectEqual(@as(usize, 100), points.len);
    for (points) |p| {
        const r = @sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        try std.testing.expectApproxEqAbs(@as(f64, 1.0), r, 1e-10);
    }
}

/// Result of SASA calculation for a pocket.
pub const SasaResult = struct {
    /// Polar SASA using the given probe radius (Angstroms squared).
    surf_pol: f64,
    /// Apolar SASA using the given probe radius (Angstroms squared).
    surf_apol: f64,
    /// Total SASA (polar + apolar).
    surf_total: f64,
};

/// Calculate SASA for a single atom using Shrake-Rupley.
///
/// For each test point, scales by (radius + probe_radius) and translates to
/// the atom center. If the point is inside any neighbor atom's
/// (radius + probe_radius) sphere, it's buried. Otherwise it's exposed.
///
/// Returns SASA in Angstroms squared.
pub fn atomSasa(
    atom_idx: usize,
    positions: []const [3]f64,
    radii: []const f64,
    test_points: []const SpherePoint,
    probe_radius: f64,
    neighbor_indices: []const u32,
) f64 {
    const cx = positions[atom_idx][0];
    const cy = positions[atom_idx][1];
    const cz = positions[atom_idx][2];
    const r_probe = radii[atom_idx] + probe_radius;

    var n_exposed: u32 = 0;

    for (test_points) |tp| {
        // Scale and translate test point.
        const tx = cx + tp[0] * r_probe;
        const ty = cy + tp[1] * r_probe;
        const tz = cz + tp[2] * r_probe;

        var buried = false;
        for (neighbor_indices) |ni| {
            if (ni == atom_idx) continue;
            const nrp = radii[ni] + probe_radius;
            const dx = tx - positions[ni][0];
            const dy = ty - positions[ni][1];
            const dz = tz - positions[ni][2];
            if (dx * dx + dy * dy + dz * dz < nrp * nrp) {
                buried = true;
                break;
            }
        }
        if (!buried) n_exposed += 1;
    }

    const total = @as(f64, @floatFromInt(test_points.len));
    return 4.0 * std.math.pi * r_probe * r_probe * @as(f64, @floatFromInt(n_exposed)) / total;
}

test "generateSpiralPoints: points are reasonably distributed" {
    const allocator = std.testing.allocator;
    const points = try generateSpiralPoints(allocator, 100);
    defer allocator.free(points);

    // Check that points span a reasonable range in z (not all clustered at poles).
    var min_z: f64 = 1.0;
    var max_z: f64 = -1.0;
    for (points) |p| {
        min_z = @min(min_z, p[2]);
        max_z = @max(max_z, p[2]);
    }
    try std.testing.expect(min_z < -0.9);
    try std.testing.expect(max_z > 0.9);
}

/// Compute SASA for the given subset of atoms, classifying into polar/apolar.
///
/// `atom_indices` are the atoms surrounding the pocket (heavy atoms only).
/// Each atom's SASA is computed and classified by electronegativity:
///   - polar:  electroneg >= electroneg_threshold (default 2.8)
///   - apolar: electroneg < electroneg_threshold
///
/// This matches fpocket's set_ASA() second pass (VDW + probe_radius).
pub fn calcPocketSasa(
    allocator: std.mem.Allocator,
    positions: []const [3]f64,
    radii: []const f64,
    elements: []const u8,
    atom_indices: []const u32,
    neighbor_indices: []const u32,
    probe_radius: f64,
    n_test_points: u32,
    electroneg_threshold: f64,
) !SasaResult {
    const test_points = try generateSpiralPoints(allocator, n_test_points);
    defer allocator.free(test_points);

    var surf_pol: f64 = 0.0;
    var surf_apol: f64 = 0.0;

    for (atom_indices) |ai| {
        const area = atomSasa(ai, positions, radii, test_points, probe_radius, neighbor_indices);
        const en = periodic_table.electronegativity(elements[ai]);
        if (en >= electroneg_threshold) {
            surf_pol += area;
        } else {
            surf_apol += area;
        }
    }

    return SasaResult{
        .surf_pol = surf_pol,
        .surf_apol = surf_apol,
        .surf_total = surf_pol + surf_apol,
    };
}

test "overlapping atoms: burial reduces SASA" {
    const allocator = std.testing.allocator;

    // Two identical C atoms (radius 1.7) separated by 3.0 Å.
    // Their solvent-accessible spheres (r + probe = 1.7 + 2.2 = 3.9 Å) overlap
    // significantly, so each atom's SASA must be less than the full sphere.
    const positions = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 3.0, 0.0, 0.0 },
    };
    const radii = [_]f64{ 1.7, 1.7 };
    const neighbors = [_]u32{ 0, 1 };

    const points = try generateSpiralPoints(allocator, 300);
    defer allocator.free(points);

    const full_sphere = 4.0 * std.math.pi * 3.9 * 3.9; // ~191 Å²

    // Atom 0 with neighbor atom 1 — should be partially buried.
    const area0 = atomSasa(0, &positions, &radii, points, 2.2, &neighbors);
    // Atom 0 alone — fully exposed.
    const area0_isolated = atomSasa(0, &positions, &radii, points, 2.2, &.{});

    try std.testing.expectApproxEqAbs(full_sphere, area0_isolated, 2.0);
    // Burial must reduce SASA by at least 10%.
    try std.testing.expect(area0 < area0_isolated * 0.9);
    try std.testing.expect(area0 > 0.0); // not fully buried
}

test "calcPocketSasa: overlapping atoms reduce total SASA" {
    const allocator = std.testing.allocator;

    // Two C atoms close together — their total SASA should be less than
    // the sum of two isolated spheres.
    const positions = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 3.0, 0.0, 0.0 },
    };
    const radii = [_]f64{ 1.7, 1.7 };
    const elements = [_]u8{ 6, 6 }; // both C (apolar)
    const atom_indices = [_]u32{ 0, 1 };

    const result = try calcPocketSasa(
        allocator,
        &positions,
        &radii,
        &elements,
        &atom_indices,
        &atom_indices,
        2.2,
        300,
        2.8,
    );

    const full_sphere = 4.0 * std.math.pi * 3.9 * 3.9;
    const two_isolated = full_sphere * 2.0;

    // Total should be strictly less than two isolated spheres.
    try std.testing.expect(result.surf_total < two_isolated * 0.9);
    try std.testing.expect(result.surf_total > 0.0);
    // Both are apolar (C), so polar should be zero.
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), result.surf_pol, 1e-10);
}

test "single isolated atom: SASA equals full sphere surface area" {
    const allocator = std.testing.allocator;

    // One atom at origin with radius 1.5, probe 2.2 -> effective radius = 3.7
    // Expected SASA = 4 * pi * 3.7^2 = 172.03
    const positions = [_][3]f64{.{ 0.0, 0.0, 0.0 }};
    const radii = [_]f64{1.5};

    const points = try generateSpiralPoints(allocator, 100);
    defer allocator.free(points);

    const area = atomSasa(0, &positions, &radii, points, 2.2, &.{});
    const expected = 4.0 * std.math.pi * 3.7 * 3.7;
    // With only 100 test points, tolerance is loose.
    try std.testing.expectApproxEqAbs(expected, area, 1.0);
}

test "calcPocketSasa: two atoms, one polar (O) one apolar (C)" {
    const allocator = std.testing.allocator;

    // Two well-separated atoms -> no mutual occlusion -> full SASA for each.
    const positions = [_][3]f64{
        .{ 0.0, 0.0, 0.0 }, // atom 0: C (apolar)
        .{ 50.0, 0.0, 0.0 }, // atom 1: O (polar)
    };
    const radii = [_]f64{ 1.7, 1.52 };
    const elements = [_]u8{ 6, 8 }; // C=6, O=8
    const atom_indices = [_]u32{ 0, 1 };

    const result = try calcPocketSasa(
        allocator,
        &positions,
        &radii,
        &elements,
        &atom_indices,
        &atom_indices, // neighbors = same set (isolated test)
        2.2,
        100,
        2.8,
    );

    // Each atom is isolated -> full sphere SASA.
    // C: 4 * pi * (1.7+2.2)^2 ~ 190.85
    // O: 4 * pi * (1.52+2.2)^2 ~ 174.37
    try std.testing.expect(result.surf_apol > 180.0); // C contribution
    try std.testing.expect(result.surf_pol > 165.0); // O contribution
    try std.testing.expect(result.surf_total > result.surf_pol);
    try std.testing.expect(result.surf_total > result.surf_apol);
}
