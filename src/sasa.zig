//! Solvent-Accessible Surface Area (SASA) calculation for pocket descriptors.
//!
//! Implements Shrake-Rupley SASA with a configurable probe radius,
//! matching fpocket's asa.c. Uses golden section spiral test points.

const std = @import("std");
const types = @import("types.zig");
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
