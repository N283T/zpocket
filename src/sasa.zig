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
