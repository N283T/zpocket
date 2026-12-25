//! SIMD batch distance operations for zpocket.
//!
//! Uses `zbiokit_commons.simd.boolMaskToInt` for cross-backend safe mask extraction.

const std = @import("std");
const commons_simd = @import("zbiokit_commons").simd;

/// Compute squared Euclidean distances from `point` to 4 `targets` simultaneously
/// using 4-wide f64 SIMD vectors.
pub fn distanceSquaredBatch4(point: [3]f64, targets: [4][3]f64) [4]f64 {
    const px: @Vector(4, f64) = @splat(point[0]);
    const py: @Vector(4, f64) = @splat(point[1]);
    const pz: @Vector(4, f64) = @splat(point[2]);

    const tx = @Vector(4, f64){ targets[0][0], targets[1][0], targets[2][0], targets[3][0] };
    const ty = @Vector(4, f64){ targets[0][1], targets[1][1], targets[2][1], targets[3][1] };
    const tz = @Vector(4, f64){ targets[0][2], targets[1][2], targets[2][2], targets[3][2] };

    const dx = px - tx;
    const dy = py - ty;
    const dz = pz - tz;

    return dx * dx + dy * dy + dz * dz;
}

/// Test which of 4 targets lie within `threshold_sq` of `point`.
/// Bit `i` (0..3) is set iff `dist_sq(point, targets[i]) <= threshold_sq`.
pub fn withinDistanceMask4(point: [3]f64, targets: [4][3]f64, threshold_sq: f64) u4 {
    const dist_sq: @Vector(4, f64) = distanceSquaredBatch4(point, targets);
    const thresh: @Vector(4, f64) = @splat(threshold_sq);
    return commons_simd.boolMaskToInt(4, dist_sq <= thresh);
}

test "distanceSquaredBatch4 and withinDistanceMask4" {
    const origin = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 1.0, 0.0, 0.0 },
        .{ 0.0, 2.0, 0.0 },
        .{ 0.0, 0.0, 3.0 },
        .{ 1.0, 2.0, 2.0 },
    };
    const d2 = distanceSquaredBatch4(origin, targets);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), d2[0], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 4.0), d2[1], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 9.0), d2[2], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 9.0), d2[3], 1e-12);
    try std.testing.expectEqual(@as(u4, 0b0011), withinDistanceMask4(origin, targets, 4.0));
}
