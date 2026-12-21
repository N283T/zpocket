//! SIMD batch distance operations for zpocket.
//!
//! Batch distance functions that operate on 4 points at once with SIMD
//! vectors.
//! Unlike geometry.zig (which uses Vec3 = @Vector(4, f64) for single-point
//! geometry), this module batches operations *across* multiple points.

const std = @import("std");
const builtin = @import("builtin");

/// Cross-backend safe `@Vector(N, bool)` -> `uN` bitmask conversion
/// (from `zbiokit-commons/src/simd.zig @ dfed06c`).
inline fn boolMaskToInt(comptime N: comptime_int, v: @Vector(N, bool)) @Int(.unsigned, N) {
    if (builtin.zig_backend == .stage2_llvm) {
        return @bitCast(@as(@Vector(N, u1), @intFromBool(v)));
    }
    const Mask = @Int(.unsigned, N);
    var mask: Mask = 0;
    inline for (0..N) |i| {
        if (v[i]) mask |= @as(Mask, 1) << i;
    }
    return mask;
}

// ============================================================================
// Batch distance functions
// ============================================================================

/// Compute squared Euclidean distance from one point to 4 target points
/// simultaneously using 4-wide SIMD vectors.
///
/// Returns an array of 4 squared distances:
///   result[i] = (point.x - targets[i].x)^2 + (point.y - targets[i].y)^2
///                                            + (point.z - targets[i].z)^2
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

// ============================================================================
// Within-distance checks
// ============================================================================

/// Return a 4-bit mask indicating which of the 4 targets are within the
/// given squared distance threshold from point.
///
/// Bit i is set if distance_squared(point, targets[i]) <= threshold_sq.
pub fn withinDistanceMask4(point: [3]f64, targets: [4][3]f64, threshold_sq: f64) u4 {
    const dist_sq: @Vector(4, f64) = distanceSquaredBatch4(point, targets);
    const thresh: @Vector(4, f64) = @splat(threshold_sq);
    const mask: @Vector(4, bool) = dist_sq <= thresh;
    return boolMaskToInt(4, mask);
}

// ============================================================================
// Tests
// ============================================================================

test "distanceSquaredBatch4: distances from origin" {
    const origin = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 1.0, 0.0, 0.0 }, // dist_sq = 1
        .{ 0.0, 2.0, 0.0 }, // dist_sq = 4
        .{ 0.0, 0.0, 3.0 }, // dist_sq = 9
        .{ 1.0, 1.0, 1.0 }, // dist_sq = 3
    };
    const result = distanceSquaredBatch4(origin, targets);

    try std.testing.expectApproxEqAbs(@as(f64, 1.0), result[0], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 4.0), result[1], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 9.0), result[2], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 3.0), result[3], 1e-12);
}

test "distanceSquaredBatch4: distances from non-origin point" {
    const point = [3]f64{ 1.0, 2.0, 3.0 };
    const targets = [4][3]f64{
        .{ 1.0, 2.0, 3.0 }, // same point, dist_sq = 0
        .{ 4.0, 6.0, 3.0 }, // dist_sq = 9 + 16 + 0 = 25
        .{ 1.0, 2.0, 0.0 }, // dist_sq = 0 + 0 + 9 = 9
        .{ 2.0, 3.0, 4.0 }, // dist_sq = 1 + 1 + 1 = 3
    };
    const result = distanceSquaredBatch4(point, targets);

    try std.testing.expectApproxEqAbs(@as(f64, 0.0), result[0], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 25.0), result[1], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 9.0), result[2], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 3.0), result[3], 1e-12);
}

test "distanceSquaredBatch4: 3-4-5 triangle verification" {
    // Verify the classic 3-4-5 right triangle distances.
    const a = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 3.0, 0.0, 0.0 }, // dist_sq = 9
        .{ 0.0, 4.0, 0.0 }, // dist_sq = 16
        .{ 3.0, 4.0, 0.0 }, // dist_sq = 25  (hypotenuse)
        .{ 0.0, 0.0, 5.0 }, // dist_sq = 25
    };
    const result = distanceSquaredBatch4(a, targets);

    try std.testing.expectApproxEqAbs(@as(f64, 9.0), result[0], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 16.0), result[1], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 25.0), result[2], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 25.0), result[3], 1e-12);
}

test "withinDistanceMask4: specific hit pattern" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 1.0, 0.0, 0.0 }, // dist_sq = 1   -- within
        .{ 10.0, 0.0, 0.0 }, // dist_sq = 100 -- outside
        .{ 0.5, 0.5, 0.0 }, // dist_sq = 0.5 -- within
        .{ 0.0, 0.0, 10.0 }, // dist_sq = 100 -- outside
    };

    // threshold_sq = 4.0 => hits at index 0 and 2 => bitmask 0b0101 = 5
    const mask = withinDistanceMask4(point, targets, 4.0);
    try std.testing.expectEqual(@as(u4, 0b0101), mask);
}

test "withinDistanceMask4: all within" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 0.1, 0.0, 0.0 },
        .{ 0.0, 0.1, 0.0 },
        .{ 0.0, 0.0, 0.1 },
        .{ 0.1, 0.1, 0.1 },
    };

    const mask = withinDistanceMask4(point, targets, 1.0);
    try std.testing.expectEqual(@as(u4, 0b1111), mask);
}

test "withinDistanceMask4: none within" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 10.0, 0.0, 0.0 },
        .{ 0.0, 10.0, 0.0 },
        .{ 0.0, 0.0, 10.0 },
        .{ 5.0, 5.0, 5.0 },
    };

    const mask = withinDistanceMask4(point, targets, 1.0);
    try std.testing.expectEqual(@as(u4, 0b0000), mask);
}
