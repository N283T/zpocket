//! SIMD batch distance operations for zpocket.
//!
//! This module provides CPU feature detection and batch distance functions
//! that operate on multiple points simultaneously using SIMD vectors.
//! Unlike geometry.zig (which uses Vec3 = @Vector(4, f64) for single-point
//! geometry), this module batches operations *across* multiple points.

const std = @import("std");
const builtin = @import("builtin");

// ============================================================================
// Compile-time CPU feature detection
// ============================================================================

/// Compile-time CPU feature detection for SIMD optimization.
pub const cpu_features = struct {
    /// AVX-512F support (512-bit vectors, 8 f64s per vector)
    pub const has_avx512f = if (builtin.cpu.arch == .x86_64)
        std.Target.x86.featureSetHas(builtin.cpu.features, .avx512f)
    else
        false;

    /// AVX2 support (256-bit vectors, 4 f64s per vector)
    pub const has_avx2 = if (builtin.cpu.arch == .x86_64)
        std.Target.x86.featureSetHas(builtin.cpu.features, .avx2)
    else
        false;

    /// ARM NEON support (128-bit vectors, available on all aarch64)
    pub const has_neon = builtin.cpu.arch == .aarch64;
};

/// Optimal vector widths for f64 based on detected CPU features.
/// - AVX-512: 8 f64s per vector (512-bit)
/// - AVX2:    4 f64s per vector (256-bit)
/// - NEON/Fallback: 2 f64s per vector (128-bit)
pub const optimal_vector_width = struct {
    pub const f64_width: comptime_int = if (cpu_features.has_avx512f) 8
        else if (cpu_features.has_avx2) 4
        else 2;
};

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

/// Compute squared Euclidean distance from one point to 8 target points.
/// Decomposes into two calls to distanceSquaredBatch4.
pub fn distanceSquaredBatch8(point: [3]f64, targets: [8][3]f64) [8]f64 {
    const lo = distanceSquaredBatch4(point, targets[0..4].*);
    const hi = distanceSquaredBatch4(point, targets[4..8].*);
    return lo ++ hi;
}

// ============================================================================
// Within-distance checks
// ============================================================================

/// Check if *any* of the 4 targets is within the given squared distance
/// threshold from point.
///
/// Uses SIMD comparison + horizontal reduction for branch-free evaluation.
pub fn anyWithinDistanceBatch4(point: [3]f64, targets: [4][3]f64, threshold_sq: f64) bool {
    const dist_sq: @Vector(4, f64) = distanceSquaredBatch4(point, targets);
    const thresh: @Vector(4, f64) = @splat(threshold_sq);
    const mask: @Vector(4, bool) = dist_sq <= thresh;
    return @reduce(.Or, mask);
}

/// Return a 4-bit mask indicating which of the 4 targets are within the
/// given squared distance threshold from point.
///
/// Bit i is set if distance_squared(point, targets[i]) <= threshold_sq.
pub fn withinDistanceMask4(point: [3]f64, targets: [4][3]f64, threshold_sq: f64) u4 {
    const dist_sq: @Vector(4, f64) = distanceSquaredBatch4(point, targets);
    const thresh: @Vector(4, f64) = @splat(threshold_sq);
    const mask: @Vector(4, bool) = dist_sq <= thresh;
    return @bitCast(mask);
}

// ============================================================================
// Tests
// ============================================================================

test "cpu_features: comptime values are well-defined" {
    // On aarch64 (Apple Silicon), NEON should be true, AVX should be false.
    // On x86_64, AVX flags depend on target CPU.
    // Regardless of platform, the width must be a power of 2 and in [2, 8].
    const width = optimal_vector_width.f64_width;
    try std.testing.expect(width == 2 or width == 4 or width == 8);

    // Feature flags must be consistent with width.
    if (cpu_features.has_avx512f) {
        try std.testing.expectEqual(@as(comptime_int, 8), width);
    } else if (cpu_features.has_avx2) {
        try std.testing.expectEqual(@as(comptime_int, 4), width);
    } else {
        try std.testing.expectEqual(@as(comptime_int, 2), width);
    }
}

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

test "distanceSquaredBatch8: known distances" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [8][3]f64{
        .{ 1.0, 0.0, 0.0 }, // 1
        .{ 0.0, 2.0, 0.0 }, // 4
        .{ 0.0, 0.0, 3.0 }, // 9
        .{ 1.0, 1.0, 1.0 }, // 3
        .{ 2.0, 2.0, 2.0 }, // 12
        .{ 3.0, 4.0, 0.0 }, // 25
        .{ 0.0, 0.0, 0.0 }, // 0
        .{ 5.0, 0.0, 0.0 }, // 25
    };
    const result = distanceSquaredBatch8(point, targets);

    const expected = [8]f64{ 1.0, 4.0, 9.0, 3.0, 12.0, 25.0, 0.0, 25.0 };
    for (expected, result) |e, r| {
        try std.testing.expectApproxEqAbs(e, r, 1e-12);
    }
}

test "distanceSquaredBatch8: consistency with batch4" {
    const point = [3]f64{ 1.5, -2.3, 7.8 };
    const targets = [8][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 1.0, 1.0, 1.0 },
        .{ -1.0, -2.0, -3.0 },
        .{ 5.0, 5.0, 5.0 },
        .{ 10.0, 0.0, 0.0 },
        .{ 0.0, 10.0, 0.0 },
        .{ 0.0, 0.0, 10.0 },
        .{ -5.0, -5.0, -5.0 },
    };

    const batch8 = distanceSquaredBatch8(point, targets);
    const lo4 = distanceSquaredBatch4(point, targets[0..4].*);
    const hi4 = distanceSquaredBatch4(point, targets[4..8].*);

    for (0..4) |i| {
        try std.testing.expectApproxEqAbs(lo4[i], batch8[i], 1e-12);
    }
    for (0..4) |i| {
        try std.testing.expectApproxEqAbs(hi4[i], batch8[4 + i], 1e-12);
    }
}

test "anyWithinDistanceBatch4: one target within threshold" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 10.0, 0.0, 0.0 }, // dist_sq = 100
        .{ 0.0, 10.0, 0.0 }, // dist_sq = 100
        .{ 1.0, 0.0, 0.0 },  // dist_sq = 1   <-- within
        .{ 0.0, 0.0, 10.0 }, // dist_sq = 100
    };

    // Threshold sq = 4.0, so dist <= 2.0.  Target[2] at dist 1.0 qualifies.
    try std.testing.expect(anyWithinDistanceBatch4(point, targets, 4.0));
}

test "anyWithinDistanceBatch4: no target within threshold" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 10.0, 0.0, 0.0 }, // dist_sq = 100
        .{ 0.0, 10.0, 0.0 }, // dist_sq = 100
        .{ 0.0, 0.0, 10.0 }, // dist_sq = 100
        .{ 5.0, 5.0, 5.0 },  // dist_sq = 75
    };

    // Threshold sq = 4.0, so dist <= 2.0.  No target qualifies.
    try std.testing.expect(!anyWithinDistanceBatch4(point, targets, 4.0));
}

test "anyWithinDistanceBatch4: exact boundary (equal distance)" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 10.0, 0.0, 0.0 },
        .{ 2.0, 0.0, 0.0 }, // dist_sq = 4.0 exactly
        .{ 10.0, 0.0, 0.0 },
        .{ 10.0, 0.0, 0.0 },
    };

    // threshold_sq = 4.0, dist_sq = 4.0 => within (<=)
    try std.testing.expect(anyWithinDistanceBatch4(point, targets, 4.0));
}

test "withinDistanceMask4: specific hit pattern" {
    const point = [3]f64{ 0.0, 0.0, 0.0 };
    const targets = [4][3]f64{
        .{ 1.0, 0.0, 0.0 },  // dist_sq = 1   -- within
        .{ 10.0, 0.0, 0.0 }, // dist_sq = 100 -- outside
        .{ 0.5, 0.5, 0.0 },  // dist_sq = 0.5 -- within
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
