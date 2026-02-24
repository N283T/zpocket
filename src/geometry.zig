//! Geometry primitives for zpocket using SIMD-friendly Vec3.
//!
//! Vec3 is a 4-wide f64 vector (@Vector(4, f64)) where lane 3 is always 0.
//! This layout ensures 32-byte alignment on AVX systems and enables
//! efficient SIMD operations without masking.

const std = @import("std");
const math = std.math;

// ===== Vec3 Type =====

/// 3D vector using a 4-wide SIMD layout.
///
/// **Invariant:** lane 3 is always 0.0. All constructors (vec3, sub, add via
/// SIMD ops) preserve this because the fourth lane starts at 0 and arithmetic
/// on 0 stays 0. Functions like dot() and distSq() rely on this to skip
/// masking — they sum lanes 0..2 only because lane 3 contributes nothing.
///
/// On NEON (ARM): maps to 2×float64x2; on AVX (x86): maps to __m256d.
pub const Vec3 = @Vector(4, f64);

/// Construct a Vec3 from three f64 components.
/// Lane 3 is set to 0 for SIMD alignment.
pub inline fn vec3(x: f64, y: f64, z: f64) Vec3 {
    return Vec3{ x, y, z, 0.0 };
}

// ===== Distance Primitives =====

/// Squared Euclidean distance between two Vec3 points.
/// Avoids the sqrt; use when only relative distances matter.
pub inline fn distSq(a: Vec3, b: Vec3) f64 {
    const d: Vec3 = a - b;
    const d2: Vec3 = d * d;
    return d2[0] + d2[1] + d2[2];
}

/// Euclidean distance between two Vec3 points.
pub inline fn dist(a: Vec3, b: Vec3) f64 {
    return math.sqrt(distSq(a, b));
}

// ===== Dot Product Helper =====

/// Dot product of two Vec3 (using only lanes 0, 1, 2).
inline fn dot(a: Vec3, b: Vec3) f64 {
    const p: Vec3 = a * b;
    return p[0] + p[1] + p[2];
}

// ===== Circumsphere =====

/// Result of circumsphere computation.
pub const CircumsphereResult = struct {
    center: Vec3,
    radius_sq: f64,
};

/// Compute the circumscribed sphere of 4 points (tetrahedron vertices).
///
/// Returns the unique sphere that passes through all four points.
/// The center is the point equidistant from all four vertices.
///
/// Algorithm: Cramer's rule on the 3×3 system derived from
/// the constraint that |center - p_i|^2 == r^2 for all i.
///
/// Given a = points[0], the differences A = b-a, B = c-a, C = d-a
/// satisfy the linear system:
///
///   2 * [A; B; C] * center_local = [dot(A,A); dot(B,B); dot(C,C)]
///
/// where center_local = center - a.
pub fn circumsphere(a: Vec3, b: Vec3, c: Vec3, d: Vec3) !CircumsphereResult {
    // Translate so that 'a' is the origin.
    const A: Vec3 = b - a;
    const B: Vec3 = c - a;
    const C: Vec3 = d - a;

    // RHS: half of squared lengths (the 2 cancels with the factor of 2 from
    // the linear system).
    const rA = dot(A, A) * 0.5;
    const rB = dot(B, B) * 0.5;
    const rC = dot(C, C) * 0.5;

    // 3x3 matrix rows are A, B, C (each is a Vec3 xyz).
    // Compute determinant via cofactor expansion along row 0.
    // det = A[0]*(B[1]*C[2] - B[2]*C[1])
    //     - A[1]*(B[0]*C[2] - B[2]*C[0])
    //     + A[2]*(B[0]*C[1] - B[1]*C[0])
    const det = A[0] * (B[1] * C[2] - B[2] * C[1]) -
        A[1] * (B[0] * C[2] - B[2] * C[0]) +
        A[2] * (B[0] * C[1] - B[1] * C[0]);

    // Guard against coplanar (degenerate) configurations where the 4 points
    // lie on a common plane.  The determinant of the 3×3 system is the signed
    // volume of the parallelepiped spanned by A, B, C; it is zero (or nearly
    // so) whenever the tetrahedron collapses to a flat shape.
    if (@abs(det) < 1e-14) return error.DegenerateTetrahedron;

    // Cramer's rule: replace each column with the RHS vector to get numerators.
    // x-component: replace column 0 with [rA, rB, rC]
    const det_x = rA * (B[1] * C[2] - B[2] * C[1]) -
        A[1] * (rB * C[2] - B[2] * rC) +
        A[2] * (rB * C[1] - B[1] * rC);

    // y-component: replace column 1 with [rA, rB, rC]
    const det_y = A[0] * (rB * C[2] - B[2] * rC) -
        rA * (B[0] * C[2] - B[2] * C[0]) +
        A[2] * (B[0] * rC - rB * C[0]);

    // z-component: replace column 2 with [rA, rB, rC]
    const det_z = A[0] * (B[1] * rC - rB * C[1]) -
        A[1] * (B[0] * rC - rB * C[0]) +
        rA * (B[0] * C[1] - B[1] * C[0]);

    const inv_det = 1.0 / det;
    const lx = det_x * inv_det;
    const ly = det_y * inv_det;
    const lz = det_z * inv_det;

    // Center in world coordinates.
    const center = vec3(a[0] + lx, a[1] + ly, a[2] + lz);
    const radius_sq = distSq(center, a);

    return CircumsphereResult{
        .center = center,
        .radius_sq = radius_sq,
    };
}

// ===== Pairwise Distance Matrix =====

/// Compute N×N Euclidean distance matrix (row-major, actual distance not squared).
///
/// matrix[i*N + j] = dist(points[i], points[j])
///
/// The inner loop batches 4 j-neighbors per iteration using 4-wide SIMD vectors
/// gathering dx, dy, dz components.
///
/// The caller owns the returned slice and must free it.
pub fn pairwiseDistMatrix(
    allocator: std.mem.Allocator,
    points: []const Vec3,
) ![]f64 {
    const n = points.len;
    const matrix = try allocator.alloc(f64, n * n);

    for (0..n) |i| {
        const pi = points[i];
        var j: usize = 0;

        // SIMD batch: process 4 j-neighbors per iteration.
        while (j + 4 <= n) : (j += 4) {
            const pj0 = points[j + 0];
            const pj1 = points[j + 1];
            const pj2 = points[j + 2];
            const pj3 = points[j + 3];

            // Gather dx values for j+0..j+3 into a 4-wide SIMD vector.
            const dx: @Vector(4, f64) = .{
                pi[0] - pj0[0],
                pi[0] - pj1[0],
                pi[0] - pj2[0],
                pi[0] - pj3[0],
            };
            const dy: @Vector(4, f64) = .{
                pi[1] - pj0[1],
                pi[1] - pj1[1],
                pi[1] - pj2[1],
                pi[1] - pj3[1],
            };
            const dz: @Vector(4, f64) = .{
                pi[2] - pj0[2],
                pi[2] - pj1[2],
                pi[2] - pj2[2],
                pi[2] - pj3[2],
            };

            const d_sq: @Vector(4, f64) = dx * dx + dy * dy + dz * dz;

            matrix[i * n + j + 0] = math.sqrt(d_sq[0]);
            matrix[i * n + j + 1] = math.sqrt(d_sq[1]);
            matrix[i * n + j + 2] = math.sqrt(d_sq[2]);
            matrix[i * n + j + 3] = math.sqrt(d_sq[3]);
        }

        // Scalar tail for remaining j values.
        while (j < n) : (j += 1) {
            matrix[i * n + j] = dist(pi, points[j]);
        }
    }

    return matrix;
}

// ===== Barycenter =====

/// Compute the geometric centroid (average) of a slice of Vec3 points.
/// Returns the zero vector if points is empty.
pub fn barycenter(points: []const Vec3) Vec3 {
    if (points.len == 0) return vec3(0.0, 0.0, 0.0);

    var sum: Vec3 = vec3(0.0, 0.0, 0.0);
    for (points) |p| {
        sum = sum + p;
    }
    const n: f64 = @floatFromInt(points.len);
    const inv_n: Vec3 = @splat(1.0 / n);
    // Zero out lane 3 after division to maintain the invariant.
    const result = sum * inv_n;
    return vec3(result[0], result[1], result[2]);
}

// ===== Tests =====

test "distSq: known 3-4-5 triangle" {
    const a = vec3(0.0, 0.0, 0.0);
    const b = vec3(3.0, 4.0, 0.0);
    try std.testing.expectApproxEqAbs(@as(f64, 25.0), distSq(a, b), 1e-12);
}

test "dist: known 3-4-5 triangle" {
    const a = vec3(0.0, 0.0, 0.0);
    const b = vec3(3.0, 4.0, 0.0);
    try std.testing.expectApproxEqAbs(@as(f64, 5.0), dist(a, b), 1e-12);
}

test "distSq: same point returns 0" {
    const a = vec3(1.5, -2.3, 7.8);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), distSq(a, a), 1e-12);
}

test "pairwiseDistMatrix: symmetry" {
    const allocator = std.testing.allocator;
    const points = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 1.0, 0.0),
        vec3(0.0, 0.0, 1.0),
        vec3(1.0, 1.0, 1.0),
    };
    const n = points.len;
    const mat = try pairwiseDistMatrix(allocator, &points);
    defer allocator.free(mat);

    for (0..n) |i| {
        for (0..n) |j| {
            try std.testing.expectApproxEqAbs(
                mat[i * n + j],
                mat[j * n + i],
                1e-12,
            );
        }
    }
}

test "pairwiseDistMatrix: diagonal is zero" {
    const allocator = std.testing.allocator;
    const points = [_]Vec3{
        vec3(1.0, 2.0, 3.0),
        vec3(4.0, 5.0, 6.0),
        vec3(7.0, 8.0, 9.0),
    };
    const n = points.len;
    const mat = try pairwiseDistMatrix(allocator, &points);
    defer allocator.free(mat);

    for (0..n) |i| {
        try std.testing.expectApproxEqAbs(@as(f64, 0.0), mat[i * n + i], 1e-12);
    }
}

test "pairwiseDistMatrix: known distances" {
    const allocator = std.testing.allocator;
    // Unit triangle in the XY-plane.
    const points = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(3.0, 0.0, 0.0),
        vec3(0.0, 4.0, 0.0),
    };
    const n = points.len;
    const mat = try pairwiseDistMatrix(allocator, &points);
    defer allocator.free(mat);

    // dist(0,1) = 3
    try std.testing.expectApproxEqAbs(@as(f64, 3.0), mat[0 * n + 1], 1e-12);
    // dist(0,2) = 4
    try std.testing.expectApproxEqAbs(@as(f64, 4.0), mat[0 * n + 2], 1e-12);
    // dist(1,2) = 5 (3-4-5 triangle)
    try std.testing.expectApproxEqAbs(@as(f64, 5.0), mat[1 * n + 2], 1e-12);
}

test "circumsphere: regular tetrahedron" {
    // Regular tetrahedron with edge length sqrt(8) inscribed in a unit sphere.
    // Vertices: (1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)
    // The circumradius is sqrt(3) and the center is at the origin.
    const a = vec3(1.0, 1.0, 1.0);
    const b = vec3(1.0, -1.0, -1.0);
    const c = vec3(-1.0, 1.0, -1.0);
    const d = vec3(-1.0, -1.0, 1.0);

    const result = try circumsphere(a, b, c, d);

    // Center should be at the origin.
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), result.center[0], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), result.center[1], 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), result.center[2], 1e-10);

    // Circumradius squared: |vertex|^2 = 1+1+1 = 3.
    try std.testing.expectApproxEqAbs(@as(f64, 3.0), result.radius_sq, 1e-10);
}

test "circumsphere: center equidistant from all 4 points" {
    // Arbitrary 4 points not forming a regular tetrahedron.
    const a = vec3(0.0, 0.0, 0.0);
    const b = vec3(4.0, 0.0, 0.0);
    const c = vec3(0.0, 4.0, 0.0);
    const d = vec3(0.0, 0.0, 4.0);

    const result = try circumsphere(a, b, c, d);

    // All four distances from center to vertex must equal sqrt(radius_sq).
    const da = distSq(result.center, a);
    const db = distSq(result.center, b);
    const dc = distSq(result.center, c);
    const dd = distSq(result.center, d);

    try std.testing.expectApproxEqAbs(result.radius_sq, da, 1e-10);
    try std.testing.expectApproxEqAbs(result.radius_sq, db, 1e-10);
    try std.testing.expectApproxEqAbs(result.radius_sq, dc, 1e-10);
    try std.testing.expectApproxEqAbs(result.radius_sq, dd, 1e-10);
}

test "circumsphere: coplanar 4 points returns error" {
    const a = vec3(0.0, 0.0, 0.0);
    const b = vec3(1.0, 0.0, 0.0);
    const c = vec3(0.0, 1.0, 0.0);
    const d = vec3(1.0, 1.0, 0.0);
    const result = circumsphere(a, b, c, d);
    try std.testing.expectError(error.DegenerateTetrahedron, result);
}

test "barycenter: known centroid" {
    const points = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(6.0, 0.0, 0.0),
        vec3(0.0, 6.0, 0.0),
    };
    const bc = barycenter(&points);
    try std.testing.expectApproxEqAbs(@as(f64, 2.0), bc[0], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 2.0), bc[1], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), bc[2], 1e-12);
    // Lane 3 must be 0.
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), bc[3], 1e-12);
}

test "barycenter: single point" {
    const points = [_]Vec3{vec3(3.0, -1.0, 2.5)};
    const bc = barycenter(&points);
    try std.testing.expectApproxEqAbs(@as(f64, 3.0), bc[0], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, -1.0), bc[1], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 2.5), bc[2], 1e-12);
}

test "barycenter: empty slice returns zero" {
    const points = [_]Vec3{};
    const bc = barycenter(&points);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), bc[0], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), bc[1], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), bc[2], 1e-12);
}

test "vec3: lane 3 is always 0" {
    const v = vec3(1.0, 2.0, 3.0);
    try std.testing.expectEqual(@as(f64, 1.0), v[0]);
    try std.testing.expectEqual(@as(f64, 2.0), v[1]);
    try std.testing.expectEqual(@as(f64, 3.0), v[2]);
    try std.testing.expectEqual(@as(f64, 0.0), v[3]);
}
