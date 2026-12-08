//! 3D Convex Hull Volume computation via Delaunay triangulation.
//!
//! The Delaunay tetrahedralization of a point set tiles the convex hull,
//! so the sum of all tetrahedra volumes equals the convex hull volume.
//! This reuses the existing well-tested quickhull4d/delaunay infrastructure.
//!
//! fpocket computes convex hull volume via qconvex (voronoi.c:1235-1291)
//! and returns 0.0 when nvert < 10.  We replicate that threshold.

const std = @import("std");
const geometry = @import("geometry.zig");
const delaunay = @import("delaunay.zig");

const Vec3 = geometry.Vec3;

// ===== Public API =====

/// Compute the volume of the 3D convex hull of the given points.
///
/// Returns 0.0 when fewer than 10 points (matching fpocket's threshold)
/// or when the points are degenerate (coplanar, etc.).
pub fn convexHullVolume(allocator: std.mem.Allocator, points: []const [3]f64) !f64 {
    // fpocket threshold: get_convex_hull_volume returns 0.0 for nvert < 10.
    if (points.len < 10) return 0.0;

    // Convert [3]f64 → Vec3 (@Vector(4, f64)) for the Delaunay API.
    const vec3_points = try allocator.alloc(Vec3, points.len);
    defer allocator.free(vec3_points);
    for (points, 0..) |p, i| {
        vec3_points[i] = Vec3{ p[0], p[1], p[2], 0.0 };
    }

    // Compute Delaunay tetrahedralization.
    var result = try delaunay.triangulate(allocator, vec3_points);
    defer result.deinit();

    if (result.tetrahedra.len == 0) return 0.0;

    // Sum absolute volumes of all tetrahedra.
    // V_tet = |det([b-a, c-a, d-a])| / 6
    var total: f64 = 0.0;
    for (result.tetrahedra) |tet| {
        const a = points[tet.vertices[0]];
        const b = points[tet.vertices[1]];
        const c = points[tet.vertices[2]];
        const d = points[tet.vertices[3]];
        total += tetVolume(a, b, c, d);
    }

    return total;
}

// ===== Internal Helpers =====

/// Volume of tetrahedron (a, b, c, d) = |det([b-a, c-a, d-a])| / 6.
fn tetVolume(a: [3]f64, b: [3]f64, c: [3]f64, d: [3]f64) f64 {
    const ba = [3]f64{ b[0] - a[0], b[1] - a[1], b[2] - a[2] };
    const ca = [3]f64{ c[0] - a[0], c[1] - a[1], c[2] - a[2] };
    const da = [3]f64{ d[0] - a[0], d[1] - a[1], d[2] - a[2] };

    // det = ba · (ca × da)
    const cross_x = ca[1] * da[2] - ca[2] * da[1];
    const cross_y = ca[2] * da[0] - ca[0] * da[2];
    const cross_z = ca[0] * da[1] - ca[1] * da[0];
    const det = ba[0] * cross_x + ba[1] * cross_y + ba[2] * cross_z;

    return @abs(det) / 6.0;
}

// ===== Tests =====

test "convexHullVolume: fewer than 10 points returns 0" {
    const allocator = std.testing.allocator;
    const points = [_][3]f64{
        .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 },
    };
    const vol = try convexHullVolume(allocator, &points);
    try std.testing.expectEqual(@as(f64, 0.0), vol);
}

test "convexHullVolume: unit cube (8 corners + 2 interior)" {
    const allocator = std.testing.allocator;
    const points = [_][3]f64{
        .{ 0, 0, 0 },       .{ 1, 0, 0 },       .{ 0, 1, 0 }, .{ 0, 0, 1 },
        .{ 1, 1, 0 },       .{ 1, 0, 1 },       .{ 0, 1, 1 }, .{ 1, 1, 1 },
        .{ 0.5, 0.5, 0.5 }, .{ 0.3, 0.3, 0.3 },
    };
    const vol = try convexHullVolume(allocator, &points);
    // Unit cube volume = 1.0
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), vol, 1e-10);
}

test "convexHullVolume: regular tetrahedron with padding points" {
    const allocator = std.testing.allocator;
    // Vertices of a regular tetrahedron inscribed in the cube [-1,1]^3.
    // Edge length = dist((1,1,1), (1,-1,-1)) = sqrt(0+4+4) = 2√2
    // V = (2√2)^3 / (6√2) = 16√2 / (6√2) = 16/6 = 8/3 ≈ 2.6667
    const points = [_][3]f64{
        .{ 1, 1, 1 },
        .{ 1, -1, -1 },
        .{ -1, 1, -1 },
        .{ -1, -1, 1 },
        // Interior points (don't change hull).
        .{ 0, 0, 0 },
        .{ 0.1, 0.1, 0.1 },
        .{ -0.1, 0.1, -0.1 },
        .{ 0.1, -0.1, -0.1 },
        .{ -0.1, -0.1, 0.1 },
        .{ 0.05, 0.05, 0.05 },
    };
    const vol = try convexHullVolume(allocator, &points);
    try std.testing.expectApproxEqAbs(@as(f64, 8.0 / 3.0), vol, 1e-10);
}

test "convexHullVolume: coplanar points return 0" {
    const allocator = std.testing.allocator;
    // 10 points all in the z=0 plane — Delaunay produces no tetrahedra.
    const points = [_][3]f64{
        .{ 0, 0, 0 }, .{ 1, 0, 0 },     .{ 2, 0, 0 }, .{ 0, 1, 0 },
        .{ 1, 1, 0 }, .{ 2, 1, 0 },     .{ 0, 2, 0 }, .{ 1, 2, 0 },
        .{ 2, 2, 0 }, .{ 0.5, 0.5, 0 },
    };
    const vol = try convexHullVolume(allocator, &points);
    try std.testing.expectEqual(@as(f64, 0.0), vol);
}
