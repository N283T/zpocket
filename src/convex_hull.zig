//! 3D Convex Hull Volume computation via Delaunay triangulation.
//!
//! The Delaunay tetrahedralization of a point set tiles the convex hull,
//! so the sum of all tetrahedra volumes equals the convex hull volume.
//! The tetrahedralization comes from ztopo (see triangulation.zig).
//!
//! fpocket computes convex hull volume via qconvex (voronoi.c:1235-1291)
//! and returns 0.0 when nvert < 10.  We replicate that threshold.

const std = @import("std");
const triangulation = @import("triangulation.zig");

// ===== Public API =====

/// Compute the volume of the 3D convex hull of the given points.
///
/// Returns 0.0 when fewer than 10 points (matching fpocket's threshold)
/// or when the points are degenerate (coplanar, etc.).
pub fn convexHullVolume(allocator: std.mem.Allocator, points: []const [3]f64) error{OutOfMemory}!f64 {
    // fpocket threshold: get_convex_hull_volume returns 0.0 for nvert < 10.
    if (points.len < 10) return 0.0;

    // Compute Delaunay tetrahedralization. Kept sorted: the floating-point
    // sum below depends on the order, and the hull volume reaches the score.
    const tets = triangulation.delaunayTetrahedra(allocator, points) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        // Not reachable for alpha sphere centres: they come from a
        // triangulation of the same coordinates that succeeded.
        error.NonFiniteInput, error.InputOutOfRange => return 0.0,
    };
    defer allocator.free(tets);

    // Sum absolute volumes of all tetrahedra.
    // V_tet = |det([b-a, c-a, d-a])| / 6
    var total: f64 = 0.0;
    for (tets) |tet| {
        total += tetVolume(points[tet[0]], points[tet[1]], points[tet[2]], points[tet[3]]);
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
