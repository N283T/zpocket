//! Delaunay tetrahedralization of atom centers, delegated to ztopo.
//!
//! `ztopo.regular.triangulate` builds the regular (weighted Delaunay)
//! triangulation as the lower hull of the lifted points with a 4D quickhull
//! and exact predicates. With all weights zero it is the Delaunay
//! triangulation.
//!
//! Perturbation: ztopo's default (1e-7 A^2 of deterministic per-point weight
//! jitter) is kept. It only matters when five or more points are exactly
//! cospherical; there it picks one well-defined triangulation (the regular
//! triangulation of weights within 1e-7 A^2 of zero) instead of one that
//! depends on the hull's insertion order. Alpha spheres of the competing
//! tetrahedra share the same circumsphere, so only the neighbor atom sets
//! can change. A side effect: of two atoms at exactly the same position,
//! only one is a vertex; that is also true without the perturbation.

const std = @import("std");
const ztopo = @import("ztopo");

pub const Tet = [4]u32;

/// Delaunay tetrahedra of `points`, each as four ascending point indices,
/// sorted lexicographically. Caller owns the returned slice.
///
/// Inputs that span no volume (fewer than four points, or all points
/// coplanar, collinear or coincident) yield no tetrahedra. Non-finite
/// coordinates are an error.
pub fn delaunayTetrahedra(allocator: std.mem.Allocator, points: []const [3]f64) error{ NonFiniteInput, OutOfMemory }![]Tet {
    if (points.len < 4) return allocator.alloc(Tet, 0);

    const weights = try allocator.alloc(f64, points.len);
    defer allocator.free(weights);
    @memset(weights, 0.0);

    var tri = ztopo.regular.triangulate(allocator, points, weights, .{}) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.NonFiniteInput => return error.NonFiniteInput,
        error.InsufficientPoints, error.DegenerateInput => return allocator.alloc(Tet, 0),
    };
    defer tri.deinit(allocator);

    // A lower-dimensional input has its cells in `lower`, and `tets` empty.
    if (tri.dim < 3) return allocator.alloc(Tet, 0);
    const tets = tri.tets;
    tri.tets = &.{};
    return tets;
}

// ===== Tests =====

const testing = std.testing;

test "delaunayTetrahedra: fewer than four points" {
    const tets = try delaunayTetrahedra(testing.allocator, &.{ .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 1, 0 } });
    defer testing.allocator.free(tets);
    try testing.expectEqual(@as(usize, 0), tets.len);
}

test "delaunayTetrahedra: single tetrahedron" {
    const tets = try delaunayTetrahedra(testing.allocator, &.{ .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } });
    defer testing.allocator.free(tets);
    try testing.expectEqual(@as(usize, 1), tets.len);
    try testing.expectEqual(Tet{ 0, 1, 2, 3 }, tets[0]);
}

test "delaunayTetrahedra: coplanar points give no tetrahedra" {
    const tets = try delaunayTetrahedra(testing.allocator, &.{
        .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 1, 1, 0 }, .{ 2, 0.5, 0 }, .{ 0.3, 0.7, 0 },
    });
    defer testing.allocator.free(tets);
    try testing.expectEqual(@as(usize, 0), tets.len);
}

test "delaunayTetrahedra: interior point splits a tetrahedron into four" {
    const tets = try delaunayTetrahedra(testing.allocator, &.{
        .{ 0, 0, 0 }, .{ 4, 0, 0 }, .{ 0, 4, 0 }, .{ 0, 0, 4 }, .{ 0.5, 0.5, 0.5 },
    });
    defer testing.allocator.free(tets);
    try testing.expectEqual(@as(usize, 4), tets.len);
    for (tets) |t| try testing.expect(std.mem.indexOfScalar(u32, &t, 4) != null);
}

test "delaunayTetrahedra: cube corners (cospherical) tile the cube" {
    const pts = [_][3]f64{
        .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 1, 1, 0 },
        .{ 0, 0, 1 }, .{ 1, 0, 1 }, .{ 0, 1, 1 }, .{ 1, 1, 1 },
    };
    const tets = try delaunayTetrahedra(testing.allocator, &pts);
    defer testing.allocator.free(tets);
    var volume: f64 = 0.0;
    for (tets) |t| volume += @abs(ztopo.regular.volume6(pts[t[0]], pts[t[1]], pts[t[2]], pts[t[3]])) / 6.0;
    try testing.expectApproxEqAbs(@as(f64, 1.0), volume, 1e-12);
}

test "delaunayTetrahedra: non-finite input is an error" {
    const inf = std.math.inf(f64);
    try testing.expectError(error.NonFiniteInput, delaunayTetrahedra(testing.allocator, &.{
        .{ 0, 0, 0 }, .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 }, .{ inf, 0, 0 },
    }));
}
