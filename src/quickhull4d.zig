//! 4D Quickhull convex hull algorithm.
//!
//! Computes the convex hull of a set of points in 4D space using the
//! Quickhull algorithm (Barber, Dobkin & Huhdanpaa, 1996).
//!
//! Used by delaunay.zig to compute 3D Delaunay triangulations via the
//! standard paraboloid lifting approach: lift (x,y,z) to (x,y,z,x²+y²+z²),
//! compute the 4D convex hull, and extract the lower envelope.

const std = @import("std");
const math = std.math;
const Allocator = std.mem.Allocator;
const ArrayList = std.ArrayListUnmanaged;

// ===== Types =====

pub const Vec4 = [4]f64;

const NO_INDEX: u32 = std.math.maxInt(u32);

pub const Facet = struct {
    vertices: [4]u32,
    normal: Vec4,
    offset: f64,
    neighbors: [4]u32,
    deleted: bool,
};

const HorizonRidge = struct {
    visible_facet: u32,
    ridge_pos: u8,
    neighbor_facet: u32,
    neighbor_ridge_pos: u8,
};

pub const HullResult = struct {
    facets: []Facet,
    allocator: Allocator,

    pub fn deinit(self: *HullResult) void {
        self.allocator.free(self.facets);
    }
};

// ===== Vec4 math =====

fn dot4(a: Vec4, b: Vec4) f64 {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
}

fn sub4(a: Vec4, b: Vec4) Vec4 {
    return .{ a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3] };
}

fn scale4(v: Vec4, s: f64) Vec4 {
    return .{ v[0] * s, v[1] * s, v[2] * s, v[3] * s };
}

fn norm4(v: Vec4) f64 {
    return math.sqrt(dot4(v, v));
}

fn distToFacet(f: Facet, point: Vec4) f64 {
    return dot4(f.normal, point) + f.offset;
}

// ===== Hyperplane computation =====

/// Compute the outward-pointing normal and offset for a 4D simplex facet.
/// The normal is oriented so that `interior` is on the negative side.
///
/// Given 4 vertices in 4D, the normal is the 4D "cross product":
/// the vector orthogonal to the 3 edge vectors, computed via cofactor
/// expansion of a 3×4 matrix.
fn computeHyperplane(
    points: []const Vec4,
    v: [4]u32,
    interior: Vec4,
) struct { normal: Vec4, offset: f64 } {
    const v0 = points[v[0]];
    const e1 = sub4(points[v[1]], v0);
    const e2 = sub4(points[v[2]], v0);
    const e3 = sub4(points[v[3]], v0);

    // 4D cross product via cofactor expansion of:
    //   | e1x e1y e1z e1w |
    //   | e2x e2y e2z e2w |
    //   | e3x e3y e3z e3w |
    // Normal[i] = (-1)^i * det(3x3 minor excluding column i)

    const m0 = e1[1] * (e2[2] * e3[3] - e2[3] * e3[2]) -
        e1[2] * (e2[1] * e3[3] - e2[3] * e3[1]) +
        e1[3] * (e2[1] * e3[2] - e2[2] * e3[1]);

    const m1 = e1[0] * (e2[2] * e3[3] - e2[3] * e3[2]) -
        e1[2] * (e2[0] * e3[3] - e2[3] * e3[0]) +
        e1[3] * (e2[0] * e3[2] - e2[2] * e3[0]);

    const m2 = e1[0] * (e2[1] * e3[3] - e2[3] * e3[1]) -
        e1[1] * (e2[0] * e3[3] - e2[3] * e3[0]) +
        e1[3] * (e2[0] * e3[1] - e2[1] * e3[0]);

    const m3 = e1[0] * (e2[1] * e3[2] - e2[2] * e3[1]) -
        e1[1] * (e2[0] * e3[2] - e2[2] * e3[0]) +
        e1[2] * (e2[0] * e3[1] - e2[1] * e3[0]);

    var normal = Vec4{ m0, -m1, m2, -m3 };
    var offset = -dot4(normal, v0);

    // Orient: interior must be on the negative side
    if (dot4(normal, interior) + offset > 0.0) {
        normal = scale4(normal, -1.0);
        offset = -offset;
    }

    return .{ .normal = normal, .offset = offset };
}

// ===== Initial simplex =====

/// Find 5 affinely independent points to form a non-degenerate 4-simplex.
fn findInitialSimplex(points: []const Vec4) ![5]u32 {
    const n = points.len;
    if (n < 5) return error.InsufficientPoints;

    // v0, v1: pair with maximum distance among axis extremes
    var min_idx: [4]u32 = .{ 0, 0, 0, 0 };
    var max_idx: [4]u32 = .{ 0, 0, 0, 0 };

    for (0..n) |i| {
        const idx: u32 = @intCast(i);
        inline for (0..4) |d| {
            if (points[i][d] < points[min_idx[d]][d]) min_idx[d] = idx;
            if (points[i][d] > points[max_idx[d]][d]) max_idx[d] = idx;
        }
    }

    var best_dist: f64 = -1.0;
    var v0: u32 = 0;
    var v1: u32 = 1;

    const cands = min_idx ++ max_idx;
    for (cands, 0..) |ci, i| {
        for (cands[i + 1 ..]) |cj| {
            if (ci == cj) continue;
            const d = sub4(points[ci], points[cj]);
            const d2 = dot4(d, d);
            if (d2 > best_dist) {
                best_dist = d2;
                v0 = ci;
                v1 = cj;
            }
        }
    }

    if (best_dist <= 0.0) return error.DegenerateInput;

    // v2: furthest from line v0-v1
    const line_dir = sub4(points[v1], points[v0]);
    const line_len_sq = dot4(line_dir, line_dir);
    var v2: u32 = 0;
    var max_d2: f64 = -1.0;

    for (0..n) |i| {
        const idx: u32 = @intCast(i);
        if (idx == v0 or idx == v1) continue;
        const w = sub4(points[i], points[v0]);
        const proj = dot4(w, line_dir) / line_len_sq;
        const residual = Vec4{
            w[0] - proj * line_dir[0],
            w[1] - proj * line_dir[1],
            w[2] - proj * line_dir[2],
            w[3] - proj * line_dir[3],
        };
        const d2 = dot4(residual, residual);
        if (d2 > max_d2) {
            max_d2 = d2;
            v2 = idx;
        }
    }

    if (max_d2 < 1e-30) return error.DegenerateInput;

    // v3: furthest from 2-plane spanned by (v0,v1,v2)
    // Gram-Schmidt to get orthonormal basis of plane
    const e1 = sub4(points[v1], points[v0]);
    const e2_raw = sub4(points[v2], points[v0]);
    const e1_len_sq = dot4(e1, e1);
    const proj_21 = dot4(e2_raw, e1) / e1_len_sq;
    const e2 = Vec4{
        e2_raw[0] - proj_21 * e1[0],
        e2_raw[1] - proj_21 * e1[1],
        e2_raw[2] - proj_21 * e1[2],
        e2_raw[3] - proj_21 * e1[3],
    };
    const e2_len_sq = dot4(e2, e2);

    var v3: u32 = 0;
    max_d2 = -1.0;

    for (0..n) |i| {
        const idx: u32 = @intCast(i);
        if (idx == v0 or idx == v1 or idx == v2) continue;
        const w = sub4(points[i], points[v0]);
        const p1 = dot4(w, e1) / e1_len_sq;
        const p2 = dot4(w, e2) / e2_len_sq;
        const residual = Vec4{
            w[0] - p1 * e1[0] - p2 * e2[0],
            w[1] - p1 * e1[1] - p2 * e2[1],
            w[2] - p1 * e1[2] - p2 * e2[2],
            w[3] - p1 * e1[3] - p2 * e2[3],
        };
        const d2 = dot4(residual, residual);
        if (d2 > max_d2) {
            max_d2 = d2;
            v3 = idx;
        }
    }

    if (max_d2 < 1e-30) return error.DegenerateInput;

    // v4: furthest from hyperplane of (v0,v1,v2,v3)
    const centroid = Vec4{
        (points[v0][0] + points[v1][0] + points[v2][0] + points[v3][0]) * 0.25,
        (points[v0][1] + points[v1][1] + points[v2][1] + points[v3][1]) * 0.25,
        (points[v0][2] + points[v1][2] + points[v2][2] + points[v3][2]) * 0.25,
        (points[v0][3] + points[v1][3] + points[v2][3] + points[v3][3]) * 0.25,
    };
    const hp = computeHyperplane(points, .{ v0, v1, v2, v3 }, centroid);

    var v4: u32 = 0;
    var max_abs: f64 = -1.0;

    for (0..n) |i| {
        const idx: u32 = @intCast(i);
        if (idx == v0 or idx == v1 or idx == v2 or idx == v3) continue;
        const d = @abs(dot4(hp.normal, points[i]) + hp.offset);
        if (d > max_abs) {
            max_abs = d;
            v4 = idx;
        }
    }

    if (max_abs < 1e-15) return error.DegenerateInput;

    return .{ v0, v1, v2, v3, v4 };
}

// ===== Ridge utilities =====

/// Find which ridge position in facet fi corresponds to the shared ridge with fj.
/// Ridge i = all vertices except vertices[i].
fn findSharedRidge(facets: []const Facet, fi: u32, fj: u32) ?u8 {
    const fv = facets[fi].vertices;
    const ov = facets[fj].vertices;
    for (0..4) |i| {
        var shared: u8 = 0;
        for (0..4) |j| {
            if (j == i) continue;
            for (0..4) |k| {
                if (fv[j] == ov[k]) {
                    shared += 1;
                    break;
                }
            }
        }
        if (shared == 3) return @intCast(i);
    }
    return null;
}

// ===== Hull builder =====

pub fn buildHull(allocator: Allocator, points: []const Vec4) !HullResult {
    const n: u32 = @intCast(points.len);
    if (n < 5) return error.InsufficientPoints;

    // Distance tolerance (matches qhull's DISTround model)
    var max_coord: f64 = 0.0;
    for (points) |p| {
        for (0..4) |d| {
            const a = @abs(p[d]);
            if (a > max_coord) max_coord = a;
        }
    }
    const eps = math.floatEps(f64);
    const dist_round = eps * (8.08 * max_coord + max_coord);
    const merge_tol = 4.0 * dist_round;

    // ---- Build initial 4-simplex ----
    const simplex = try findInitialSimplex(points);

    var interior = Vec4{ 0, 0, 0, 0 };
    for (simplex) |si| {
        for (0..4) |d| interior[d] += points[si][d];
    }
    for (0..4) |d| interior[d] /= 5.0;

    var facets: ArrayList(Facet) = .empty;
    defer facets.deinit(allocator);

    // 5 facets of the 4-simplex (face i = all vertices except simplex[i])
    for (0..5) |skip| {
        var verts: [4]u32 = undefined;
        var vi: usize = 0;
        for (0..5) |j| {
            if (j == skip) continue;
            verts[vi] = simplex[j];
            vi += 1;
        }
        const hp = computeHyperplane(points, verts, interior);
        try facets.append(allocator, .{
            .vertices = verts,
            .normal = hp.normal,
            .offset = hp.offset,
            .neighbors = .{ NO_INDEX, NO_INDEX, NO_INDEX, NO_INDEX },
            .deleted = false,
        });
    }

    // Connect initial facet neighbors
    for (0..5) |i| {
        for (i + 1..5) |j| {
            const fi: u32 = @intCast(i);
            const fj: u32 = @intCast(j);
            if (findSharedRidge(facets.items, fi, fj)) |ri| {
                if (findSharedRidge(facets.items, fj, fi)) |rj| {
                    facets.items[fi].neighbors[ri] = fj;
                    facets.items[fj].neighbors[rj] = fi;
                }
            }
        }
    }

    // ---- Per-point assignment: which facet each point is "outside" of ----
    // point_facet[i] = facet index this point is assigned to, or NO_INDEX
    const point_facet = try allocator.alloc(u32, n);
    defer allocator.free(point_facet);
    @memset(point_facet, NO_INDEX);

    // Assign non-simplex points to their best (furthest) facet
    for (0..n) |pi| {
        var is_simplex = false;
        for (simplex) |si| {
            if (pi == si) {
                is_simplex = true;
                break;
            }
        }
        if (is_simplex) continue;

        var best_f: u32 = NO_INDEX;
        var best_d: f64 = dist_round;
        for (facets.items, 0..) |f, fi| {
            const d = distToFacet(f, points[pi]);
            if (d > best_d) {
                best_d = d;
                best_f = @intCast(fi);
            }
        }
        point_facet[pi] = best_f;
    }

    // ---- Main Quickhull loop ----
    var visible_set = ArrayList(u32).empty;
    defer visible_set.deinit(allocator);
    var visit_stack = ArrayList(u32).empty;
    defer visit_stack.deinit(allocator);
    var horizon_buf = ArrayList(HorizonRidge).empty;
    defer horizon_buf.deinit(allocator);
    var new_facets_buf = ArrayList(u32).empty;
    defer new_facets_buf.deinit(allocator);
    var orphan_pts = ArrayList(u32).empty;
    defer orphan_pts.deinit(allocator);

    // Visited flag array for BFS -- hoisted out of the loop to reduce allocation pressure.
    // Reallocated only when facet count exceeds current capacity.
    var visited = try allocator.alloc(bool, facets.items.len);
    defer allocator.free(visited);

    while (true) {
        // Find the facet with the furthest outside point
        var apex: u32 = NO_INDEX;
        var apex_dist: f64 = 0.0;
        var start_facet: u32 = NO_INDEX;

        for (0..n) |pi| {
            const fi = point_facet[pi];
            if (fi == NO_INDEX) continue;
            if (facets.items[fi].deleted) {
                point_facet[pi] = NO_INDEX;
                continue;
            }
            const d = distToFacet(facets.items[fi], points[pi]);
            if (d > apex_dist) {
                apex_dist = d;
                apex = @intCast(pi);
                start_facet = fi;
            }
        }
        if (apex == NO_INDEX) break;

        // Remove apex from outside set
        point_facet[apex] = NO_INDEX;

        // BFS: find all visible facets from apex
        visible_set.clearRetainingCapacity();
        visit_stack.clearRetainingCapacity();

        // Grow visited array if facet count exceeds current capacity
        if (facets.items.len > visited.len) {
            const new_visited = try allocator.alloc(bool, facets.items.len);
            allocator.free(visited);
            visited = new_visited;
        }
        @memset(visited[0..facets.items.len], false);

        visited[start_facet] = true;
        try visit_stack.append(allocator, start_facet);

        while (visit_stack.items.len > 0) {
            const fi = visit_stack.pop().?;
            try visible_set.append(allocator, fi);

            for (facets.items[fi].neighbors) |ni| {
                if (ni == NO_INDEX or ni >= facets.items.len) continue;
                if (visited[ni] or facets.items[ni].deleted) continue;
                const d = distToFacet(facets.items[ni], points[apex]);
                if (d > -merge_tol) {
                    visited[ni] = true;
                    try visit_stack.append(allocator, ni);
                }
            }
        }

        // Find horizon ridges
        horizon_buf.clearRetainingCapacity();
        for (visible_set.items) |vi| {
            for (0..4) |ri| {
                const ni = facets.items[vi].neighbors[ri];
                if (ni == NO_INDEX or ni >= facets.items.len) continue;
                if (facets.items[ni].deleted) continue;
                if (!visited[ni]) {
                    // ni is NOT visible -> this is a horizon ridge
                    var nb_ridge: u8 = 0;
                    for (0..4) |nri| {
                        if (facets.items[ni].neighbors[nri] == vi) {
                            nb_ridge = @intCast(nri);
                            break;
                        }
                    }
                    try horizon_buf.append(allocator, .{
                        .visible_facet = vi,
                        .ridge_pos = @intCast(ri),
                        .neighbor_facet = ni,
                        .neighbor_ridge_pos = nb_ridge,
                    });
                }
            }
        }

        if (horizon_buf.items.len < 4) {
            // Degenerate case: cannot build cone, skip this point
            continue;
        }

        // Collect orphaned outside points from visible facets
        orphan_pts.clearRetainingCapacity();
        for (0..n) |pi| {
            if (point_facet[pi] == NO_INDEX) continue;
            if (visited[point_facet[pi]]) {
                try orphan_pts.append(allocator, @intCast(pi));
                point_facet[pi] = NO_INDEX;
            }
        }

        // Build cone: one new facet per horizon ridge
        new_facets_buf.clearRetainingCapacity();
        for (horizon_buf.items) |hr| {
            const vf = facets.items[hr.visible_facet].vertices;
            var ridge_verts: [3]u32 = undefined;
            var rvi: usize = 0;
            for (0..4) |k| {
                if (k == hr.ridge_pos) continue;
                ridge_verts[rvi] = vf[k];
                rvi += 1;
            }

            const new_verts = [4]u32{ ridge_verts[0], ridge_verts[1], ridge_verts[2], apex };
            const hp = computeHyperplane(points, new_verts, interior);
            const new_fi: u32 = @intCast(facets.items.len);

            try facets.append(allocator, .{
                .vertices = new_verts,
                .normal = hp.normal,
                .offset = hp.offset,
                .neighbors = .{ NO_INDEX, NO_INDEX, NO_INDEX, NO_INDEX },
                .deleted = false,
            });

            // Connect to horizon neighbor
            if (findSharedRidge(facets.items, new_fi, hr.neighbor_facet)) |rp| {
                facets.items[new_fi].neighbors[rp] = hr.neighbor_facet;
                facets.items[hr.neighbor_facet].neighbors[hr.neighbor_ridge_pos] = new_fi;
            }

            try new_facets_buf.append(allocator, new_fi);
        }

        // Connect new facets to each other
        for (new_facets_buf.items, 0..) |fi, i| {
            for (new_facets_buf.items[i + 1 ..]) |fj| {
                if (findSharedRidge(facets.items, fi, fj)) |ri| {
                    if (facets.items[fi].neighbors[ri] == NO_INDEX) {
                        if (findSharedRidge(facets.items, fj, fi)) |rj| {
                            if (facets.items[fj].neighbors[rj] == NO_INDEX) {
                                facets.items[fi].neighbors[ri] = fj;
                                facets.items[fj].neighbors[rj] = fi;
                            }
                        }
                    }
                }
            }
        }

        // Mark visible facets as deleted
        for (visible_set.items) |vi| {
            facets.items[vi].deleted = true;
        }

        // Redistribute orphaned points to new facets
        for (orphan_pts.items) |pi| {
            var best_f: u32 = NO_INDEX;
            var best_d: f64 = dist_round;
            for (new_facets_buf.items) |fi| {
                const d = distToFacet(facets.items[fi], points[pi]);
                if (d > best_d) {
                    best_d = d;
                    best_f = fi;
                }
            }
            point_facet[pi] = best_f;
        }
    }

    // ---- Collect non-deleted facets ----
    var result = ArrayList(Facet).empty;
    defer result.deinit(allocator);

    for (facets.items) |f| {
        if (!f.deleted) {
            try result.append(allocator, f);
        }
    }

    return .{
        .facets = try result.toOwnedSlice(allocator),
        .allocator = allocator,
    };
}

// ===== Tests =====

test "dot4: known values" {
    const a = Vec4{ 1.0, 2.0, 3.0, 4.0 };
    const b = Vec4{ 5.0, 6.0, 7.0, 8.0 };
    try std.testing.expectApproxEqAbs(@as(f64, 70.0), dot4(a, b), 1e-12);
}

test "hyperplane: normal orthogonal to edges" {
    const pts = [_]Vec4{
        .{ 0, 0, 0, 0 },
        .{ 1, 0, 0, 0 },
        .{ 0, 1, 0, 0 },
        .{ 0, 0, 1, 0 },
        .{ 0, 0, 0, 1 },
    };
    const interior = Vec4{ 0.2, 0.2, 0.2, 0.2 };
    const hp = computeHyperplane(&pts, .{ 0, 1, 2, 3 }, interior);

    const e1 = sub4(pts[1], pts[0]);
    const e2 = sub4(pts[2], pts[0]);
    const e3 = sub4(pts[3], pts[0]);

    try std.testing.expectApproxEqAbs(@as(f64, 0.0), dot4(hp.normal, e1), 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), dot4(hp.normal, e2), 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), dot4(hp.normal, e3), 1e-10);
}

test "hyperplane: interior point on negative side" {
    const pts = [_]Vec4{
        .{ 0, 0, 0, 0 },
        .{ 1, 0, 0, 0 },
        .{ 0, 1, 0, 0 },
        .{ 0, 0, 1, 0 },
        .{ 0, 0, 0, 1 },
    };
    const interior = Vec4{ 0.2, 0.2, 0.2, 0.2 };
    const hp = computeHyperplane(&pts, .{ 0, 1, 2, 3 }, interior);
    const d = dot4(hp.normal, interior) + hp.offset;
    try std.testing.expect(d <= 0.0);
}

test "initial simplex: all distinct" {
    const pts = [_]Vec4{
        .{ 1, 1, 1, -0.5 },
        .{ 1, -1, -1, -0.5 },
        .{ -1, 1, -1, -0.5 },
        .{ -1, -1, 1, -0.5 },
        .{ 0, 0, 0, 1.5 },
        .{ 0.1, 0.1, 0.1, 0.0 },
    };
    const simplex = try findInitialSimplex(&pts);
    for (0..5) |i| {
        for (i + 1..5) |j| {
            try std.testing.expect(simplex[i] != simplex[j]);
        }
    }
}

test "buildHull: 4-simplex has 5 facets" {
    const allocator = std.testing.allocator;
    const pts = [_]Vec4{
        .{ 0, 0, 0, 0 },
        .{ 1, 0, 0, 0 },
        .{ 0, 1, 0, 0 },
        .{ 0, 0, 1, 0 },
        .{ 0, 0, 0, 1 },
    };
    var result = try buildHull(allocator, &pts);
    defer result.deinit();
    try std.testing.expectEqual(@as(usize, 5), result.facets.len);
}

test "buildHull: 6 points" {
    const allocator = std.testing.allocator;
    const pts = [_]Vec4{
        .{ 0, 0, 0, 0 },
        .{ 10, 0, 0, 0 },
        .{ 0, 10, 0, 0 },
        .{ 0, 0, 10, 0 },
        .{ 0, 0, 0, 10 },
        .{ 2, 2, 2, 2 }, // interior
    };
    var result = try buildHull(allocator, &pts);
    defer result.deinit();
    // 5 hull vertices, interior point absorbed -> still 5 facets
    try std.testing.expectEqual(@as(usize, 5), result.facets.len);
}

test "buildHull: all points on or inside hull" {
    const allocator = std.testing.allocator;
    var pts: [20]Vec4 = undefined;
    var seed: u64 = 0xdeadbeef;

    for (0..20) |i| {
        for (0..4) |d| {
            seed = seed *% 6364136223846793005 +% 1442695040888963407;
            pts[i][d] = @as(f64, @floatFromInt(seed >> 11)) / @as(f64, 1 << 53) * 10.0;
        }
    }

    var result = try buildHull(allocator, &pts);
    defer result.deinit();

    // Every point should be on or inside every facet (dist <= tolerance)
    for (pts) |p| {
        for (result.facets) |f| {
            const d = distToFacet(f, p);
            try std.testing.expect(d < 1e-6);
        }
    }
}

test "buildHull: 4D cross-polytope" {
    const allocator = std.testing.allocator;
    // 8 vertices of 4D cross-polytope (hyperoctahedron)
    const pts = [_]Vec4{
        .{ 1, 0, 0, 0 },
        .{ -1, 0, 0, 0 },
        .{ 0, 1, 0, 0 },
        .{ 0, -1, 0, 0 },
        .{ 0, 0, 1, 0 },
        .{ 0, 0, -1, 0 },
        .{ 0, 0, 0, 1 },
        .{ 0, 0, 0, -1 },
    };
    var result = try buildHull(allocator, &pts);
    defer result.deinit();

    // 4D cross-polytope has 16 tetrahedral facets
    try std.testing.expectEqual(@as(usize, 16), result.facets.len);
}
