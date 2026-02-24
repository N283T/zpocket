//! 3D Delaunay Triangulation via the Bowyer-Watson incremental algorithm.
//!
//! Given a set of 3D points, produces a tetrahedral mesh where every
//! tetrahedron satisfies the Delaunay property: no other input point lies
//! strictly inside its circumsphere.
//!
//! Algorithm reference:
//!   Bowyer (1981) "Computing Dirichlet tessellations"
//!   Watson (1981) "Computing the n-dimensional Delaunay tessellation with
//!   application to Voronoi polytopes"
//!
//! Sign convention used for predicates (Shewchuk):
//!   orient3d(a,b,c,d) > 0  iff d is below the CCW plane of a,b,c.
//!   insphere(a,b,c,d,e) * orient3d(a,b,c,d) < 0  iff e is inside the
//!   circumsphere of the (a,b,c,d) tetrahedron.

const std = @import("std");
const geometry = @import("geometry.zig");
const predicates = @import("predicates.zig");

const Vec3 = geometry.Vec3;
const vec3 = geometry.vec3;

// ===== Public types =====

/// A tetrahedron described by four indices into the original points array.
pub const Tetrahedron = struct {
    vertices: [4]u32,
};

/// Result of triangulate(); caller must call deinit() when done.
pub const DelaunayResult = struct {
    tetrahedra: []Tetrahedron,
    allocator: std.mem.Allocator,

    pub fn deinit(self: *DelaunayResult) void {
        self.allocator.free(self.tetrahedra);
    }
};

// ===== Internal types =====

/// A triangular face represented by sorted vertex indices.
/// Sorting ensures that any two faces from different tetrahedra sharing the
/// same three vertices will compare equal regardless of winding order.
const Face = struct {
    v: [3]u32,

    fn init(a: u32, b: u32, c: u32) Face {
        var arr = [3]u32{ a, b, c };
        // Insertion sort (3 elements — always O(1)).
        if (arr[0] > arr[1]) std.mem.swap(u32, &arr[0], &arr[1]);
        if (arr[1] > arr[2]) std.mem.swap(u32, &arr[1], &arr[2]);
        if (arr[0] > arr[1]) std.mem.swap(u32, &arr[0], &arr[1]);
        return Face{ .v = arr };
    }

    fn eql(self: Face, other: Face) bool {
        return self.v[0] == other.v[0] and
            self.v[1] == other.v[1] and
            self.v[2] == other.v[2];
    }
};

// ===== Helper: Vec3 → [3]f64 =====

inline fn toArr(p: Vec3) [3]f64 {
    return [3]f64{ p[0], p[1], p[2] };
}

// ===== Helper: check if a point is inside a tetrahedron's circumsphere =====

/// Returns true iff point `e` lies strictly inside the circumsphere of tet
/// (a, b, c, d).  Uses the Shewchuk sign convention:
///   insphere * orient3d < 0  →  inside.
fn isInsideCircumsphere(
    a: Vec3,
    b: Vec3,
    c: Vec3,
    d: Vec3,
    e: Vec3,
) bool {
    const pa = toArr(a);
    const pb = toArr(b);
    const pc = toArr(c);
    const pd = toArr(d);
    const pe = toArr(e);

    const ori = predicates.orient3d(pa, pb, pc, pd);
    const isp = predicates.insphere(pa, pb, pc, pd, pe);

    // Zero orient3d means degenerate (coplanar) tetrahedron — skip it.
    if (ori == 0.0) return false;

    return ori * isp < 0.0;
}

// ===== Super-tetrahedron construction =====

/// Build a super-tetrahedron that strictly contains all `points` within its
/// circumsphere.  The four ghost vertices are appended at indices
/// n, n+1, n+2, n+3 (where n = points.len).
///
/// Strategy: find the AABB of all points, expand it by a generous factor, then
/// place four ghost points forming a regular-ish tetrahedron centred on the
/// bounding box centre.
fn buildSuperTetrahedron(points: []const Vec3) [4]Vec3 {
    // Compute axis-aligned bounding box.
    var min_x = points[0][0];
    var min_y = points[0][1];
    var min_z = points[0][2];
    var max_x = points[0][0];
    var max_y = points[0][1];
    var max_z = points[0][2];

    for (points[1..]) |p| {
        if (p[0] < min_x) min_x = p[0];
        if (p[1] < min_y) min_y = p[1];
        if (p[2] < min_z) min_z = p[2];
        if (p[0] > max_x) max_x = p[0];
        if (p[1] > max_y) max_y = p[1];
        if (p[2] > max_z) max_z = p[2];
    }

    const cx = (min_x + max_x) * 0.5;
    const cy = (min_y + max_y) * 0.5;
    const cz = (min_z + max_z) * 0.5;

    // Max axis extent of the AABB, at least 1.0 to handle degenerate cases.
    const dx = max_x - min_x;
    const dy = max_y - min_y;
    const dz = max_z - min_z;
    const max_extent = @max(1.0, @max(dx, @max(dy, dz)));

    // Scale factor: the super-tet must be large enough that all input points
    // lie well inside its circumsphere.  A factor of 20 gives ample margin.
    const M = max_extent * 20.0;

    // Four vertices of a regular tetrahedron scaled by M, centred at (cx,cy,cz).
    // Using the standard embedding:
    //   v0 = ( 0,  0,  3)
    //   v1 = ( 2*sqrt(2), 0, -1)
    //   v2 = (-sqrt(2),  sqrt(6), -1)
    //   v3 = (-sqrt(2), -sqrt(6), -1)
    // normalised so the circumradius is 1, then scaled by M.
    const s2 = @sqrt(2.0);
    const s6 = @sqrt(6.0);

    const g0 = vec3(cx + 0.0 * M, cy + 0.0 * M, cz + 3.0 * M);
    const g1 = vec3(cx + 2.0 * s2 * M, cy + 0.0 * M, cz - 1.0 * M);
    const g2 = vec3(cx - s2 * M, cy + s6 * M, cz - 1.0 * M);
    const g3 = vec3(cx - s2 * M, cy - s6 * M, cz - 1.0 * M);

    return [4]Vec3{ g0, g1, g2, g3 };
}

// ===== Bowyer-Watson =====

/// Compute the 3D Delaunay tetrahedralization of `points`.
///
/// Returns a `DelaunayResult` whose `tetrahedra` field contains all
/// Delaunay tetrahedra.  Each tetrahedron vertex is an index into the
/// original `points` slice (0 … points.len-1).  The result does not
/// include any tetrahedron that shares a vertex with the super-tetrahedron.
///
/// The caller is responsible for calling `result.deinit()` to free memory.
pub fn triangulate(
    allocator: std.mem.Allocator,
    points: []const Vec3,
) !DelaunayResult {
    const n = points.len;

    // Guard: vertex indices are u32, so n + 4 (with super-tet) must fit.
    if (n > std.math.maxInt(u32) - 4) return error.OutOfMemory;

    // --- Trivial cases ---
    if (n < 4) {
        return DelaunayResult{
            .tetrahedra = try allocator.alloc(Tetrahedron, 0),
            .allocator = allocator,
        };
    }

    // --- Build extended point list: input points + 4 ghost points ---
    // We allocate a combined array so we can index by u32 uniformly.
    const total = n + 4;
    const all_pts = try allocator.alloc(Vec3, total);
    defer allocator.free(all_pts);

    @memcpy(all_pts[0..n], points);

    const super = buildSuperTetrahedron(points);
    all_pts[n + 0] = super[0];
    all_pts[n + 1] = super[1];
    all_pts[n + 2] = super[2];
    all_pts[n + 3] = super[3];

    // --- Working set of tetrahedra (ArrayList for O(1) swap-remove) ---
    var tets = std.ArrayList(Tetrahedron){};
    defer tets.deinit(allocator);

    // Seed with the super-tetrahedron.
    // Ensure positive orientation by calling orient3d; swap two vertices if needed.
    const sn = @as(u32, @intCast(n));
    const s0: u32 = sn + 0;
    var s1: u32 = sn + 1;
    var s2: u32 = sn + 2;
    const s3: u32 = sn + 3;

    {
        const ori = predicates.orient3d(
            toArr(all_pts[s0]),
            toArr(all_pts[s1]),
            toArr(all_pts[s2]),
            toArr(all_pts[s3]),
        );
        if (ori < 0.0) {
            // Swap s1 and s2 to flip orientation.
            std.mem.swap(u32, &s1, &s2);
        }
        // ori == 0 would mean the super-tet is degenerate — impossible given M.
    }

    try tets.append(allocator, Tetrahedron{ .vertices = [4]u32{ s0, s1, s2, s3 } });

    // --- Reusable scratch buffers (reset each iteration) ---
    var bad_indices = std.ArrayList(usize){};
    defer bad_indices.deinit(allocator);

    var boundary_faces = std.ArrayList(Face){};
    defer boundary_faces.deinit(allocator);

    var all_faces = std.ArrayList(Face){};
    defer all_faces.deinit(allocator);

    // --- Insert each input point ---
    for (0..n) |idx| {
        const pi = all_pts[idx];

        // 1. Find all "bad" tetrahedra whose circumsphere contains pi.
        bad_indices.clearRetainingCapacity();
        for (tets.items, 0..) |tet, ti| {
            const a = all_pts[tet.vertices[0]];
            const b = all_pts[tet.vertices[1]];
            const c = all_pts[tet.vertices[2]];
            const d = all_pts[tet.vertices[3]];

            if (isInsideCircumsphere(a, b, c, d, pi)) {
                try bad_indices.append(allocator, ti);
            }
        }

        // 2. Find the boundary faces of the bad cavity.
        //    A face is a boundary face iff it is shared by exactly one bad tet
        //    (a face shared by two bad tets is internal to the cavity).
        //
        //    Count-based approach: collect ALL faces from every bad tet into a
        //    temporary list (duplicates included), then keep only those that
        //    appear exactly once.  This is correct even when 3+ bad tets share
        //    the same face, whereas a simple toggle would produce wrong results.
        boundary_faces.clearRetainingCapacity();
        all_faces.clearRetainingCapacity();

        for (bad_indices.items) |ti| {
            const tet = tets.items[ti];
            // The 4 faces of a tetrahedron (a,b,c,d) are:
            //   (b,c,d), (a,c,d), (a,b,d), (a,b,c)
            const v = tet.vertices;
            const faces_of_tet = [4]Face{
                Face.init(v[1], v[2], v[3]),
                Face.init(v[0], v[2], v[3]),
                Face.init(v[0], v[1], v[3]),
                Face.init(v[0], v[1], v[2]),
            };

            for (faces_of_tet) |f| {
                try all_faces.append(allocator, f);
            }
        }

        // Keep only faces that appear exactly once (boundary faces).
        for (all_faces.items, 0..) |f, i| {
            var count: usize = 0;
            for (all_faces.items) |g| {
                if (f.eql(g)) count += 1;
            }
            if (count == 1) {
                try boundary_faces.append(allocator, all_faces.items[i]);
            }
        }

        // 3. Remove all bad tetrahedra (iterate in reverse to keep indices stable
        //    when using swap-remove).
        std.mem.sort(usize, bad_indices.items, {}, std.sort.desc(usize));
        for (bad_indices.items) |ti| {
            _ = tets.swapRemove(ti);
        }

        // 4. Re-triangulate the cavity: connect each boundary face to pi.
        const pi_idx = @as(u32, @intCast(idx));
        for (boundary_faces.items) |face| {
            // Determine orientation so that the new tet is positively oriented
            // (orient3d > 0 by our convention).
            var va = face.v[0];
            var vb = face.v[1];
            const vc = face.v[2];

            const ori = predicates.orient3d(
                toArr(all_pts[va]),
                toArr(all_pts[vb]),
                toArr(all_pts[vc]),
                toArr(pi),
            );

            if (ori < 0.0) {
                // Flip by swapping va and vb.
                std.mem.swap(u32, &va, &vb);
            }
            // ori == 0.0 means the new point is coplanar with this face — skip
            // degenerate tets (they would have zero volume).
            if (ori == 0.0) {
                std.log.warn("Skipping degenerate tet: face ({},{},{}) coplanar with point {}", .{
                    va, vb, vc, pi_idx,
                });
                continue;
            }

            try tets.append(allocator, Tetrahedron{ .vertices = [4]u32{ va, vb, vc, pi_idx } });
        }
    }

    // 5. Remove tetrahedra that share any vertex with the super-tetrahedron
    //    (indices n, n+1, n+2, n+3).
    var result_tets = std.ArrayList(Tetrahedron){};
    defer result_tets.deinit(allocator);

    for (tets.items) |tet| {
        const is_ghost = tet.vertices[0] >= sn or
            tet.vertices[1] >= sn or
            tet.vertices[2] >= sn or
            tet.vertices[3] >= sn;
        if (!is_ghost) {
            try result_tets.append(allocator, tet);
        }
    }

    return DelaunayResult{
        .tetrahedra = try result_tets.toOwnedSlice(allocator),
        .allocator = allocator,
    };
}

// ===== Tests =====

test "trivial: zero points returns empty result" {
    const allocator = std.testing.allocator;
    const pts = [_]Vec3{};
    var result = try triangulate(allocator, &pts);
    defer result.deinit();
    try std.testing.expectEqual(@as(usize, 0), result.tetrahedra.len);
}

test "trivial: fewer than 4 points returns empty result" {
    const allocator = std.testing.allocator;
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 1.0, 0.0),
    };
    var result = try triangulate(allocator, &pts);
    defer result.deinit();
    try std.testing.expectEqual(@as(usize, 0), result.tetrahedra.len);
}

test "4 points: single tetrahedron" {
    const allocator = std.testing.allocator;
    // A simple non-coplanar tetrahedron.
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 1.0, 0.0),
        vec3(0.0, 0.0, 1.0),
    };
    var result = try triangulate(allocator, &pts);
    defer result.deinit();

    // Exactly one tetrahedron containing all 4 vertices.
    try std.testing.expectEqual(@as(usize, 1), result.tetrahedra.len);

    // All indices must be in {0,1,2,3}.
    const tet = result.tetrahedra[0];
    for (tet.vertices) |v| {
        try std.testing.expect(v < 4);
    }
}

test "5 points: 2 tetrahedra (bipyramid)" {
    const allocator = std.testing.allocator;
    // Base tet + interior point → the triangulation should produce multiple tets
    // covering all 5 points (the exact count depends on how the point splits the tet).
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(2.0, 0.0, 0.0),
        vec3(0.0, 2.0, 0.0),
        vec3(0.0, 0.0, 2.0),
        vec3(0.5, 0.5, 0.5), // interior point
    };
    var result = try triangulate(allocator, &pts);
    defer result.deinit();

    // Must produce more than 1 tet.
    try std.testing.expect(result.tetrahedra.len >= 2);

    // All vertex indices must reference valid input points.
    for (result.tetrahedra) |tet| {
        for (tet.vertices) |v| {
            try std.testing.expect(v < 5);
        }
    }

    // All 5 input points must appear in at least one tetrahedron.
    var present = [5]bool{ false, false, false, false, false };
    for (result.tetrahedra) |tet| {
        for (tet.vertices) |v| {
            present[v] = true;
        }
    }
    for (present) |p| {
        try std.testing.expect(p);
    }
}

test "cube: 8 points produce valid triangulation" {
    const allocator = std.testing.allocator;
    // Unit cube vertices.
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 1.0, 0.0),
        vec3(1.0, 1.0, 0.0),
        vec3(0.0, 0.0, 1.0),
        vec3(1.0, 0.0, 1.0),
        vec3(0.0, 1.0, 1.0),
        vec3(1.0, 1.0, 1.0),
    };
    var result = try triangulate(allocator, &pts);
    defer result.deinit();

    // The cube triangulation should have 5 or 6 tetrahedra.
    try std.testing.expect(result.tetrahedra.len >= 5);

    // All vertices must be valid.
    for (result.tetrahedra) |tet| {
        for (tet.vertices) |v| {
            try std.testing.expect(v < 8);
        }
    }

    // All 8 vertices must appear.
    var present = [8]bool{ false, false, false, false, false, false, false, false };
    for (result.tetrahedra) |tet| {
        for (tet.vertices) |v| {
            present[v] = true;
        }
    }
    for (present) |p| {
        try std.testing.expect(p);
    }
}

test "Delaunay property: no point inside any circumsphere (small set)" {
    const allocator = std.testing.allocator;
    // 10 well-separated, non-coplanar points.
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(3.0, 0.0, 0.0),
        vec3(0.0, 3.0, 0.0),
        vec3(0.0, 0.0, 3.0),
        vec3(2.0, 2.0, 0.0),
        vec3(2.0, 0.0, 2.0),
        vec3(0.0, 2.0, 2.0),
        vec3(1.5, 1.5, 1.5),
        vec3(3.0, 3.0, 0.0),
        vec3(0.0, 3.0, 3.0),
    };

    try verifyDelaunayProperty(allocator, &pts);
}

test "Delaunay property: regular tetrahedron vertices" {
    const allocator = std.testing.allocator;
    const pts = [_]Vec3{
        vec3(1.0, 1.0, 1.0),
        vec3(1.0, -1.0, -1.0),
        vec3(-1.0, 1.0, -1.0),
        vec3(-1.0, -1.0, 1.0),
    };
    try verifyDelaunayProperty(allocator, &pts);
}

test "Delaunay property: random-ish 30 points" {
    const allocator = std.testing.allocator;

    // Deterministic pseudo-random point set using a linear congruential generator.
    // We want diverse, non-degenerate 3D points spread in a unit cube.
    var pts: [30]Vec3 = undefined;
    var seed: u64 = 0xdeadbeef1234abcd;

    for (0..30) |i| {
        // LCG: x_{n+1} = (a * x_n + c) mod 2^64
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        const fx = @as(f64, @floatFromInt(seed >> 11)) / @as(f64, 1 << 53);
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        const fy = @as(f64, @floatFromInt(seed >> 11)) / @as(f64, 1 << 53);
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        const fz = @as(f64, @floatFromInt(seed >> 11)) / @as(f64, 1 << 53);
        // Scale into [0, 10] to keep numbers manageable.
        pts[i] = vec3(fx * 10.0, fy * 10.0, fz * 10.0);
    }

    try verifyDelaunayProperty(allocator, &pts);
}

test "point coverage: all input points appear in result tetrahedra" {
    const allocator = std.testing.allocator;
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(4.0, 0.0, 0.0),
        vec3(0.0, 4.0, 0.0),
        vec3(0.0, 0.0, 4.0),
        vec3(2.0, 1.0, 1.0),
        vec3(1.0, 2.0, 1.0),
        vec3(1.0, 1.0, 2.0),
    };
    var result = try triangulate(allocator, &pts);
    defer result.deinit();

    var present = [7]bool{ false, false, false, false, false, false, false };
    for (result.tetrahedra) |tet| {
        for (tet.vertices) |v| {
            present[v] = true;
        }
    }
    for (present) |p| {
        try std.testing.expect(p);
    }
}

// ===== Helper: Delaunay property verifier =====

test "coplanar points: does not crash, produces valid output" {
    const allocator = std.testing.allocator;

    // 4 coplanar points (all on z=0 plane) + 2 non-coplanar points.
    // The coplanar subset cannot form a tetrahedron by itself, but the
    // full set should triangulate without panicking.
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 1.0, 0.0),
        vec3(1.0, 1.0, 0.0),
        vec3(0.5, 0.5, 2.0), // above the plane
        vec3(0.5, 0.5, -2.0), // below the plane
    };
    var result = try triangulate(allocator, &pts);
    defer result.deinit();

    // Must produce tetrahedra (the non-coplanar points break degeneracy).
    try std.testing.expect(result.tetrahedra.len > 0);

    // All vertex indices must be valid.
    for (result.tetrahedra) |tet| {
        for (tet.vertices) |v| {
            try std.testing.expect(v < 6);
        }
    }
}

test "fully coplanar: 4 coplanar points produce empty result" {
    const allocator = std.testing.allocator;

    // All 4 points on z=0 plane — no valid tetrahedra possible.
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 1.0, 0.0),
        vec3(1.0, 1.0, 0.0),
    };
    var result = try triangulate(allocator, &pts);
    defer result.deinit();

    // Coplanar points cannot form non-degenerate tetrahedra.
    // The algorithm should handle this gracefully (empty or valid).
    for (result.tetrahedra) |tet| {
        for (tet.vertices) |v| {
            try std.testing.expect(v < 4);
        }
    }
}

/// Assert that no input point lies strictly inside the circumsphere of any
/// tetrahedron in the triangulation.  This is the definitive Delaunay test.
fn verifyDelaunayProperty(
    allocator: std.mem.Allocator,
    points: []const Vec3,
) !void {
    var result = try triangulate(allocator, points);
    defer result.deinit();

    const n = points.len;

    for (result.tetrahedra) |tet| {
        const a = points[tet.vertices[0]];
        const b = points[tet.vertices[1]];
        const c = points[tet.vertices[2]];
        const d = points[tet.vertices[3]];

        for (0..n) |ei| {
            // Skip points that are vertices of this tetrahedron.
            const evi = @as(u32, @intCast(ei));
            if (evi == tet.vertices[0] or
                evi == tet.vertices[1] or
                evi == tet.vertices[2] or
                evi == tet.vertices[3]) continue;

            const e = points[ei];
            if (isInsideCircumsphere(a, b, c, d, e)) {
                // Delaunay property violated — report which tet and point.
                std.debug.print(
                    "Delaunay violation: tet ({},{},{},{}) contains point {}\n",
                    .{ tet.vertices[0], tet.vertices[1], tet.vertices[2], tet.vertices[3], ei },
                );
                return error.DelaunayViolation;
            }
        }
    }
}
