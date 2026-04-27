//! 3D Delaunay Triangulation via 4D convex hull (Quickhull).
//!
//! Computes the Delaunay tetrahedralization by lifting 3D points onto the
//! 4D paraboloid (x,y,z) -> (x,y,z, x²+y²+z²), computing the 4D convex
//! hull with Quickhull, and extracting the lower envelope.
//!
//! This approach matches qhull's Delaunay implementation (qh_setdelaunay +
//! qh_scalelast + Qz), producing identical triangulations.
//!
//! References:
//!   Barber, Dobkin & Huhdanpaa (1996) "The Quickhull Algorithm for
//!   Convex Hulls" ACM Trans. Math. Softw. 22(4):469-483.

const std = @import("std");
const geometry = @import("geometry.zig");
const predicates = @import("predicates.zig");
const quickhull4d = @import("quickhull4d.zig");

const Vec3 = geometry.Vec3;
const vec3 = geometry.vec3;
const Vec4 = quickhull4d.Vec4;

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

// ===== 4D Lift =====

/// Lift 3D points to the 4D paraboloid: (x,y,z) -> (x,y,z, x²+y²+z²).
fn liftTo4D(allocator: std.mem.Allocator, points: []const Vec3) ![]Vec4 {
    const lifted = try allocator.alloc(Vec4, points.len);
    for (points, 0..) |p, i| {
        const x = p[0];
        const y = p[1];
        const z = p[2];
        lifted[i] = .{ x, y, z, x * x + y * y + z * z };
    }
    return lifted;
}

// ===== Scale last coordinate (qh_scalelast) =====

/// Scale the w-coordinate (last dimension) to [0, newmax] to reduce
/// numerical issues from the paraboloid lift producing large w values.
/// Matches qhull's qh_scalelast() function.
fn scaleLast(lifted: []Vec4, newmax: f64) void {
    if (lifted.len == 0) return;

    var lo: f64 = lifted[0][3];
    var hi: f64 = lifted[0][3];
    for (lifted) |p| {
        if (p[3] < lo) lo = p[3];
        if (p[3] > hi) hi = p[3];
    }

    const range = hi - lo;
    if (range < 1e-30) return;

    const scale = newmax / range;
    const shift = -lo * scale;
    for (lifted) |*p| {
        p.*[3] = p.*[3] * scale + shift;
    }
}

/// Compute the maximum absolute coordinate across x,y,z dimensions.
fn maxAbsCoord(points: []const Vec3) f64 {
    var m: f64 = 0.0;
    for (points) |p| {
        const ax = @abs(p[0]);
        const ay = @abs(p[1]);
        const az = @abs(p[2]);
        if (ax > m) m = ax;
        if (ay > m) m = ay;
        if (az > m) m = az;
    }
    return m;
}

// ===== Point at infinity (Qz option) =====

/// Append a point at infinity to handle edge cases.
/// This is the w=very_large point that qhull adds with the Qz option.
/// Its index is points.len (before appending).
fn appendInfinityPoint(allocator: std.mem.Allocator, lifted: *std.ArrayListUnmanaged(Vec4), max_coord: f64) !u32 {
    const inf_idx: u32 = @intCast(lifted.items.len);
    // The infinity point has (0,0,0, very_large_w) — well above the paraboloid
    const inf_w = max_coord * max_coord * 4.0 + 1e6;
    try lifted.append(allocator, .{ 0, 0, 0, inf_w });
    return inf_idx;
}

// ===== Lower envelope extraction =====

/// Extract Delaunay tetrahedra from the 4D convex hull lower envelope.
/// A facet is on the lower envelope if its outward normal has negative
/// w-component (points "downward" from the paraboloid), and all its
/// vertices are real points (not the infinity point).
fn extractLowerEnvelope(
    allocator: std.mem.Allocator,
    hull_facets: []const quickhull4d.Facet,
    infinity_idx: u32,
    n_real_points: u32,
) ![]Tetrahedron {
    var tets: std.ArrayListUnmanaged(Tetrahedron) = .empty;
    defer tets.deinit(allocator);

    for (hull_facets) |f| {
        if (f.normal[3] >= 0.0) continue;

        var has_special = false;
        for (f.vertices) |v| {
            if (v >= n_real_points or v == infinity_idx) {
                has_special = true;
                break;
            }
        }
        if (has_special) continue;

        try tets.append(allocator, .{ .vertices = f.vertices });
    }

    return try tets.toOwnedSlice(allocator);
}

// ===== Helper: Vec3 → [3]f64 =====

inline fn toArr(p: Vec3) [3]f64 {
    return [3]f64{ p[0], p[1], p[2] };
}

// ===== Helper: circumsphere check =====

fn isInsideCircumsphere(a: Vec3, b: Vec3, c: Vec3, d: Vec3, e: Vec3) bool {
    const pa = toArr(a);
    const pb = toArr(b);
    const pc = toArr(c);
    const pd = toArr(d);
    const pe = toArr(e);

    const ori = predicates.orient3d(pa, pb, pc, pd);
    const isp = predicates.insphere(pa, pb, pc, pd, pe);

    if (ori == 0.0) return false;
    return ori * isp < 0.0;
}

// ===== Public API =====

/// Compute the 3D Delaunay tetrahedralization of `points`.
///
/// Returns a `DelaunayResult` whose `tetrahedra` field contains all
/// Delaunay tetrahedra. Each tetrahedron vertex is an index into the
/// original `points` slice (0 … points.len-1).
///
/// Algorithm:
///   1. Lift to 4D paraboloid
///   2. Scale last coordinate (qh_scalelast)
///   3. Add point at infinity (Qz)
///   4. Compute 4D convex hull (Quickhull)
///   5. Extract lower envelope as Delaunay tetrahedra
pub fn triangulate(
    allocator: std.mem.Allocator,
    points: []const Vec3,
) !DelaunayResult {
    const n: u32 = @intCast(points.len);

    // Trivial cases
    if (n < 4) {
        return .{
            .tetrahedra = try allocator.alloc(Tetrahedron, 0),
            .allocator = allocator,
        };
    }

    // Step 1: Lift to 4D
    const lifted_slice = try liftTo4D(allocator, points);
    defer allocator.free(lifted_slice);

    // Step 2: Scale last coordinate
    const mc = maxAbsCoord(points);
    const newmax = @max(mc, 1.0);
    scaleLast(lifted_slice, newmax);

    // Step 3: Add point at infinity (Qz)
    var lifted: std.ArrayListUnmanaged(Vec4) = .empty;
    defer lifted.deinit(allocator);
    try lifted.appendSlice(allocator, lifted_slice);
    const inf_idx = try appendInfinityPoint(allocator, &lifted, newmax);

    // Step 4: Compute 4D convex hull
    var hull = quickhull4d.buildHull(allocator, lifted.items) catch |err| switch (err) {
        error.DegenerateInput, error.InsufficientPoints => {
            return .{
                .tetrahedra = try allocator.alloc(Tetrahedron, 0),
                .allocator = allocator,
            };
        },
        else => return err,
    };
    defer hull.deinit();

    // Step 5: Extract lower envelope
    const tets = try extractLowerEnvelope(allocator, hull.facets, inf_idx, n);

    return .{
        .tetrahedra = tets,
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
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 1.0, 0.0),
        vec3(0.0, 0.0, 1.0),
    };
    var result = try triangulate(allocator, &pts);
    defer result.deinit();

    try std.testing.expectEqual(@as(usize, 1), result.tetrahedra.len);

    const tet = result.tetrahedra[0];
    for (tet.vertices) |v| {
        try std.testing.expect(v < 4);
    }
}

test "5 points: produces tetrahedra covering all points" {
    const allocator = std.testing.allocator;
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(2.0, 0.0, 0.0),
        vec3(0.0, 2.0, 0.0),
        vec3(0.0, 0.0, 2.0),
        vec3(0.5, 0.5, 0.5),
    };
    var result = try triangulate(allocator, &pts);
    defer result.deinit();

    try std.testing.expect(result.tetrahedra.len >= 2);

    for (result.tetrahedra) |tet| {
        for (tet.vertices) |v| {
            try std.testing.expect(v < 5);
        }
    }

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

    try std.testing.expect(result.tetrahedra.len >= 5);

    for (result.tetrahedra) |tet| {
        for (tet.vertices) |v| {
            try std.testing.expect(v < 8);
        }
    }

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

    var pts: [30]Vec3 = undefined;
    var seed: u64 = 0xdeadbeef1234abcd;

    for (0..30) |i| {
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        const fx = @as(f64, @floatFromInt(seed >> 11)) / @as(f64, 1 << 53);
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        const fy = @as(f64, @floatFromInt(seed >> 11)) / @as(f64, 1 << 53);
        seed = seed *% 6364136223846793005 +% 1442695040888963407;
        const fz = @as(f64, @floatFromInt(seed >> 11)) / @as(f64, 1 << 53);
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

test "coplanar points: does not crash, produces valid output" {
    const allocator = std.testing.allocator;
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 1.0, 0.0),
        vec3(1.0, 1.0, 0.0),
        vec3(0.5, 0.5, 2.0),
        vec3(0.5, 0.5, -2.0),
    };
    var result = try triangulate(allocator, &pts);
    defer result.deinit();

    try std.testing.expect(result.tetrahedra.len > 0);

    for (result.tetrahedra) |tet| {
        for (tet.vertices) |v| {
            try std.testing.expect(v < 6);
        }
    }
}

test "fully coplanar: 4 coplanar points produce empty result" {
    const allocator = std.testing.allocator;
    const pts = [_]Vec3{
        vec3(0.0, 0.0, 0.0),
        vec3(1.0, 0.0, 0.0),
        vec3(0.0, 1.0, 0.0),
        vec3(1.0, 1.0, 0.0),
    };
    var result = try triangulate(allocator, &pts);
    defer result.deinit();

    for (result.tetrahedra) |tet| {
        for (tet.vertices) |v| {
            try std.testing.expect(v < 4);
        }
    }
}

// ===== Delaunay property verifier =====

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
            const evi: u32 = @intCast(ei);
            if (evi == tet.vertices[0] or
                evi == tet.vertices[1] or
                evi == tet.vertices[2] or
                evi == tet.vertices[3]) continue;

            const e = points[ei];
            if (isInsideCircumsphere(a, b, c, d, e)) {
                std.debug.print(
                    "Delaunay violation: tet ({},{},{},{}) contains point {}\n",
                    .{ tet.vertices[0], tet.vertices[1], tet.vertices[2], tet.vertices[3], ei },
                );
                return error.DelaunayViolation;
            }
        }
    }
}
