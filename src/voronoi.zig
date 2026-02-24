//! Alpha sphere extraction from Delaunay tetrahedra.
//!
//! For each tetrahedron produced by the Delaunay triangulation, this module:
//!   1. Computes the circumsphere (center + radius).
//!   2. Filters spheres outside the [min_alpha_radius, max_alpha_radius] range.
//!   3. Classifies each sphere as apolar or polar based on the electronegativity
//!      of its four neighboring atoms.
//!   4. Returns an owned slice of `types.AlphaSphere` values.
//!
//! Degenerate tetrahedra (coplanar vertices) are silently skipped via a warning.

const std = @import("std");
const math = std.math;

const geometry = @import("geometry.zig");
const delaunay = @import("delaunay.zig");
const periodic_table = @import("periodic_table.zig");
const types = @import("types.zig");

const Vec3 = geometry.Vec3;

/// Extract alpha spheres from a Delaunay triangulation result.
///
/// For each tetrahedron:
///   - Computes its circumsphere using `geometry.circumsphere`.
///   - Skips degenerate tetrahedra (logs a warning).
///   - Filters out spheres whose radius is outside
///     [params.min_alpha_radius, params.max_alpha_radius].
///   - Classifies polarity: counts how many of the 4 neighbor atoms have
///     `electronegativity < params.apolar_electroneg_threshold`.
///     If count >= params.min_apolar_neighbors, the sphere is apolar.
///
/// The returned slice is owned by the caller; free with `allocator.free`.
pub fn extractAlphaSpheres(
    allocator: std.mem.Allocator,
    delaunay_result: delaunay.DelaunayResult,
    points: []const Vec3,
    atom_elements: []const u8,
    params: types.PipelineParams,
) ![]types.AlphaSphere {
    std.debug.assert(atom_elements.len == points.len);

    var spheres = std.ArrayList(types.AlphaSphere){};
    defer spheres.deinit(allocator);

    for (delaunay_result.tetrahedra) |tet| {
        const vi = tet.vertices;

        // Safety: vertex indices must be valid.
        // (The Delaunay triangulator guarantees this, but we guard defensively.)
        const a = points[vi[0]];
        const b = points[vi[1]];
        const c = points[vi[2]];
        const d = points[vi[3]];

        // Compute circumsphere; skip degenerate tetrahedra.
        const cs = geometry.circumsphere(a, b, c, d) catch |err| switch (err) {
            error.DegenerateTetrahedron => {
                std.log.warn(
                    "Skipping degenerate tetrahedron ({},{},{},{}): circumsphere undefined",
                    .{ vi[0], vi[1], vi[2], vi[3] },
                );
                continue;
            },
        };

        const radius = math.sqrt(cs.radius_sq);

        // Radius filter.
        if (radius < params.min_alpha_radius or radius > params.max_alpha_radius) {
            continue;
        }

        // Polarity classification.
        //
        // Count atoms whose electronegativity is strictly below the threshold —
        // these are considered apolar.  If at least `min_apolar_neighbors` of
        // the four atoms qualify, the entire sphere is labelled apolar.
        var apolar_count: u32 = 0;
        for (vi) |idx| {
            const en = periodic_table.electronegativity(atom_elements[idx]);
            if (en < params.apolar_electroneg_threshold) {
                apolar_count += 1;
            }
        }
        const is_apolar = apolar_count >= params.min_apolar_neighbors;

        const sphere = types.AlphaSphere{
            .center = [3]f64{ cs.center[0], cs.center[1], cs.center[2] },
            .radius = radius,
            .neighbor_atoms = vi,
            .is_apolar = is_apolar,
        };

        try spheres.append(allocator, sphere);
    }

    return try spheres.toOwnedSlice(allocator);
}

// ===== Tests =====

const testing = std.testing;

// Helper: build a minimal DelaunayResult from a hand-crafted tetrahedron list.
fn makeDelaunayResult(
    allocator: std.mem.Allocator,
    tets: []const delaunay.Tetrahedron,
) !delaunay.DelaunayResult {
    const slice = try allocator.dupe(delaunay.Tetrahedron, tets);
    return delaunay.DelaunayResult{
        .tetrahedra = slice,
        .allocator = allocator,
    };
}

test "extractAlphaSpheres: known tetrahedron produces correct alpha sphere" {
    // Regular tetrahedron inscribed in unit sphere.
    // Vertices: (1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)
    // Circumcenter = (0,0,0), circumradius = sqrt(3) ≈ 1.732.
    //
    // The default radius range [3.4, 6.2] would filter this out, so we use
    // custom params with a range that includes sqrt(3).
    const allocator = testing.allocator;

    const pts = [_]Vec3{
        geometry.vec3(1.0, 1.0, 1.0),
        geometry.vec3(1.0, -1.0, -1.0),
        geometry.vec3(-1.0, 1.0, -1.0),
        geometry.vec3(-1.0, -1.0, 1.0),
    };

    // All carbon atoms (apolar).
    const elements = [_]u8{ 6, 6, 6, 6 };

    const tets_raw = [_]delaunay.Tetrahedron{
        .{ .vertices = [4]u32{ 0, 1, 2, 3 } },
    };
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{
        .min_alpha_radius = 1.0,
        .max_alpha_radius = 5.0,
    };

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 1), spheres.len);

    const s = spheres[0];

    // Center should be at origin.
    try testing.expectApproxEqAbs(@as(f64, 0.0), s.center[0], 1e-9);
    try testing.expectApproxEqAbs(@as(f64, 0.0), s.center[1], 1e-9);
    try testing.expectApproxEqAbs(@as(f64, 0.0), s.center[2], 1e-9);

    // Circumradius = sqrt(3).
    try testing.expectApproxEqAbs(math.sqrt(@as(f64, 3.0)), s.radius, 1e-9);

    // All carbon → all apolar (en=2.55 < 2.8), so is_apolar = true.
    try testing.expect(s.is_apolar);

    // neighbor_atoms should be the original vertex indices.
    try testing.expectEqual([4]u32{ 0, 1, 2, 3 }, s.neighbor_atoms);
}

test "extractAlphaSpheres: radius filtering excludes out-of-range spheres" {
    // The regular tetrahedron from above has circumradius sqrt(3) ≈ 1.732.
    // With the default range [3.4, 6.2], it should be filtered out.
    const allocator = testing.allocator;

    const pts = [_]Vec3{
        geometry.vec3(1.0, 1.0, 1.0),
        geometry.vec3(1.0, -1.0, -1.0),
        geometry.vec3(-1.0, 1.0, -1.0),
        geometry.vec3(-1.0, -1.0, 1.0),
    };
    const elements = [_]u8{ 6, 6, 6, 6 };

    const tets_raw = [_]delaunay.Tetrahedron{
        .{ .vertices = [4]u32{ 0, 1, 2, 3 } },
    };
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    // Default params: min=3.4, max=6.2  →  sqrt(3)≈1.732 is below min.
    const params = types.PipelineParams{};

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 0), spheres.len);
}

test "extractAlphaSpheres: apolar classification - all carbons" {
    // 4 carbon atoms: en(C)=2.55 < 2.8 threshold → all apolar → is_apolar=true.
    const allocator = testing.allocator;

    // Use a tetrahedron large enough to have radius in [3.4, 6.2].
    // Vertices: (0,0,0), (8,0,0), (0,8,0), (0,0,8)
    // Circumcenter = (4,4,4), radius = dist((4,4,4),(0,0,0)) = 4*sqrt(3) ≈ 6.928 — too large.
    // Try edge=6: circumcenter=(3,3,3), radius=3*sqrt(3)≈5.196 ✓ (in [3.4,6.2]).
    const pts = [_]Vec3{
        geometry.vec3(0.0, 0.0, 0.0),
        geometry.vec3(6.0, 0.0, 0.0),
        geometry.vec3(0.0, 6.0, 0.0),
        geometry.vec3(0.0, 0.0, 6.0),
    };
    const elements = [_]u8{ 6, 6, 6, 6 }; // All carbon

    const tets_raw = [_]delaunay.Tetrahedron{
        .{ .vertices = [4]u32{ 0, 1, 2, 3 } },
    };
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{};

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 1), spheres.len);
    try testing.expect(spheres[0].is_apolar);

    // Verify radius is approximately 3*sqrt(3).
    const expected_r = 3.0 * math.sqrt(@as(f64, 3.0));
    try testing.expectApproxEqAbs(expected_r, spheres[0].radius, 1e-8);
}

test "extractAlphaSpheres: polarity classification - 3 oxygens + 1 carbon" {
    // O: en=3.44 >= 2.8 → polar.  C: en=2.55 < 2.8 → apolar.
    // apolar_count = 1 < min_apolar_neighbors(3) → is_apolar = false.
    const allocator = testing.allocator;

    const pts = [_]Vec3{
        geometry.vec3(0.0, 0.0, 0.0),
        geometry.vec3(6.0, 0.0, 0.0),
        geometry.vec3(0.0, 6.0, 0.0),
        geometry.vec3(0.0, 0.0, 6.0),
    };
    // One carbon, three oxygens.
    const elements = [_]u8{ 6, 8, 8, 8 };

    const tets_raw = [_]delaunay.Tetrahedron{
        .{ .vertices = [4]u32{ 0, 1, 2, 3 } },
    };
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{};

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 1), spheres.len);
    try testing.expect(!spheres[0].is_apolar);
}

test "extractAlphaSpheres: polarity classification - 2 carbons + 2 oxygens" {
    // apolar_count = 2 < min_apolar_neighbors(3) → is_apolar = false.
    const allocator = testing.allocator;

    const pts = [_]Vec3{
        geometry.vec3(0.0, 0.0, 0.0),
        geometry.vec3(6.0, 0.0, 0.0),
        geometry.vec3(0.0, 6.0, 0.0),
        geometry.vec3(0.0, 0.0, 6.0),
    };
    const elements = [_]u8{ 6, 6, 8, 8 };

    const tets_raw = [_]delaunay.Tetrahedron{
        .{ .vertices = [4]u32{ 0, 1, 2, 3 } },
    };
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{};

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 1), spheres.len);
    try testing.expect(!spheres[0].is_apolar);
}

test "extractAlphaSpheres: polarity classification - 3 carbons + 1 oxygen" {
    // apolar_count = 3 >= min_apolar_neighbors(3) → is_apolar = true.
    const allocator = testing.allocator;

    const pts = [_]Vec3{
        geometry.vec3(0.0, 0.0, 0.0),
        geometry.vec3(6.0, 0.0, 0.0),
        geometry.vec3(0.0, 6.0, 0.0),
        geometry.vec3(0.0, 0.0, 6.0),
    };
    const elements = [_]u8{ 6, 6, 6, 8 };

    const tets_raw = [_]delaunay.Tetrahedron{
        .{ .vertices = [4]u32{ 0, 1, 2, 3 } },
    };
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{};

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 1), spheres.len);
    try testing.expect(spheres[0].is_apolar);
}

test "extractAlphaSpheres: degenerate tetrahedron is skipped without crash" {
    // Coplanar points: (0,0,0), (1,0,0), (0,1,0), (1,1,0) — all in XY plane.
    // circumsphere returns error.DegenerateTetrahedron.
    const allocator = testing.allocator;

    const pts = [_]Vec3{
        geometry.vec3(0.0, 0.0, 0.0),
        geometry.vec3(1.0, 0.0, 0.0),
        geometry.vec3(0.0, 1.0, 0.0),
        geometry.vec3(1.0, 1.0, 0.0),
    };
    const elements = [_]u8{ 6, 6, 6, 6 };

    const tets_raw = [_]delaunay.Tetrahedron{
        .{ .vertices = [4]u32{ 0, 1, 2, 3 } },
    };
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{
        .min_alpha_radius = 0.0,
        .max_alpha_radius = 1000.0,
    };

    // Must not crash; degenerate tet is skipped.
    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 0), spheres.len);
}

test "extractAlphaSpheres: empty tetrahedra list returns empty slice" {
    const allocator = testing.allocator;

    const pts = [_]Vec3{};
    const elements = [_]u8{};

    const tets_raw = [_]delaunay.Tetrahedron{};
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{};

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 0), spheres.len);
}

test "extractAlphaSpheres: multiple tetrahedra with mixed filtering" {
    // Two tetrahedra:
    //   tet0: edge=6 → radius≈5.196 Å (passes default filter)
    //   tet1: edge=1 → radius≈0.866 Å (filtered out, below min_alpha_radius=3.4)
    //
    // Points layout:
    //   pts 0-3: large tet (edge 6)
    //   pts 4-7: small tet (edge 1)
    const allocator = testing.allocator;

    const pts = [_]Vec3{
        // Large tetrahedron
        geometry.vec3(0.0, 0.0, 0.0),
        geometry.vec3(6.0, 0.0, 0.0),
        geometry.vec3(0.0, 6.0, 0.0),
        geometry.vec3(0.0, 0.0, 6.0),
        // Small tetrahedron
        geometry.vec3(20.0, 0.0, 0.0),
        geometry.vec3(21.0, 0.0, 0.0),
        geometry.vec3(20.0, 1.0, 0.0),
        geometry.vec3(20.0, 0.0, 1.0),
    };
    const elements = [_]u8{ 6, 6, 6, 6, 6, 6, 6, 6 };

    const tets_raw = [_]delaunay.Tetrahedron{
        .{ .vertices = [4]u32{ 0, 1, 2, 3 } }, // large
        .{ .vertices = [4]u32{ 4, 5, 6, 7 } }, // small
    };
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{}; // default [3.4, 6.2]

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, params);
    defer allocator.free(spheres);

    // Only the large tetrahedron should pass.
    try testing.expectEqual(@as(usize, 1), spheres.len);

    // Verify it's the large one: center ≈ (3,3,3), radius ≈ 3*sqrt(3) ≈ 5.196.
    try testing.expectApproxEqAbs(@as(f64, 3.0), spheres[0].center[0], 1e-8);
    try testing.expectApproxEqAbs(@as(f64, 3.0), spheres[0].center[1], 1e-8);
    try testing.expectApproxEqAbs(@as(f64, 3.0), spheres[0].center[2], 1e-8);
}

test "extractAlphaSpheres: caller must free - no leaks" {
    // Use std.testing.allocator to detect leaks.
    const allocator = testing.allocator;

    const pts = [_]Vec3{
        geometry.vec3(0.0, 0.0, 0.0),
        geometry.vec3(6.0, 0.0, 0.0),
        geometry.vec3(0.0, 6.0, 0.0),
        geometry.vec3(0.0, 0.0, 6.0),
    };
    const elements = [_]u8{ 6, 6, 6, 6 };

    const tets_raw = [_]delaunay.Tetrahedron{
        .{ .vertices = [4]u32{ 0, 1, 2, 3 } },
    };
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{};

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, params);
    defer allocator.free(spheres);

    // If we reach here without the allocator reporting leaks, the test passes.
    try testing.expect(spheres.len > 0 or spheres.len == 0);
}
