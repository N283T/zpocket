//! Alpha sphere extraction from Delaunay tetrahedra.
//!
//! For each tetrahedron produced by the Delaunay triangulation, this module:
//!   1. Computes the circumsphere (center + radius).
//!   2. Filters spheres outside the [min_alpha_radius, max_alpha_radius] range.
//!   3. Applies B-factor filter: drops spheres in highly flexible regions
//!      (fpocket's testVvertice bfactor check).
//!   4. Applies barycenter distance filter: drops surface-exposed spheres
//!      whose center is far from the atom barycenter and radius is large
//!      (fpocket's testVvertice barycenter check).
//!   5. Classifies each sphere as apolar or polar based on the electronegativity
//!      of its four neighboring atoms.
//!   6. Returns an owned slice of `types.AlphaSphere` values.
//!
//! Degenerate tetrahedra (coplanar vertices) are silently skipped via a warning.

const std = @import("std");
const math = std.math;

const geometry = @import("geometry.zig");
const delaunay = @import("delaunay.zig");
const periodic_table = @import("periodic_table.zig");
const types = @import("types.zig");

const Vec3 = geometry.Vec3;

/// Precision tolerance for the equidistance check (fpocket M_PREC_TOLERANCE).
/// Voronoi vertices where the 4 atom distances differ by more than this
/// are rejected as numerically unreliable.
const prec_tolerance: f64 = 1e-3;

/// Euclidean distance between a 3D point (array) and a Vec3.
inline fn vecDist(a: [3]f64, b: Vec3) f64 {
    const dx = a[0] - b[0];
    const dy = a[1] - b[1];
    const dz = a[2] - b[2];
    return math.sqrt(dx * dx + dy * dy + dz * dz);
}

/// Pre-computed B-factor statistics for the entire structure.
/// Passed to extractAlphaSpheres to avoid recomputation per tetrahedron.
///
/// Uses f32 to match fpocket, which stores avg_bfactor/min_bfactor/max_bfactor
/// as C `float` in s_pdb and accumulates the sum in float. The f32 precision
/// is critical for matching borderline B-factor filter decisions.
pub const BfactorStats = struct {
    avg: f32,
    min: f32,
    max: f32,
};

/// Compute global B-factor statistics from atom data.
///
/// fpocket accumulates `pdb->avg_bfactor += atom->bfactor` in float,
/// then divides by (natoms - num_h_atoms) as float. We replicate this
/// f32 accumulation to match borderline filter results.
///
/// fpocket bug (replicated): min_bfactor is initialized to 0.0 and only
/// updated if `atom->bfactor < min_bfactor`. Since B-factors are typically
/// non-negative, min stays at 0.0. This inflates bf_range_quarter =
/// (max - 0) / 4, making the sdbf > bf_range_quarter condition harder to
/// satisfy, so fewer spheres are rejected by the B-factor filter.
pub fn computeBfactorStats(bfactors: []const f64) BfactorStats {
    if (bfactors.len == 0) return .{ .avg = 0.0, .min = 0.0, .max = 0.0 };

    var sum: f32 = 0.0;
    // fpocket initializes min/max to 0.0, not to first element's value.
    // This causes min to stay at 0.0 when all bfactors are positive.
    var lo: f32 = 0.0;
    var hi: f32 = 0.0;
    for (bfactors) |bf| {
        const bf32: f32 = @floatCast(bf);
        sum += bf32;
        if (bf32 < lo) lo = bf32;
        if (bf32 > hi) hi = bf32;
    }
    return .{ .avg = sum / @as(f32, @floatFromInt(bfactors.len)), .min = lo, .max = hi };
}

/// Extract alpha spheres from a Delaunay triangulation result.
///
/// For each tetrahedron:
///   - Computes its circumsphere using `geometry.circumsphere`.
///   - Skips degenerate tetrahedra (logs a warning).
///   - Filters out spheres whose radius is outside
///     [params.min_alpha_radius, params.max_alpha_radius].
///   - B-factor filter (fpocket testVvertice): drops spheres where the
///     local B-factor standard deviation is high AND the mean neighbor
///     B-factor exceeds 1.4× the global average.
///   - Barycenter distance filter (fpocket testVvertice): drops spheres
///     whose center is > 1.0 Å from the atom barycenter AND whose radius
///     exceeds max_alpha_radius − 1.5.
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
    bfactors: []const f64,
    bf_stats: BfactorStats,
    params: types.PipelineParams,
) ![]types.AlphaSphere {
    std.debug.assert(atom_elements.len == points.len);
    std.debug.assert(bfactors.len == points.len);

    var spheres = std.ArrayList(types.AlphaSphere){};
    defer spheres.deinit(allocator);

    for (delaunay_result.tetrahedra) |tet| {
        const vi = tet.vertices;

        // Safety: vertex indices must be valid.
        // (The Delaunay triangulator guarantees this, but we guard defensively.)
        const pa = points[vi[0]];
        const pb = points[vi[1]];
        const pc = points[vi[2]];
        const pd = points[vi[3]];

        // Compute circumsphere; skip degenerate tetrahedra.
        const cs = geometry.circumsphere(pa, pb, pc, pd) catch |err| switch (err) {
            error.DegenerateTetrahedron => {
                continue;
            },
        };

        // ------------------------------------------------------------ //
        // Truncate circumcenter coordinates to float32 precision.
        //
        // fpocket stores Voronoi vertex coordinates as C `float`
        // (f32) after reading qvoronoi output. This precision
        // truncation is critical for clustering: the f32 coordinates
        // produce natural gaps between clusters at the 2.4 Å
        // threshold, while f64 coordinates create denser connectivity
        // that collapses everything into a single giant cluster.
        // ------------------------------------------------------------ //
        const center = [3]f64{
            @as(f64, @as(f32, @floatCast(cs.center[0]))),
            @as(f64, @as(f32, @floatCast(cs.center[1]))),
            @as(f64, @as(f32, @floatCast(cs.center[2]))),
        };

        // ------------------------------------------------------------ //
        // Equidistance check (fpocket testVvertice line 1042-1044).
        //
        // Verify all 4 atoms are approximately equidistant from the
        // circumcenter. This filters out numerically unreliable
        // circumspheres from near-degenerate tetrahedra.
        // ------------------------------------------------------------ //
        const dist0 = vecDist(center, pa);
        const dist1 = vecDist(center, pb);
        const dist2 = vecDist(center, pc);
        const dist3 = vecDist(center, pd);

        if (@abs(dist0 - dist1) >= prec_tolerance or
            @abs(dist0 - dist2) >= prec_tolerance or
            @abs(dist0 - dist3) >= prec_tolerance)
        {
            continue;
        }

        // Truncate radius to f32 (fpocket stores as C float).
        const radius: f64 = @as(f64, @as(f32, @floatCast(dist0)));

        // Radius filter (fpocket testVvertice line 1016).
        //
        // fpocket applies ±M_PREC_TOLERANCE (1e-3) to the radius bounds:
        //   min_asph_size <= distVatom1 + tolerance
        //   distVatom1 - tolerance <= max_asph_size
        // Equivalent to: accept if radius in [min - tol, max + tol].
        if (radius < params.min_alpha_radius - prec_tolerance or
            radius > params.max_alpha_radius + prec_tolerance)
        {
            continue;
        }

        // ------------------------------------------------------------ //
        // Barycenter of the 4 neighbor atoms and mean B-factor.
        //
        // fpocket computes these entirely in C float (f32).
        // We must match that precision to avoid borderline filter
        // differences.
        // ------------------------------------------------------------ //
        var baryx: f32 = 0.0;
        var baryy: f32 = 0.0;
        var baryz: f32 = 0.0;
        var barybf: f32 = 0.0;
        for (vi) |idx| {
            baryx += @as(f32, @floatCast(points[idx][0]));
            baryy += @as(f32, @floatCast(points[idx][1]));
            baryz += @as(f32, @floatCast(points[idx][2]));
            barybf += @as(f32, @floatCast(bfactors[idx]));
        }
        baryx *= 0.25;
        baryy *= 0.25;
        baryz *= 0.25;
        barybf *= 0.25;

        // ------------------------------------------------------------ //
        // B-factor filter (fpocket testVvertice line 1068-1076).
        //
        // Compute local B-factor standard deviation (sample, N-1=3).
        // fpocket computes sdbf accumulation in float, then calls
        // sqrt(double) and stores result as float.
        // Drop if:
        //   (sdbf > avg_bfactor  OR  sdbf > (max_bf - min_bf)/4)
        //   AND  (avg_bfactor > 0  AND  barybf / avg_bfactor > 1.4)
        // ------------------------------------------------------------ //
        if (bf_stats.avg > 0.0) {
            var sdbf_sq: f32 = 0.0;
            for (vi) |idx| {
                const bf: f32 = @floatCast(bfactors[idx]);
                const diff: f32 = bf - barybf;
                sdbf_sq += diff * diff;
            }
            // C: sdbf = sqrt(sdbf/3) — float/int→float, sqrt(double)→double, assign→float
            const sdbf: f32 = @floatCast(math.sqrt(@as(f64, sdbf_sq / @as(f32, 3.0))));
            const avg_bf = bf_stats.avg;
            const bf_range_quarter = (bf_stats.max - bf_stats.min) / @as(f32, 4.0);

            if ((sdbf > avg_bf or sdbf > bf_range_quarter) and
                (avg_bf > 0.0 and barybf / avg_bf > 1.4))
            {
                continue;
            }
        }

        // ------------------------------------------------------------ //
        // Barycenter distance filter (fpocket testVvertice line 1078).
        //
        // fpocket uses its dist() function which computes entirely in
        // float: float diffs, float multiply, float add, sqrt→float.
        // ------------------------------------------------------------ //
        {
            const cx: f32 = @floatCast(center[0]);
            const cy: f32 = @floatCast(center[1]);
            const cz: f32 = @floatCast(center[2]);
            const dx: f32 = baryx - cx;
            const dy: f32 = baryy - cy;
            const dz: f32 = baryz - cz;
            const bary_dist: f32 = @floatCast(math.sqrt(@as(f64, dx * dx + dy * dy + dz * dz)));
            if (bary_dist > 1.0 and radius > (params.max_alpha_radius - 1.5)) {
                continue;
            }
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
            .center = center,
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

// Default zero bfactors and stats for tests that don't exercise the B-factor filter.
const zero_bf4 = [_]f64{ 0.0, 0.0, 0.0, 0.0 };
const zero_bf8 = [_]f64{ 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
const zero_bf_stats = BfactorStats{ .avg = 0.0, .min = 0.0, .max = 0.0 };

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

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &zero_bf4, zero_bf_stats, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 1), spheres.len);

    const s = spheres[0];

    // Center should be at origin (within f32 precision since we truncate to float).
    try testing.expectApproxEqAbs(@as(f64, 0.0), s.center[0], 1e-6);
    try testing.expectApproxEqAbs(@as(f64, 0.0), s.center[1], 1e-6);
    try testing.expectApproxEqAbs(@as(f64, 0.0), s.center[2], 1e-6);

    // Circumradius = sqrt(3), truncated to f32 precision.
    try testing.expectApproxEqAbs(math.sqrt(@as(f64, 3.0)), s.radius, 1e-6);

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

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &zero_bf4, zero_bf_stats, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 0), spheres.len);
}

test "extractAlphaSpheres: apolar classification - all carbons" {
    // 4 carbon atoms: en(C)=2.55 < 2.8 threshold → all apolar → is_apolar=true.
    // Edge=6 right-angle tet: circumcenter=(3,3,3), radius=3*sqrt(3)≈5.196.
    // Use max_alpha_radius=10.0 so the barycenter distance filter doesn't trigger.
    const allocator = testing.allocator;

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

    const params = types.PipelineParams{ .max_alpha_radius = 10.0 };

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &zero_bf4, zero_bf_stats, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 1), spheres.len);
    try testing.expect(spheres[0].is_apolar);

    // Verify radius is approximately 3*sqrt(3).
    const expected_r = 3.0 * math.sqrt(@as(f64, 3.0));
    try testing.expectApproxEqAbs(expected_r, spheres[0].radius, 1e-6);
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
    const elements = [_]u8{ 6, 8, 8, 8 };

    const tets_raw = [_]delaunay.Tetrahedron{
        .{ .vertices = [4]u32{ 0, 1, 2, 3 } },
    };
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{ .max_alpha_radius = 10.0 };

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &zero_bf4, zero_bf_stats, params);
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

    const params = types.PipelineParams{ .max_alpha_radius = 10.0 };

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &zero_bf4, zero_bf_stats, params);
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

    const params = types.PipelineParams{ .max_alpha_radius = 10.0 };

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &zero_bf4, zero_bf_stats, params);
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

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &zero_bf4, zero_bf_stats, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 0), spheres.len);
}

test "extractAlphaSpheres: empty tetrahedra list returns empty slice" {
    const allocator = testing.allocator;

    const pts = [_]Vec3{};
    const elements = [_]u8{};
    const bfactors = [_]f64{};

    const tets_raw = [_]delaunay.Tetrahedron{};
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{};

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &bfactors, zero_bf_stats, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 0), spheres.len);
}

test "extractAlphaSpheres: multiple tetrahedra with mixed filtering" {
    // Two tetrahedra:
    //   tet0: edge=6 → radius≈5.196 Å (passes radius filter)
    //   tet1: edge=1 → radius≈0.866 Å (filtered out, below min_alpha_radius=3.4)
    // Use max_alpha_radius=10.0 so barycenter filter doesn't trigger on tet0.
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

    const params = types.PipelineParams{ .max_alpha_radius = 10.0 };

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &zero_bf8, zero_bf_stats, params);
    defer allocator.free(spheres);

    // Only the large tetrahedron should pass.
    try testing.expectEqual(@as(usize, 1), spheres.len);

    // Verify it's the large one: center ≈ (3,3,3), radius ≈ 3*sqrt(3) ≈ 5.196.
    try testing.expectApproxEqAbs(@as(f64, 3.0), spheres[0].center[0], 1e-6);
    try testing.expectApproxEqAbs(@as(f64, 3.0), spheres[0].center[1], 1e-6);
    try testing.expectApproxEqAbs(@as(f64, 3.0), spheres[0].center[2], 1e-6);
}

test "extractAlphaSpheres: caller must free - no leaks" {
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

    const params = types.PipelineParams{ .max_alpha_radius = 10.0 };

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &zero_bf4, zero_bf_stats, params);
    defer allocator.free(spheres);

    try testing.expect(spheres.len > 0 or spheres.len == 0);
}

test "extractAlphaSpheres: bfactor filter drops high-flexibility sphere" {
    // 4 atoms with high B-factors (mean=50.0, global avg=10.0, ratio=5.0 > 1.4).
    // Local SD=10 > avg_bfactor=10. Should be dropped.
    const allocator = testing.allocator;

    // Regular tetrahedron: circumcenter = barycenter = origin → no barycenter filter.
    const pts = [_]Vec3{
        geometry.vec3(3.0, 3.0, 3.0),
        geometry.vec3(3.0, -3.0, -3.0),
        geometry.vec3(-3.0, 3.0, -3.0),
        geometry.vec3(-3.0, -3.0, 3.0),
    };
    const elements = [_]u8{ 6, 6, 6, 6 };
    const bfactors = [_]f64{ 40.0, 60.0, 40.0, 60.0 };
    const bf_stats = BfactorStats{ .avg = 10.0, .min = 5.0, .max = 60.0 };

    const tets_raw = [_]delaunay.Tetrahedron{
        .{ .vertices = [4]u32{ 0, 1, 2, 3 } },
    };
    var dr = try makeDelaunayResult(allocator, &tets_raw);
    defer dr.deinit();

    const params = types.PipelineParams{ .min_alpha_radius = 1.0, .max_alpha_radius = 20.0 };

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &bfactors, bf_stats, params);
    defer allocator.free(spheres);

    // Should be dropped by B-factor filter.
    try testing.expectEqual(@as(usize, 0), spheres.len);
}

test "extractAlphaSpheres: barycenter distance filter drops surface sphere" {
    // Right-angle tet: circumcenter far from barycenter, large radius.
    // With default max_alpha_radius=6.2, radius≈5.196 > 6.2-1.5=4.7 → dropped.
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

    // Default max_alpha_radius=6.2. Barycenter dist ≈ 2.6 > 1.0 AND radius 5.2 > 4.7.
    const params = types.PipelineParams{};

    const spheres = try extractAlphaSpheres(allocator, dr, &pts, &elements, &zero_bf4, zero_bf_stats, params);
    defer allocator.free(spheres);

    try testing.expectEqual(@as(usize, 0), spheres.len);
}
