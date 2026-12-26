//! Principal-Axes Shape Tensor, Convex-Hull Rugosity, Koenderink Shape Index &
//! Curvedness on SAS Points, and Within-Protein Z-Score / Percentile-Rank Statistics.
//!
//! Mathematical invariants formally verified in `proofs/ZpocketProofs/ProfileGeometry.lean`:
//! - Koenderink Shape Index `S(k1, k2) in [-1, 1]`, scale-invariant (`S(c*k1, c*k2) = S(k1, k2)`
//!   for `c > 0`), strictly negative on concave cups (`k1, k2 < 0 => S < 0`).
//! - Koenderink Curvedness `C(k1, k2) = sqrt((k1^2 + k2^2) / 2) >= 0`, homogeneous of degree 1.
//! - Shape-tensor ratios (`elongation`, `flatness`, `anisotropy`) in `[0, 1]` for
//!   `lambda1 >= lambda2 >= lambda3 >= 0`, scale-invariant.
//! - Within-protein Z-score shift/scale invariance (`Z(a*x + b) = Z(x)` for `a > 0`).

const std = @import("std");
const math = std.math;
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const triangulation = @import("triangulation.zig");
const surface_mod = @import("../sasrank/surface.zig");

/// Result of 3x3 symmetric Jacobi eigendecomposition (`lambda[0] >= lambda[1] >= lambda[2]`).
pub const Eigen3 = struct {
    /// Eigenvalues sorted descending: `values[0] >= values[1] >= values[2]`.
    values: [3]f64,
    /// Orthonormal eigenvectors stored as columns (`vectors[col]` is eigenvector `col`).
    vectors: [3][3]f64,
};

/// Principal-axes shape tensor metrics computed from a 3D point cloud.
pub const ShapeTensorMetrics = struct {
    lambda1: f64 = 0.0,
    lambda2: f64 = 0.0,
    lambda3: f64 = 0.0,
    /// `1 - sqrt(lambda2 / lambda1) in [0, 1]` (0 = isotropic/oblate, 1 = needle).
    elongation: f64 = 0.0,
    /// `1 - sqrt(lambda3 / lambda2) in [0, 1]` (0 = isotropic/prolate, 1 = flat disk).
    flatness: f64 = 0.0,
    /// `(lambda1 - lambda3) / (lambda1 + lambda2 + lambda3) in [0, 1]`.
    anisotropy: f64 = 0.0,
};

/// Per-point principal curvature, Koenderink Shape Index, and Curvedness.
pub const PointCurvature = struct {
    k1: f64 = 0.0,
    k2: f64 = 0.0,
    shape_index: f64 = 0.0,
    curvedness: f64 = 0.0,
    valid: bool = false,
};

/// Summary Koenderink curvature descriptors over a pocket's SAS points.
pub const CurvatureSummary = struct {
    shape_index_mean: f64 = 0.0,
    /// 10th percentile of Koenderink Shape Index (concavity tail; more negative = deeper cup).
    shape_index_p10: f64 = 0.0,
    curvedness_mean: f64 = 0.0,
    /// Mean local normal roughness `1 - ||mean_normal||` in `[0, 1]`.
    normal_roughness: f64 = 0.0,
    n_points: u32 = 0,
};

/// Within-protein Z-score and percentile rank summary for a scalar observable.
pub const ZScoreStats = struct {
    raw_mean: f64 = 0.0,
    protein_mean: f64 = 0.0,
    protein_std: f64 = 0.0,
    z_score: f64 = 0.0,
    /// Mid-rank percentile in `[0, 1]` (`0.5` when protein is constant or empty).
    percentile_rank: f64 = 0.5,
};

// ===== 1. 3x3 Symmetric Jacobi Eigendecomposition =====

/// Exact cyclic Jacobi eigendecomposition of a 3x3 real symmetric matrix `a_in`.
/// Returns eigenvalues sorted descending (`values[0] >= values[1] >= values[2]`)
/// and corresponding unit eigenvectors in `vectors[0..3]`.
pub fn jacobiEigen3x3(a_in: [3][3]f64) Eigen3 {
    var a: [3][3]f64 = .{
        .{ a_in[0][0], 0.5 * (a_in[0][1] + a_in[1][0]), 0.5 * (a_in[0][2] + a_in[2][0]) },
        .{ 0.5 * (a_in[0][1] + a_in[1][0]), a_in[1][1], 0.5 * (a_in[1][2] + a_in[2][1]) },
        .{ 0.5 * (a_in[0][2] + a_in[2][0]), 0.5 * (a_in[1][2] + a_in[2][1]), a_in[2][2] },
    };
    // Eigenvectors stored as columns: v[col][row].
    var v: [3][3]f64 = .{
        .{ 1.0, 0.0, 0.0 },
        .{ 0.0, 1.0, 0.0 },
        .{ 0.0, 0.0, 1.0 },
    };

    const pairs = [3][2]usize{ .{ 0, 1 }, .{ 0, 2 }, .{ 1, 2 } };
    for (0..64) |_| {
        const off = @abs(a[0][1]) + @abs(a[0][2]) + @abs(a[1][2]);
        const scale = @abs(a[0][0]) + @abs(a[1][1]) + @abs(a[2][2]);
        if (off <= 1e-15 * @max(scale, 1.0)) break;

        for (pairs) |pair| {
            const p = pair[0];
            const q = pair[1];
            const apq = a[p][q];
            if (@abs(apq) <= 1e-18 * @max(scale, 1.0)) continue;

            const app = a[p][p];
            const aqq = a[q][q];
            const tau = (aqq - app) / (2.0 * apq);
            const t = if (tau >= 0.0)
                1.0 / (tau + @sqrt(1.0 + tau * tau))
            else
                -1.0 / (-tau + @sqrt(1.0 + tau * tau));
            const c = 1.0 / @sqrt(1.0 + t * t);
            const s = t * c;

            a[p][p] = app - t * apq;
            a[q][q] = aqq + t * apq;
            a[p][q] = 0.0;
            a[q][p] = 0.0;

            const r: usize = 3 - p - q;
            const arp = a[r][p];
            const arq = a[r][q];
            const new_arp = c * arp - s * arq;
            const new_arq = s * arp + c * arq;
            a[r][p] = new_arp;
            a[p][r] = new_arp;
            a[r][q] = new_arq;
            a[q][r] = new_arq;

            for (0..3) |k| {
                const vp = v[p][k];
                const vq = v[q][k];
                v[p][k] = c * vp - s * vq;
                v[q][k] = s * vp + c * vq;
            }
        }
    }

    var vals = [3]f64{ a[0][0], a[1][1], a[2][2] };
    // Sort eigenvalues descending with matching eigenvector columns (3-element bubble sort).
    if (vals[0] < vals[1]) {
        std.mem.swap(f64, &vals[0], &vals[1]);
        std.mem.swap([3]f64, &v[0], &v[1]);
    }
    if (vals[1] < vals[2]) {
        std.mem.swap(f64, &vals[1], &vals[2]);
        std.mem.swap([3]f64, &v[1], &v[2]);
    }
    if (vals[0] < vals[1]) {
        std.mem.swap(f64, &vals[0], &vals[1]);
        std.mem.swap([3]f64, &v[0], &v[1]);
    }

    return .{ .values = vals, .vectors = v };
}

// ===== 2. Principal-Axes Shape Tensor & Sphericity =====

/// Compute principal-axes covariance eigenvalues and shape ratios (`elongation`,
/// `flatness`, `anisotropy`) for a 3D point cloud.
pub fn computeShapeTensor(points: []const [3]f64) ShapeTensorMetrics {
    if (points.len < 2) return .{};

    var mean = [3]f64{ 0.0, 0.0, 0.0 };
    var count: usize = 0;
    for (points) |p| {
        if (!math.isFinite(p[0]) or !math.isFinite(p[1]) or !math.isFinite(p[2])) continue;
        mean[0] += p[0];
        mean[1] += p[1];
        mean[2] += p[2];
        count += 1;
    }
    if (count < 2) return .{};
    const inv_n = 1.0 / @as(f64, @floatFromInt(count));
    mean[0] *= inv_n;
    mean[1] *= inv_n;
    mean[2] *= inv_n;

    var cov = [3][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 0.0, 0.0, 0.0 },
        .{ 0.0, 0.0, 0.0 },
    };
    for (points) |p| {
        if (!math.isFinite(p[0]) or !math.isFinite(p[1]) or !math.isFinite(p[2])) continue;
        const dx = p[0] - mean[0];
        const dy = p[1] - mean[1];
        const dz = p[2] - mean[2];
        cov[0][0] += dx * dx;
        cov[0][1] += dx * dy;
        cov[0][2] += dx * dz;
        cov[1][1] += dy * dy;
        cov[1][2] += dy * dz;
        cov[2][2] += dz * dz;
    }
    cov[0][0] *= inv_n;
    cov[0][1] *= inv_n;
    cov[0][2] *= inv_n;
    cov[1][0] = cov[0][1];
    cov[1][1] *= inv_n;
    cov[1][2] *= inv_n;
    cov[2][0] = cov[0][2];
    cov[2][1] = cov[1][2];
    cov[2][2] *= inv_n;

    const eig = jacobiEigen3x3(cov);
    const l1 = @max(0.0, eig.values[0]);
    const l2 = @max(0.0, @min(l1, eig.values[1]));
    const l3 = @max(0.0, @min(l2, eig.values[2]));

    return shapeRatiosFromEigenvalues(l1, l2, l3);
}

/// Pure function mapping sorted non-negative covariance eigenvalues `l1 >= l2 >= l3 >= 0`
/// to `ShapeTensorMetrics` (mirrors `ZpocketProofs.ProfileGeometry`).
pub fn shapeRatiosFromEigenvalues(l1: f64, l2: f64, l3: f64) ShapeTensorMetrics {
    const a1 = @max(0.0, l1);
    const a2 = @max(0.0, @min(a1, l2));
    const a3 = @max(0.0, @min(a2, l3));

    const elongation = if (a1 > 1e-15)
        math.clamp(1.0 - @sqrt(@max(0.0, a2 / a1)), 0.0, 1.0)
    else
        0.0;
    const flatness = if (a2 > 1e-15)
        math.clamp(1.0 - @sqrt(@max(0.0, a3 / a2)), 0.0, 1.0)
    else
        0.0;
    const trace = a1 + a2 + a3;
    const anisotropy = if (trace > 1e-15)
        math.clamp((a1 - a3) / trace, 0.0, 1.0)
    else
        0.0;

    return .{
        .lambda1 = a1,
        .lambda2 = a2,
        .lambda3 = a3,
        .elongation = elongation,
        .flatness = flatness,
        .anisotropy = anisotropy,
    };
}

/// Wadell sphericity `Psi = pi^(1/3) * (6 * V)^(2/3) / A`, cleanly clamped to `(0, 1]`
/// when `V > 0` and `A > 0` (returns `0.0` otherwise).
pub fn calcSphericity(volume: f64, surface_area: f64) f64 {
    if (!math.isFinite(volume) or !math.isFinite(surface_area)) return 0.0;
    if (volume <= 0.0 or surface_area <= 0.0) return 0.0;
    const pi_cbrt = math.cbrt(@as(f64, math.pi));
    const six_v_cbrt = math.cbrt(6.0 * volume);
    const raw = (pi_cbrt * six_v_cbrt * six_v_cbrt) / surface_area;
    return math.clamp(raw, 0.0, 1.0);
}

// ===== 3. Exact 3D Convex Hull Surface Area & Rugosity =====

/// Exact 3D convex hull surface area computed from boundary triangular faces
/// (faces belonging to exactly one tetrahedron) of the Delaunay tetrahedralization.
/// Returns `0.0` if fewer than 4 points or degenerate (coplanar).
pub fn convexHullSurfaceArea(allocator: Allocator, points: []const [3]f64) Allocator.Error!f64 {
    if (points.len < 4) return 0.0;

    const tets = triangulation.delaunayTetrahedra(allocator, points) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.NonFiniteInput, error.InputOutOfRange => return 0.0,
    };
    defer allocator.free(tets);
    if (tets.len == 0) return 0.0;

    const FaceKey = [3]u32;
    const sort3 = struct {
        inline fn apply(a: u32, b: u32, c: u32) FaceKey {
            var k = FaceKey{ a, b, c };
            if (k[0] > k[1]) std.mem.swap(u32, &k[0], &k[1]);
            if (k[1] > k[2]) std.mem.swap(u32, &k[1], &k[2]);
            if (k[0] > k[1]) std.mem.swap(u32, &k[0], &k[1]);
            return k;
        }
    }.apply;

    var face_counts: std.AutoHashMapUnmanaged(FaceKey, u8) = .empty;
    defer face_counts.deinit(allocator);
    try face_counts.ensureTotalCapacity(allocator, @intCast(tets.len * 2));

    for (tets) |tet| {
        const faces = [4]FaceKey{
            sort3(tet[0], tet[1], tet[2]),
            sort3(tet[0], tet[1], tet[3]),
            sort3(tet[0], tet[2], tet[3]),
            sort3(tet[1], tet[2], tet[3]),
        };
        for (faces) |fk| {
            const gop = try face_counts.getOrPut(allocator, fk);
            if (!gop.found_existing) {
                gop.value_ptr.* = 1;
            } else if (gop.value_ptr.* < 255) {
                gop.value_ptr.* += 1;
            }
        }
    }

    // Collect boundary faces and sort deterministically before summing areas.
    var boundary: std.ArrayList(FaceKey) = .empty;
    defer boundary.deinit(allocator);
    var it = face_counts.iterator();
    while (it.next()) |entry| {
        if (entry.value_ptr.* == 1) {
            try boundary.append(allocator, entry.key_ptr.*);
        }
    }
    std.mem.sort(FaceKey, boundary.items, {}, struct {
        fn lt(_: void, a: FaceKey, b: FaceKey) bool {
            if (a[0] != b[0]) return a[0] < b[0];
            if (a[1] != b[1]) return a[1] < b[1];
            return a[2] < b[2];
        }
    }.lt);

    var total_area: f64 = 0.0;
    for (boundary.items) |f| {
        const p0 = points[f[0]];
        const p1 = points[f[1]];
        const p2 = points[f[2]];
        const e1 = [3]f64{ p1[0] - p0[0], p1[1] - p0[1], p1[2] - p0[2] };
        const e2 = [3]f64{ p2[0] - p0[0], p2[1] - p0[1], p2[2] - p0[2] };
        const cx = e1[1] * e2[2] - e1[2] * e2[1];
        const cy = e1[2] * e2[0] - e1[0] * e2[2];
        const cz = e1[0] * e2[1] - e1[1] * e2[0];
        total_area += 0.5 * @sqrt(cx * cx + cy * cy + cz * cz);
    }
    return total_area;
}

/// Molecular rugosity `surface_area / convex_hull_surface_area` when the convex hull is
/// well-defined, falling back cleanly to `1 + normal_roughness` otherwise.
pub fn calcRugosity(surface_area: f64, hull_surface_area: f64, fallback_normal_roughness: f64) f64 {
    if (math.isFinite(surface_area) and surface_area > 0.0 and
        math.isFinite(hull_surface_area) and hull_surface_area > 1e-6)
    {
        return surface_area / hull_surface_area;
    }
    if (math.isFinite(fallback_normal_roughness) and fallback_normal_roughness >= 0.0) {
        return 1.0 + math.clamp(fallback_normal_roughness, 0.0, 1.0);
    }
    return 0.0;
}

// ===== 4. Koenderink Shape Index & Curvedness on SAS Points =====

/// Koenderink & van Doorn (1992) Shape Index `S(k1, k2) in [-1, 1]` for principal
/// curvatures `k1 >= k2`:
/// - `S = -1.0`: spherical cup (deeply concave pocket)
/// - `S = -0.5`: trough / groove
/// - `S =  0.0`: saddle / plane
/// - `S = +0.5`: ridge
/// - `S = +1.0`: spherical cap (convex protrusion)
pub fn koenderinkShapeIndex(k1_in: f64, k2_in: f64) f64 {
    if (!math.isFinite(k1_in) or !math.isFinite(k2_in)) return 0.0;
    const k1 = @max(k1_in, k2_in);
    const k2 = @min(k1_in, k2_in);
    const diff = k1 - k2;
    if (diff <= 1e-12 * @max(1.0, @abs(k1) + @abs(k2))) {
        if (k1 > 1e-12) return 1.0;
        if (k1 < -1e-12) return -1.0;
        return 0.0;
    }
    return math.clamp((2.0 / math.pi) * math.atan((k1 + k2) / diff), -1.0, 1.0);
}

/// Koenderink Curvedness `C(k1, k2) = sqrt((k1^2 + k2^2) / 2) >= 0` (in A^-1).
pub fn koenderinkCurvedness(k1: f64, k2: f64) f64 {
    if (!math.isFinite(k1) or !math.isFinite(k2)) return 0.0;
    return @sqrt(0.5 * (k1 * k1 + k2 * k2));
}

/// Solve a small `5x5` symmetric positive-definite system `A * x = b` via Gaussian elimination
/// with partial pivoting. Returns `null` if singular.
fn solve5x5(a_in: [5][5]f64, b_in: [5]f64) ?[5]f64 {
    var a = a_in;
    var b = b_in;

    for (0..5) |col| {
        var pivot_row = col;
        var max_val = @abs(a[col][col]);
        for (col + 1..5) |r| {
            const v = @abs(a[r][col]);
            if (v > max_val) {
                max_val = v;
                pivot_row = r;
            }
        }
        if (max_val <= 1e-12) return null;
        if (pivot_row != col) {
            std.mem.swap([5]f64, &a[col], &a[pivot_row]);
            std.mem.swap(f64, &b[col], &b[pivot_row]);
        }
        const inv_piv = 1.0 / a[col][col];
        for (col + 1..5) |r| {
            const factor = a[r][col] * inv_piv;
            a[r][col] = 0.0;
            for (col + 1..5) |c| {
                a[r][c] -= factor * a[col][c];
            }
            b[r] -= factor * b[col];
        }
    }

    var x = [5]f64{ 0, 0, 0, 0, 0 };
    var i: usize = 5;
    while (i > 0) {
        i -= 1;
        var sum = b[i];
        for (i + 1..5) |c| sum -= a[i][c] * x[c];
        x[i] = sum / a[i][i];
        if (!math.isFinite(x[i])) return null;
    }
    return x;
}

/// Build an orthonormal tangent frame `(e1, e2)` perpendicular to unit normal `n`.
fn tangentFrame(n: [3]f64) struct { e1: [3]f64, e2: [3]f64 } {
    const ref: [3]f64 = if (@abs(n[0]) < 0.9) .{ 1.0, 0.0, 0.0 } else .{ 0.0, 1.0, 0.0 };
    // e1 = normalize(ref - (ref . n) n)
    const d = ref[0] * n[0] + ref[1] * n[1] + ref[2] * n[2];
    var e1 = [3]f64{ ref[0] - d * n[0], ref[1] - d * n[1], ref[2] - d * n[2] };
    const l1 = @sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]);
    if (l1 > 1e-12) {
        e1[0] /= l1;
        e1[1] /= l1;
        e1[2] /= l1;
    }
    // e2 = n x e1
    const e2 = [3]f64{
        n[1] * e1[2] - n[2] * e1[1],
        n[2] * e1[0] - n[0] * e1[2],
        n[0] * e1[1] - n[1] * e1[0],
    };
    return .{ .e1 = e1, .e2 = e2 };
}

/// Evaluate quadratic Monge-patch principal curvatures, Koenderink Shape Index, and
/// Curvedness at a single SAS point `pi` using neighboring SAS points within `r_patch`.
///
/// Sign convention: outward normal `n` points away from the protein into solvent/cavity.
/// Fitting `h(u, v) = (p_j - p_i) . n_smooth = 0.5*a*u^2 + b*u*v + 0.5*c*v^2 + d1*u + d2*v`,
/// the shape operator is `S = -[[a, b], [b, c]]` so convex protrusions have `k1, k2 > 0`
/// (`S > 0`) and concave pocket cups have `k1, k2 < 0` (`S < 0`).
pub fn estimatePointCurvature(
    points: []const surface_mod.SasPoint,
    grid: ?*const spatial.AutoGrid,
    pi: usize,
    r_patch: f64,
) struct { curv: PointCurvature, normal_roughness: f64 } {
    if (pi >= points.len or r_patch <= 0.0) return .{ .curv = .{}, .normal_roughness = 0.0 };
    const p0 = points[pi];
    const r_sq = r_patch * r_patch;
    const sigma_sq = (0.5 * r_patch) * (0.5 * r_patch);
    const norm_r_sq = (0.65 * r_patch) * (0.65 * r_patch);

    // Collect neighbors within r_patch (deterministic order when using brute force;
    // accumulation of symmetric sums is order-invariant up to FP rounding, and we collect
    // into a bounded stack buffer sorted by index for exact determinism).
    var nb_buf: [256]u32 = undefined;
    var nb_len: usize = 0;

    if (grid) |g| {
        if (g.neighbors(p0.pos())) |it_const| {
            var it = it_const;
            while (it.next()) |j| {
                const dx = points[j].x - p0.x;
                const dy = points[j].y - p0.y;
                const dz = points[j].z - p0.z;
                if (dx * dx + dy * dy + dz * dz <= r_sq) {
                    if (nb_len < nb_buf.len) {
                        nb_buf[nb_len] = @intCast(j);
                        nb_len += 1;
                    }
                }
            }
        }
    } else {
        for (points, 0..) |pj, j| {
            const dx = pj.x - p0.x;
            const dy = pj.y - p0.y;
            const dz = pj.z - p0.z;
            if (dx * dx + dy * dy + dz * dz <= r_sq) {
                if (nb_len < nb_buf.len) {
                    nb_buf[nb_len] = @intCast(j);
                    nb_len += 1;
                }
            }
        }
    }

    if (nb_len < 6) return .{ .curv = .{}, .normal_roughness = 0.0 };
    std.mem.sort(u32, nb_buf[0..nb_len], {}, std.sort.asc(u32));

    // Step 1: Smooth local outward normal over neighborhood and measure normal roughness.
    var nsx: f64 = 0.0;
    var nsy: f64 = 0.0;
    var nsz: f64 = 0.0;
    var nw_sum: f64 = 0.0;
    for (nb_buf[0..nb_len]) |j| {
        const pj = points[j];
        const dx = pj.x - p0.x;
        const dy = pj.y - p0.y;
        const dz = pj.z - p0.z;
        const d2 = dx * dx + dy * dy + dz * dz;
        if (d2 <= norm_r_sq) {
            const w = @exp(-0.5 * d2 / @max(0.25 * norm_r_sq, 1e-6));
            nsx += w * pj.nx;
            nsy += w * pj.ny;
            nsz += w * pj.nz;
            nw_sum += w;
        }
    }
    const n_norm = @sqrt(nsx * nsx + nsy * nsy + nsz * nsz);
    if (n_norm <= 1e-9 or nw_sum <= 1e-9) return .{ .curv = .{}, .normal_roughness = 0.0 };
    const normal_roughness = math.clamp(1.0 - (n_norm / nw_sum), 0.0, 1.0);
    const n_hat = [3]f64{ nsx / n_norm, nsy / n_norm, nsz / n_norm };

    // Step 2: Weighted 5-parameter quadratic Monge patch fit in tangent frame (e1, e2, n_hat):
    //   h(u, v) = 0.5*a*u^2 + b*u*v + 0.5*c*v^2 + d1*u + d2*v
    const frame = tangentFrame(n_hat);
    var ata: [5][5]f64 = @splat(@splat(0.0));
    var atb: [5]f64 = @splat(0.0);
    var n_used: usize = 0;

    for (nb_buf[0..nb_len]) |j| {
        if (j == pi) continue;
        const pj = points[j];
        const dx = pj.x - p0.x;
        const dy = pj.y - p0.y;
        const dz = pj.z - p0.z;
        const d2 = dx * dx + dy * dy + dz * dz;
        if (d2 <= 1e-12) continue;

        const u = dx * frame.e1[0] + dy * frame.e1[1] + dz * frame.e1[2];
        const v = dx * frame.e2[0] + dy * frame.e2[1] + dz * frame.e2[2];
        const h = dx * n_hat[0] + dy * n_hat[1] + dz * n_hat[2];
        const w = @exp(-0.5 * d2 / @max(sigma_sq, 1e-6));

        const phi = [5]f64{ 0.5 * u * u, u * v, 0.5 * v * v, u, v };
        for (0..5) |r| {
            const wr = w * phi[r];
            atb[r] += wr * h;
            for (r..5) |c| {
                ata[r][c] += wr * phi[c];
            }
        }
        n_used += 1;
    }

    if (n_used < 5) return .{ .curv = .{}, .normal_roughness = normal_roughness };
    for (0..5) |r| {
        ata[r][r] += 1e-6; // tiny Tikhonov ridge for conditioning
        for (0..r) |c| {
            ata[r][c] = ata[c][r];
        }
    }

    const sol = solve5x5(ata, atb) orelse return .{ .curv = .{}, .normal_roughness = normal_roughness };
    const a_c = sol[0];
    const b_c = sol[1];
    const c_c = sol[2];

    // Shape operator S = -[[a, b], [b, c]] -> eigenvalues k1 >= k2.
    const neg_trace = -(a_c + c_c);
    const disc = @sqrt((a_c - c_c) * (a_c - c_c) + 4.0 * b_c * b_c);
    const k1 = 0.5 * (neg_trace + disc);
    const k2 = 0.5 * (neg_trace - disc);

    return .{
        .curv = .{
            .k1 = k1,
            .k2 = k2,
            .shape_index = koenderinkShapeIndex(k1, k2),
            .curvedness = koenderinkCurvedness(k1, k2),
            .valid = true,
        },
        .normal_roughness = normal_roughness,
    };
}

/// Compute summary Koenderink Shape Index (`mean`, `p10` concavity tail) and Curvedness
/// (`mean`) over `selected_indices` into `surf.points`.
/// Optionally fills `out_per_point` (same length as `selected_indices`) when non-null.
pub fn computeSasCurvatureSummary(
    allocator: Allocator,
    points: []const surface_mod.SasPoint,
    grid_opt: ?*const spatial.AutoGrid,
    selected_indices: []const u32,
    r_patch: f64,
    out_per_point: ?[]PointCurvature,
) Allocator.Error!CurvatureSummary {
    if (selected_indices.len == 0 or points.len < 6) return .{};

    // Build a temporary spatial grid over `points` if caller didn't supply one.
    var owned_grid: ?spatial.AutoGrid = null;
    defer if (owned_grid) |*g| g.deinit(allocator);
    const grid_ptr: ?*const spatial.AutoGrid = if (grid_opt) |gp| gp else blk: {
        const coords = try allocator.alloc([3]f64, points.len);
        defer allocator.free(coords);
        for (points, coords) |pt, *dst| dst.* = pt.pos();
        owned_grid = try spatial.AutoGrid.init(allocator, coords, @max(r_patch + 0.1, 1.0));
        break :blk if (owned_grid) |*g| g else null;
    };

    var si_vals: std.ArrayList(f64) = .empty;
    defer si_vals.deinit(allocator);
    try si_vals.ensureTotalCapacity(allocator, selected_indices.len);

    var si_sum: f64 = 0.0;
    var c_sum: f64 = 0.0;
    var nr_sum: f64 = 0.0;
    var nr_cnt: usize = 0;

    for (selected_indices, 0..) |pi, idx| {
        const res = estimatePointCurvature(points, grid_ptr, pi, r_patch);
        if (out_per_point) |buf| {
            if (idx < buf.len) buf[idx] = res.curv;
        }
        nr_sum += res.normal_roughness;
        nr_cnt += 1;
        if (res.curv.valid) {
            si_vals.appendAssumeCapacity(res.curv.shape_index);
            si_sum += res.curv.shape_index;
            c_sum += res.curv.curvedness;
        }
    }

    const nr_mean = if (nr_cnt > 0) nr_sum / @as(f64, @floatFromInt(nr_cnt)) else 0.0;
    const n_valid = si_vals.items.len;
    if (n_valid == 0) {
        return .{ .normal_roughness = nr_mean, .n_points = 0 };
    }

    std.mem.sort(f64, si_vals.items, {}, std.sort.asc(f64));
    const p10 = percentileSorted(si_vals.items, 0.10);
    const nf: f64 = @floatFromInt(n_valid);
    return .{
        .shape_index_mean = si_sum / nf,
        .shape_index_p10 = p10,
        .curvedness_mean = c_sum / nf,
        .normal_roughness = nr_mean,
        .n_points = @intCast(n_valid),
    };
}

/// Deterministic linear-interpolated percentile `q in [0, 1]` on a sorted non-empty slice.
pub fn percentileSorted(sorted: []const f64, q: f64) f64 {
    if (sorted.len == 0) return 0.0;
    if (sorted.len == 1) return sorted[0];
    const qc = math.clamp(q, 0.0, 1.0);
    const pos = qc * @as(f64, @floatFromInt(sorted.len - 1));
    const lo: usize = @intFromFloat(@floor(pos));
    const hi: usize = @min(lo + 1, sorted.len - 1);
    const frac = pos - @as(f64, @floatFromInt(lo));
    return sorted[lo] * (1.0 - frac) + sorted[hi] * frac;
}

// ===== 5. Within-Protein Z-Score & Percentile Rank =====

/// Compute protein-wide mean/std and the Z-score + mid-rank percentile of a single value `val`.
pub fn computeValueZScoreAndRank(protein_vals: []const f64, val: f64) ZScoreStats {
    var sum: f64 = 0.0;
    var count: usize = 0;
    for (protein_vals) |v| {
        if (!math.isFinite(v)) continue;
        sum += v;
        count += 1;
    }
    if (count == 0 or !math.isFinite(val)) return .{ .raw_mean = if (math.isFinite(val)) val else 0.0 };

    const nf: f64 = @floatFromInt(count);
    const mean = sum / nf;
    var var_sum: f64 = 0.0;
    var n_less: usize = 0;
    var n_equal: usize = 0;
    for (protein_vals) |v| {
        if (!math.isFinite(v)) continue;
        const d = v - mean;
        var_sum += d * d;
        if (v < val) {
            n_less += 1;
        } else if (v == val) {
            n_equal += 1;
        }
    }
    const std_dev = @sqrt(var_sum / nf);
    const z = if (std_dev > 1e-12) (val - mean) / std_dev else 0.0;
    const rank = (@as(f64, @floatFromInt(n_less)) + 0.5 * @as(f64, @floatFromInt(n_equal))) / nf;
    return .{
        .raw_mean = val,
        .protein_mean = mean,
        .protein_std = std_dev,
        .z_score = z,
        .percentile_rank = math.clamp(rank, 0.0, 1.0),
    };
}

/// Compute mean over `subset_indices` of `protein_vals`, along with its within-protein
/// Z-score `(subset_mean - protein_mean) / protein_std` and mid-rank percentile in `[0, 1]`.
pub fn computeSubsetZScoreAndRank(protein_vals: []const f64, subset_indices: []const usize) ZScoreStats {
    if (subset_indices.len == 0 or protein_vals.len == 0) return .{};
    var sub_sum: f64 = 0.0;
    var sub_cnt: usize = 0;
    for (subset_indices) |idx| {
        if (idx >= protein_vals.len) continue;
        const v = protein_vals[idx];
        if (!math.isFinite(v)) continue;
        sub_sum += v;
        sub_cnt += 1;
    }
    if (sub_cnt == 0) return .{};
    const sub_mean = sub_sum / @as(f64, @floatFromInt(sub_cnt));
    return computeValueZScoreAndRank(protein_vals, sub_mean);
}

// ===== Unit Tests =====

test "jacobiEigen3x3: exact diagonalization and descending order" {
    // Symmetric matrix with known eigenvalues 6, 3, 1.
    // Construct A = Q * diag(6, 3, 1) * Q^T with an orthogonal rotation Q.
    const c = @cos(0.7);
    const s = @sin(0.7);
    const q = [3][3]f64{
        .{ c, -s, 0.0 },
        .{ s, c, 0.0 },
        .{ 0.0, 0.0, 1.0 },
    };
    const d = [3]f64{ 3.0, 6.0, 1.0 };
    var a: [3][3]f64 = @splat(@splat(0.0));
    for (0..3) |i| {
        for (0..3) |j| {
            for (0..3) |k| a[i][j] += q[i][k] * d[k] * q[j][k];
        }
    }
    const eig = jacobiEigen3x3(a);
    try std.testing.expectApproxEqAbs(@as(f64, 6.0), eig.values[0], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 3.0), eig.values[1], 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), eig.values[2], 1e-12);

    // Check A * v_k = lambda_k * v_k and orthonormality.
    for (0..3) |k| {
        const vk = eig.vectors[k];
        const norm_sq = vk[0] * vk[0] + vk[1] * vk[1] + vk[2] * vk[2];
        try std.testing.expectApproxEqAbs(@as(f64, 1.0), norm_sq, 1e-12);
        for (0..3) |i| {
            const av_i = a[i][0] * vk[0] + a[i][1] * vk[1] + a[i][2] * vk[2];
            try std.testing.expectApproxEqAbs(eig.values[k] * vk[i], av_i, 1e-11);
        }
    }
}

test "shape tensor: isotropic cube, needle, and disk bounds" {
    // 1. Isotropic 8 cube vertices -> lambda1 == lambda2 == lambda3, all shape ratios == 0.
    const cube = [_][3]f64{
        .{ -1, -1, -1 }, .{ 1, -1, -1 }, .{ -1, 1, -1 }, .{ 1, 1, -1 },
        .{ -1, -1, 1 },  .{ 1, -1, 1 },  .{ -1, 1, 1 },  .{ 1, 1, 1 },
    };
    const st_cube = computeShapeTensor(&cube);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), st_cube.lambda1, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), st_cube.elongation, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), st_cube.flatness, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), st_cube.anisotropy, 1e-12);

    // 2. Elongated needle along x -> high elongation & anisotropy, low flatness.
    const needle = [_][3]f64{
        .{ -10, -0.5, -0.5 }, .{ 10, -0.5, -0.5 }, .{ -10, 0.5, -0.5 }, .{ 10, 0.5, -0.5 },
        .{ -10, -0.5, 0.5 },  .{ 10, -0.5, 0.5 },  .{ -10, 0.5, 0.5 },  .{ 10, 0.5, 0.5 },
    };
    const st_needle = computeShapeTensor(&needle);
    try std.testing.expect(st_needle.elongation > 0.90);
    try std.testing.expect(st_needle.flatness < 0.05);
    try std.testing.expect(st_needle.anisotropy > 0.95);

    // 3. Flat disk in xy-plane -> low elongation, high flatness.
    const disk = [_][3]f64{
        .{ -5, -5, -0.1 }, .{ 5, -5, -0.1 }, .{ -5, 5, -0.1 }, .{ 5, 5, -0.1 },
        .{ -5, -5, 0.1 },  .{ 5, -5, 0.1 },  .{ -5, 5, 0.1 },  .{ 5, 5, 0.1 },
    };
    const st_disk = computeShapeTensor(&disk);
    try std.testing.expect(st_disk.elongation < 0.05);
    try std.testing.expect(st_disk.flatness > 0.95);
    try std.testing.expect(st_disk.anisotropy > 0.45 and st_disk.anisotropy <= 1.0);

    // 4. Sphericity of exact sphere == 1.0.
    const r: f64 = 5.0;
    const v_sph = (4.0 / 3.0) * math.pi * r * r * r;
    const a_sph = 4.0 * math.pi * r * r;
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), calcSphericity(v_sph, a_sph), 1e-12);
    try std.testing.expectEqual(@as(f64, 0.0), calcSphericity(0.0, a_sph));
}

test "convexHullSurfaceArea: unit cube has area 6.0" {
    const alloc = std.testing.allocator;
    const pts = [_][3]f64{
        .{ 0, 0, 0 },       .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 },
        .{ 1, 1, 0 },       .{ 1, 0, 1 }, .{ 0, 1, 1 }, .{ 1, 1, 1 },
        .{ 0.5, 0.5, 0.5 },
    };
    const area = try convexHullSurfaceArea(alloc, &pts);
    try std.testing.expectApproxEqAbs(@as(f64, 6.0), area, 1e-10);
}

test "Koenderink Shape Index and Curvedness: exact analytic invariants and Monge fit" {
    const alloc = std.testing.allocator;

    // 1. Analytic invariants
    try std.testing.expectApproxEqAbs(@as(f64, -1.0), koenderinkShapeIndex(-0.5, -0.5), 1e-12); // cup
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), koenderinkShapeIndex(0.5, 0.5), 1e-12); // cap
    try std.testing.expectApproxEqAbs(@as(f64, -0.5), koenderinkShapeIndex(0.0, -0.4), 1e-12); // trough
    try std.testing.expectApproxEqAbs(@as(f64, 0.5), koenderinkShapeIndex(0.4, 0.0), 1e-12); // ridge
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), koenderinkShapeIndex(0.3, -0.3), 1e-12); // saddle

    // Scale invariance of S and 1-homogeneity of C
    const s1 = koenderinkShapeIndex(-0.2, -0.7);
    const s2 = koenderinkShapeIndex(-0.2 * 3.5, -0.7 * 3.5);
    try std.testing.expectApproxEqAbs(s1, s2, 1e-12);
    try std.testing.expect(s1 < 0.0);

    const c1 = koenderinkCurvedness(-0.2, -0.7);
    const c2 = koenderinkCurvedness(-0.2 * 3.5, -0.7 * 3.5);
    try std.testing.expectApproxEqAbs(3.5 * c1, c2, 1e-12);

    // 2. Monge patch fit on a synthetic spherical shell (radius R = 6.0 A):
    //    - Outward normals (+dir): convex sphere -> S ≈ +1.0, C ≈ 1/6.
    //    - Inward normals (-dir): concave cavity cup -> S ≈ -1.0, C ≈ 1/6.
    const dirs = try surface_mod.fibonacciSphereUnit(alloc, 300);
    defer alloc.free(dirs);

    const R: f64 = 6.0;
    const convex_pts = try alloc.alloc(surface_mod.SasPoint, dirs.len);
    defer alloc.free(convex_pts);
    const concave_pts = try alloc.alloc(surface_mod.SasPoint, dirs.len);
    defer alloc.free(concave_pts);
    const sel = try alloc.alloc(u32, 40);
    defer alloc.free(sel);

    for (dirs, 0..) |d, i| {
        convex_pts[i] = .{
            .x = R * d[0],
            .y = R * d[1],
            .z = R * d[2],
            .nx = d[0],
            .ny = d[1],
            .nz = d[2],
            .owner_atom = 0,
            .owner_res = 0,
        };
        concave_pts[i] = .{
            .x = R * d[0],
            .y = R * d[1],
            .z = R * d[2],
            .nx = -d[0],
            .ny = -d[1],
            .nz = -d[2],
            .owner_atom = 0,
            .owner_res = 0,
        };
    }
    for (0..sel.len) |i| sel[i] = @intCast(i * 7);

    const sum_convex = try computeSasCurvatureSummary(alloc, convex_pts, null, sel, 3.5, null);
    const sum_concave = try computeSasCurvatureSummary(alloc, concave_pts, null, sel, 3.5, null);

    try std.testing.expectEqual(@as(u32, 40), sum_convex.n_points);
    try std.testing.expect(sum_convex.shape_index_mean > 0.90);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0 / R), sum_convex.curvedness_mean, 0.03);

    try std.testing.expectEqual(@as(u32, 40), sum_concave.n_points);
    try std.testing.expect(sum_concave.shape_index_mean < -0.90);
    try std.testing.expect(sum_concave.shape_index_p10 < -0.90);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0 / R), sum_concave.curvedness_mean, 0.03);
}

test "within-protein Z-score: exact affine (shift + positive scale) invariance" {
    const base = [_]f64{ 1.0, 2.0, 3.0, 4.0, 10.0 };
    var affine: [base.len]f64 = undefined;
    const a: f64 = 2.75;
    const b: f64 = -14.3;
    for (base, 0..) |x, i| affine[i] = a * x + b;

    const subset = [_]usize{ 3, 4 };
    const z1 = computeSubsetZScoreAndRank(&base, &subset);
    const z2 = computeSubsetZScoreAndRank(&affine, &subset);

    try std.testing.expectApproxEqAbs(z1.z_score, z2.z_score, 1e-12);
    try std.testing.expectApproxEqAbs(z1.percentile_rank, z2.percentile_rank, 1e-12);
    try std.testing.expect(z1.z_score > 0.0);
    try std.testing.expect(z1.percentile_rank > 0.7);
}
