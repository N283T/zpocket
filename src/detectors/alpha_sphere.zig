//! Engine 1: fpocket-style Delaunay / Voronoi alpha-sphere pocket detector.
//!
//! Stages:
//!   1. Delaunay triangulation of atom centers via `ztopo.regular.delaunay`.
//!   2. Alpha sphere extraction (circumsphere radius [3.4, 6.2] A, equidistance,
//!      B-factor flexibility filter, barycenter exposure filter, polarity).
//!   3. Single-linkage clustering via Lean 4-proven `geom/clustering.zig`.
//!   4. Cluster grouping into unified `PocketCandidate` records with lining
//!      atoms/residues, centroid, AABB, and bounding radius.

const std = @import("std");
const math = std.math;
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const vec = @import("../geom/vec.zig");
const triangulation = @import("../geom/triangulation.zig");
const clustering = @import("../geom/clustering.zig");
const electroneg = @import("../chem/electroneg.zig");
const timing_mod = @import("../timing.zig");

const prec_tolerance: f64 = 1e-3;

pub const BfactorStats = struct {
    avg: f64,
    min: f64,
    max: f64,
};

pub fn computeBfactorStats(bfactors: []const f64) BfactorStats {
    if (bfactors.len == 0) return .{ .avg = 0.0, .min = 0.0, .max = 0.0 };
    var sum: f64 = 0.0;
    var lo = bfactors[0];
    var hi = bfactors[0];
    for (bfactors) |bf| {
        sum += bf;
        lo = @min(lo, bf);
        hi = @max(hi, bf);
    }
    return .{ .avg = sum / @as(f64, @floatFromInt(bfactors.len)), .min = lo, .max = hi };
}

inline fn vecDist(a: [3]f64, b: vec.Vec3) f64 {
    const dx = a[0] - b[0];
    const dy = a[1] - b[1];
    const dz = a[2] - b[2];
    return math.sqrt(dx * dx + dy * dy + dz * dz);
}

/// Extract alpha spheres from Delaunay tetrahedra.
pub fn extractAlphaSpheres(
    allocator: std.mem.Allocator,
    tets: []const [4]u32,
    points: []const vec.Vec3,
    atom_elements: []const u8,
    bfactors: []const f64,
    bf_stats: BfactorStats,
    params: params_mod.AlphaSphereParams,
) ![]candidate.AlphaSphere {
    std.debug.assert(atom_elements.len == points.len);
    std.debug.assert(bfactors.len == points.len);

    var spheres: std.ArrayList(candidate.AlphaSphere) = .empty;
    defer spheres.deinit(allocator);

    for (tets) |vi| {
        const pa = points[vi[0]];
        const pb = points[vi[1]];
        const pc = points[vi[2]];
        const pd = points[vi[3]];

        const cs = vec.circumsphere(pa, pb, pc, pd) catch |err| switch (err) {
            error.DegenerateTetrahedron => continue,
        };

        const center = [3]f64{ cs.center[0], cs.center[1], cs.center[2] };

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

        const radius: f64 = @sqrt(cs.radius_sq);
        if (radius < params.min_alpha_radius - prec_tolerance or
            radius > params.max_alpha_radius + prec_tolerance)
        {
            continue;
        }

        var bary: [3]f64 = @splat(0.0);
        var barybf: f64 = 0.0;
        for (vi) |idx| {
            inline for (0..3) |a| bary[a] += points[idx][a];
            barybf += bfactors[idx];
        }
        for (&bary) |*b| b.* *= 0.25;
        barybf *= 0.25;

        if (bf_stats.avg > 0.0) {
            var sdbf_sq: f64 = 0.0;
            for (vi) |idx| {
                const diff = bfactors[idx] - barybf;
                sdbf_sq += diff * diff;
            }
            const sdbf = math.sqrt(sdbf_sq / 3.0);
            const avg_bf = bf_stats.avg;
            const bf_range_quarter = (bf_stats.max - bf_stats.min) / 4.0;
            if ((sdbf > avg_bf or sdbf > bf_range_quarter) and barybf / avg_bf > 1.4) {
                continue;
            }
        }

        {
            const dx = bary[0] - center[0];
            const dy = bary[1] - center[1];
            const dz = bary[2] - center[2];
            const bary_dist = math.sqrt(dx * dx + dy * dy + dz * dz);
            if (bary_dist > 1.0 and radius > (params.max_alpha_radius - 1.5)) {
                continue;
            }
        }

        var apolar_count: u32 = 0;
        for (vi) |idx| {
            const en = electroneg.electronegativity(atom_elements[idx]);
            if (en < params.apolar_electroneg_threshold) apolar_count += 1;
        }
        const is_apolar = apolar_count >= params.min_apolar_neighbors;

        try spheres.append(allocator, .{
            .center = center,
            .radius = radius,
            .neighbor_atoms = vi,
            .is_apolar = is_apolar,
        });
    }

    return spheres.toOwnedSlice(allocator);
}

/// Raw alpha-sphere detection output (all clusters kept prior to fpocket
/// cross-cluster normalization & quality filtering).
pub const RawAlphaDetection = struct {
    allocator: std.mem.Allocator,
    candidates: []candidate.PocketCandidate,
    spheres: []candidate.AlphaSphere,

    pub fn deinit(self: *RawAlphaDetection) void {
        for (self.candidates) |*p| p.deinit(self.allocator);
        if (self.candidates.len > 0) self.allocator.free(self.candidates);
        if (self.spheres.len > 0) self.allocator.free(self.spheres);
        self.* = undefined;
    }
};

/// Run the Delaunay alpha-sphere detector on `atoms`.
pub fn detect(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
    params: params_mod.AlphaSphereParams,
    timing: ?*timing_mod.Timing,
) !RawAlphaDetection {
    var lap = timing_mod.Lap.start(timing);

    const n = atoms.atomCount();
    const points = try allocator.alloc(vec.Vec3, n);
    defer allocator.free(points);
    const coords = try allocator.alloc([3]f64, n);
    defer allocator.free(coords);

    for (0..n) |i| {
        coords[i] = .{ atoms.x[i], atoms.y[i], atoms.z[i] };
        points[i] = vec.vec3(coords[i][0], coords[i][1], coords[i][2]);
    }

    const tets = try triangulation.delaunayTetrahedra(allocator, coords);
    defer allocator.free(tets);
    lap.mark(.triangulation);

    const bf_stats = computeBfactorStats(atoms.bfactor);
    const spheres = try extractAlphaSpheres(
        allocator,
        tets,
        points,
        atoms.element,
        atoms.bfactor,
        bf_stats,
        params,
    );
    errdefer allocator.free(spheres);
    lap.mark(.alpha_spheres);
    if (timing) |t| t.counts = .{ .atoms = n, .tetrahedra = tets.len, .alpha_spheres = spheres.len };

    if (spheres.len == 0) {
        return .{
            .allocator = allocator,
            .candidates = try allocator.alloc(candidate.PocketCandidate, 0),
            .spheres = spheres,
        };
    }

    const cluster_ids = try clustering.singleLinkageClustering(allocator, spheres, params.clustering_distance);
    defer allocator.free(cluster_ids);
    lap.mark(.clustering);

    const candidates = try groupClusters(allocator, atoms, spheres, cluster_ids);
    errdefer {
        for (candidates) |*c| c.deinit(allocator);
        allocator.free(candidates);
    }
    lap.mark(.pocket_assignment);

    return .{
        .allocator = allocator,
        .candidates = candidates,
        .spheres = spheres,
    };
}

fn groupClusters(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
    spheres: []const candidate.AlphaSphere,
    cluster_ids: []const u32,
) ![]candidate.PocketCandidate {
    var max_id: u32 = 0;
    for (cluster_ids) |id| max_id = @max(max_id, id);
    const n_clusters: usize = if (spheres.len == 0) 0 else @as(usize, max_id) + 1;

    const buckets = try allocator.alloc(std.ArrayList(u32), n_clusters);
    defer {
        for (buckets) |*b| b.deinit(allocator);
        allocator.free(buckets);
    }
    for (buckets) |*b| b.* = .empty;

    for (cluster_ids, 0..) |cid, i| {
        try buckets[cid].append(allocator, @intCast(i));
    }

    var out: std.ArrayList(candidate.PocketCandidate) = .empty;
    errdefer {
        for (out.items) |*p| p.deinit(allocator);
        out.deinit(allocator);
    }
    try out.ensureTotalCapacity(allocator, n_clusters);

    var raw_atoms: std.ArrayList(u32) = .empty;
    defer raw_atoms.deinit(allocator);

    for (buckets) |*b| {
        const owned_indices = try allocator.dupe(u32, b.items);
        errdefer allocator.free(owned_indices);

        var n_apol: u32 = 0;
        var n_pol: u32 = 0;
        var cx: f64 = 0.0;
        var cy: f64 = 0.0;
        var cz: f64 = 0.0;
        var aabb_min: [3]f64 = @splat(std.math.inf(f64));
        var aabb_max: [3]f64 = @splat(-std.math.inf(f64));

        raw_atoms.clearRetainingCapacity();
        for (owned_indices) |si| {
            const sp = spheres[si];
            if (sp.is_apolar) n_apol += 1 else n_pol += 1;
            cx += sp.center[0];
            cy += sp.center[1];
            cz += sp.center[2];
            inline for (0..3) |d| {
                aabb_min[d] = @min(aabb_min[d], sp.center[d] - sp.radius);
                aabb_max[d] = @max(aabb_max[d], sp.center[d] + sp.radius);
            }
            try raw_atoms.appendSlice(allocator, &sp.neighbor_atoms);
        }

        const nf: f64 = if (owned_indices.len > 0) @floatFromInt(owned_indices.len) else 1.0;
        const centroid = [3]f64{ cx / nf, cy / nf, cz / nf };
        if (owned_indices.len == 0) {
            aabb_min = .{ 0, 0, 0 };
            aabb_max = .{ 0, 0, 0 };
        }

        var bounding_r: f64 = 0.0;
        for (owned_indices) |si| {
            const sp = spheres[si];
            const dx = sp.center[0] - centroid[0];
            const dy = sp.center[1] - centroid[1];
            const dz = sp.center[2] - centroid[2];
            bounding_r = @max(bounding_r, @sqrt(dx * dx + dy * dy + dz * dz) + sp.radius);
        }

        const lining = try candidate.populateLining(allocator, atoms, raw_atoms.items);
        errdefer {
            if (lining.atoms.len > 0) allocator.free(lining.atoms);
            if (lining.residues.len > 0) allocator.free(lining.residues);
        }

        out.appendAssumeCapacity(.{
            .detector = .alpha_sphere,
            .geometry = .{ .alpha_spheres = .{
                .sphere_indices = owned_indices,
                .n_apolar = n_apol,
                .n_polar = n_pol,
            } },
            .lining_atoms = lining.atoms,
            .lining_residues = lining.residues,
            .centroid = centroid,
            .aabb_min = aabb_min,
            .aabb_max = aabb_max,
            .bounding_radius = bounding_r,
        });
    }

    return out.toOwnedSlice(allocator);
}

/// Whether the fpocket quality filter drops an alpha-sphere pocket.
pub fn isLowQuality(p: candidate.PocketCandidate, params: params_mod.AlphaSphereParams) bool {
    const as = switch (p.geometry) {
        .alpha_spheres => |g| g,
        else => return false,
    };
    const n = as.sphere_indices.len;
    if (n < params.min_spheres_per_pocket) return true;

    const d = p.descriptors orelse return false;
    const apolar_prop = if (n > 0)
        @as(f64, @floatFromInt(as.n_apolar)) / @as(f64, @floatFromInt(n))
    else
        0.0;

    const threshold: f64 = if (params.refine_min_apolar_proportion != 0.0 or
        d.alpha_density < params.min_alpha_density)
        1.0
    else
        0.0;

    return apolar_prop < threshold;
}

/// Drop low-quality alpha-sphere pockets in place (swap-remove, freeing dropped items).
pub fn dropLowQuality(
    allocator: std.mem.Allocator,
    pockets: []candidate.PocketCandidate,
    params: params_mod.AlphaSphereParams,
) usize {
    var count = pockets.len;
    var i: usize = 0;
    while (i < count) {
        if (isLowQuality(pockets[i], params)) {
            pockets[i].deinit(allocator);
            count -= 1;
            if (i < count) {
                pockets[i] = pockets[count];
            }
        } else {
            i += 1;
        }
    }
    return count;
}

test "extractAlphaSpheres: regular tetrahedron" {
    const alloc = std.testing.allocator;
    const pts = [_]vec.Vec3{
        vec.vec3(1.0, 1.0, 1.0),
        vec.vec3(1.0, -1.0, -1.0),
        vec.vec3(-1.0, 1.0, -1.0),
        vec.vec3(-1.0, -1.0, 1.0),
    };
    const elems = [_]u8{ 6, 6, 6, 6 };
    const bfs = [_]f64{ 0, 0, 0, 0 };
    const tets = [_][4]u32{.{ 0, 1, 2, 3 }};
    const spheres = try extractAlphaSpheres(alloc, &tets, &pts, &elems, &bfs, computeBfactorStats(&bfs), .{
        .min_alpha_radius = 1.0,
        .max_alpha_radius = 5.0,
    });
    defer alloc.free(spheres);
    try std.testing.expectEqual(@as(usize, 1), spheres.len);
    try std.testing.expect(spheres[0].is_apolar);
    try std.testing.expectApproxEqAbs(@sqrt(@as(f64, 3.0)), spheres[0].radius, 1e-12);
}
