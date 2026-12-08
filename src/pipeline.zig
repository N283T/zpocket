//! Pipeline orchestration for zpocket pocket detection.
//!
//! Ties together all processing stages in order:
//!   1. Build Vec3 point array from AtomData coordinates.
//!   2. Delaunay triangulation (ztopo's 4D quickhull, exact predicates).
//!   3. Alpha sphere extraction (Voronoi dual, radius filtering, polarity).
//!   4. Single-linkage clustering of alpha spheres.
//!   5. Pocket assignment and filtering.
//!   6. Descriptor calculation per pocket.
//!   7. Scoring and ranking.
//!
//! Memory ownership: all output lives in the returned PipelineResult.
//! Call PipelineResult.deinit() to free everything.

const std = @import("std");
const types = @import("types.zig");
const geometry = @import("geometry.zig");
const triangulation = @import("triangulation.zig");
const voronoi = @import("voronoi.zig");
const clustering = @import("clustering.zig");
const pocket = @import("pocket.zig");
const descriptors = @import("descriptors.zig");
const sasa = @import("sasa.zig");
const scoring = @import("scoring.zig");
const timing_mod = @import("timing.zig");

pub const Timing = timing_mod.Timing;

// ===== Public Result Type =====

/// Owned result of the full pocket-detection pipeline.
/// Call deinit() to free all allocated memory.
pub const PipelineResult = struct {
    /// Detected pockets in descending drug-score order.
    pockets: []types.Pocket,
    /// All alpha spheres extracted from the Delaunay triangulation.
    spheres: []types.AlphaSphere,
    /// Per-atom SASA values (a0/dA/abpa), indexed by global atom index.
    atom_sasa: []types.AtomSasa,
    allocator: std.mem.Allocator,

    /// Free all memory held by this result.
    pub fn deinit(self: *PipelineResult) void {
        for (self.pockets) |p| {
            self.allocator.free(p.sphere_indices);
        }
        self.allocator.free(self.pockets);
        self.allocator.free(self.spheres);
        self.allocator.free(self.atom_sasa);
    }
};

// ===== Public API =====

/// Run the complete pocket-detection pipeline on `atoms`.
///
/// Returns a PipelineResult owned by the caller; call deinit() when done.
/// If there are fewer than 4 atoms (cannot form a tetrahedron) or if no
/// alpha spheres pass the radius filter, the result contains empty slices.
pub fn detectPockets(
    allocator: std.mem.Allocator,
    atoms: types.AtomData,
    sasa_atoms: types.AtomData,
    params: types.PipelineParams,
) !PipelineResult {
    return detectPocketsTimed(allocator, atoms, sasa_atoms, params, null);
}

/// `detectPockets` that also charges the time of each stage to `timing`
/// (when not null) and records the workload sizes in `timing.counts`.
pub fn detectPocketsTimed(
    allocator: std.mem.Allocator,
    atoms: types.AtomData,
    sasa_atoms: types.AtomData,
    params: types.PipelineParams,
    timing: ?*Timing,
) !PipelineResult {
    var lap = timing_mod.Lap.start(timing);
    // Validate parameters before starting the pipeline.
    try params.validate();

    // ------------------------------------------------------------------ //
    // Step 1: Build Vec3 point array from AtomData SoA coordinates.
    //
    // Truncate to f32 precision to match fpocket, which stores atom
    // coordinates as C float.  This ensures the Delaunay triangulation
    // (and derived circumcenters) are computed from the same precision
    // inputs that fpocket's qvoronoi receives.
    // ------------------------------------------------------------------ //
    const points = try allocator.alloc(geometry.Vec3, atoms.atomCount());
    defer allocator.free(points);
    const coords = try allocator.alloc([3]f64, atoms.atomCount());
    defer allocator.free(coords);

    for (0..atoms.atomCount()) |i| {
        coords[i] = .{
            @as(f64, @as(f32, @floatCast(atoms.x[i]))),
            @as(f64, @as(f32, @floatCast(atoms.y[i]))),
            @as(f64, @as(f32, @floatCast(atoms.z[i]))),
        };
        points[i] = geometry.vec3(coords[i][0], coords[i][1], coords[i][2]);
    }

    // ------------------------------------------------------------------ //
    // Step 2: Delaunay triangulation.
    // ------------------------------------------------------------------ //
    const tets = try triangulation.delaunayTetrahedra(allocator, coords);
    defer allocator.free(tets);
    lap.mark(.triangulation);

    // ------------------------------------------------------------------ //
    // Step 2.5: Compute B-factor statistics for alpha sphere filtering.
    // ------------------------------------------------------------------ //
    const bf_stats = voronoi.computeBfactorStats(atoms.bfactor);

    // ------------------------------------------------------------------ //
    // Step 3: Extract alpha spheres (Voronoi dual).
    // ------------------------------------------------------------------ //
    const spheres = try voronoi.extractAlphaSpheres(
        allocator,
        tets,
        points,
        atoms.element,
        atoms.bfactor,
        bf_stats,
        params,
    );
    // spheres is owned from here; use errdefer so it is freed on any later error.
    errdefer allocator.free(spheres);
    lap.mark(.alpha_spheres);
    if (timing) |t| t.counts = .{ .atoms = atoms.atomCount(), .tetrahedra = tets.len, .alpha_spheres = spheres.len };

    // ------------------------------------------------------------------ //
    // Short-circuit: no alpha spheres → return an empty result.
    // ------------------------------------------------------------------ //
    if (spheres.len == 0) {
        const empty_pockets = try allocator.alloc(types.Pocket, 0);
        const empty_sasa = try allocator.alloc(types.AtomSasa, 0);
        return PipelineResult{
            .pockets = empty_pockets,
            .spheres = spheres,
            .atom_sasa = empty_sasa,
            .allocator = allocator,
        };
    }

    // ------------------------------------------------------------------ //
    // Step 4: Cluster alpha spheres.
    // ------------------------------------------------------------------ //
    const cluster_ids = try clustering.singleLinkageClustering(
        allocator,
        spheres,
        params.clustering_distance,
    );
    defer allocator.free(cluster_ids);
    lap.mark(.clustering);

    // ------------------------------------------------------------------ //
    // Step 5: Assign pockets (group, filter).
    //
    // pocket.assignPockets returns a PocketResult that owns the pocket
    // slice and each pocket's sphere_indices slice.  We must transfer
    // that ownership to PipelineResult without double-freeing.
    //
    // Strategy:
    //   • Set up errdefer on pocket_result so that if any later step
    //     fails the pockets are properly cleaned up.
    //   • On the success path, extract the pockets slice and "neuter"
    //     pocket_result so its deinit becomes a no-op.
    // ------------------------------------------------------------------ //
    var pocket_result = try pocket.assignPockets(
        allocator,
        spheres,
        cluster_ids,
    );
    // If any later step returns an error, clean up the pockets we just built.
    errdefer pocket_result.deinit();
    lap.mark(.pocket_assignment);

    // ------------------------------------------------------------------ //
    // Step 6: Calculate descriptors for each pocket, including per-atom SASA.
    // ------------------------------------------------------------------ //
    const atom_sasa = try allocator.alloc(types.AtomSasa, atoms.atomCount());
    errdefer allocator.free(atom_sasa);
    @memset(atom_sasa, types.AtomSasa{});

    // Structure-wide descriptor inputs, built once and shared by all pockets.
    var sasa_grid = try sasa.buildGrid(allocator, sasa_atoms, spheres);
    defer if (sasa_grid) |*g| g.deinit(allocator);
    const desc_ctx: descriptors.Context = .{
        .structure = .{
            .atoms = atoms,
            .sasa_atoms = sasa_atoms,
            .sasa_grid = if (sasa_grid) |*g| g else null,
        },
        .params = params,
    };
    lap.mark(.atom_grid);

    // Basic descriptors for every cluster. Normalisation and scoring below
    // run over the full cluster set, as in fpocket (it normalises before
    // dropping), and only use these basic descriptors across pockets.
    for (pocket_result.pockets) |*p| {
        p.descriptors = try descriptors.calculateBasic(allocator, desc_ctx, p.*, spheres, timing);
    }
    // The quality filter only needs the basic descriptors, so decide it
    // now and compute volume, convex hull and SASA for kept pockets only.
    // The expensive fields of dropped clusters stay zero; they would only
    // have entered those clusters' own (discarded) scores.
    for (pocket_result.pockets) |*p| {
        if (pocket.isLowQuality(p.*, params)) continue;
        try descriptors.addExpensive(allocator, desc_ctx, p.*, spheres, &p.descriptors.?, atom_sasa, timing);
    }
    lap = timing_mod.Lap.start(timing);
    if (timing) |t| {
        t.counts.pockets_scored = pocket_result.pockets.len;
        for (pocket_result.pockets) |p| t.counts.spheres_in_pockets += p.sphere_indices.len;
    }

    // ------------------------------------------------------------------ //
    // Step 6.5: Score pockets (normalize + compute scores).
    //
    // fpocket normalizes and scores on the FULL pocket set before filtering
    // (set_pockets_descriptors → set_normalized_descriptors → score_pocket,
    //  then dropSmallNpolarPockets).  Normalization uses min-max across all
    // pockets, so the set must be complete here.
    // ------------------------------------------------------------------ //
    try scoring.scorePockets(allocator, pocket_result.pockets);

    // ------------------------------------------------------------------ //
    // Step 6.6: Drop low-quality pockets (fpocket's dropSmallNpolarPockets).
    //
    // Must run after descriptors since it uses alpha_density.
    // Scores are already computed; dropped pockets simply disappear.
    // ------------------------------------------------------------------ //
    const live_count = pocket.dropLowQualityPockets(
        allocator,
        pocket_result.pockets,
        params,
    );
    if (live_count < pocket_result.pockets.len) {
        // Zero out dead entries so errdefer pocket_result.deinit() won't
        // double-free sphere_indices that dropLowQualityPockets already freed.
        for (pocket_result.pockets[live_count..]) |*dead| {
            dead.sphere_indices = &.{};
        }
        const trimmed = try allocator.dupe(types.Pocket, pocket_result.pockets[0..live_count]);
        allocator.free(pocket_result.pockets);
        pocket_result.pockets = trimmed;
    }

    // ------------------------------------------------------------------ //
    // Step 7: Rank pockets (sort by score descending).
    //
    // fpocket sorts after dropSmallNpolarPockets (sort_pockets in fpocket.c:206).
    // ------------------------------------------------------------------ //
    scoring.rankPockets(pocket_result.pockets);
    lap.mark(.scoring);
    if (timing) |t| t.counts.pockets = pocket_result.pockets.len;

    // ------------------------------------------------------------------ //
    // Transfer ownership from pocket_result to PipelineResult.
    //
    // We take the pockets slice directly and replace pocket_result.pockets
    // with an empty slice so that pocket_result.deinit() (which the errdefer
    // above registered) becomes a no-op.  The spheres slice was already
    // transferred to the caller via PipelineResult.
    // ------------------------------------------------------------------ //
    const pockets = pocket_result.pockets;
    pocket_result.pockets = &.{};
    // pocket_result.deinit() will now free nothing (empty slice).

    return PipelineResult{
        .pockets = pockets,
        .spheres = spheres,
        .atom_sasa = atom_sasa,
        .allocator = allocator,
    };
}

// ===== Tests =====

/// Build a minimal AtomData with n atoms at the given positions.
/// All optional fields are zeroed. Caller must call deinit().
fn makeAtomData(
    allocator: std.mem.Allocator,
    xs: []const f64,
    ys: []const f64,
    zs: []const f64,
) !types.AtomData {
    const n = xs.len;
    std.debug.assert(n == ys.len and n == zs.len);

    var data = types.AtomData{
        .x = try allocator.alloc(f64, n),
        .y = try allocator.alloc(f64, n),
        .z = try allocator.alloc(f64, n),
        .vdw_radius = try allocator.alloc(f64, n),
        .bfactor = try allocator.alloc(f64, n),
        .atom_name = try allocator.alloc(types.FixedString4, n),
        .residue_name = try allocator.alloc(types.FixedString5, n),
        .chain_id = try allocator.alloc(types.FixedString4, n),
        .residue_num = try allocator.alloc(i32, n),
        .element = try allocator.alloc(u8, n),
        .is_polar = try allocator.alloc(bool, n),
        .allocator = allocator,
    };

    @memcpy(data.x, xs);
    @memcpy(data.y, ys);
    @memcpy(data.z, zs);

    for (0..n) |i| {
        data.vdw_radius[i] = 1.7;
        data.bfactor[i] = 0.0;
        data.atom_name[i] = types.FixedString4.fromSlice("CA");
        data.residue_name[i] = types.FixedString5.fromSlice("ALA");
        data.chain_id[i] = types.FixedString4.fromSlice("A");
        data.residue_num[i] = @intCast(i);
        // Use carbon (element 6) — apolar, so spheres pass the polarity filter.
        data.element[i] = 6;
        data.is_polar[i] = false;
    }

    return data;
}

test "detectPockets: empty input (0 atoms) — empty result, no crash" {
    const allocator = std.testing.allocator;
    const params = types.PipelineParams{};

    var atoms = types.AtomData{
        .x = try allocator.alloc(f64, 0),
        .y = try allocator.alloc(f64, 0),
        .z = try allocator.alloc(f64, 0),
        .vdw_radius = try allocator.alloc(f64, 0),
        .bfactor = try allocator.alloc(f64, 0),
        .atom_name = try allocator.alloc(types.FixedString4, 0),
        .residue_name = try allocator.alloc(types.FixedString5, 0),
        .chain_id = try allocator.alloc(types.FixedString4, 0),
        .residue_num = try allocator.alloc(i32, 0),
        .element = try allocator.alloc(u8, 0),
        .is_polar = try allocator.alloc(bool, 0),
        .allocator = allocator,
    };
    defer atoms.deinit();

    var result = try detectPockets(allocator, atoms, atoms, params);
    defer result.deinit();

    try std.testing.expectEqual(@as(usize, 0), result.pockets.len);
    try std.testing.expectEqual(@as(usize, 0), result.spheres.len);
}

test "detectPockets: 3 atoms (fewer than 4) — empty result, no crash" {
    const allocator = std.testing.allocator;
    const params = types.PipelineParams{};

    const xs = [_]f64{ 0.0, 1.0, 2.0 };
    const ys = [_]f64{ 0.0, 0.0, 0.0 };
    const zs = [_]f64{ 0.0, 0.0, 0.0 };

    var atoms = try makeAtomData(allocator, &xs, &ys, &zs);
    defer atoms.deinit();

    var result = try detectPockets(allocator, atoms, atoms, params);
    defer result.deinit();

    // Fewer than 4 atoms means no tetrahedra → no alpha spheres → empty pockets.
    try std.testing.expectEqual(@as(usize, 0), result.pockets.len);
}

test "detectPockets: basic structure — pipeline completes without error" {
    const allocator = std.testing.allocator;

    // Use a very low min_spheres_per_pocket so that any pockets found are kept.
    // For a small atom set the Delaunay/Voronoi filtering may produce 0 pockets;
    // the important assertion is that the pipeline runs to completion without
    // leaking memory or crashing.
    const params = types.PipelineParams{
        .min_spheres_per_pocket = 1,
        .min_alpha_radius = 0.0,
        .max_alpha_radius = 100.0,
    };

    // 5 atoms arranged in a non-degenerate 3D configuration.
    const xs = [_]f64{ 0.0, 5.0, 0.0, 0.0, 2.5 };
    const ys = [_]f64{ 0.0, 0.0, 5.0, 0.0, 2.5 };
    const zs = [_]f64{ 0.0, 0.0, 0.0, 5.0, 2.5 };

    var atoms = try makeAtomData(allocator, &xs, &ys, &zs);
    defer atoms.deinit();

    var result = try detectPockets(allocator, atoms, atoms, params);
    defer result.deinit();

    // The result must be valid: every pocket references valid sphere indices.
    for (result.pockets) |p| {
        try std.testing.expect(p.sphere_indices.len > 0);
        for (p.sphere_indices) |idx| {
            try std.testing.expect(idx < result.spheres.len);
        }
    }
}
