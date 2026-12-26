//! Unified single-structure pocket detection pipeline:
//!   StructureView -> detector -> descriptors (parallel, deterministic) -> scorer -> rank.

const std = @import("std");
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const desc_mod = @import("../model/descriptors.zig");
const detector = @import("../detectors/detector.zig");
const scorer = @import("../score/scorer.zig");
const sasa = @import("../geom/pocket_sasa.zig");
const consensus = @import("../describe/consensus.zig");
const timing_mod = @import("../timing.zig");

pub const Timing = timing_mod.Timing;

/// Run the complete pocket-detection pipeline on borrowed `StructureView`s.
pub fn detectPockets(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
    sasa_atoms: sv.StructureView,
    params: params_mod.PipelineParams,
) !candidate.DetectionResult {
    return detectPocketsTimed(allocator, atoms, sasa_atoms, params, null);
}

/// `detectPockets` with optional per-stage wall-clock timing.
pub fn detectPocketsTimed(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
    sasa_atoms: sv.StructureView,
    params: params_mod.PipelineParams,
    timing: ?*Timing,
) !candidate.DetectionResult {
    atoms.validate();
    sasa_atoms.validate();
    try params.validate();

    // Multi-detector consensus mode orchestrates an orthogonal panel of single-detector pipelines.
    if (params.detector == .consensus) {
        return consensus.detectConsensus(allocator, atoms, sasa_atoms, params, timing);
    }

    return detectSinglePocketsTimed(allocator, atoms, sasa_atoms, params, timing);
}

/// Run a single non-consensus pocket-detection pipeline on borrowed `StructureView`s.
pub fn detectSinglePocketsTimed(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
    sasa_atoms: sv.StructureView,
    params: params_mod.PipelineParams,
    timing: ?*Timing,
) !candidate.DetectionResult {
    atoms.validate();
    sasa_atoms.validate();
    try params.validate();

    // 1. Run selected detector engine.
    var raw = try detector.run(allocator, atoms, params, timing);
    errdefer raw.deinit();

    if (raw.candidates.len == 0) {
        const spheres = raw.spheres;
        raw.spheres = &.{};
        const pockets = raw.candidates;
        raw.candidates = &.{};
        return .{
            .allocator = allocator,
            .detector = params.detector,
            .scorer = params.scorer,
            .pockets = pockets,
            .spheres = spheres,
            .atom_sasa = try allocator.alloc(candidate.AtomSasa, 0),
        };
    }

    // 2. Build structure-wide SASA grid & self-index once for all pockets.
    var lap = timing_mod.Lap.start(timing);
    const atom_sasa = try allocator.alloc(candidate.AtomSasa, atoms.atomCount());
    errdefer allocator.free(atom_sasa);
    @memset(atom_sasa, .{});

    var sasa_grid = if (raw.spheres.len > 0)
        try sasa.buildGrid(allocator, sasa_atoms, raw.spheres)
    else
        try sasa.buildGridWithReach(allocator, sasa_atoms, 8.0);
    defer if (sasa_grid) |*g| g.deinit(allocator);

    const self_idx = try sasa.selfIndex(allocator, atoms, sasa_atoms);
    defer allocator.free(self_idx);

    var ray_grid = try sasa.buildGridWithReach(allocator, atoms, desc_mod.enclosure_grid_reach);
    defer if (ray_grid) |*rg| rg.deinit(allocator);

    const sasa_struct: sasa.Structure = .{
        .atoms = atoms,
        .sasa_atoms = sasa_atoms,
        .sasa_grid = if (sasa_grid) |*g| g else null,
        .self_index = self_idx,
    };
    const protein_sasa = try sasa.calcProteinSasa(allocator, sasa_struct, params.n_threads);
    const n_protein_res = try sasa.countUniqueResidues(allocator, atoms);

    const desc_ctx: desc_mod.Context = .{
        .structure = sasa_struct,
        .params = params,
        .ray_grid = if (ray_grid) |*rg| rg else null,
        .protein_sasa = protein_sasa,
        .n_protein_res = n_protein_res,
    };
    lap.mark(.atom_grid);

    // 3. Basic descriptors for every cluster (needed for cross-cluster normalization & filtering).
    for (raw.candidates) |*p| {
        p.descriptors = try desc_mod.calculateBasic(allocator, desc_ctx, p.*, raw.spheres, timing);
    }

    // 4. Identify kept pockets and compute expensive descriptors in parallel.
    var kept: std.ArrayList(u32) = .empty;
    defer kept.deinit(allocator);
    for (raw.candidates, 0..) |p, i| {
        const drop = (params.detector == .alpha_sphere) and
            detector.alpha_sphere.isLowQuality(p, params.alpha_sphere);
        if (!drop) try kept.append(allocator, @intCast(i));
    }

    try desc_mod.addExpensiveParallel(
        allocator,
        desc_ctx,
        raw.candidates,
        kept.items,
        raw.spheres,
        atom_sasa,
        params.n_threads,
        timing,
    );

    lap = timing_mod.Lap.start(timing);
    if (timing) |t| {
        t.counts.pockets_scored = raw.candidates.len;
        for (raw.candidates) |p| t.counts.spheres_in_pockets += p.geometry.elementCount();
    }

    // 5. Score on full candidate set (fpocket normalizes before dropping low-quality clusters).
    try scorer.scorePocketsWithParams(allocator, raw.candidates, params);

    // 6. Drop low-quality alpha-sphere pockets.
    if (params.detector == .alpha_sphere) {
        const live_count = detector.alpha_sphere.dropLowQuality(allocator, raw.candidates, params.alpha_sphere);
        if (live_count < raw.candidates.len) {
            const trimmed = try allocator.dupe(candidate.PocketCandidate, raw.candidates[0..live_count]);
            // Ownership of live items moved to `trimmed`; dead items were already deinited by dropLowQuality.
            allocator.free(raw.candidates);
            raw.candidates = trimmed;
        }
    }

    // 7. Rank pockets descending by score and assign 1-based rank IDs.
    scorer.rankPockets(raw.candidates);
    lap.mark(.scoring);
    if (timing) |t| t.counts.pockets = raw.candidates.len;

    // Transfer ownership from `raw` to `DetectionResult`.
    const pockets = raw.candidates;
    const spheres = raw.spheres;
    raw.candidates = &.{};
    raw.spheres = &.{};

    return .{
        .allocator = allocator,
        .detector = params.detector,
        .scorer = params.scorer,
        .pockets = pockets,
        .spheres = spheres,
        .atom_sasa = atom_sasa,
    };
}

// ===== Tests =====

const loader = @import("../io/loader.zig");
const json_io = @import("../io/json.zig");

test "detectPockets: deterministic across thread counts on medium.pdb" {
    const allocator = std.testing.allocator;
    var loaded = loader.loadFile(allocator, std.testing.io, "test_data/mini_bench/medium.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    var one = try detectPockets(allocator, loaded.detectionView(), loaded.sasaView(), .{ .n_threads = 1 });
    defer one.deinit();
    try std.testing.expect(one.pockets.len > 1);

    for ([_]u32{ 2, 5 }) |n| {
        var many = try detectPockets(allocator, loaded.detectionView(), loaded.sasaView(), .{ .n_threads = n });
        defer many.deinit();
        try std.testing.expectEqual(one.pockets.len, many.pockets.len);
        for (one.pockets, many.pockets) |a, b| {
            try std.testing.expectEqual(a.score, b.score);
            try std.testing.expectEqual(a.drug_score, b.drug_score);
            try std.testing.expectEqual(a.descriptors.?, b.descriptors.?);
        }
        try std.testing.expectEqualSlices(candidate.AtomSasa, one.atom_sasa, many.atom_sasa);
    }
}

test "detectPockets: bit-identical JSON for threads 1 vs 8 on small.pdb for all 4 voxel detectors" {
    const allocator = std.testing.allocator;
    var loaded = loader.loadFile(allocator, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    const kinds = [_]params_mod.DetectorKind{ .ligsite, .pocketpicker, .ghecom, .kvfinder };
    for (kinds) |kind| {
        var r1 = try detectPockets(allocator, loaded.detectionView(), loaded.sasaView(), .{
            .detector = kind,
            .scorer = .geometric,
            .n_threads = 1,
        });
        defer r1.deinit();
        try std.testing.expect(r1.pockets.len > 0);

        var r8 = try detectPockets(allocator, loaded.detectionView(), loaded.sasaView(), .{
            .detector = kind,
            .scorer = .geometric,
            .n_threads = 8,
        });
        defer r8.deinit();

        var aw1: std.Io.Writer.Allocating = .init(allocator);
        defer aw1.deinit();
        try json_io.writeDetectionResult(&aw1.writer, &r1);

        var aw8: std.Io.Writer.Allocating = .init(allocator);
        defer aw8.deinit();
        try json_io.writeDetectionResult(&aw8.writer, &r8);

        try std.testing.expectEqualStrings(aw1.written(), aw8.written());
    }
}
