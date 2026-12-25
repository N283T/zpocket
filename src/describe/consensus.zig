//! Multi-Detector Consensus Mode (`--method consensus`).
//!
//! Runs a fast orthogonal panel of pocket detectors (default: `alpha_sphere`,
//! `castp`, `ghecom`, `autosite`, configurable via `ConsensusParams`), merges
//! spatially overlapping pockets across distinct detectors via centroid distance
//! OR lining-residue Jaccard overlap, and emits unified consensus pockets with
//! detector agreement counts (`n_detectors`), per-detector votes, and reciprocal-
//! rank-boosted consensus scores.

const std = @import("std");
const Allocator = std.mem.Allocator;
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const pipeline = @import("../apps/pipeline.zig");
const timing_mod = @import("../timing.zig");

const MemberPocket = struct {
    panel_idx: usize,
    detector: params_mod.DetectorKind,
    rank_zero: usize,
    pocket_idx: usize,
};

fn ufFind(parent: []u32, x: u32) u32 {
    var r = x;
    while (parent[r] != r) r = parent[r];
    var c = x;
    while (parent[c] != r) {
        const next = parent[c];
        parent[c] = r;
        c = next;
    }
    return r;
}

fn ufUnite(parent: []u32, a: u32, b: u32) void {
    const ra = ufFind(parent, a);
    const rb = ufFind(parent, b);
    if (ra < rb) {
        parent[rb] = ra;
    } else if (rb < ra) {
        parent[ra] = rb;
    }
}

fn residueKeyEql(a: candidate.ResidueRef, b: candidate.ResidueRef) bool {
    return a.auth_seq_id == b.auth_seq_id and
        a.ins_code == b.ins_code and
        a.auth_asym_id.eql(b.auth_asym_id);
}

/// Compute Jaccard overlap `|A ∩ B| / |A ∪ B|` on dual-numbered lining residues.
pub fn residueJaccard(a: []const candidate.ResidueRef, b: []const candidate.ResidueRef) f64 {
    if (a.len == 0 or b.len == 0) return 0.0;
    var inter: usize = 0;
    for (a) |ra| {
        for (b) |rb| {
            if (residueKeyEql(ra, rb)) {
                inter += 1;
                break;
            }
        }
    }
    const union_sz = a.len + b.len - inter;
    if (union_sz == 0) return 0.0;
    return @as(f64, @floatFromInt(inter)) / @as(f64, @floatFromInt(union_sz));
}

fn centroidDistSq(a: [3]f64, b: [3]f64) f64 {
    const dx = a[0] - b[0];
    const dy = a[1] - b[1];
    const dz = a[2] - b[2];
    return dx * dx + dy * dy + dz * dz;
}

/// Execute the orthogonal detector panel and merge overlapping detections into
/// ranked consensus pockets.
pub fn detectConsensus(
    allocator: Allocator,
    atoms: sv.StructureView,
    sasa_atoms: sv.StructureView,
    params: params_mod.PipelineParams,
    timing: ?*timing_mod.Timing,
) !candidate.DetectionResult {
    atoms.validate();
    sasa_atoms.validate();
    try params.validate();

    const panel_raw = params.consensus.detectors();
    // Deduplicate panel detectors and skip `.consensus` to prevent recursion.
    var panel_list: std.ArrayList(params_mod.DetectorKind) = .empty;
    defer panel_list.deinit(allocator);
    for (panel_raw) |dk| {
        if (dk == .consensus) continue;
        var dup = false;
        for (panel_list.items) |ex| {
            if (ex == dk) {
                dup = true;
                break;
            }
        }
        if (!dup) try panel_list.append(allocator, dk);
    }

    if (panel_list.items.len == 0) {
        return .{
            .allocator = allocator,
            .detector = .consensus,
            .scorer = params.scorer,
            .pockets = &.{},
            .spheres = &.{},
            .atom_sasa = try allocator.alloc(candidate.AtomSasa, 0),
        };
    }

    const n_panel = panel_list.items.len;
    const sub_results = try allocator.alloc(?candidate.DetectionResult, n_panel);
    @memset(sub_results, null);
    defer {
        for (sub_results) |*mr| {
            if (mr.*) |*r| r.deinit();
        }
        allocator.free(sub_results);
    }

    // Run each detector in the orthogonal panel.
    var members: std.ArrayList(MemberPocket) = .empty;
    defer members.deinit(allocator);

    for (panel_list.items, 0..) |dk, pi| {
        var sub_p = params;
        sub_p.detector = dk;
        sub_p.scorer = params_mod.defaultScorerForDetector(dk);
        const res = try pipeline.detectSinglePocketsTimed(allocator, atoms, sasa_atoms, sub_p, null);
        sub_results[pi] = res;
        for (0..res.pockets.len) |ki| {
            try members.append(allocator, .{
                .panel_idx = pi,
                .detector = dk,
                .rank_zero = ki,
                .pocket_idx = ki,
            });
        }
    }

    if (members.items.len == 0) {
        return .{
            .allocator = allocator,
            .detector = .consensus,
            .scorer = params.scorer,
            .pockets = &.{},
            .spheres = &.{},
            .atom_sasa = try allocator.alloc(candidate.AtomSasa, 0),
        };
    }

    // Build overlap graph across distinct detectors using Union-Find.
    const n_mem = members.items.len;
    const parent = try allocator.alloc(u32, n_mem);
    defer allocator.free(parent);
    for (0..n_mem) |i| parent[i] = @intCast(i);

    const max_d2 = params.consensus.centroid_distance * params.consensus.centroid_distance;
    const min_jacc = params.consensus.min_residue_jaccard;

    for (0..n_mem) |i| {
        const mi = members.items[i];
        const pi = sub_results[mi.panel_idx].?.pockets[mi.pocket_idx];
        for (i + 1..n_mem) |j| {
            const mj = members.items[j];
            if (mi.detector == mj.detector) continue;
            const pj = sub_results[mj.panel_idx].?.pockets[mj.pocket_idx];
            const close_centroid = centroidDistSq(pi.centroid, pj.centroid) <= max_d2;
            const high_jacc = residueJaccard(pi.lining_residues, pj.lining_residues) >= min_jacc;
            if (close_centroid or high_jacc) {
                ufUnite(parent, @intCast(i), @intCast(j));
            }
        }
    }

    // Group members by root component in deterministic ascending root order.
    var root_map: std.AutoHashMapUnmanaged(u32, usize) = .empty;
    defer root_map.deinit(allocator);
    var clusters: std.ArrayList(std.ArrayList(usize)) = .empty;
    defer {
        for (clusters.items) |*cl| cl.deinit(allocator);
        clusters.deinit(allocator);
    }

    for (0..n_mem) |i| {
        const r = ufFind(parent, @intCast(i));
        const gop = try root_map.getOrPut(allocator, r);
        if (!gop.found_existing) {
            gop.value_ptr.* = clusters.items.len;
            try clusters.append(allocator, .empty);
        }
        try clusters.items[gop.value_ptr.*].append(allocator, i);
    }

    // Build consensus PocketCandidates.
    var out_pockets: std.ArrayList(candidate.PocketCandidate) = .empty;
    errdefer {
        for (out_pockets.items) |*p| p.deinit(allocator);
        out_pockets.deinit(allocator);
    }

    var raw_lining: std.ArrayList(u32) = .empty;
    defer raw_lining.deinit(allocator);
    var rep_points: std.ArrayList([3]f64) = .empty;
    defer rep_points.deinit(allocator);

    for (clusters.items) |cl| {
        // Deduplicate detector votes and compute best rank per voting detector.
        var best_rank_per_panel = try allocator.alloc(?usize, n_panel);
        defer allocator.free(best_rank_per_panel);
        @memset(best_rank_per_panel, null);

        var cx: f64 = 0.0;
        var cy: f64 = 0.0;
        var cz: f64 = 0.0;
        var aabb_min: [3]f64 = @splat(std.math.inf(f64));
        var aabb_max: [3]f64 = @splat(-std.math.inf(f64));
        var drug_sum: f64 = 0.0;
        var all_void = true;

        raw_lining.clearRetainingCapacity();
        rep_points.clearRetainingCapacity();

        // Pick representative pocket (lowest rank_zero, tie-break by earlier panel index) for descriptors.
        var rep_mem: MemberPocket = members.items[cl.items[0]];
        for (cl.items) |mi_idx| {
            const m = members.items[mi_idx];
            if (m.rank_zero < rep_mem.rank_zero or (m.rank_zero == rep_mem.rank_zero and m.panel_idx < rep_mem.panel_idx)) {
                rep_mem = m;
            }
            const p = sub_results[m.panel_idx].?.pockets[m.pocket_idx];
            if (best_rank_per_panel[m.panel_idx] == null or m.rank_zero < best_rank_per_panel[m.panel_idx].?) {
                best_rank_per_panel[m.panel_idx] = m.rank_zero;
            }
            cx += p.centroid[0];
            cy += p.centroid[1];
            cz += p.centroid[2];
            inline for (0..3) |d| {
                aabb_min[d] = @min(aabb_min[d], p.aabb_min[d]);
                aabb_max[d] = @max(aabb_max[d], p.aabb_max[d]);
            }
            drug_sum += p.drug_score;
            if (!p.is_void) all_void = false;
            try raw_lining.appendSlice(allocator, p.lining_atoms);
            try rep_points.append(allocator, p.centroid);
        }

        var votes_list: std.ArrayList(params_mod.DetectorKind) = .empty;
        errdefer votes_list.deinit(allocator);
        var rrf_sum: f64 = 0.0;
        for (best_rank_per_panel, 0..) |maybe_r, pi| {
            if (maybe_r) |rk| {
                try votes_list.append(allocator, panel_list.items[pi]);
                rrf_sum += 1.0 / (1.0 + @as(f64, @floatFromInt(rk)));
            }
        }
        const n_agree: u32 = @intCast(votes_list.items.len);
        if (n_agree < params.consensus.min_agreement) {
            votes_list.deinit(allocator);
            continue;
        }

        // Canonical vote order (sorted by DetectorKind enum value).
        std.sort.block(params_mod.DetectorKind, votes_list.items, {}, struct {
            fn asc(_: void, a: params_mod.DetectorKind, b: params_mod.DetectorKind) bool {
                return @backingInt(a) < @backingInt(b);
            }
        }.asc);

        const inv_n = 1.0 / @as(f64, @floatFromInt(cl.items.len));
        const centroid = [3]f64{ cx * inv_n, cy * inv_n, cz * inv_n };
        var max_r2: f64 = 0.0;
        for (rep_points.items) |pt| {
            max_r2 = @max(max_r2, centroidDistSq(pt, centroid));
        }

        const lining = try candidate.populateLining(allocator, atoms, raw_lining.items);
        errdefer {
            if (lining.atoms.len > 0) allocator.free(lining.atoms);
            if (lining.residues.len > 0) allocator.free(lining.residues);
        }

        // Store member centroids as compact `.voxels` geometry (self-contained, no dangling sphere refs).
        const pts_owned = try allocator.dupe([3]f64, rep_points.items);
        errdefer allocator.free(pts_owned);
        const votes_owned = try votes_list.toOwnedSlice(allocator);
        errdefer allocator.free(votes_owned);

        const rep_p = sub_results[rep_mem.panel_idx].?.pockets[rep_mem.pocket_idx];
        const consensus_score = @as(f64, @floatFromInt(n_agree)) + rrf_sum / @as(f64, @floatFromInt(n_panel));

        try out_pockets.append(allocator, .{
            .detector = .consensus,
            .geometry = .{
                .voxels = .{
                    .points = pts_owned,
                    .voxel_size = 1.0,
                },
            },
            .lining_atoms = lining.atoms,
            .lining_residues = lining.residues,
            .centroid = centroid,
            .aabb_min = aabb_min,
            .aabb_max = aabb_max,
            .bounding_radius = @max(@sqrt(max_r2), rep_p.bounding_radius),
            .is_void = all_void,
            .consensus_detectors = n_agree,
            .detector_votes = votes_owned,
            .score = consensus_score,
            .drug_score = drug_sum * inv_n,
            .descriptors = rep_p.descriptors,
        });
    }

    // Rank descending by (score, consensus_detectors, centroid[0] asc) for strict determinism.
    std.sort.block(candidate.PocketCandidate, out_pockets.items, {}, struct {
        fn lessThan(_: void, lhs: candidate.PocketCandidate, rhs: candidate.PocketCandidate) bool {
            if (lhs.score != rhs.score) return lhs.score > rhs.score;
            if (lhs.consensus_detectors != rhs.consensus_detectors) return lhs.consensus_detectors > rhs.consensus_detectors;
            if (lhs.centroid[0] != rhs.centroid[0]) return lhs.centroid[0] < rhs.centroid[0];
            if (lhs.centroid[1] != rhs.centroid[1]) return lhs.centroid[1] < rhs.centroid[1];
            return lhs.centroid[2] < rhs.centroid[2];
        }
    }.lessThan);
    for (out_pockets.items, 0..) |*p, i| p.id = @intCast(i + 1);

    if (timing) |t| t.counts.pockets = out_pockets.items.len;

    return .{
        .allocator = allocator,
        .detector = .consensus,
        .scorer = params.scorer,
        .pockets = try out_pockets.toOwnedSlice(allocator),
        .spheres = &.{},
        .atom_sasa = try allocator.alloc(candidate.AtomSasa, 0),
    };
}

// ===== Tests =====

const loader = @import("../io/loader.zig");
const json_io = @import("../io/json.zig");

test "consensus: smoke and bit-identical determinism on small.pdb" {
    const alloc = std.testing.allocator;
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    var r1 = try detectConsensus(alloc, loaded.detectionView(), loaded.sasaView(), .{
        .detector = .consensus,
        .n_threads = 1,
    }, null);
    defer r1.deinit();

    try std.testing.expect(r1.pockets.len > 0);
    // Top consensus pocket should have >= 2 agreeing orthogonal detectors on small.pdb.
    try std.testing.expect(r1.pockets[0].consensus_detectors >= 2);
    try std.testing.expectEqual(@as(usize, r1.pockets[0].consensus_detectors), r1.pockets[0].detector_votes.len);
    for (1..r1.pockets.len) |i| {
        try std.testing.expect(r1.pockets[i - 1].score >= r1.pockets[i].score);
    }

    var r4 = try detectConsensus(alloc, loaded.detectionView(), loaded.sasaView(), .{
        .detector = .consensus,
        .n_threads = 4,
    }, null);
    defer r4.deinit();

    var aw1: std.Io.Writer.Allocating = .init(alloc);
    defer aw1.deinit();
    try json_io.writeDetectionResult(&aw1.writer, &r1);

    var aw4: std.Io.Writer.Allocating = .init(alloc);
    defer aw4.deinit();
    try json_io.writeDetectionResult(&aw4.writer, &r4);

    try std.testing.expectEqualStrings(aw1.written(), aw4.written());
}
