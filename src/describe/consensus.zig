//! Multi-Detector Consensus Mode (`--method consensus`).
//!
//! Runs a high-precision orthogonal non-percolating panel of pocket detectors
//! (default: `alpha_sphere`, `castp`, `sitemap`, `topofield`, configurable via
//! `ConsensusParams`), ranks every member detector with the zero-leakage
//! calibrated `zscore` scorer, filters giant percolating outlier pockets
//! (`max_lining_residues`), and merges overlapping pockets across distinct
//! detectors via non-chaining greedy anchor clustering (`centroid <= 4.0 A` OR
//! `residue Jaccard >= 0.35`, at most one pocket per detector per cluster).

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
    score: f64,
};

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
/// ranked consensus pockets without transitive chaining.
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

    // Run each detector in the orthogonal panel, scored with calibrated `zscore`.
    var members: std.ArrayList(MemberPocket) = .empty;
    defer members.deinit(allocator);

    const max_res = params.consensus.max_lining_residues;
    for (panel_list.items, 0..) |dk, pi| {
        var sub_p = params;
        sub_p.detector = dk;
        sub_p.scorer = .calibrated;
        const res = try pipeline.detectSinglePocketsTimed(allocator, atoms, sasa_atoms, sub_p, null);
        sub_results[pi] = res;
        for (res.pockets, 0..) |pk, ki| {
            // Giant-pocket guard: skip abnormal percolating outlier pockets.
            if (pk.lining_residues.len > max_res) continue;
            const sc = if (std.math.isFinite(pk.score)) pk.score else 0.0;
            try members.append(allocator, .{
                .panel_idx = pi,
                .detector = dk,
                .rank_zero = ki,
                .pocket_idx = ki,
                .score = sc,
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

    // Sort candidate member pockets globally by descending calibrated score
    // (tie-break by rank, then panel index, then pocket index) for deterministic
    // non-chaining anchor clustering.
    std.sort.block(MemberPocket, members.items, {}, struct {
        fn lessThan(_: void, a: MemberPocket, b: MemberPocket) bool {
            if (a.score != b.score) return a.score > b.score;
            if (a.rank_zero != b.rank_zero) return a.rank_zero < b.rank_zero;
            if (a.panel_idx != b.panel_idx) return a.panel_idx < b.panel_idx;
            return a.pocket_idx < b.pocket_idx;
        }
    }.lessThan);

    const Cluster = struct {
        anchor: usize,
        has_panel: [8]bool = @splat(false),
        member_indices: std.ArrayList(usize) = .empty,
    };
    var clusters: std.ArrayList(Cluster) = .empty;
    defer {
        for (clusters.items) |*cl| cl.member_indices.deinit(allocator);
        clusters.deinit(allocator);
    }

    const max_d2 = params.consensus.centroid_distance * params.consensus.centroid_distance;
    const min_jacc = params.consensus.min_residue_jaccard;

    for (members.items, 0..) |m, mi| {
        const pm = sub_results[m.panel_idx].?.pockets[m.pocket_idx];

        var best_cl: ?usize = null;
        var best_jacc: f64 = -1.0;
        var best_d2: f64 = std.math.inf(f64);

        for (clusters.items, 0..) |cl, ci| {
            // At most one pocket per detector per consensus cluster (prevents chaining).
            if (cl.has_panel[m.panel_idx]) continue;
            const am = members.items[cl.anchor];
            const pa = sub_results[am.panel_idx].?.pockets[am.pocket_idx];

            const d2 = centroidDistSq(pm.centroid, pa.centroid);
            const jacc = residueJaccard(pm.lining_residues, pa.lining_residues);
            if (d2 <= max_d2 or jacc >= min_jacc) {
                if (best_cl == null or jacc > best_jacc or (jacc == best_jacc and d2 < best_d2)) {
                    best_cl = ci;
                    best_jacc = jacc;
                    best_d2 = d2;
                }
            }
        }

        if (best_cl) |ci| {
            clusters.items[ci].has_panel[m.panel_idx] = true;
            try clusters.items[ci].member_indices.append(allocator, mi);
        } else {
            var cl: Cluster = .{ .anchor = mi };
            cl.has_panel[m.panel_idx] = true;
            try cl.member_indices.append(allocator, mi);
            try clusters.append(allocator, cl);
        }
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
    var atom_counts: std.AutoHashMapUnmanaged(u32, u32) = .empty;
    defer atom_counts.deinit(allocator);

    for (clusters.items) |cl| {
        const n_agree: u32 = @intCast(cl.member_indices.items.len);
        if (n_agree < params.consensus.min_agreement) continue;

        var votes_list: std.ArrayList(params_mod.DetectorKind) = .empty;
        errdefer votes_list.deinit(allocator);

        var wx: f64 = 0.0;
        var wy: f64 = 0.0;
        var wz: f64 = 0.0;
        var w_sum: f64 = 0.0;
        var score_sum: f64 = 0.0;
        var max_score: f64 = 0.0;
        var drug_w_sum: f64 = 0.0;
        var all_void = true;

        raw_lining.clearRetainingCapacity();
        rep_points.clearRetainingCapacity();
        atom_counts.clearRetainingCapacity();

        const anchor_m = members.items[cl.anchor];
        const anchor_p = sub_results[anchor_m.panel_idx].?.pockets[anchor_m.pocket_idx];
        var aabb_min: [3]f64 = anchor_p.aabb_min;
        var aabb_max: [3]f64 = anchor_p.aabb_max;

        for (cl.member_indices.items) |mi_idx| {
            const m = members.items[mi_idx];
            const p = sub_results[m.panel_idx].?.pockets[m.pocket_idx];
            try votes_list.append(allocator, m.detector);

            const sc = std.math.clamp(m.score, 0.0, 1.0);
            const wt = @max(sc, 1e-4);
            wx += wt * p.centroid[0];
            wy += wt * p.centroid[1];
            wz += wt * p.centroid[2];
            w_sum += wt;
            score_sum += sc;
            max_score = @max(max_score, sc);
            const ds = if (std.math.isFinite(p.drug_score)) std.math.clamp(p.drug_score, 0.0, 1.0) else 0.0;
            drug_w_sum += wt * ds;

            inline for (0..3) |d| {
                aabb_min[d] = @min(aabb_min[d], p.aabb_min[d]);
                aabb_max[d] = @max(aabb_max[d], p.aabb_max[d]);
            }
            if (!p.is_void) all_void = false;
            try rep_points.append(allocator, p.centroid);

            for (p.lining_atoms) |ai| {
                const gop = try atom_counts.getOrPut(allocator, ai);
                if (!gop.found_existing) {
                    gop.value_ptr.* = 1;
                } else {
                    gop.value_ptr.* += 1;
                }
            }
        }

        // Canonical vote order (sorted by DetectorKind enum value).
        std.sort.block(params_mod.DetectorKind, votes_list.items, {}, struct {
            fn asc(_: void, a: params_mod.DetectorKind, b: params_mod.DetectorKind) bool {
                return @backingInt(a) < @backingInt(b);
            }
        }.asc);

        const inv_w = if (w_sum > 0.0) 1.0 / w_sum else 1.0;
        const centroid = [3]f64{ wx * inv_w, wy * inv_w, wz * inv_w };
        var max_r2: f64 = 0.0;
        for (rep_points.items) |pt| {
            max_r2 = @max(max_r2, centroidDistSq(pt, centroid));
        }

        // Lining atoms: prefer atoms supported by >= 2 agreeing detectors (improves
        // residue precision & prevents union bloat), falling back to anchor pocket atoms.
        if (n_agree >= 2) {
            var ait = atom_counts.iterator();
            while (ait.next()) |entry| {
                if (entry.value_ptr.* >= 2) try raw_lining.append(allocator, entry.key_ptr.*);
            }
        }
        if (raw_lining.items.len == 0) {
            try raw_lining.appendSlice(allocator, anchor_p.lining_atoms);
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

        // Scale-free calibrated consensus score in [0, 1] combining multi-detector
        // calibrated probability mass with peak member confidence.
        const panel_f: f64 = @floatFromInt(n_panel);
        const consensus_score = 0.75 * (score_sum / panel_f) + 0.25 * max_score;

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
            .bounding_radius = @max(@sqrt(max_r2), anchor_p.bounding_radius),
            .is_void = all_void,
            .consensus_detectors = n_agree,
            .detector_votes = votes_owned,
            .score = consensus_score,
            .drug_score = drug_w_sum * inv_w,
            .descriptors = anchor_p.descriptors,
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
