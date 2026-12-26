//! P2Rank-Style SAS-Point Clustering, Pocket Aggregation & Per-Residue Profiles.
//!
//! Pipeline:
//!   1. Filter exposed SAS points with `prob >= point_threshold` (default `0.35`).
//!   2. Single-linkage cluster positive points at `cluster_distance` (default `3.0 A`)
//!      via `geom/clustering.zig::singleLinkagePoints` (backed by Lean-4-proven
//!      `zbiokit_commons.spatial.Grid`, preserving all `clustering.zig` invariants).
//!   3. Score each cluster by the P2Rank squared-probability sum `S(C) = sum_{i in C} p_i^2`,
//!      plus `mean_prob`, `max_prob`, probability-squared-weighted centroid, AABB,
//!      and dual-numbered lining residues within `lining_distance` (default `4.0 A`).
//!   4. Emit standard `candidate.PocketCandidate` records (`.probe_points` geometry)
//!      so all zpocket descriptors, NRDLD `zdrug` druggability, and modern I/O
//!      (JSON, JSONL, CSV, Parquet, mmCIF, BCIF, Vina, Boltz, MVSJ) work seamlessly.
//!   5. Compute per-residue `ResidueSasRankProfile` (`max_prob`, `top3_mean_prob`,
//!      `sum_p2`, `n_sas_points`, dual `label_*`/`auth_*` IDs) for direct
//!      CryptoBench / PocketMiner residue-level evaluation.

const std = @import("std");
const math = std.math;
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const sv = @import("../model/structure_view.zig");
const candidate = @import("../model/candidate.zig");
const ff_params = @import("../chem/ff_params.zig");
const clustering = @import("../geom/clustering.zig");
const ensemble_mod = @import("../dyn/ensemble.zig");
const surface_mod = @import("surface.zig");

pub const Error = error{
    InvalidParams,
} || Allocator.Error;

/// Parameters controlling SAS-point filtering, clustering, and lining assignment.
pub const ClusterParams = struct {
    /// Minimum SAS-point probability to include in pocket clustering (default: 0.35).
    point_threshold: f64 = 0.35,
    /// Single-linkage clustering distance in Angstroms (default: 3.0 A).
    cluster_distance: f64 = 3.0,
    /// Minimum number of positive SAS points required to emit a pocket cluster (default: 3).
    min_cluster_points: u32 = 3,
    /// Distance cutoff from cluster SAS points to receptor heavy atoms for lining residues (default: 4.0 A).
    lining_distance: f64 = 4.0,

    pub fn validate(self: ClusterParams) Error!void {
        if (!math.isFinite(self.point_threshold) or self.point_threshold < 0.0 or self.point_threshold > 1.0) {
            return error.InvalidParams;
        }
        if (!math.isFinite(self.cluster_distance) or self.cluster_distance <= 0.0) return error.InvalidParams;
        if (self.min_cluster_points == 0) return error.InvalidParams;
        if (!math.isFinite(self.lining_distance) or self.lining_distance <= 0.0) return error.InvalidParams;
    }
};

/// SASRank-specific cluster probability summary paired 1:1 with each ranked `PocketCandidate`.
pub const ClusterStats = struct {
    /// P2Rank squared-probability sum `sum_{i in C} p_i^2`.
    sum_p2: f64 = 0.0,
    /// Arithmetic mean probability across points in the cluster.
    mean_prob: f64 = 0.0,
    /// Maximum point probability in the cluster.
    max_prob: f64 = 0.0,
    /// Number of positive SAS points in the cluster.
    n_points: u32 = 0,
};

/// Per-residue SASRank binding-site profile for direct CryptoBench residue evaluation.
pub const ResidueSasRankProfile = struct {
    residue: candidate.ResidueRef,
    /// Maximum SAS-point probability across exposed SAS points owned by this residue.
    max_prob: f64 = 0.0,
    /// Mean of the top `min(3, n_sas_points)` probabilities on this residue.
    top3_mean_prob: f64 = 0.0,
    /// Sum of squared probabilities `sum(p_i^2)` on this residue.
    sum_p2: f64 = 0.0,
    /// Number of exposed SAS points owned by this residue.
    n_sas_points: u32 = 0,
};

pub const ClusterOutput = struct {
    candidates: []candidate.PocketCandidate,
    stats: []ClusterStats,
    n_positive_points: usize,
};

/// Cluster positive SAS points (`prob >= point_threshold`) into ranked `PocketCandidate`s
/// with `.probe_points` geometry, probability-weighted centroids, AABBs, and lining residues.
pub fn clusterSasPoints(
    allocator: Allocator,
    atoms: sv.StructureView,
    surf: *const surface_mod.SasSurface,
    probs: []const f64,
    params: ClusterParams,
) Error!ClusterOutput {
    try params.validate();
    std.debug.assert(surf.points.len == probs.len);

    // 1. Filter positive SAS points in canonical order.
    var pos_indices: std.ArrayList(u32) = .empty;
    defer pos_indices.deinit(allocator);
    var pos_coords: std.ArrayList([3]f64) = .empty;
    defer pos_coords.deinit(allocator);

    for (surf.points, probs, 0..) |pt, p, i| {
        if (math.isFinite(p) and p >= params.point_threshold) {
            try pos_indices.append(allocator, @intCast(i));
            try pos_coords.append(allocator, pt.pos());
        }
    }

    const n_pos = pos_indices.items.len;
    if (n_pos < params.min_cluster_points) {
        return .{
            .candidates = try allocator.alloc(candidate.PocketCandidate, 0),
            .stats = try allocator.alloc(ClusterStats, 0),
            .n_positive_points = n_pos,
        };
    }

    // 2. Single-linkage clustering on Lean-proven spatial.Grid.
    const labels = try clustering.singleLinkagePoints(allocator, pos_coords.items, params.cluster_distance);
    defer allocator.free(labels);

    var n_clusters: usize = 0;
    for (labels) |lbl| {
        if (@as(usize, lbl) + 1 > n_clusters) n_clusters = @as(usize, lbl) + 1;
    }

    const counts = try allocator.alloc(u32, n_clusters);
    defer allocator.free(counts);
    @memset(counts, 0);
    for (labels) |lbl| counts[lbl] += 1;

    // Build CSR grouping of positive-point indices per cluster.
    const offsets = try allocator.alloc(usize, n_clusters + 1);
    defer allocator.free(offsets);
    var running: usize = 0;
    for (0..n_clusters) |c| {
        offsets[c] = running;
        running += counts[c];
    }
    offsets[n_clusters] = running;

    const cursor = try allocator.dupe(usize, offsets[0..n_clusters]);
    defer allocator.free(cursor);
    const members = try allocator.alloc(u32, n_pos);
    defer allocator.free(members);
    for (labels, 0..) |lbl, pi| {
        members[cursor[lbl]] = pos_indices.items[pi];
        cursor[lbl] += 1;
    }

    // Build AutoGrid over heavy atoms for lining residue extraction (radius = lining_distance).
    var heavy_grid_opt = try spatial.AutoGrid.init(allocator, surf.heavy_coords, params.lining_distance + 1e-4);
    defer if (heavy_grid_opt) |*g| g.deinit(allocator);
    const heavy_grid_ptr: ?*const spatial.AutoGrid = if (heavy_grid_opt) |*g| g else null;
    const lining_sq = params.lining_distance * params.lining_distance;

    const ClusterRecord = struct {
        cand: candidate.PocketCandidate,
        stat: ClusterStats,
        orig_cid: usize,
    };
    var records: std.ArrayList(ClusterRecord) = .empty;
    errdefer {
        for (records.items) |*r| r.cand.deinit(allocator);
        records.deinit(allocator);
    }

    var raw_lining: std.ArrayList(u32) = .empty;
    defer raw_lining.deinit(allocator);

    for (0..n_clusters) |cid| {
        const mems = members[offsets[cid]..offsets[cid + 1]];
        if (mems.len < params.min_cluster_points) continue;

        const pts_out = try allocator.alloc([3]f64, mems.len);
        errdefer allocator.free(pts_out);
        const energies_out = try allocator.alloc(f32, mems.len);
        errdefer allocator.free(energies_out);
        const ptypes_out = try allocator.alloc(u8, mems.len);
        errdefer allocator.free(ptypes_out);

        var sum_p2: f64 = 0.0;
        var sum_p: f64 = 0.0;
        var max_p: f64 = 0.0;
        var w_cx: f64 = 0.0;
        var w_cy: f64 = 0.0;
        var w_cz: f64 = 0.0;
        var aabb_min: [3]f64 = @splat(math.inf(f64));
        var aabb_max: [3]f64 = @splat(-math.inf(f64));

        raw_lining.clearRetainingCapacity();

        for (mems, 0..) |si, k| {
            const sp = surf.points[si];
            const pos = sp.pos();
            const p = probs[si];
            const p2 = p * p;

            pts_out[k] = pos;
            energies_out[k] = @floatCast(-p); // negative = more favorable in probe_points convention
            ptypes_out[k] = @backingInt(ff_params.ProbeKind.C);

            sum_p2 += p2;
            sum_p += p;
            if (p > max_p) max_p = p;
            w_cx += p2 * pos[0];
            w_cy += p2 * pos[1];
            w_cz += p2 * pos[2];

            inline for (0..3) |d| {
                if (pos[d] < aabb_min[d]) aabb_min[d] = pos[d];
                if (pos[d] > aabb_max[d]) aabb_max[d] = pos[d];
            }

            // Collect receptor heavy atoms within `lining_distance` (4.0 A) of SAS point.
            try raw_lining.append(allocator, sp.owner_atom);
            if (heavy_grid_ptr) |g| {
                if (g.neighbors(pos)) |it_const| {
                    var it = it_const;
                    while (it.next()) |hj| {
                        const hc = surf.heavy_coords[hj];
                        const dx = pos[0] - hc[0];
                        const dy = pos[1] - hc[1];
                        const dz = pos[2] - hc[2];
                        if (dx * dx + dy * dy + dz * dz <= lining_sq) {
                            try raw_lining.append(allocator, surf.heavy_to_atom[hj]);
                        }
                    }
                    continue;
                }
            }
            for (surf.heavy_coords, 0..) |hc, hj| {
                const dx = pos[0] - hc[0];
                const dy = pos[1] - hc[1];
                const dz = pos[2] - hc[2];
                if (dx * dx + dy * dy + dz * dz <= lining_sq) {
                    try raw_lining.append(allocator, surf.heavy_to_atom[hj]);
                }
            }
        }

        const centroid: [3]f64 = if (sum_p2 > 1e-12)
            .{ w_cx / sum_p2, w_cy / sum_p2, w_cz / sum_p2 }
        else blk: {
            var gx: f64 = 0.0;
            var gy: f64 = 0.0;
            var gz: f64 = 0.0;
            for (pts_out) |pt| {
                gx += pt[0];
                gy += pt[1];
                gz += pt[2];
            }
            const inv_n = 1.0 / @as(f64, @floatFromInt(pts_out.len));
            break :blk .{ gx * inv_n, gy * inv_n, gz * inv_n };
        };

        var max_rad_sq: f64 = 0.0;
        for (pts_out) |pt| {
            const dx = pt[0] - centroid[0];
            const dy = pt[1] - centroid[1];
            const dz = pt[2] - centroid[2];
            const r2 = dx * dx + dy * dy + dz * dz;
            if (r2 > max_rad_sq) max_rad_sq = r2;
        }

        const lining = try candidate.populateLining(allocator, atoms, raw_lining.items);

        try records.append(allocator, .{
            .cand = .{
                .id = 0,
                .detector = .sasrank,
                .geometry = .{ .probe_points = .{
                    .points = pts_out,
                    .energies = energies_out,
                    .probe_types = ptypes_out,
                    .grid_spacing = 1.0,
                } },
                .lining_atoms = lining.atoms,
                .lining_residues = lining.residues,
                .centroid = centroid,
                .aabb_min = aabb_min,
                .aabb_max = aabb_max,
                .bounding_radius = @sqrt(max_rad_sq),
                .score = sum_p2,
                .drug_score = 0.0,
            },
            .stat = .{
                .sum_p2 = sum_p2,
                .mean_prob = sum_p / @as(f64, @floatFromInt(mems.len)),
                .max_prob = max_p,
                .n_points = @intCast(mems.len),
            },
            .orig_cid = cid,
        });
    }

    // Deterministic descending ranking by P2Rank `sum_p2` score.
    std.sort.block(ClusterRecord, records.items, {}, struct {
        fn lessThan(_: void, a: ClusterRecord, b: ClusterRecord) bool {
            if (a.stat.sum_p2 != b.stat.sum_p2) return a.stat.sum_p2 > b.stat.sum_p2;
            if (a.stat.max_prob != b.stat.max_prob) return a.stat.max_prob > b.stat.max_prob;
            if (a.stat.n_points != b.stat.n_points) return a.stat.n_points > b.stat.n_points;
            return a.orig_cid < b.orig_cid;
        }
    }.lessThan);

    const out_cands = try allocator.alloc(candidate.PocketCandidate, records.items.len);
    errdefer allocator.free(out_cands);
    const out_stats = try allocator.alloc(ClusterStats, records.items.len);
    errdefer allocator.free(out_stats);

    for (records.items, 0..) |*rec, i| {
        rec.cand.id = @intCast(i + 1);
        out_cands[i] = rec.cand;
        out_stats[i] = rec.stat;
    }
    // Ownership moved into `out_cands`; free only the temporary slice header.
    records.deinit(allocator);

    return .{
        .candidates = out_cands,
        .stats = out_stats,
        .n_positive_points = n_pos,
    };
}

/// Compute per-residue SASRank summary profiles (`max_prob`, `top3_mean_prob`, `sum_p2`, `n_sas_points`)
/// for every residue in `res_map` (direct CryptoBench / PocketMiner evaluation).
pub fn computeResidueProfiles(
    allocator: Allocator,
    res_map: *const ensemble_mod.ResidueMap,
    surf: *const surface_mod.SasSurface,
    probs: []const f64,
) Allocator.Error![]ResidueSasRankProfile {
    const n_res = res_map.residueCount();
    const profiles = try allocator.alloc(ResidueSasRankProfile, n_res);
    errdefer allocator.free(profiles);

    const Top3 = struct {
        vals: [3]f64 = .{ 0.0, 0.0, 0.0 },
        count: u32 = 0,
        sum_p2: f64 = 0.0,

        inline fn push(self: *@This(), p: f64) void {
            self.count += 1;
            self.sum_p2 += p * p;
            if (p > self.vals[0]) {
                self.vals[2] = self.vals[1];
                self.vals[1] = self.vals[0];
                self.vals[0] = p;
            } else if (p > self.vals[1]) {
                self.vals[2] = self.vals[1];
                self.vals[1] = p;
            } else if (p > self.vals[2]) {
                self.vals[2] = p;
            }
        }
    };

    const accum = try allocator.alloc(Top3, n_res);
    defer allocator.free(accum);
    @memset(accum, .{});

    for (surf.points, probs) |pt, raw_p| {
        if (pt.owner_res >= n_res) continue;
        const p = if (math.isFinite(raw_p)) @max(0.0, raw_p) else 0.0;
        accum[pt.owner_res].push(p);
    }

    for (0..n_res) |r| {
        const a = accum[r];
        const k: usize = @min(a.count, 3);
        var top_sum: f64 = 0.0;
        for (0..k) |j| top_sum += a.vals[j];
        profiles[r] = .{
            .residue = res_map.residues[r],
            .max_prob = if (a.count > 0) a.vals[0] else 0.0,
            .top3_mean_prob = if (k > 0) top_sum / @as(f64, @floatFromInt(k)) else 0.0,
            .sum_p2 = a.sum_p2,
            .n_sas_points = a.count,
        };
    }

    return profiles;
}

// ===== Tests =====

test "cluster: P2Rank squared-probability clustering, ranking, and residue profiles" {
    const alloc = std.testing.allocator;
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(alloc);
    // Two well-separated atoms on two residues.
    try b.append(alloc, .{
        .x = 0.0,
        .y = 0.0,
        .z = 0.0,
        .vdw_radius = 1.70,
        .element = 6,
        .is_polar = false,
        .atom_name = "CA",
        .comp_id = "PHE",
        .label_asym_id = "A",
        .label_seq_id = 1,
        .auth_asym_id = "A",
        .auth_seq_id = 10,
    });
    try b.append(alloc, .{
        .x = 25.0,
        .y = 0.0,
        .z = 0.0,
        .vdw_radius = 1.70,
        .element = 6,
        .is_polar = false,
        .atom_name = "CA",
        .comp_id = "TRP",
        .label_asym_id = "A",
        .label_seq_id = 2,
        .auth_asym_id = "A",
        .auth_seq_id = 20,
    });
    var owned = try b.toOwned(alloc);
    defer owned.deinit();

    var rmap = try ensemble_mod.extractResidueMap(alloc, owned.view());
    defer rmap.deinit();

    // Synthesize two clusters of SAS points: res 0 (3 pts @ 0.5 -> sum_p2 = 0.75) vs res 1 (4 pts @ 0.8 -> sum_p2 = 2.56).
    const pts = try alloc.dupe(surface_mod.SasPoint, &.{
        .{ .x = 1.0, .y = 0.0, .z = 0.0, .nx = 1, .ny = 0, .nz = 0, .owner_atom = 0, .owner_res = 0 },
        .{ .x = 2.0, .y = 0.0, .z = 0.0, .nx = 1, .ny = 0, .nz = 0, .owner_atom = 0, .owner_res = 0 },
        .{ .x = 1.5, .y = 1.0, .z = 0.0, .nx = 0, .ny = 1, .nz = 0, .owner_atom = 0, .owner_res = 0 },
        .{ .x = 25.5, .y = 0.0, .z = 0.0, .nx = 1, .ny = 0, .nz = 0, .owner_atom = 1, .owner_res = 1 },
        .{ .x = 26.5, .y = 0.0, .z = 0.0, .nx = 1, .ny = 0, .nz = 0, .owner_atom = 1, .owner_res = 1 },
        .{ .x = 26.0, .y = 1.0, .z = 0.0, .nx = 0, .ny = 1, .nz = 0, .owner_atom = 1, .owner_res = 1 },
        .{ .x = 26.0, .y = -1.0, .z = 0.0, .nx = 0, .ny = -1, .nz = 0, .owner_atom = 1, .owner_res = 1 },
        .{ .x = 12.0, .y = 0.0, .z = 0.0, .nx = 0, .ny = 1, .nz = 0, .owner_atom = 0, .owner_res = 0 }, // below threshold
    });
    const hc = try alloc.dupe([3]f64, &.{ .{ 0, 0, 0 }, .{ 25, 0, 0 } });
    const hv = try alloc.dupe(f64, &.{ 1.7, 1.7 });
    const h2a = try alloc.dupe(u32, &.{ 0, 1 });
    const hr = try alloc.dupe(u32, &.{ 0, 1 });
    var surf = surface_mod.SasSurface{
        .allocator = alloc,
        .points = pts,
        .heavy_coords = hc,
        .heavy_vdw = hv,
        .heavy_to_atom = h2a,
        .heavy_res = hr,
    };
    defer surf.deinit();

    const probs = [_]f64{ 0.5, 0.5, 0.5, 0.8, 0.8, 0.8, 0.8, 0.1 };

    const out = try clusterSasPoints(alloc, owned.view(), &surf, &probs, .{
        .point_threshold = 0.35,
        .cluster_distance = 3.0,
        .min_cluster_points = 3,
        .lining_distance = 4.0,
    });
    defer {
        for (out.candidates) |*c| c.deinit(alloc);
        alloc.free(out.candidates);
        alloc.free(out.stats);
    }

    try std.testing.expectEqual(@as(usize, 7), out.n_positive_points);
    try std.testing.expectEqual(@as(usize, 2), out.candidates.len);
    // Higher sum_p2 cluster (res 1, 2.56) must rank #1.
    try std.testing.expectEqual(@as(u32, 1), out.candidates[0].id);
    try std.testing.expectApproxEqAbs(@as(f64, 2.56), out.candidates[0].score, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.75), out.candidates[1].score, 1e-12);

    const rprofs = try computeResidueProfiles(alloc, &rmap, &surf, &probs);
    defer alloc.free(rprofs);
    try std.testing.expectEqual(@as(usize, 2), rprofs.len);
    try std.testing.expectEqual(@as(u32, 4), rprofs[0].n_sas_points);
    try std.testing.expectApproxEqAbs(@as(f64, 0.5), rprofs[0].max_prob, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.5), rprofs[0].top3_mean_prob, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 0.76), rprofs[0].sum_p2, 1e-12);
    try std.testing.expectEqual(@as(u32, 4), rprofs[1].n_sas_points);
    try std.testing.expectApproxEqAbs(@as(f64, 0.8), rprofs[1].top3_mean_prob, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 2.56), rprofs[1].sum_p2, 1e-12);
}
