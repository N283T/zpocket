//! Parallel Ensemble Pocket Tracking & 3D Openness / Cryptic Opening Density Maps
//! for `zpocket dyn` (`DynPocket`).
//!
//! Guarantees:
//! - 100% deterministic across `--threads 1` vs `--threads N` (parallel frame
//!   detection writes to disjoint frame slots; track clustering and volumetric
//!   accumulation execute in canonical frame & score order).
//! - Non-chaining anchor pocket tracking (`centroid <= 4.5 Å` OR
//!   `lining-residue Jaccard >= 0.25`, anchored by best-scoring frame).
//! - Normalized Boltzmann openness map `p_open(x) in [0, 1]` and cryptic opening
//!   gain map `max(0, p_open_dyn(x) - p_open_apo(x)) * max(0, score_dyn_max(x) - score_apo(x))`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const thread = commons.thread;
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const consensus = @import("../describe/consensus.zig");
const voxel_grid = @import("../geom/voxel_grid.zig");
const pipeline = @import("../apps/pipeline.zig");
const ensemble_mod = @import("ensemble.zig");

pub const TrackParams = struct {
    /// Maximum centroid distance (A) for matching a frame pocket to a track anchor.
    centroid_match_distance: f64 = 4.5,
    /// Minimum lining-residue Jaccard index for matching a frame pocket to a track anchor.
    min_residue_jaccard: f64 = 0.25,
    /// Voxel spacing (A) for 3D openness frequency & cryptic opening gain maps.
    volume_grid_spacing: f64 = 1.0,
    /// Padding (A) around apo structure bounding box for 3D volumetric maps.
    volume_grid_padding: f64 = 5.0,
    /// Compute 3D volumetric openness & cryptic gain grids.
    compute_volume_maps: bool = false,
    /// Worker thread count for parallel ensemble pocket detection.
    n_threads: u32 = 1,

    pub fn validate(self: TrackParams) error{InvalidParams}!void {
        if (!std.math.isFinite(self.centroid_match_distance) or self.centroid_match_distance < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.min_residue_jaccard) or self.min_residue_jaccard < 0.0 or self.min_residue_jaccard > 1.0) return error.InvalidParams;
        if (!std.math.isFinite(self.volume_grid_spacing) or self.volume_grid_spacing <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.volume_grid_padding) or self.volume_grid_padding < 0.0) return error.InvalidParams;
        if (self.n_threads == 0) return error.InvalidParams;
    }
};

/// Single frame observation matched into a dynamic pocket track.
pub const TrackObservation = struct {
    frame_idx: u32,
    pocket_idx: u32,
    score: f64,
    drug_score: f64,
    volume: f64,
    centroid: [3]f64,
};

/// Raw matched track across ensemble frames (before cryptic/allosteric scoring).
pub const RawTrack = struct {
    anchor_frame: u32,
    anchor_pocket: u32,
    anchor_centroid: [3]f64,
    observations: []TrackObservation,

    pub fn deinit(self: *RawTrack, allocator: Allocator) void {
        if (self.observations.len > 0) allocator.free(self.observations);
        self.* = undefined;
    }
};

/// 3D volumetric openness frequency and cryptic opening gain grids (C-order `(ix * ny + iy) * nz + iz`).
pub const DynVolumeMaps = struct {
    allocator: Allocator,
    grid: voxel_grid.VoxelGrid,
    /// Boltzmann-weighted pocket openness probability `p_open(x) in [0, 1]`.
    openness_freq: []f32,
    /// Cryptic opening gain `max(0, p_open_dyn(x) - p_open_apo(x)) * max(0, score_dyn_max(x) - score_apo(x))`.
    cryptic_gain: []f32,

    pub fn deinit(self: *DynVolumeMaps) void {
        self.allocator.free(self.openness_freq);
        self.allocator.free(self.cryptic_gain);
        self.* = undefined;
    }
};

/// Output of parallel ensemble pocket detection and tracking.
pub const TrackingResult = struct {
    allocator: Allocator,
    /// Full `DetectionResult` for every ensemble frame `0..F-1`.
    frame_results: []candidate.DetectionResult,
    /// Matched dynamic pocket tracks across frames.
    tracks: []RawTrack,
    /// Optional 3D volumetric density maps.
    volume_maps: ?DynVolumeMaps = null,

    pub fn deinit(self: *TrackingResult) void {
        for (self.frame_results) |*r| r.deinit();
        self.allocator.free(self.frame_results);
        for (self.tracks) |*t| t.deinit(self.allocator);
        self.allocator.free(self.tracks);
        if (self.volume_maps) |*vm| vm.deinit();
        self.* = undefined;
    }
};

/// Run pocket detection across all frames of `ensemble` in parallel, match pockets
/// into dynamic tracks, and optionally build 3D openness/cryptic density maps.
pub fn trackEnsemble(
    allocator: Allocator,
    base_view: sv.StructureView,
    ensemble: *const ensemble_mod.Ensemble,
    pipeline_params: params_mod.PipelineParams,
    track_params: TrackParams,
) !TrackingResult {
    try pipeline_params.validate();
    try track_params.validate();

    const n_frames = ensemble.frames.len;
    const opt_results = try allocator.alloc(?candidate.DetectionResult, n_frames);
    defer {
        for (opt_results) |*mr| {
            if (mr.*) |*r| r.deinit();
        }
        allocator.free(opt_results);
    }
    @memset(opt_results, null);

    const errs = try allocator.alloc(?anyerror, n_frames);
    defer allocator.free(errs);
    @memset(errs, null);

    const FrameCtx = struct {
        allocator: Allocator,
        base_view: sv.StructureView,
        frames: []const ensemble_mod.EnsembleFrame,
        params: params_mod.PipelineParams,
        inner_threads: u32,
        results: []?candidate.DetectionResult,
        errs: []?anyerror,

        fn work(c: @This(), start: usize, end: usize) void {
            for (start..end) |f| {
                const fv = c.frames[f].view(c.base_view);
                var p = c.params;
                p.n_threads = c.inner_threads;
                if (pipeline.detectPockets(c.allocator, fv, fv, p)) |res| {
                    c.results[f] = res;
                } else |e| {
                    c.errs[f] = e;
                }
            }
        }
    };

    const outer_threads: usize = if (n_frames <= 1 or track_params.n_threads <= 1) 1 else @min(@as(usize, track_params.n_threads), n_frames);
    const inner_threads: u32 = if (outer_threads == 1) track_params.n_threads else 1;

    const ctx = FrameCtx{
        .allocator = allocator,
        .base_view = base_view,
        .frames = ensemble.frames,
        .params = pipeline_params,
        .inner_threads = inner_threads,
        .results = opt_results,
        .errs = errs,
    };

    if (outer_threads <= 1) {
        FrameCtx.work(ctx, 0, n_frames);
    } else {
        try thread.parallelForRange(
            allocator,
            n_frames,
            .{ .n_threads = outer_threads, .chunk_size = 1 },
            ctx,
            FrameCtx.work,
        );
    }

    for (errs) |me| {
        if (me) |e| return e;
    }

    const frame_results = try allocator.alloc(candidate.DetectionResult, n_frames);
    var moved: usize = 0;
    errdefer {
        for (frame_results[0..moved]) |*r| r.deinit();
        allocator.free(frame_results);
    }
    for (0..n_frames) |f| {
        frame_results[f] = opt_results[f].?;
        opt_results[f] = null;
        moved += 1;
    }

    const tracks = try matchTracks(allocator, frame_results, track_params);
    errdefer {
        for (tracks) |*t| t.deinit(allocator);
        allocator.free(tracks);
    }

    const volume_maps: ?DynVolumeMaps = if (track_params.compute_volume_maps)
        try buildVolumeMaps(allocator, base_view, ensemble, frame_results, track_params)
    else
        null;

    return .{
        .allocator = allocator,
        .frame_results = frame_results,
        .tracks = tracks,
        .volume_maps = volume_maps,
    };
}

const FramePocketRef = struct {
    frame_idx: u32,
    pocket_idx: u32,
    score: f64,
    drug_score: f64,
    volume: f64,
    centroid: [3]f64,
};

fn centroidDistSq(a: [3]f64, b: [3]f64) f64 {
    const dx = a[0] - b[0];
    const dy = a[1] - b[1];
    const dz = a[2] - b[2];
    return dx * dx + dy * dy + dz * dz;
}

/// Non-chaining greedy anchor track matching across frames.
/// Guaranteed deterministic independent of thread count.
fn matchTracks(
    allocator: Allocator,
    frame_results: []const candidate.DetectionResult,
    params: TrackParams,
) Allocator.Error![]RawTrack {
    var refs: std.ArrayList(FramePocketRef) = .empty;
    defer refs.deinit(allocator);

    for (frame_results, 0..) |res, fi| {
        for (res.pockets, 0..) |pk, pi| {
            const vol = if (pk.descriptors) |d| d.volume else 0.0;
            const sc = if (std.math.isFinite(pk.score)) pk.score else 0.0;
            const dr = if (std.math.isFinite(pk.drug_score)) pk.drug_score else 0.0;
            try refs.append(allocator, .{
                .frame_idx = @intCast(fi),
                .pocket_idx = @intCast(pi),
                .score = sc,
                .drug_score = dr,
                .volume = if (std.math.isFinite(vol) and vol > 0.0) vol else 0.0,
                .centroid = pk.centroid,
            });
        }
    }

    if (refs.items.len == 0) {
        return allocator.alloc(RawTrack, 0);
    }

    // Sort globally by descending score, then ascending frame_idx, then ascending pocket_idx.
    std.sort.block(FramePocketRef, refs.items, {}, struct {
        fn lessThan(_: void, a: FramePocketRef, b: FramePocketRef) bool {
            if (a.score != b.score) return a.score > b.score;
            if (a.frame_idx != b.frame_idx) return a.frame_idx < b.frame_idx;
            return a.pocket_idx < b.pocket_idx;
        }
    }.lessThan);

    const n_frames = frame_results.len;
    const TrackBuilder = struct {
        anchor_frame: u32,
        anchor_pocket: u32,
        anchor_centroid: [3]f64,
        seen_frame: []bool,
        obs: std.ArrayList(TrackObservation) = .empty,
    };

    var builders: std.ArrayList(TrackBuilder) = .empty;
    defer {
        for (builders.items) |*tb| {
            allocator.free(tb.seen_frame);
            tb.obs.deinit(allocator);
        }
        builders.deinit(allocator);
    }

    const max_dist_sq = params.centroid_match_distance * params.centroid_match_distance;

    for (refs.items) |ref| {
        const ref_res = frame_results[ref.frame_idx].pockets[ref.pocket_idx].lining_residues;

        var best_track: ?usize = null;
        var best_jac: f64 = -1.0;
        var best_d2: f64 = std.math.inf(f64);

        for (builders.items, 0..) |tb, ti| {
            const anchor_pk = frame_results[tb.anchor_frame].pockets[tb.anchor_pocket];
            const d2 = centroidDistSq(ref.centroid, tb.anchor_centroid);
            const jac = consensus.residueJaccard(ref_res, anchor_pk.lining_residues);
            if (d2 <= max_dist_sq or jac >= params.min_residue_jaccard) {
                const better = if (best_track == null)
                    true
                else if (jac != best_jac)
                    jac > best_jac
                else
                    d2 < best_d2;
                if (better) {
                    best_track = ti;
                    best_jac = jac;
                    best_d2 = d2;
                }
            }
        }

        if (best_track) |ti| {
            // Keep highest-scoring observation per frame (do not create duplicate tracks for split sub-fragments).
            if (!builders.items[ti].seen_frame[ref.frame_idx]) {
                builders.items[ti].seen_frame[ref.frame_idx] = true;
                try builders.items[ti].obs.append(allocator, .{
                    .frame_idx = ref.frame_idx,
                    .pocket_idx = ref.pocket_idx,
                    .score = ref.score,
                    .drug_score = ref.drug_score,
                    .volume = ref.volume,
                    .centroid = ref.centroid,
                });
            }
        } else {
            const seen = try allocator.alloc(bool, n_frames);
            errdefer allocator.free(seen);
            @memset(seen, false);
            seen[ref.frame_idx] = true;

            var obs: std.ArrayList(TrackObservation) = .empty;
            errdefer obs.deinit(allocator);
            try obs.append(allocator, .{
                .frame_idx = ref.frame_idx,
                .pocket_idx = ref.pocket_idx,
                .score = ref.score,
                .drug_score = ref.drug_score,
                .volume = ref.volume,
                .centroid = ref.centroid,
            });

            try builders.append(allocator, .{
                .anchor_frame = ref.frame_idx,
                .anchor_pocket = ref.pocket_idx,
                .anchor_centroid = ref.centroid,
                .seen_frame = seen,
                .obs = obs,
            });
        }
    }

    const out = try allocator.alloc(RawTrack, builders.items.len);
    var built: usize = 0;
    errdefer {
        for (out[0..built]) |*t| t.deinit(allocator);
        allocator.free(out);
    }

    for (builders.items, 0..) |*tb, ti| {
        // Canonicalize observation order by ascending frame_idx.
        std.sort.block(TrackObservation, tb.obs.items, {}, struct {
            fn lessThan(_: void, a: TrackObservation, b: TrackObservation) bool {
                return a.frame_idx < b.frame_idx;
            }
        }.lessThan);
        out[ti] = .{
            .anchor_frame = tb.anchor_frame,
            .anchor_pocket = tb.anchor_pocket,
            .anchor_centroid = tb.anchor_centroid,
            .observations = try tb.obs.toOwnedSlice(allocator),
        };
        built += 1;
    }

    return out;
}

/// Build deterministic Boltzmann-weighted 3D openness frequency and cryptic opening
/// gain volumetric maps on a regular world-aligned `VoxelGrid`.
fn buildVolumeMaps(
    allocator: Allocator,
    base_view: sv.StructureView,
    ensemble: *const ensemble_mod.Ensemble,
    frame_results: []const candidate.DetectionResult,
    params: TrackParams,
) !DynVolumeMaps {
    var max_rmsd: f64 = 0.0;
    for (ensemble.frames) |fr| max_rmsd = @max(max_rmsd, fr.realized_ca_rmsd);

    const grid = try voxel_grid.VoxelGrid.initFromAtoms(
        base_view,
        params.volume_grid_spacing,
        params.volume_grid_padding + max_rmsd,
    );
    const total = grid.totalVoxels();

    const openness_freq = try allocator.alloc(f32, total);
    errdefer allocator.free(openness_freq);
    @memset(openness_freq, 0.0);

    const cryptic_gain = try allocator.alloc(f32, total);
    errdefer allocator.free(cryptic_gain);
    @memset(cryptic_gain, 0.0);

    if (total == 0 or ensemble.frames.len == 0) {
        return .{
            .allocator = allocator,
            .grid = grid,
            .openness_freq = openness_freq,
            .cryptic_gain = cryptic_gain,
        };
    }

    const freq_acc = try allocator.alloc(f64, total);
    defer allocator.free(freq_acc);
    @memset(freq_acc, 0.0);

    const dyn_freq_acc = try allocator.alloc(f64, total);
    defer allocator.free(dyn_freq_acc);
    @memset(dyn_freq_acc, 0.0);

    const apo_occ = try allocator.alloc(u8, total);
    defer allocator.free(apo_occ);
    @memset(apo_occ, 0);

    const apo_score = try allocator.alloc(f64, total);
    defer allocator.free(apo_score);
    @memset(apo_score, 0.0);

    const dyn_max_score = try allocator.alloc(f64, total);
    defer allocator.free(dyn_max_score);
    @memset(dyn_max_score, 0.0);

    const frame_occ = try allocator.alloc(u8, total);
    defer allocator.free(frame_occ);
    const frame_score = try allocator.alloc(f64, total);
    defer allocator.free(frame_score);

    const inv_z = if (ensemble.partition_z > 0.0) 1.0 / ensemble.partition_z else 0.0;
    var z_dyn: f64 = 0.0;
    for (ensemble.frames[1..]) |fr| z_dyn += fr.boltzmann_weight;
    const inv_z_dyn = if (z_dyn > 0.0) 1.0 / z_dyn else 0.0;

    for (frame_results, 0..) |*res, fi| {
        @memset(frame_occ, 0);
        @memset(frame_score, 0.0);

        for (res.pockets) |pk| {
            const sc = if (std.math.isFinite(pk.score) and pk.score > 0.0) pk.score else 0.0;
            rasterizePocketIntoMask(grid, pk, res.spheres, sc, frame_occ, frame_score);
        }

        const wf = ensemble.frames[fi].boltzmann_weight * inv_z;
        if (fi == 0) {
            for (0..total) |v| {
                if (frame_occ[v] != 0) {
                    freq_acc[v] += wf;
                    apo_occ[v] = 1;
                    apo_score[v] = frame_score[v];
                }
            }
        } else {
            const wf_dyn = ensemble.frames[fi].boltzmann_weight * inv_z_dyn;
            for (0..total) |v| {
                if (frame_occ[v] != 0) {
                    freq_acc[v] += wf;
                    dyn_freq_acc[v] += wf_dyn;
                    if (frame_score[v] > dyn_max_score[v]) {
                        dyn_max_score[v] = frame_score[v];
                    }
                }
            }
        }
    }

    for (0..total) |v| {
        const p_open = std.math.clamp(freq_acc[v], 0.0, 1.0);
        openness_freq[v] = @floatCast(p_open);

        if (ensemble.frames.len > 1) {
            const p_apo: f64 = if (apo_occ[v] != 0) 1.0 else 0.0;
            const p_dyn = std.math.clamp(dyn_freq_acc[v], 0.0, 1.0);
            const open_gain = @max(0.0, p_dyn - p_apo);
            const score_gain = @max(0.0, dyn_max_score[v] - apo_score[v]);
            cryptic_gain[v] = @floatCast(open_gain * score_gain);
        }
    }

    return .{
        .allocator = allocator,
        .grid = grid,
        .openness_freq = openness_freq,
        .cryptic_gain = cryptic_gain,
    };
}

fn stampSphere(
    grid: voxel_grid.VoxelGrid,
    center: [3]f64,
    radius: f64,
    score: f64,
    occ: []u8,
    score_buf: []f64,
) void {
    if (!std.math.isFinite(radius) or radius <= 0.0) return;
    const inv_h = 1.0 / grid.spacing;
    const r2 = radius * radius;
    const nx_i: i64 = @intCast(grid.nx);
    const ny_i: i64 = @intCast(grid.ny);
    const nz_i: i64 = @intCast(grid.nz);

    const ix0: i64 = @max(0, @as(i64, @intFromFloat(@floor((center[0] - radius - grid.origin[0]) * inv_h))));
    const ix1: i64 = @min(nx_i - 1, @as(i64, @intFromFloat(@ceil((center[0] + radius - grid.origin[0]) * inv_h))));
    const iy0: i64 = @max(0, @as(i64, @intFromFloat(@floor((center[1] - radius - grid.origin[1]) * inv_h))));
    const iy1: i64 = @min(ny_i - 1, @as(i64, @intFromFloat(@ceil((center[1] + radius - grid.origin[1]) * inv_h))));
    const iz0: i64 = @max(0, @as(i64, @intFromFloat(@floor((center[2] - radius - grid.origin[2]) * inv_h))));
    const iz1: i64 = @min(nz_i - 1, @as(i64, @intFromFloat(@ceil((center[2] + radius - grid.origin[2]) * inv_h))));
    if (ix0 > ix1 or iy0 > iy1 or iz0 > iz1) return;

    var ix = ix0;
    while (ix <= ix1) : (ix += 1) {
        const dx = (grid.origin[0] + @as(f64, @floatFromInt(ix)) * grid.spacing) - center[0];
        const dx2 = dx * dx;
        if (dx2 > r2) continue;
        const x_off = @as(usize, @intCast(ix)) * @as(usize, grid.ny);

        var iy = iy0;
        while (iy <= iy1) : (iy += 1) {
            const dy = (grid.origin[1] + @as(f64, @floatFromInt(iy)) * grid.spacing) - center[1];
            const dxy2 = dx2 + dy * dy;
            if (dxy2 > r2) continue;
            const xy_off = (x_off + @as(usize, @intCast(iy))) * @as(usize, grid.nz);

            var iz = iz0;
            while (iz <= iz1) : (iz += 1) {
                const dz = (grid.origin[2] + @as(f64, @floatFromInt(iz)) * grid.spacing) - center[2];
                if (dxy2 + dz * dz <= r2) {
                    const idx = xy_off + @as(usize, @intCast(iz));
                    occ[idx] = 1;
                    if (score > score_buf[idx]) score_buf[idx] = score;
                }
            }
        }
    }
}

fn rasterizePocketIntoMask(
    grid: voxel_grid.VoxelGrid,
    pk: candidate.PocketCandidate,
    spheres: []const candidate.AlphaSphere,
    score: f64,
    occ: []u8,
    score_buf: []f64,
) void {
    switch (pk.geometry) {
        .alpha_spheres => |as| {
            for (as.sphere_indices) |si| {
                const sp = spheres[si];
                stampSphere(grid, sp.center, sp.radius, score, occ, score_buf);
            }
        },
        .voxels => |vg| {
            const r = @max(vg.voxel_size * 0.75, grid.spacing * 0.6);
            for (vg.points) |pt| {
                stampSphere(grid, pt, r, score, occ, score_buf);
            }
        },
        .probe_points => |pg| {
            const r = @max(pg.grid_spacing * 0.75, grid.spacing * 0.6);
            for (pg.points) |pt| {
                stampSphere(grid, pt, r, score, occ, score_buf);
            }
        },
        .tetrahedra => {
            const r = @max(pk.bounding_radius * 0.6, 2.0);
            stampSphere(grid, pk.centroid, r, score, occ, score_buf);
        },
    }
}

test "tracker: TrackParams validation" {
    try (TrackParams{}).validate();
    try std.testing.expectError(error.InvalidParams, (TrackParams{ .n_threads = 0 }).validate());
    try std.testing.expectError(error.InvalidParams, (TrackParams{ .min_residue_jaccard = 1.5 }).validate());
}
