//! Engine 5: Physics & Energy-Probe Pocket Detectors (`autosite`, `sitemap`, `qsitefinder`).
//!
//! Three classical non-AI energy/probe pocket detection modes sharing a unified
//! 8.5 A `AutoGrid` physical field (`chem/energy_grid.zig`) on AMBER ff14SB charges:
//!   - **AutoSite** (`autosite`): Evaluates C, OA, and HD affinity grids in the
//!     receptor surface shell (1.0 A default spacing), filters by type cutoffs
//!     (`-0.30`, `-0.50`, `-0.66 kcal/mol`), clusters contiguous fills via
//!     deterministic 26-connected flood-fill, and emits `.probe_points` candidates.
//!   - **SiteMap-style** (`sitemap`): Places sheltered site points on a 1.0 A grid
//!     passing both favorable vdW energy and 110-direction Fibonacci isotropic ray
//!     enclosure (`e >= 0.4`), classifies hydrophobic/hydrophilic probe character,
//!     and clusters adjacent site points.
//!   - **Q-SiteFinder** (`qsitefinder`): Evaluates a single united-atom methyl (`CH3`)
//!     vdW-only interaction grid, clusters favorable points via 26-connected flood-fill,
//!     and records per-point interaction energies for total-energy ranking.
//!
//! All grid evaluations are parallelized across X-slices via
//! `zbiokit_commons.thread.parallelForRange`, followed by canonical lexicographical
//! `(ix, iy, iz)` 26-connected flood-fill so output is bit-identical across `--threads`.

const std = @import("std");
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const thread = commons.thread;
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const desc_mod = @import("../model/descriptors.zig");
const ff_params = @import("../chem/ff_params.zig");
const topology = @import("../chem/topology.zig");
const energy_grid = @import("../chem/energy_grid.zig");
const sasa = @import("../geom/pocket_sasa.zig");
const timing_mod = @import("../timing.zig");

pub const Mode = enum {
    autosite,
    sitemap,
    qsitefinder,

    pub fn detectorKind(self: Mode) params_mod.DetectorKind {
        return switch (self) {
            .autosite => .autosite,
            .sitemap => .sitemap,
            .qsitefinder => .qsitefinder,
        };
    }
};

const max_grid_dim: u32 = 1024;
const unselected_marker: u8 = 0xff;

/// Run Engine 5 (`autosite`, `sitemap`, or `qsitefinder`) using built-in AMBER ff14SB parameters
/// (automatically conserving united-atom residue charges when explicit hydrogens are absent).
pub fn detect(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
    params: params_mod.EnergyProbeParams,
    mode: Mode,
    n_threads: u32,
    timing: ?*timing_mod.Timing,
) ![]candidate.PocketCandidate {
    var topo = try topology.assignFromBuiltinTableForField(allocator, atoms);
    defer topo.deinit();
    return detectWithFF(allocator, atoms, topo.atoms, params, mode, n_threads, timing);
}

/// Run Engine 5 with caller-supplied `AtomFF` parameters (ideal for custom topologies & synthetic tests).
pub fn detectWithFF(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
    ff_atoms: []const topology.AtomFF,
    params: params_mod.EnergyProbeParams,
    mode: Mode,
    n_threads: u32,
    timing: ?*timing_mod.Timing,
) ![]candidate.PocketCandidate {
    const n_atoms = atoms.atomCount();
    if (n_atoms == 0) return allocator.alloc(candidate.PocketCandidate, 0);

    // Validate finite coordinates and compute receptor bounding box.
    var xmin: f64 = std.math.inf(f64);
    var ymin: f64 = std.math.inf(f64);
    var zmin: f64 = std.math.inf(f64);
    var xmax: f64 = -std.math.inf(f64);
    var ymax: f64 = -std.math.inf(f64);
    var zmax: f64 = -std.math.inf(f64);

    for (0..n_atoms) |i| {
        const x = atoms.x[i];
        const y = atoms.y[i];
        const z = atoms.z[i];
        if (!std.math.isFinite(x) or !std.math.isFinite(y) or !std.math.isFinite(z)) {
            return error.NonFiniteInput;
        }
        xmin = @min(xmin, x);
        ymin = @min(ymin, y);
        zmin = @min(zmin, z);
        xmax = @max(xmax, x);
        ymax = @max(ymax, y);
        zmax = @max(zmax, z);
    }

    var lap = timing_mod.Lap.start(timing);
    var model = try energy_grid.ReceptorFieldModel.initWithFF(allocator, atoms, ff_atoms);
    defer model.deinit();

    // Build 12.5 A spatial grid for SiteMap 110-ray isotropic enclosure when in `.sitemap` mode.
    var ray_grid: ?spatial.Grid = if (mode == .sitemap)
        try sasa.buildGridWithReach(allocator, atoms, desc_mod.enclosure_grid_reach)
    else
        null;
    defer if (ray_grid) |*rg| rg.deinit(allocator);

    const h = params.grid_spacing;
    const pad = params.grid_padding;
    const ox = @floor((xmin - pad) / h) * h;
    const oy = @floor((ymin - pad) / h) * h;
    const oz = @floor((zmin - pad) / h) * h;

    const span_x = (xmax + pad) - ox;
    const span_y = (ymax + pad) - oy;
    const span_z = (zmax + pad) - oz;
    if (span_x / h > @as(f64, @floatFromInt(max_grid_dim)) or
        span_y / h > @as(f64, @floatFromInt(max_grid_dim)) or
        span_z / h > @as(f64, @floatFromInt(max_grid_dim)))
    {
        return error.InputOutOfRange;
    }

    const nx: u32 = 1 + @as(u32, @intFromFloat(@ceil(span_x / h)));
    const ny: u32 = 1 + @as(u32, @intFromFloat(@ceil(span_y / h)));
    const nz: u32 = 1 + @as(u32, @intFromFloat(@ceil(span_z / h)));
    if (nx > max_grid_dim or ny > max_grid_dim or nz > max_grid_dim) {
        return error.InputOutOfRange;
    }

    const total = @as(usize, nx) * @as(usize, ny) * @as(usize, nz);
    const kind_grid = try allocator.alloc(u8, total);
    defer allocator.free(kind_grid);
    @memset(kind_grid, unselected_marker);

    const energy_grid_vals = try allocator.alloc(f32, total);
    defer allocator.free(energy_grid_vals);
    @memset(energy_grid_vals, 0.0);

    // Stage 1: Parallel deterministic per-slice probe field evaluation.
    const EvalCtx = struct {
        mode: Mode,
        params: params_mod.EnergyProbeParams,
        model: *const energy_grid.ReceptorFieldModel,
        atoms: sv.StructureView,
        ray_grid: ?*const spatial.Grid,
        ox: f64,
        oy: f64,
        oz: f64,
        h: f64,
        ny: u32,
        nz: u32,
        kind_grid: []u8,
        energy_vals: []f32,

        fn run(c: @This(), start_ix: usize, end_ix: usize) void {
            const shell_outer: f32 = @floatCast(c.params.shell_outer_radius);
            const ch3_spec = ff_params.probeSpec(.CH3);
            const nyz = @as(usize, c.ny) * @as(usize, c.nz);

            for (start_ix..end_ix) |ix| {
                const gx_f64 = c.ox + @as(f64, @floatFromInt(ix)) * c.h;
                const gx: f32 = @floatCast(gx_f64);
                for (0..c.ny) |iy| {
                    const gy_f64 = c.oy + @as(f64, @floatFromInt(iy)) * c.h;
                    const gy: f32 = @floatCast(gy_f64);
                    const row_base = ix * nyz + iy * @as(usize, c.nz);
                    for (0..c.nz) |iz| {
                        const gz_f64 = c.oz + @as(f64, @floatFromInt(iz)) * c.h;
                        const gz: f32 = @floatCast(gz_f64);
                        const fi = row_base + iz;

                        switch (c.mode) {
                            .autosite => {
                                const res = c.model.evaluateAutoSiteTriple(gx, gy, gz);
                                if (res.min_atom_dist > shell_outer or res.min_vdw_clearance < 0.0) continue;

                                var best_kind: u8 = unselected_marker;
                                var best_e: f32 = std.math.inf(f32);
                                if (res.c <= c.params.cutoff_c and res.c < best_e) {
                                    best_kind = @backingInt(ff_params.ProbeKind.C);
                                    best_e = res.c;
                                }
                                if (res.oa <= c.params.cutoff_oa and res.oa < best_e) {
                                    best_kind = @backingInt(ff_params.ProbeKind.OA);
                                    best_e = res.oa;
                                }
                                if (res.hd <= c.params.cutoff_hd and res.hd < best_e) {
                                    best_kind = @backingInt(ff_params.ProbeKind.HD);
                                    best_e = res.hd;
                                }
                                if (best_kind != unselected_marker) {
                                    c.kind_grid[fi] = best_kind;
                                    c.energy_vals[fi] = best_e;
                                }
                            },
                            .sitemap => {
                                const res = c.model.evaluateAutoSiteTriple(gx, gy, gz);
                                // SiteMap places sheltered site points outside receptor vdW clearance
                                // with favorable vdW contact energy and 110-ray enclosure >= 0.4.
                                if (res.min_atom_dist > shell_outer or res.min_vdw_clearance < 0.4) continue;
                                if (res.c > c.params.sitemap_vdw_cutoff) continue;

                                const enc = desc_mod.rayEnclosureAtPoint(
                                    .{ gx_f64, gy_f64, gz_f64 },
                                    c.atoms,
                                    c.ray_grid,
                                    desc_mod.enclosure_ray_distance,
                                );
                                if (enc < c.params.sitemap_min_enclosure) continue;

                                // Classify site point as hydrophobic (C) vs hydrophilic (OA / HD).
                                var pt_kind: u8 = @backingInt(ff_params.ProbeKind.C);
                                var pt_e: f32 = res.c;
                                if (res.oa <= c.params.cutoff_oa and res.oa < pt_e) {
                                    pt_kind = @backingInt(ff_params.ProbeKind.OA);
                                    pt_e = res.oa;
                                }
                                if (res.hd <= c.params.cutoff_hd and res.hd < pt_e) {
                                    pt_kind = @backingInt(ff_params.ProbeKind.HD);
                                    pt_e = res.hd;
                                }
                                c.kind_grid[fi] = pt_kind;
                                c.energy_vals[fi] = pt_e;
                            },
                            .qsitefinder => {
                                // Quick shell/clash check via CH3 vdW evaluation.
                                const e_ch3 = c.model.evaluateProbe(ch3_spec, gx, gy, gz);
                                if (e_ch3 <= c.params.cutoff_ch3) {
                                    c.kind_grid[fi] = @backingInt(ff_params.ProbeKind.CH3);
                                    c.energy_vals[fi] = e_ch3;
                                }
                            },
                        }
                    }
                }
            }
        }
    };

    try thread.parallelForRange(
        allocator,
        nx,
        .{ .n_threads = @max(1, n_threads), .chunk_size = 1 },
        EvalCtx{
            .mode = mode,
            .params = params,
            .model = &model,
            .atoms = atoms,
            .ray_grid = if (ray_grid) |*rg| rg else null,
            .ox = ox,
            .oy = oy,
            .oz = oz,
            .h = h,
            .ny = ny,
            .nz = nz,
            .kind_grid = kind_grid,
            .energy_vals = energy_grid_vals,
        },
        EvalCtx.run,
    );
    lap.mark(.alpha_spheres);

    // Stage 2: Deterministic 26-connected flood-fill clustering in canonical (ix, iy, iz) order.
    const visited = try allocator.alloc(bool, total);
    defer allocator.free(visited);
    @memset(visited, false);

    var queue: std.ArrayList(u32) = .empty;
    defer queue.deinit(allocator);
    var cluster_indices: std.ArrayList(u32) = .empty;
    defer cluster_indices.deinit(allocator);

    var candidates: std.ArrayList(candidate.PocketCandidate) = .empty;
    errdefer {
        for (candidates.items) |*p| p.deinit(allocator);
        candidates.deinit(allocator);
    }

    var raw_lining: std.ArrayList(u32) = .empty;
    defer raw_lining.deinit(allocator);

    const nyz = @as(usize, ny) * @as(usize, nz);
    const lining_sq = params.lining_cutoff * params.lining_cutoff;

    for (0..nx) |ix| {
        for (0..ny) |iy| {
            for (0..nz) |iz| {
                const start_fi = ix * nyz + iy * @as(usize, nz) + iz;
                if (kind_grid[start_fi] == unselected_marker or visited[start_fi]) continue;

                queue.clearRetainingCapacity();
                cluster_indices.clearRetainingCapacity();
                visited[start_fi] = true;
                try queue.append(allocator, @intCast(start_fi));

                var qhead: usize = 0;
                while (qhead < queue.items.len) : (qhead += 1) {
                    const cur = @as(usize, queue.items[qhead]);
                    try cluster_indices.append(allocator, @intCast(cur));

                    const cx: i32 = @intCast(cur / nyz);
                    const rem = cur % nyz;
                    const cy: i32 = @intCast(rem / @as(usize, nz));
                    const cz: i32 = @intCast(rem % @as(usize, nz));

                    var dx: i32 = -1;
                    while (dx <= 1) : (dx += 1) {
                        const nx_i = cx + dx;
                        if (nx_i < 0 or nx_i >= @as(i32, @intCast(nx))) continue;
                        var dy: i32 = -1;
                        while (dy <= 1) : (dy += 1) {
                            const ny_i = cy + dy;
                            if (ny_i < 0 or ny_i >= @as(i32, @intCast(ny))) continue;
                            var dz: i32 = -1;
                            while (dz <= 1) : (dz += 1) {
                                if (dx == 0 and dy == 0 and dz == 0) continue;
                                const nz_i = cz + dz;
                                if (nz_i < 0 or nz_i >= @as(i32, @intCast(nz))) continue;
                                const nfi = @as(usize, @intCast(nx_i)) * nyz +
                                    @as(usize, @intCast(ny_i)) * @as(usize, nz) +
                                    @as(usize, @intCast(nz_i));
                                if (kind_grid[nfi] == unselected_marker or visited[nfi]) continue;
                                visited[nfi] = true;
                                try queue.append(allocator, @intCast(nfi));
                            }
                        }
                    }
                }

                if (cluster_indices.items.len < params.min_cluster_points) continue;

                // Sort cluster flat indices canonically for guaranteed determinism.
                std.mem.sort(u32, cluster_indices.items, {}, std.sort.asc(u32));

                const m = cluster_indices.items.len;
                const pts = try allocator.alloc([3]f64, m);
                errdefer allocator.free(pts);
                const energies = try allocator.alloc(f32, m);
                errdefer allocator.free(energies);
                const ptypes = try allocator.alloc(u8, m);
                errdefer allocator.free(ptypes);

                var cx_sum: f64 = 0.0;
                var cy_sum: f64 = 0.0;
                var cz_sum: f64 = 0.0;
                var aabb_min: [3]f64 = @splat(std.math.inf(f64));
                var aabb_max: [3]f64 = @splat(-std.math.inf(f64));
                raw_lining.clearRetainingCapacity();

                for (cluster_indices.items, 0..) |fi_u32, k| {
                    const fi = @as(usize, fi_u32);
                    const gix = fi / nyz;
                    const rem = fi % nyz;
                    const giy = rem / @as(usize, nz);
                    const giz = rem % @as(usize, nz);

                    const pt = [3]f64{
                        ox + @as(f64, @floatFromInt(gix)) * h,
                        oy + @as(f64, @floatFromInt(giy)) * h,
                        oz + @as(f64, @floatFromInt(giz)) * h,
                    };
                    pts[k] = pt;
                    energies[k] = energy_grid_vals[fi];
                    ptypes[k] = kind_grid[fi];

                    cx_sum += pt[0];
                    cy_sum += pt[1];
                    cz_sum += pt[2];
                    inline for (0..3) |d| {
                        aabb_min[d] = @min(aabb_min[d], pt[d] - 0.5 * h);
                        aabb_max[d] = @max(aabb_max[d], pt[d] + 0.5 * h);
                    }

                    // Collect receptor atoms within `lining_cutoff` of this probe point.
                    if (model.grid) |*g| {
                        if (g.neighbors(pt)) |it_const| {
                            var it = it_const;
                            while (it.next()) |ai| {
                                const ap = model.coords[ai];
                                const ddx = pt[0] - ap[0];
                                const ddy = pt[1] - ap[1];
                                const ddz = pt[2] - ap[2];
                                if (ddx * ddx + ddy * ddy + ddz * ddz <= lining_sq) {
                                    try raw_lining.append(allocator, @intCast(ai));
                                }
                            }
                        } else {
                            for (model.coords, 0..) |ap, ai| {
                                const ddx = pt[0] - ap[0];
                                const ddy = pt[1] - ap[1];
                                const ddz = pt[2] - ap[2];
                                if (ddx * ddx + ddy * ddy + ddz * ddz <= lining_sq) {
                                    try raw_lining.append(allocator, @intCast(ai));
                                }
                            }
                        }
                    } else {
                        for (model.coords, 0..) |ap, ai| {
                            const ddx = pt[0] - ap[0];
                            const ddy = pt[1] - ap[1];
                            const ddz = pt[2] - ap[2];
                            if (ddx * ddx + ddy * ddy + ddz * ddz <= lining_sq) {
                                try raw_lining.append(allocator, @intCast(ai));
                            }
                        }
                    }
                }

                const mf: f64 = @floatFromInt(m);
                const centroid = [3]f64{ cx_sum / mf, cy_sum / mf, cz_sum / mf };
                var bounding_r: f64 = 0.0;
                for (pts) |pt| {
                    const ddx = pt[0] - centroid[0];
                    const ddy = pt[1] - centroid[1];
                    const ddz = pt[2] - centroid[2];
                    bounding_r = @max(bounding_r, @sqrt(ddx * ddx + ddy * ddy + ddz * ddz) + 0.5 * h);
                }

                const lining = try candidate.populateLining(allocator, atoms, raw_lining.items);
                errdefer {
                    if (lining.atoms.len > 0) allocator.free(lining.atoms);
                    if (lining.residues.len > 0) allocator.free(lining.residues);
                }

                try candidates.append(allocator, .{
                    .detector = mode.detectorKind(),
                    .geometry = .{ .probe_points = .{
                        .points = pts,
                        .energies = energies,
                        .probe_types = ptypes,
                        .grid_spacing = h,
                    } },
                    .lining_atoms = lining.atoms,
                    .lining_residues = lining.residues,
                    .centroid = centroid,
                    .aabb_min = aabb_min,
                    .aabb_max = aabb_max,
                    .bounding_radius = bounding_r,
                });
            }
        }
    }
    lap.mark(.clustering);

    return candidates.toOwnedSlice(allocator);
}

// ============================================================================
// Tests
// ============================================================================

const loader = @import("../io/loader.zig");
const pipeline = @import("../apps/pipeline.zig");
const sitemap_scorer = @import("../score/sitemap.zig");

fn buildSyntheticCavity(
    allocator: std.mem.Allocator,
    radius: f64,
    n_atoms: usize,
    z_max_cut: f64,
    kind: enum { neg_o, pos_n, hydrophobic_c, hydrophilic_on },
) !struct { owned: sv.OwnedAtoms, ff: []topology.AtomFF } {
    var b: sv.OwnedAtomsBuilder = .{};
    errdefer b.deinit(allocator);
    var ff_list: std.ArrayList(topology.AtomFF) = .empty;
    errdefer ff_list.deinit(allocator);

    const golden: f64 = std.math.pi * (3.0 - @sqrt(5.0));
    var seq: i32 = 1;
    for (0..n_atoms) |k| {
        const kf: f64 = @floatFromInt(k);
        const nf: f64 = @floatFromInt(n_atoms);
        const z_unit = 1.0 - (2.0 * kf + 1.0) / nf;
        if (z_unit > z_max_cut) continue; // Optional mouth aperture at north pole
        const rr = @sqrt(@max(0.0, 1.0 - z_unit * z_unit));
        const th = kf * golden;

        const elem: u8 = switch (kind) {
            .neg_o => 8,
            .pos_n => 7,
            .hydrophobic_c => 6,
            .hydrophilic_on => if (k % 2 == 0) 8 else 7,
        };
        const is_pol = (kind != .hydrophobic_c);
        const aname: []const u8 = switch (elem) {
            8 => "O",
            7 => "N",
            else => "CB",
        };
        const comp: []const u8 = switch (kind) {
            .hydrophobic_c => "LEU",
            else => "ASN",
        };
        const ff_r: f32 = switch (elem) {
            8 => 1.6612,
            7 => 1.8240,
            else => 1.9080,
        };
        const eps_v: f32 = switch (elem) {
            8 => 0.2100,
            7 => 0.1700,
            else => 0.1094,
        };
        const chg: f32 = switch (kind) {
            .neg_o => -0.60,
            .pos_n => 0.60,
            .hydrophobic_c => 0.0,
            .hydrophilic_on => if (k % 2 == 0) -0.60 else 0.60,
        };

        try b.append(allocator, .{
            .x = radius * rr * @cos(th),
            .y = radius * rr * @sin(th),
            .z = radius * z_unit,
            .vdw_radius = @floatCast(ff_r),
            .element = elem,
            .is_polar = is_pol,
            .atom_name = aname,
            .comp_id = comp,
            .label_asym_id = "A",
            .label_seq_id = seq,
            .auth_asym_id = "A",
            .auth_seq_id = seq,
        });
        try ff_list.append(allocator, .{
            .charge = chg,
            .radius = ff_r,
            .well_depth = eps_v,
            .has_well_depth = true,
        });
        seq += 1;
    }

    return .{
        .owned = try b.toOwned(allocator),
        .ff = try ff_list.toOwnedSlice(allocator),
    };
}

test "synthetic chemistry: negatively charged O vs positively charged N produces selective HD vs OA probe hits" {
    const alloc = std.testing.allocator;
    const ep_params: params_mod.EnergyProbeParams = .{
        .grid_spacing = 1.0,
        .min_cluster_points = 5,
    };

    // Identical hollow spherical cavity (radius 5.2 A, 36 wall atoms).
    var cav_o = try buildSyntheticCavity(alloc, 5.2, 36, 1.0, .neg_o);
    defer {
        cav_o.owned.deinit();
        alloc.free(cav_o.ff);
    }
    var cav_n = try buildSyntheticCavity(alloc, 5.2, 36, 1.0, .pos_n);
    defer {
        cav_n.owned.deinit();
        alloc.free(cav_n.ff);
    }

    const cands_o = try detectWithFF(alloc, cav_o.owned.view(), cav_o.ff, ep_params, .autosite, 1, null);
    defer {
        for (cands_o) |*p| p.deinit(alloc);
        alloc.free(cands_o);
    }
    const cands_n = try detectWithFF(alloc, cav_n.owned.view(), cav_n.ff, ep_params, .autosite, 1, null);
    defer {
        for (cands_n) |*p| p.deinit(alloc);
        alloc.free(cands_n);
    }

    try std.testing.expect(cands_o.len > 0);
    try std.testing.expect(cands_n.len > 0);

    var o_hd: usize = 0;
    var o_oa: usize = 0;
    for (cands_o) |p| {
        for (p.geometry.probe_points.probe_types) |pt| {
            if (pt == @backingInt(ff_params.ProbeKind.HD)) o_hd += 1;
            if (pt == @backingInt(ff_params.ProbeKind.OA)) o_oa += 1;
        }
    }

    var n_hd: usize = 0;
    var n_oa: usize = 0;
    for (cands_n) |p| {
        for (p.geometry.probe_points.probe_types) |pt| {
            if (pt == @backingInt(ff_params.ProbeKind.HD)) n_hd += 1;
            if (pt == @backingInt(ff_params.ProbeKind.OA)) n_oa += 1;
        }
    }

    // Negatively charged O acceptor cavity selectively attracts HD donor probes and repels OA.
    try std.testing.expect(o_hd > 10);
    try std.testing.expectEqual(@as(usize, 0), o_oa);
    // Positively charged N donor cavity selectively attracts OA acceptor probes and repels HD.
    try std.testing.expect(n_oa > 10);
    try std.testing.expectEqual(@as(usize, 0), n_hd);
}

test "synthetic chemistry: hydrophobic buried cavity achieves strictly higher Dscore than identical overly hydrophilic cavity" {
    const alloc = std.testing.allocator;
    const ep_params: params_mod.EnergyProbeParams = .{
        .grid_spacing = 1.0,
        .min_cluster_points = 10,
    };

    // Identical buried cavity with a small mouth opening (z <= 0.85, radius 5.4 A).
    var cav_hyd = try buildSyntheticCavity(alloc, 5.4, 42, 0.85, .hydrophobic_c);
    defer {
        cav_hyd.owned.deinit();
        alloc.free(cav_hyd.ff);
    }
    var cav_pol = try buildSyntheticCavity(alloc, 5.4, 42, 0.85, .hydrophilic_on);
    defer {
        cav_pol.owned.deinit();
        alloc.free(cav_pol.ff);
    }

    const evalBestDscore = struct {
        fn run(a: std.mem.Allocator, view: sv.StructureView, ff: []const topology.AtomFF, ep: params_mod.EnergyProbeParams) !struct { site: f64, drug: f64, enc: f64, bur: f64 } {
            const cands = try detectWithFF(a, view, ff, ep, .sitemap, 1, null);
            defer {
                for (cands) |*p| p.deinit(a);
                a.free(cands);
            }
            try std.testing.expect(cands.len > 0);
            var sasa_grid = try sasa.buildGridWithReach(a, view, 8.0);
            defer if (sasa_grid) |*g| g.deinit(a);
            var ray_grid = try sasa.buildGridWithReach(a, view, desc_mod.enclosure_grid_reach);
            defer if (ray_grid) |*g| g.deinit(a);
            const self_idx = try sasa.selfIndex(a, view, view);
            defer a.free(self_idx);

            const ctx: desc_mod.Context = .{
                .structure = .{
                    .atoms = view,
                    .sasa_atoms = view,
                    .sasa_grid = if (sasa_grid) |*g| g else null,
                    .self_index = self_idx,
                },
                .params = .{ .detector = .sitemap, .scorer = .sitemap, .energy_probe = ep },
                .ray_grid = if (ray_grid) |*g| g else null,
            };

            var best_d: f64 = -std.math.inf(f64);
            var best_s: f64 = 0.0;
            var best_e: f64 = 0.0;
            var best_b: f64 = 0.0;
            for (cands) |*p| {
                p.descriptors = try desc_mod.calculateBasic(a, ctx, p.*, &.{}, null);
                try desc_mod.addExpensive(a, ctx, p.*, &.{}, &p.descriptors.?, null, null);
                const sm = sitemap_scorer.scorePocket(p.*);
                if (sm.dscore > best_d) {
                    best_d = sm.dscore;
                    best_s = sm.site_score;
                    best_e = p.descriptors.?.enclosure;
                    best_b = p.descriptors.?.buriedness;
                }
            }
            return .{ .site = best_s, .drug = best_d, .enc = best_e, .bur = best_b };
        }
    }.run;

    const hyd = try evalBestDscore(alloc, cav_hyd.owned.view(), cav_hyd.ff, ep_params);
    const pol = try evalBestDscore(alloc, cav_pol.owned.view(), cav_pol.ff, ep_params);

    // Both cavities are deeply enclosed and buried.
    try std.testing.expect(hyd.enc > 0.70);
    try std.testing.expect(pol.enc > 0.70);
    try std.testing.expect(hyd.bur > 0.65);
    // Hydrophobic buried cavity achieves substantially higher Dscore than identical overly hydrophilic cavity!
    try std.testing.expect(hyd.drug > pol.drug + 0.30);
    try std.testing.expect(hyd.drug > 0.98); // druggable
    try std.testing.expect(pol.drug < 0.83); // undruggable
}

test "real PDB smoke test (small.pdb): all 3 energy-probe modes + bit-identical threads 1 vs 8" {
    const alloc = std.testing.allocator;
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    const configs = [_]struct { det: params_mod.DetectorKind, scr: params_mod.ScorerKind }{
        .{ .det = .autosite, .scr = .autosite },
        .{ .det = .sitemap, .scr = .sitemap },
        .{ .det = .qsitefinder, .scr = .energy },
    };

    for (configs) |cfg| {
        var r1 = try pipeline.detectPockets(alloc, loaded.detectionView(), loaded.sasaView(), .{
            .detector = cfg.det,
            .scorer = cfg.scr,
            .n_threads = 1,
        });
        defer r1.deinit();

        var r8 = try pipeline.detectPockets(alloc, loaded.detectionView(), loaded.sasaView(), .{
            .detector = cfg.det,
            .scorer = cfg.scr,
            .n_threads = 8,
        });
        defer r8.deinit();

        try std.testing.expect(r1.pockets.len > 0);
        try std.testing.expectEqual(r1.pockets.len, r8.pockets.len);

        for (r1.pockets, r8.pockets) |a, b| {
            try std.testing.expectEqual(a.id, b.id);
            try std.testing.expectEqual(a.score, b.score);
            try std.testing.expectEqual(a.drug_score, b.drug_score);
            try std.testing.expectEqual(a.centroid, b.centroid);
            try std.testing.expectEqual(a.descriptors.?, b.descriptors.?);
            try std.testing.expect(std.math.isFinite(a.score));
            try std.testing.expect(std.math.isFinite(a.drug_score));
            try std.testing.expect(a.descriptors.?.enclosure > 0.0);
            try std.testing.expect(a.descriptors.?.buriedness > 0.0);
            try std.testing.expectEqualSlices([3]f64, a.geometry.probe_points.points, b.geometry.probe_points.points);
            try std.testing.expectEqualSlices(f32, a.geometry.probe_points.energies, b.geometry.probe_points.energies);
            try std.testing.expectEqualSlices(u8, a.geometry.probe_points.probe_types, b.geometry.probe_points.probe_types);
        }
    }

    // Detector-agnostic scoring check: alpha_sphere scored with sitemap & autosite scorers.
    for ([_]params_mod.ScorerKind{ .sitemap, .autosite }) |scr| {
        var r = try pipeline.detectPockets(alloc, loaded.detectionView(), loaded.sasaView(), .{
            .detector = .alpha_sphere,
            .scorer = scr,
            .n_threads = 4,
        });
        defer r.deinit();
        try std.testing.expect(r.pockets.len > 0);
        const top = r.pockets[0];
        try std.testing.expect(top.score > 0.0 and std.math.isFinite(top.score));
        try std.testing.expect(top.descriptors.?.enclosure > 0.0);
        try std.testing.expect(top.descriptors.?.buriedness > 0.0);
    }
}
