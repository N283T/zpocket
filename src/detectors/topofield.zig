//! Engine 6: `TopoField` — Persistence-Decomposed Multiscale-Enclosure
//! Physical-Field Pocket Detection & Scoring.
//!
//! Four coupled stages:
//! 1. **Unified Cavity Domain `D`**: Fuses exact weighted-alpha discrete-flow
//!    basins (`ztopo.flow`) with 5-scale 3D-EDT morphological closing
//!    (`R_k in {2.0, 2.8, 4.0, 5.6, 8.0} A`, `r_min = 1.25 A`, `h = 0.75 A`),
//!    then evaluates exact continuous clearance `r_clear(g)` sparsely on `D`
//!    via `zbiokit_commons.spatial.AutoGrid`.
//! 2. **Two-Pass Persistence-Guided Sub-Pocket Decomposition (`watershed.zig`)**:
//!    Splits multi-chamber channels across steric necks on pure `r_clear|_D`
//!    with canonical tie-break `(r_clear desc, grid_idx asc)` and extracts the
//!    inter-pocket portal graph.
//! 3. **Multi-Probe Physical Interaction Field (`probe_field.zig`)**:
//!    42-ray DDA solid-angle burial `B_Omega(g)` + ff14SB HYD/HBD/HBA + metal
//!    Helmholtz free-energy density `phi(g) = B_Omega(g)^2 * a(g)` evaluated
//!    sparsely on `D` (or geometry-only ablation `a_geom(g)`).
//! 4. **Scale-Free Cross-Protein Comparable Score (`score/topofield.zig`)**:
//!    Top-`V_cap` core integral (`V_cap = 180 A^3`, `V_atom = 7.5 A^3`) with
//!    ZERO per-protein min-max normalization.

const std = @import("std");
const Allocator = std.mem.Allocator;
const ztopo = @import("ztopo");
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const vg = @import("../geom/voxel_grid.zig");
const watershed = @import("../geom/watershed.zig");
const probe_field = @import("../chem/probe_field.zig");
const tf_score = @import("../score/topofield.zig");
const timing_mod = @import("../timing.zig");

pub const DetectError = vg.GridError;

/// Exact barycentric rasterization of tetrahedron `(a, b, c, d)` into `in_flow`
/// and `flow_basin` over its tight grid AABB.
fn rasterizeTet(
    grid: vg.VoxelGrid,
    a: [3]f64,
    b: [3]f64,
    c: [3]f64,
    d: [3]f64,
    basin_id: u32,
    in_flow: []u8,
    flow_basin: []u32,
) void {
    const v0 = [3]f64{ b[0] - a[0], b[1] - a[1], b[2] - a[2] };
    const v1 = [3]f64{ c[0] - a[0], c[1] - a[1], c[2] - a[2] };
    const v2 = [3]f64{ d[0] - a[0], d[1] - a[1], d[2] - a[2] };

    const c12 = [3]f64{
        v1[1] * v2[2] - v1[2] * v2[1],
        v1[2] * v2[0] - v1[0] * v2[2],
        v1[0] * v2[1] - v1[1] * v2[0],
    };
    const det = v0[0] * c12[0] + v0[1] * c12[1] + v0[2] * c12[2];
    if (@abs(det) < 1e-12) return;
    const inv_det = 1.0 / det;

    const c20 = [3]f64{
        v2[1] * v0[2] - v2[2] * v0[1],
        v2[2] * v0[0] - v2[0] * v0[2],
        v2[0] * v0[1] - v2[1] * v0[0],
    };
    const c01 = [3]f64{
        v0[1] * v1[2] - v0[2] * v1[1],
        v0[2] * v1[0] - v0[0] * v1[2],
        v0[0] * v1[1] - v0[1] * v1[0],
    };

    var lo: [3]f64 = undefined;
    var hi: [3]f64 = undefined;
    inline for (0..3) |ax| {
        lo[ax] = @min(@min(a[ax], b[ax]), @min(c[ax], d[ax]));
        hi[ax] = @max(@max(a[ax], b[ax]), @max(c[ax], d[ax]));
    }

    const inv_h = 1.0 / grid.spacing;
    const nx_i: i64 = @intCast(grid.nx);
    const ny_i: i64 = @intCast(grid.ny);
    const nz_i: i64 = @intCast(grid.nz);

    const ix0: i64 = @max(0, @as(i64, @intFromFloat(@floor((lo[0] - grid.origin[0]) * inv_h))));
    const ix1: i64 = @min(nx_i - 1, @as(i64, @intFromFloat(@ceil((hi[0] - grid.origin[0]) * inv_h))));
    const iy0: i64 = @max(0, @as(i64, @intFromFloat(@floor((lo[1] - grid.origin[1]) * inv_h))));
    const iy1: i64 = @min(ny_i - 1, @as(i64, @intFromFloat(@ceil((hi[1] - grid.origin[1]) * inv_h))));
    const iz0: i64 = @max(0, @as(i64, @intFromFloat(@floor((lo[2] - grid.origin[2]) * inv_h))));
    const iz1: i64 = @min(nz_i - 1, @as(i64, @intFromFloat(@ceil((hi[2] - grid.origin[2]) * inv_h))));
    if (ix0 > ix1 or iy0 > iy1 or iz0 > iz1) return;

    const tol: f64 = -1e-9;
    var ix = ix0;
    while (ix <= ix1) : (ix += 1) {
        const px = grid.origin[0] + @as(f64, @floatFromInt(ix)) * grid.spacing - a[0];
        var iy = iy0;
        while (iy <= iy1) : (iy += 1) {
            const py = grid.origin[1] + @as(f64, @floatFromInt(iy)) * grid.spacing - a[1];
            var iz = iz0;
            while (iz <= iz1) : (iz += 1) {
                const pz = grid.origin[2] + @as(f64, @floatFromInt(iz)) * grid.spacing - a[2];
                const u = (px * c12[0] + py * c12[1] + pz * c12[2]) * inv_det;
                if (u < tol) continue;
                const v = (px * c20[0] + py * c20[1] + pz * c20[2]) * inv_det;
                if (v < tol) continue;
                const w = (px * c01[0] + py * c01[1] + pz * c01[2]) * inv_det;
                if (w < tol or (1.0 - u - v - w) < tol) continue;
                const fi = grid.flatIndex(@intCast(ix), @intCast(iy), @intCast(iz));
                in_flow[fi] = 1;
                if (flow_basin[fi] == 0) flow_basin[fi] = basin_id;
            }
        }
    }
}

/// Compute exact continuous clearance `min_i (||p - c_i|| - r_i^vdw)` at world point `p`.
fn exactClearanceAtPoint(
    p: [3]f64,
    atoms: sv.StructureView,
    clear_grid: ?*const spatial.AutoGrid,
) f64 {
    var min_c: f64 = std.math.inf(f64);
    if (clear_grid) |g| {
        if (g.neighbors(p)) |it_const| {
            var it = it_const;
            while (it.next()) |ai| {
                const dx = p[0] - atoms.x[ai];
                const dy = p[1] - atoms.y[ai];
                const dz = p[2] - atoms.z[ai];
                const r = if (atoms.vdw_radius[ai] > 0.0) atoms.vdw_radius[ai] else vg.default_vdw_radius;
                const c = @sqrt(dx * dx + dy * dy + dz * dz) - r;
                if (c < min_c) min_c = c;
            }
            if (std.math.isFinite(min_c)) return min_c;
        }
    }
    for (0..atoms.atomCount()) |ai| {
        const dx = p[0] - atoms.x[ai];
        const dy = p[1] - atoms.y[ai];
        const dz = p[2] - atoms.z[ai];
        const r = if (atoms.vdw_radius[ai] > 0.0) atoms.vdw_radius[ai] else vg.default_vdw_radius;
        const c = @sqrt(dx * dx + dy * dy + dz * dz) - r;
        if (c < min_c) min_c = c;
    }
    return min_c;
}

/// Detect pockets using `TopoField` (Engine 6).
pub fn detect(
    allocator: Allocator,
    atoms: sv.StructureView,
    params: params_mod.TopoFieldParams,
    n_threads: u32,
    timing: ?*timing_mod.Timing,
) DetectError![]candidate.PocketCandidate {
    const n = atoms.atomCount();
    if (n == 0) return &.{};

    const flags = params.effectiveFlags();
    const r_max = params.closing_radii[params.closing_radii.len - 1];
    const padding = r_max + 2.0 * params.grid_spacing;

    var lap = timing_mod.Lap.start(timing);
    const grid = try vg.VoxelGrid.initFromAtoms(atoms, params.grid_spacing, padding);
    const total = grid.totalVoxels();
    if (total == 0) return &.{};

    // ===== Stage 1a: Exact Topological Core (`ztopo.flow`) =====
    const in_flow = try allocator.alloc(u8, total);
    defer allocator.free(in_flow);
    @memset(in_flow, 0);

    const flow_basin = try allocator.alloc(u32, total);
    defer allocator.free(flow_basin);
    @memset(flow_basin, 0);

    var flow_an_opt: ?ztopo.flow.Analysis = null;
    defer if (flow_an_opt) |*an| an.deinit(allocator);

    if (flags.enable_flow and n >= 4) {
        const pts = try allocator.alloc(ztopo.Vec3, n);
        defer allocator.free(pts);
        const vdw = try allocator.alloc(f64, n);
        defer allocator.free(vdw);
        for (0..n) |i| {
            pts[i] = .{ atoms.x[i], atoms.y[i], atoms.z[i] };
            vdw[i] = if (atoms.vdw_radius[i] > 0.0) atoms.vdw_radius[i] else vg.default_vdw_radius;
        }
        flow_an_opt = ztopo.flow.analyzeBalls(allocator, pts, vdw, params.probe_radius, .{
            .compute_persistence = false,
        }) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.NonFiniteInput => return error.NonFiniteInput,
            error.InputOutOfRange => return error.InputOutOfRange,
            else => null,
        };

        if (flow_an_opt) |an| {
            const max_flow_alpha = r_max * r_max;
            for (an.result.items, 0..) |fp, fpi| {
                const bid: u32 = @intCast(fpi + 1);
                for (fp.tet_simplices) |si| {
                    // Preserve all tetrahedra of true sealed voids; for open flow pockets,
                    // ignore giant inter-domain bulk-solvent bridges with alpha radius > R_max.
                    if (fp.kind != .void and an.filtration.simplices[si].value > max_flow_alpha) continue;
                    const vs = an.filtration.simplices[si].vertices;
                    rasterizeTet(
                        grid,
                        pts[vs[0]],
                        pts[vs[1]],
                        pts[vs[2]],
                        pts[vs[3]],
                        bid,
                        in_flow,
                        flow_basin,
                    );
                }
            }
        }
    }

    // ===== Stage 1b: Multiscale 3D-EDT Morphological Closing (5 scales) =====
    const m_prot = try vg.rasterizeAtoms(allocator, grid, atoms, 0.0);
    defer allocator.free(m_prot);
    const m_in = try vg.rasterizeAtoms(allocator, grid, atoms, params.r_min);
    defer allocator.free(m_in);

    const r_inaccess_grid = try allocator.alloc(f64, total);
    defer allocator.free(r_inaccess_grid);
    @memset(r_inaccess_grid, std.math.inf(f64));

    if (flags.enable_closing) {
        const prot_edt = try vg.computeSquaredEdt(allocator, grid, m_prot, n_threads);
        defer allocator.free(prot_edt);

        const closed = try allocator.alloc(u8, total);
        defer allocator.free(closed);
        const scratch_mask = try allocator.alloc(u8, total);
        defer allocator.free(scratch_mask);
        const scratch_ext = try allocator.alloc(u8, total);
        defer allocator.free(scratch_ext);
        const scratch_edt = try allocator.alloc(u32, total);
        defer allocator.free(scratch_edt);

        // Scales are ascending; smallest R_k that closes voxel `g` is `R_inaccess(g)`.
        for (params.closing_radii) |rk| {
            try vg.morphologicalCloseFromEdt(
                allocator,
                grid,
                prot_edt,
                rk,
                true,
                n_threads,
                closed,
                scratch_mask,
                scratch_ext,
                scratch_edt,
            );
            for (0..total) |gi| {
                if (closed[gi] != 0 and !std.math.isFinite(r_inaccess_grid[gi])) {
                    r_inaccess_grid[gi] = rk;
                }
            }
        }
    }

    // ===== Stage 1c: Unified Active Cavity Domain D + Exact Continuous Clearance =====
    var raw_dom: std.ArrayList(u32) = .empty;
    defer raw_dom.deinit(allocator);
    for (0..total) |gi| {
        if (m_in[gi] != 0) continue;
        const ok_flow = in_flow[gi] != 0;
        const ok_close = flags.enable_closing and r_inaccess_grid[gi] <= r_max;
        if (ok_flow or ok_close) {
            try raw_dom.append(allocator, @intCast(gi));
        }
    }
    if (raw_dom.items.len == 0) {
        lap.mark(.triangulation);
        return &.{};
    }

    // Build AutoGrid over atoms for O(1) exact continuous clearance queries on D.
    const atom_coords = try allocator.alloc([3]f64, n);
    defer allocator.free(atom_coords);
    var max_vdw: f64 = vg.default_vdw_radius;
    for (0..n) |i| {
        atom_coords[i] = atoms.pos(i);
        const r = if (atoms.vdw_radius[i] > 0.0) atoms.vdw_radius[i] else vg.default_vdw_radius;
        max_vdw = @max(max_vdw, r);
    }
    var clear_grid = try spatial.AutoGrid.init(allocator, atom_coords, max_vdw + r_max + 2.0);
    defer if (clear_grid) |*g| g.deinit(allocator);

    const raw_rclear = try allocator.alloc(f64, raw_dom.items.len);
    defer allocator.free(raw_rclear);

    const ClearCtx = struct {
        grid: vg.VoxelGrid,
        atoms: sv.StructureView,
        clear_grid: ?*const spatial.AutoGrid,
        raw_dom: []const u32,
        out: []f64,

        fn run(c: @This(), start: usize, end: usize) void {
            for (start..end) |i| {
                const p = c.grid.voxelCenterFromIndex(c.raw_dom[i]);
                c.out[i] = exactClearanceAtPoint(p, c.atoms, c.clear_grid);
            }
        }
    };
    try vg.runParallel(allocator, raw_dom.items.len, n_threads, ClearCtx{
        .grid = grid,
        .atoms = atoms,
        .clear_grid = if (clear_grid) |*g| g else null,
        .raw_dom = raw_dom.items,
        .out = raw_rclear,
    }, ClearCtx.run);

    // Filter strictly to `r_clear >= r_min` (ascending grid_idx order preserved).
    var dom_voxels: std.ArrayList(u32) = .empty;
    defer dom_voxels.deinit(allocator);
    var dom_rclear: std.ArrayList(f64) = .empty;
    defer dom_rclear.deinit(allocator);
    for (raw_dom.items, raw_rclear) |gidx, rc| {
        if (rc >= params.r_min) {
            try dom_voxels.append(allocator, gidx);
            try dom_rclear.append(allocator, rc);
        }
    }
    lap.mark(.triangulation);

    if (dom_voxels.items.len == 0) return &.{};

    // ===== Stage 2: Two-Pass Persistence-Guided Sub-Pocket Decomposition =====
    lap = timing_mod.Lap.start(timing);
    var ws = try watershed.decompose(allocator, grid, dom_voxels.items, dom_rclear.items, .{
        .tau_pers = params.tau_pers,
        .eta_max = params.eta_max,
        .v_min_sub = params.v_min_sub,
        .enable_split = flags.enable_watershed,
    });
    defer ws.deinit();
    lap.mark(.clustering);

    if (ws.sub_pockets.len == 0) return &.{};

    // ===== Stage 3: Multi-Probe Physical Field + 42-Ray Burial on D =====
    var field = try probe_field.evaluateDomain(allocator, grid, m_prot, atoms, dom_voxels.items, .{
        .l_burial = params.l_burial,
        .r_cut = params.r_cut,
        .enable_metals = flags.enable_metals,
        .enable_physics = flags.enable_physics,
    }, n_threads);
    defer field.deinit();

    // If geometry-only ablation (`!enable_physics`), populate `field.phi` with `B_Omega^2 * a_geom`.
    if (!flags.enable_physics) {
        for (dom_voxels.items, dom_rclear.items, 0..) |gidx, rc, di| {
            const b = field.burial[di];
            const ri = r_inaccess_grid[gidx];
            const ag = tf_score.geomAffinity(ri, rc, params.r_min, r_max);
            field.affinity[di] = ag;
            field.phi[di] = (b * b) * ag;
        }
    }

    // ===== Assemble Filtered PocketCandidates + Portals + Flow Metadata =====
    const voxel_vol = grid.voxelVolume();
    const min_voxels: usize = @max(1, @as(usize, @intFromFloat(@ceil(params.v_min_pocket / voxel_vol))));

    // Map kept watershed sub-pocket index -> emitted output index.
    const sub_to_out = try allocator.alloc(?u32, ws.sub_pockets.len);
    defer allocator.free(sub_to_out);
    @memset(sub_to_out, null);

    // Count how many kept sub-pockets map predominantly to each flow basin so we
    // only attach exact basin `sa_volume` / `is_void` when cleanly associated.
    const n_flow = if (flow_an_opt) |an| an.result.items.len else 0;
    const sub_primary_basin = try allocator.alloc(u32, ws.sub_pockets.len);
    defer allocator.free(sub_primary_basin);
    @memset(sub_primary_basin, 0);

    const sub_all_in_basin = try allocator.alloc(bool, ws.sub_pockets.len);
    defer allocator.free(sub_all_in_basin);
    @memset(sub_all_in_basin, false);

    const basin_sub_counts = try allocator.alloc(u32, n_flow + 1);
    defer allocator.free(basin_sub_counts);
    @memset(basin_sub_counts, 0);

    var n_kept: u32 = 0;
    for (ws.sub_pockets, 0..) |sp, si| {
        if (sp.dom_indices.len < min_voxels) continue;
        sub_to_out[si] = n_kept;
        n_kept += 1;

        if (n_flow > 0) {
            const seed_b = flow_basin[dom_voxels.items[sp.seed_dom_idx]];
            var in_seed_b: usize = 0;
            for (sp.dom_indices) |di| {
                if (seed_b != 0 and flow_basin[dom_voxels.items[di]] == seed_b) {
                    in_seed_b += 1;
                }
            }
            if (seed_b != 0 and in_seed_b * 2 >= sp.dom_indices.len) {
                sub_primary_basin[si] = seed_b;
                sub_all_in_basin[si] = (in_seed_b == sp.dom_indices.len);
                basin_sub_counts[seed_b] += 1;
            }
        }
    }
    if (n_kept == 0) return &.{};

    var atom_index = try vg.AtomSpatialIndex.init(allocator, atoms, params.lining_margin);
    defer atom_index.deinit();

    var raw_lining_scratch: std.ArrayList(u32) = .empty;
    defer raw_lining_scratch.deinit(allocator);

    var out: std.ArrayList(candidate.PocketCandidate) = .empty;
    errdefer {
        for (out.items) |*p| p.deinit(allocator);
        out.deinit(allocator);
    }

    for (ws.sub_pockets, 0..) |sp, si| {
        const oi = sub_to_out[si] orelse continue;
        const nv = sp.dom_indices.len;

        const grid_indices = try allocator.alloc(u32, nv);
        defer allocator.free(grid_indices);
        const p_rin = try allocator.alloc(f64, nv);
        errdefer allocator.free(p_rin);
        const p_rclear = try allocator.alloc(f64, nv);
        errdefer allocator.free(p_rclear);
        const p_burial = try allocator.alloc(f64, nv);
        errdefer allocator.free(p_burial);
        const p_phi = try allocator.alloc(f64, nv);
        errdefer allocator.free(p_phi);
        const p_ptype = try allocator.alloc(u8, nv);
        errdefer allocator.free(p_ptype);

        for (sp.dom_indices, 0..) |di, k| {
            const gidx = dom_voxels.items[di];
            grid_indices[k] = gidx;
            p_rin[k] = if (std.math.isFinite(r_inaccess_grid[gidx])) r_inaccess_grid[gidx] else r_max;
            p_rclear[k] = dom_rclear.items[di];
            p_burial[k] = field.burial[di];
            p_phi[k] = field.phi[di];
            p_ptype[k] = field.dominant_probe[di];
        }

        // Determine flow void/mouths/sa_volume metadata.
        var is_void = false;
        var flow_sa_vol: ?f64 = null;
        var mouths: []candidate.Mouth = &.{};
        errdefer if (mouths.len > 0) allocator.free(mouths);

        const bid = sub_primary_basin[si];
        if (bid != 0) {
            if (flow_an_opt) |an| {
                const fp = an.result.items[bid - 1];
                if (basin_sub_counts[bid] == 1) {
                    flow_sa_vol = fp.sa_volume;
                    if (fp.kind == .void and sub_all_in_basin[si]) {
                        is_void = true;
                    } else if (fp.mouths.len > 0) {
                        mouths = try allocator.alloc(candidate.Mouth, fp.mouths.len);
                        for (fp.mouths, mouths) |m, *dst| {
                            dst.* = .{
                                .center = m.centroid,
                                .area = m.area,
                                .effective_radius = if (m.area > 0.0) @sqrt(m.area / std.math.pi) else 0.0,
                                .n_triangles = m.triangles,
                                .perimeter = m.perimeter,
                                .normal = m.normal,
                            };
                        }
                    }
                }
            }
        }

        // Collect incident inter-pocket portals connecting two kept sub-pockets.
        var portal_list: std.ArrayList(candidate.Portal) = .empty;
        errdefer portal_list.deinit(allocator);
        for (ws.portals) |pe| {
            if (pe.a == si) {
                if (sub_to_out[pe.b]) |nb_out| {
                    try portal_list.append(allocator, .{
                        .neighbor_idx = nb_out,
                        .position = grid.voxelCenterFromIndex(dom_voxels.items[pe.saddle_dom_idx]),
                        .portal_radius = pe.portal_radius,
                    });
                }
            } else if (pe.b == si) {
                if (sub_to_out[pe.a]) |nb_out| {
                    try portal_list.append(allocator, .{
                        .neighbor_idx = nb_out,
                        .position = grid.voxelCenterFromIndex(dom_voxels.items[pe.saddle_dom_idx]),
                        .portal_radius = pe.portal_radius,
                    });
                }
            }
        }
        const portals = try portal_list.toOwnedSlice(allocator);
        errdefer if (portals.len > 0) allocator.free(portals);

        var cand = try vg.buildPocketCandidate(
            allocator,
            grid,
            atoms,
            &atom_index,
            .topofield,
            grid_indices,
            .{
                .r_inaccess = p_rin,
                .is_void = is_void,
            },
            &raw_lining_scratch,
        );
        // Transfer TopoField-specific voxel slices & metadata into `cand`.
        cand.geometry.voxels.r_clear = p_rclear;
        cand.geometry.voxels.burial = p_burial;
        cand.geometry.voxels.phi = p_phi;
        cand.geometry.voxels.probe_types = p_ptype;
        cand.geometry.voxels.flow_sa_volume = flow_sa_vol;
        cand.mouths = mouths;
        cand.portals = portals;
        cand.id = oi + 1;

        try out.append(allocator, cand);
    }

    return out.toOwnedSlice(allocator);
}

// ===== Rigorous TopoField Unit-Test Oracles (All 5 Oracles from #11) =====

const pipeline = @import("../apps/pipeline.zig");
const castp = @import("castp.zig");
const loader = @import("../io/loader.zig");
const json_io = @import("../io/json.zig");

fn makeHollowSphere(allocator: Allocator, n_atoms: usize, radius: f64, r_vdw: f64, elem: u8, aname: []const u8, comp: []const u8, center: [3]f64) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(allocator);
    try appendHollowSphere(&b, allocator, n_atoms, radius, r_vdw, elem, aname, comp, "A", center, 1);
    return b.toOwned(allocator);
}

fn appendHollowSphere(
    b: *sv.OwnedAtomsBuilder,
    allocator: Allocator,
    n_atoms: usize,
    radius: f64,
    r_vdw: f64,
    elem: u8,
    aname: []const u8,
    comp: []const u8,
    chain: []const u8,
    center: [3]f64,
    start_seq: i32,
) !void {
    const golden: f64 = std.math.pi * (3.0 - @sqrt(5.0));
    for (0..n_atoms) |k| {
        const kf: f64 = @floatFromInt(k);
        const nf: f64 = @floatFromInt(n_atoms);
        const z_unit = 1.0 - (2.0 * kf + 1.0) / nf;
        const rr = @sqrt(@max(0.0, 1.0 - z_unit * z_unit));
        const th = kf * golden;
        try b.append(allocator, .{
            .x = center[0] + radius * rr * @cos(th),
            .y = center[1] + radius * rr * @sin(th),
            .z = center[2] + radius * z_unit,
            .vdw_radius = r_vdw,
            .element = elem,
            .is_polar = (elem == 7 or elem == 8),
            .atom_name = aname,
            .comp_id = comp,
            .label_asym_id = chain,
            .label_seq_id = start_seq + @as(i32, @intCast(k)),
            .auth_asym_id = chain,
            .auth_seq_id = start_seq + @as(i32, @intCast(k)),
        });
    }
}

/// Build an axisymmetric hourglass / ACE channel along X:
/// two spherical chambers at x = -5.5 (inner radius R_A = 4.2) and x = +5.5 (R_B = 3.8),
/// joined by a cylindrical neck of inner clearance `r_neck` around x = 0.
fn makeHourglass(allocator: Allocator, r_neck: f64, rot: [3][3]f64) !sv.OwnedAtoms {
    const r_vdw: f64 = 1.7;
    const ra_wall: f64 = 4.2 + r_vdw; // 5.9 A
    const rb_wall: f64 = 3.8 + r_vdw; // 5.5 A
    const rn_wall: f64 = r_neck + r_vdw;

    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(allocator);

    const pushRotated = struct {
        fn add(builder: *sv.OwnedAtomsBuilder, alloc: Allocator, p: [3]f64, m: [3][3]f64, seq: *i32) !void {
            const rp = [3]f64{
                m[0][0] * p[0] + m[0][1] * p[1] + m[0][2] * p[2],
                m[1][0] * p[0] + m[1][1] * p[1] + m[1][2] * p[2],
                m[2][0] * p[0] + m[2][1] * p[1] + m[2][2] * p[2],
            };
            try builder.append(alloc, .{
                .x = rp[0],
                .y = rp[1],
                .z = rp[2],
                .vdw_radius = 1.7,
                .element = 6,
                .is_polar = false,
                .atom_name = "CA",
                .comp_id = "ALA",
                .label_asym_id = "A",
                .label_seq_id = seq.*,
                .auth_asym_id = "A",
                .auth_seq_id = seq.*,
            });
            seq.* += 1;
        }
    }.add;

    var seq: i32 = 1;
    // Sample surface of union of 2 spheres + smooth connecting neck envelope along X in [-11.4, +11.0].
    // For each axial slice x, the envelope radius R_wall(x) is the maximum of the two sphere cross-sections
    // and the neck profile smoothly interpolating down to `rn_wall` at x = 0.
    const x_min: f64 = -5.5 - ra_wall;
    const x_max: f64 = 5.5 + rb_wall;
    const n_slices: usize = 29;
    for (0..n_slices) |si| {
        const t = @as(f64, @floatFromInt(si)) / @as(f64, @floatFromInt(n_slices - 1));
        const x = x_min + t * (x_max - x_min);

        var r_env: f64 = 0.0;
        const dxa = x - (-5.5);
        if (@abs(dxa) < ra_wall) r_env = @max(r_env, @sqrt(ra_wall * ra_wall - dxa * dxa));
        const dxb = x - 5.5;
        if (@abs(dxb) < rb_wall) r_env = @max(r_env, @sqrt(rb_wall * rb_wall - dxb * dxb));
        if (x >= -5.5 and x <= 5.5) {
            r_env = @max(r_env, rn_wall);
        }

        if (r_env < 0.4) {
            try pushRotated(&b, allocator, .{ x, 0.0, 0.0 }, rot, &seq);
            continue;
        }
        const n_ring: usize = @max(6, @as(usize, @intFromFloat(@round(2.0 * std.math.pi * r_env / 1.8))));
        const phase: f64 = if (si % 2 == 1) std.math.pi / @as(f64, @floatFromInt(n_ring)) else 0.0;
        for (0..n_ring) |ci| {
            const th = phase + 2.0 * std.math.pi * @as(f64, @floatFromInt(ci)) / @as(f64, @floatFromInt(n_ring));
            try pushRotated(&b, allocator, .{ x, r_env * @cos(th), r_env * @sin(th) }, rot, &seq);
        }
    }
    return b.toOwned(allocator);
}

fn rotationMatrixFromAngles(alpha: f64, beta: f64, gamma: f64) [3][3]f64 {
    const ca = @cos(alpha);
    const sa = @sin(alpha);
    const cb = @cos(beta);
    const sb = @sin(beta);
    const cg = @cos(gamma);
    const sg = @sin(gamma);
    return .{
        .{ ca * cb * cg - sa * sg, -ca * cb * sg - sa * cg, ca * sb },
        .{ sa * cb * cg + ca * sg, -sa * cb * sg + ca * cg, sa * sb },
        .{ -sb * cg, sb * sg, cb },
    };
}

test "TopoField Oracle 1: Hollow Sphere Void (is_void=true, 0 mouths, exact flow SA vol)" {
    const alloc = std.testing.allocator;
    var sphere = try makeHollowSphere(alloc, 120, 6.0, 1.7, 6, "CA", "ALA", .{ 0, 0, 0 });
    defer sphere.deinit();

    // Reference exact ztopo.flow SA volume.
    const castp_ref = try castp.detect(alloc, sphere.view(), .{ .probe_radius = 1.4, .min_volume = 10.0, .compute_persistence = false }, null);
    defer {
        for (castp_ref) |*c| c.deinit(alloc);
        alloc.free(castp_ref);
    }
    try std.testing.expectEqual(@as(usize, 1), castp_ref.len);
    const ref_sa_vol = castp_ref[0].geometry.tetrahedra.sa_volume;

    var res = try pipeline.detectPockets(alloc, sphere.view(), sphere.view(), .{
        .detector = .topofield,
        .scorer = .topofield,
        .n_threads = 1,
    });
    defer res.deinit();

    try std.testing.expectEqual(@as(usize, 1), res.pockets.len);
    const p = res.pockets[0];
    try std.testing.expect(p.is_void);
    try std.testing.expectEqual(@as(usize, 0), p.mouths.len);
    const d = p.descriptors.?;
    // |r_peak - 4.3| <= sqrt(3)/2 * h + 0.15 = 0.65 + 0.15 = 0.80 A.
    try std.testing.expectApproxEqAbs(@as(f64, 4.3), d.r_clear_max.?, 0.80);
    // Mean 42-ray burial >= 0.98.
    try std.testing.expect(d.burial_mean.? >= 0.98);
    // Exact ztopo.flow SA volume matches within 1%.
    try std.testing.expectApproxEqRel(ref_sa_vol, d.flow_sa_volume.?, 0.01);
}

test "TopoField Oracle 2: Open Shallow Groove (CASTp finds 0, TopoField finds 1)" {
    const alloc = std.testing.allocator;
    // Open rectangular U-trough: width 10 A (y in [-5, +5]), depth 4.5 A (z floor at -4.5, rim at 0), length 12 A (x in [-6, +6]).
    // Completely open at top (+z) and gently sloped open ends so no discrete-flow pocket exists.
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(alloc);
    var seq: i32 = 1;
    var ix: i32 = -6;
    while (ix <= 6) : (ix += 2) {
        var iy: i32 = -5;
        while (iy <= 5) : (iy += 2) {
            const xf: f64 = @floatFromInt(ix);
            const yf: f64 = @floatFromInt(iy);
            // Parabolic shallow groove surface: z(y) = -4.5 + 4.5 * (y / 5.0)^2, completely open along +z and ends.
            const zf = -4.5 + 4.5 * (yf / 5.0) * (yf / 5.0);
            try b.append(alloc, .{
                .x = xf,
                .y = yf,
                .z = zf,
                .vdw_radius = 1.7,
                .element = 6,
                .is_polar = false,
                .atom_name = "CA",
                .comp_id = "ALA",
                .label_asym_id = "A",
                .label_seq_id = seq,
                .auth_asym_id = "A",
                .auth_seq_id = seq,
            });
            seq += 1;
        }
    }
    // Add flanking outer rims at y = +/- 7 to give solid groove shoulders (still wide open at top).
    var ix2: i32 = -6;
    while (ix2 <= 6) : (ix2 += 2) {
        for ([_]f64{ -7.0, 7.0 }) |yf| {
            try b.append(alloc, .{
                .x = @floatFromInt(ix2),
                .y = yf,
                .z = 0.0,
                .vdw_radius = 1.7,
                .element = 6,
                .is_polar = false,
                .atom_name = "CA",
                .comp_id = "ALA",
                .label_asym_id = "A",
                .label_seq_id = seq,
                .auth_asym_id = "A",
                .auth_seq_id = seq,
            });
            seq += 1;
        }
    }
    var groove = try b.toOwned(alloc);
    defer groove.deinit();

    // CASTp discrete flow finds 0 pockets on the open shallow groove!
    const castp_cands = try castp.detect(alloc, groove.view(), .{ .probe_radius = 1.4, .min_volume = 10.0, .compute_persistence = false }, null);
    defer {
        for (castp_cands) |*c| c.deinit(alloc);
        alloc.free(castp_cands);
    }
    try std.testing.expectEqual(@as(usize, 0), castp_cands.len);

    // TopoField detects 1 open pocket inside the trough with moderate burial.
    var tf_res = try pipeline.detectPockets(alloc, groove.view(), groove.view(), .{
        .detector = .topofield,
        .scorer = .topofield,
        .n_threads = 1,
    });
    defer tf_res.deinit();

    try std.testing.expectEqual(@as(usize, 1), tf_res.pockets.len);
    const p = tf_res.pockets[0];
    try std.testing.expect(!p.is_void);
    // Centroid sits inside the trough.
    try std.testing.expect(@abs(p.centroid[0]) < 3.0);
    try std.testing.expect(@abs(p.centroid[1]) < 2.5);
    try std.testing.expect(p.centroid[2] > -4.0 and p.centroid[2] < 1.5);
    const bm = p.descriptors.?.burial_mean.?;
    try std.testing.expect(bm >= 0.40 and bm <= 0.80);
}

test "TopoField Oracle 3: Hourglass / ACE Channel splits narrow neck and keeps wide neck merged" {
    const alloc = std.testing.allocator;
    const eye = [3][3]f64{ .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } };

    // Narrow neck (r_neck = 1.9 A).
    var hg_narrow = try makeHourglass(alloc, 1.9, eye);
    defer hg_narrow.deinit();

    // TF-A1 (geom_only, no persistence split): 1 merged pocket.
    var merged = try pipeline.detectPockets(alloc, hg_narrow.view(), hg_narrow.view(), .{
        .detector = .topofield,
        .scorer = .topofield,
        .topofield = .{ .ablation = .geom_only },
        .n_threads = 1,
    });
    defer merged.deinit();
    try std.testing.expectEqual(@as(usize, 1), merged.pockets.len);

    // TF-A2 (geom_split) & TF-A3 (full): 2 sub-pockets at x ~ +/-5.5 + 1 portal at |x| < 1.0, r ~ 1.9.
    for ([_]params_mod.TopoFieldAblation{ .geom_split, .full }) |ab| {
        var split = try pipeline.detectPockets(alloc, hg_narrow.view(), hg_narrow.view(), .{
            .detector = .topofield,
            .scorer = .topofield,
            .topofield = .{ .ablation = ab },
            .n_threads = 1,
        });
        defer split.deinit();
        try std.testing.expectEqual(@as(usize, 2), split.pockets.len);

        const x0 = split.pockets[0].centroid[0];
        const x1 = split.pockets[1].centroid[0];
        const lo_x = @min(x0, x1);
        const hi_x = @max(x0, x1);
        try std.testing.expectApproxEqAbs(@as(f64, -5.5), lo_x, 1.2);
        try std.testing.expectApproxEqAbs(@as(f64, 5.5), hi_x, 1.2);

        // Both sub-pockets record the connecting portal at the neck.
        try std.testing.expectEqual(@as(usize, 1), split.pockets[0].portals.len);
        try std.testing.expectEqual(@as(usize, 1), split.pockets[1].portals.len);
        const portal = split.pockets[0].portals[0];
        try std.testing.expect(@abs(portal.position[0]) < 1.5);
        try std.testing.expectApproxEqAbs(@as(f64, 1.9), portal.portal_radius, 0.65);
    }

    // Wide-neck control (r_neck = 3.4 A): stays 1 pocket!
    var hg_wide = try makeHourglass(alloc, 3.4, eye);
    defer hg_wide.deinit();
    var wide_res = try pipeline.detectPockets(alloc, hg_wide.view(), hg_wide.view(), .{
        .detector = .topofield,
        .scorer = .topofield,
        .topofield = .{ .ablation = .full },
        .n_threads = 1,
    });
    defer wide_res.deinit();
    try std.testing.expectEqual(@as(usize, 1), wide_res.pockets.len);
}

test "TopoField Oracle 4: Chemistry selectivity, burial ranking, and strict 40 A locality invariance" {
    const alloc = std.testing.allocator;

    // 4(a): O-lined vs N-lined identical cavities classify HBD vs HBA predominantly
    // (both with neutral H-bond-only walls `UNK` and with realistic charged protein sidechains `ASP OD1` / `LYS NZ`).
    for ([_]struct { o_an: []const u8, o_c: []const u8, n_an: []const u8, n_c: []const u8 }{
        .{ .o_an = "O", .o_c = "UNK", .n_an = "N", .n_c = "UNK" },
        .{ .o_an = "OD1", .o_c = "ASP", .n_an = "NZ", .n_c = "LYS" },
    }) |pair| {
        var o_cav = try makeHollowSphere(alloc, 90, 5.0, 1.55, 8, pair.o_an, pair.o_c, .{ 0, 0, 0 });
        defer o_cav.deinit();
        var o_res = try pipeline.detectPockets(alloc, o_cav.view(), o_cav.view(), .{
            .detector = .topofield,
            .scorer = .topofield,
            .n_threads = 1,
        });
        defer o_res.deinit();
        try std.testing.expectEqual(@as(usize, 1), o_res.pockets.len);
        try std.testing.expect(o_res.pockets[0].descriptors.?.n_probe_hd > o_res.pockets[0].descriptors.?.n_probe_oa);

        var n_cav = try makeHollowSphere(alloc, 90, 5.0, 1.55, 7, pair.n_an, pair.n_c, .{ 0, 0, 0 });
        defer n_cav.deinit();
        var n_res = try pipeline.detectPockets(alloc, n_cav.view(), n_cav.view(), .{
            .detector = .topofield,
            .scorer = .topofield,
            .n_threads = 1,
        });
        defer n_res.deinit();
        try std.testing.expectEqual(@as(usize, 1), n_res.pockets.len);
        try std.testing.expect(n_res.pockets[0].descriptors.?.n_probe_oa > n_res.pockets[0].descriptors.?.n_probe_hd);
    }

    // 4(b): Deeply buried amphiphilic pocket outranks open/shallow low-burial cavity.
    var o_buried = try makeHollowSphere(alloc, 90, 5.0, 1.55, 8, "O", "ALA", .{ 0, 0, 0 });
    defer o_buried.deinit();
    var o_res = try pipeline.detectPockets(alloc, o_buried.view(), o_buried.view(), .{
        .detector = .topofield,
        .scorer = .topofield,
        .n_threads = 1,
    });
    defer o_res.deinit();
    try std.testing.expectEqual(@as(usize, 1), o_res.pockets.len);

    // Open hemispherical cup of identical radius & chemistry (unburied on +z side).
    var b_open: sv.OwnedAtomsBuilder = .{};
    defer b_open.deinit(alloc);
    {
        const golden: f64 = std.math.pi * (3.0 - @sqrt(5.0));
        var seq: i32 = 1;
        for (0..90) |k| {
            const kf: f64 = @floatFromInt(k);
            const z_unit = 1.0 - (2.0 * kf + 1.0) / 90.0;
            if (z_unit > 0.05) continue;
            const rr = @sqrt(@max(0.0, 1.0 - z_unit * z_unit));
            const th = kf * golden;
            try b_open.append(alloc, .{
                .x = 5.0 * rr * @cos(th),
                .y = 5.0 * rr * @sin(th),
                .z = 5.0 * z_unit,
                .vdw_radius = 1.55,
                .element = 8,
                .is_polar = true,
                .atom_name = "O",
                .comp_id = "ALA",
                .label_asym_id = "A",
                .label_seq_id = seq,
                .auth_asym_id = "A",
                .auth_seq_id = seq,
            });
            seq += 1;
        }
    }
    var o_open = try b_open.toOwned(alloc);
    defer o_open.deinit();
    var open_res = try pipeline.detectPockets(alloc, o_open.view(), o_open.view(), .{
        .detector = .topofield,
        .scorer = .topofield,
        .n_threads = 1,
    });
    defer open_res.deinit();
    try std.testing.expect(open_res.pockets.len >= 1);
    try std.testing.expect(o_res.pockets[0].score > open_res.pockets[0].score);

    // 4(c): Strict cross-protein locality invariance — adding a distant domain at +40 A
    // leaves Pocket 1's TopoField score bit-for-bit identical!
    var b_two: sv.OwnedAtomsBuilder = .{};
    defer b_two.deinit(alloc);
    try appendHollowSphere(&b_two, alloc, 90, 5.0, 1.55, 8, "O", "ALA", "A", .{ 0, 0, 0 }, 1);
    try appendHollowSphere(&b_two, alloc, 120, 6.0, 1.70, 6, "CA", "LEU", "B", .{ 40.0, 0, 0 }, 1);
    var two_dom = try b_two.toOwned(alloc);
    defer two_dom.deinit();

    var two_res = try pipeline.detectPockets(alloc, two_dom.view(), two_dom.view(), .{
        .detector = .topofield,
        .scorer = .topofield,
        .n_threads = 1,
    });
    defer two_res.deinit();
    try std.testing.expectEqual(@as(usize, 2), two_res.pockets.len);

    // Locate Pocket 1 (near origin) in `two_res`.
    var found_p1 = false;
    for (two_res.pockets) |p| {
        if (@abs(p.centroid[0]) < 2.0) {
            found_p1 = true;
            try std.testing.expectApproxEqAbs(o_res.pockets[0].score, p.score, 1e-12);
            try std.testing.expectApproxEqAbs(o_res.pockets[0].drug_score, p.drug_score, 1e-12);
        }
    }
    try std.testing.expect(found_p1);
}

test "TopoField Oracle 5: SO(3) rotation stability (10 rotations) and bit-identical thread determinism" {
    const alloc = std.testing.allocator;

    // 5(a): 10 rotations on Hourglass split 10/10 times with centroid error < h and score CV < 3%.
    const angles = [_][3]f64{
        .{ 0.0, 0.0, 0.0 },
        .{ 0.35, 0.52, 0.18 },
        .{ 1.10, 0.77, 2.05 },
        .{ 2.25, 1.40, 0.60 },
        .{ 0.85, 2.15, 1.33 },
        .{ 1.72, 0.31, 2.80 },
        .{ 2.95, 1.05, 0.92 },
        .{ 0.48, 1.88, 2.41 },
        .{ 1.57, 0.78, 0.78 },
        .{ 2.60, 0.62, 1.95 },
    };

    var scores_a: [angles.len]f64 = undefined;
    var scores_b: [angles.len]f64 = undefined;

    for (angles, 0..) |ang, ri| {
        const rot = rotationMatrixFromAngles(ang[0], ang[1], ang[2]);
        var hg = try makeHourglass(alloc, 1.9, rot);
        defer hg.deinit();

        var res = try pipeline.detectPockets(alloc, hg.view(), hg.view(), .{
            .detector = .topofield,
            .scorer = .topofield,
            .n_threads = 1,
        });
        defer res.deinit();

        // Must split cleanly on all 10/10 rotations!
        try std.testing.expectEqual(@as(usize, 2), res.pockets.len);

        // Rotate centroids back to canonical frame and check accuracy (< 1.2 A) and score CV.
        var s_neg: f64 = 0.0;
        var s_pos: f64 = 0.0;
        for (res.pockets) |p| {
            // Inverse rotation is transpose of `rot`.
            const ux = rot[0][0] * p.centroid[0] + rot[1][0] * p.centroid[1] + rot[2][0] * p.centroid[2];
            const uy = rot[0][1] * p.centroid[0] + rot[1][1] * p.centroid[1] + rot[2][1] * p.centroid[2];
            const uz = rot[0][2] * p.centroid[0] + rot[1][2] * p.centroid[1] + rot[2][2] * p.centroid[2];
            if (ux < 0.0) {
                const err = @sqrt((ux + 5.5) * (ux + 5.5) + uy * uy + uz * uz);
                try std.testing.expect(err < 1.2);
                s_neg = p.score;
            } else {
                const err = @sqrt((ux - 5.5) * (ux - 5.5) + uy * uy + uz * uz);
                try std.testing.expect(err < 1.2);
                s_pos = p.score;
            }
        }
        scores_a[ri] = s_neg;
        scores_b[ri] = s_pos;
    }

    // Score CV < 3% across all 10 rotations for both chambers.
    for ([_][]const f64{ &scores_a, &scores_b }) |arr| {
        var mean: f64 = 0.0;
        for (arr) |v| mean += v;
        mean /= @as(f64, @floatFromInt(arr.len));
        try std.testing.expect(mean > 0.0);
        var var_sum: f64 = 0.0;
        for (arr) |v| var_sum += (v - mean) * (v - mean);
        const cv = @sqrt(var_sum / @as(f64, @floatFromInt(arr.len))) / mean;
        try std.testing.expect(cv < 0.03);
    }

    // 5(b): Bit-identical JSON across --threads 1 vs --threads 8 on real protein small.pdb.
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    var r1 = try pipeline.detectPockets(alloc, loaded.detectionView(), loaded.sasaView(), .{
        .detector = .topofield,
        .scorer = .topofield,
        .n_threads = 1,
    });
    defer r1.deinit();
    try std.testing.expect(r1.pockets.len > 0);

    var r8 = try pipeline.detectPockets(alloc, loaded.detectionView(), loaded.sasaView(), .{
        .detector = .topofield,
        .scorer = .topofield,
        .n_threads = 8,
    });
    defer r8.deinit();

    var aw1: std.Io.Writer.Allocating = .init(alloc);
    defer aw1.deinit();
    try json_io.writeDetectionResult(&aw1.writer, &r1);

    var aw8: std.Io.Writer.Allocating = .init(alloc);
    defer aw8.deinit();
    try json_io.writeDetectionResult(&aw8.writer, &r8);

    try std.testing.expectEqualStrings(aw1.written(), aw8.written());
}
