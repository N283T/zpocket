//! Engine 4: Dual-Probe & Multiscale Mathematical Morphology Pocket Detectors
//! (GHECOM & KVFinder) built on the exact linear-time 3D EDT (`geom/voxel_grid.zig`).
//!
//! 1. **GHECOM** (Kawabata, 2010, Proteins 78:1195):
//!    - Multiscale morphological closing across an ascending probe ladder `R_k`
//!      (default `R_min = 1.4 A`, ladder `[2.0, 2.8, 4.0, 5.6, 8.0] A`, grid
//!      spacing `h = 0.75 A`).
//!    - Computes `Pocket = (Union_k C_{R_k}^{ext}(P)) \ C_{R_min}(P)` and exact
//!      per-voxel minimum inaccessible probe radius:
//!        `R_inaccess(x) = min { R_k | x in C_{R_k}^{ext}(P) }`
//!      plus cluster-level `r_inaccess_min`, `r_inaccess_mean`, and dimensionless
//!      Kawabata pocketness `mean(R_min / R_inaccess(x))` in `(0, 1]`.
//!
//! 2. **KVFinder** (Oliveira et al., 2014; Guerra et al., 2021, BMC Bioinf. 22:607):
//!    - Dual-probe morphological closing (`r_in = 1.40 A`, `r_out = 4.0 A`,
//!      grid spacing `h = 0.6 A`), restricting `~D_{r_out}` to exterior bulk
//!      solvent connected to the grid boundary so internal voids remain intact.
//!    - Third exact 3D EDT pass from the bulk solvent frontier `~C_{r_out}^{ext}(P)`
//!      with `removal_distance = 2.4 A` trims shallow exposed rims and splits
//!      merged sub-pockets while providing exact per-voxel depth from bulk frontier.

const std = @import("std");
const Allocator = std.mem.Allocator;
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const vg = @import("../geom/voxel_grid.zig");
const watershed = @import("../geom/watershed.zig");
const timing_mod = @import("../timing.zig");

/// Run GHECOM multiscale morphological closing pocket detection on `atoms`.
pub fn detectGhecom(
    allocator: Allocator,
    atoms: sv.StructureView,
    params: params_mod.GhecomParams,
    n_threads: u32,
    timing: ?*timing_mod.Timing,
) vg.GridError![]candidate.PocketCandidate {
    if (atoms.atomCount() == 0) return try allocator.alloc(candidate.PocketCandidate, 0);

    const probes = params.probes();
    if (probes.len == 0) return try allocator.alloc(candidate.PocketCandidate, 0);
    // Determine effective probe ladder bounded by `max_r_inaccess` to prevent
    // shallow high-R_inaccess surface films from percolating around the protein.
    var n_eff_probes: usize = 0;
    for (probes) |rk| {
        if (rk <= params.max_r_inaccess) n_eff_probes += 1;
    }
    if (n_eff_probes == 0) n_eff_probes = 1;
    const eff_probes = probes[0..n_eff_probes];
    const r_max = eff_probes[eff_probes.len - 1];

    var lap = timing_mod.Lap.start(timing);
    const padding = r_max + 2.0 * params.grid_spacing;
    const grid = try vg.VoxelGrid.initFromAtoms(atoms, params.grid_spacing, padding);
    const total = grid.totalVoxels();
    if (total == 0) return try allocator.alloc(candidate.PocketCandidate, 0);

    // Rasterize protein VdW mask P and compute its exact 3D squared EDT once.
    const protein_mask = try vg.rasterizeAtoms(allocator, grid, atoms, 0.0);
    defer allocator.free(protein_mask);

    const protein_edt_sq = try vg.computeSquaredEdt(allocator, grid, protein_mask, n_threads);
    defer allocator.free(protein_edt_sq);

    // Reusable scratch buffers for all morphological closings.
    const closed_min = try allocator.alloc(u8, total);
    defer allocator.free(closed_min);
    const closed_k = try allocator.alloc(u8, total);
    defer allocator.free(closed_k);
    const scratch_mask = try allocator.alloc(u8, total);
    defer allocator.free(scratch_mask);
    const scratch_ext = try allocator.alloc(u8, total);
    defer allocator.free(scratch_ext);
    const scratch_edt = try allocator.alloc(u32, total);
    defer allocator.free(scratch_edt);

    // C_{R_min}(P): full closing (exterior_only = false) so water-accessible
    // internal cavities are NOT subtracted out.
    try vg.morphologicalCloseFromEdt(
        allocator,
        grid,
        protein_edt_sq,
        params.r_min,
        false,
        n_threads,
        closed_min,
        scratch_mask,
        null,
        scratch_edt,
    );

    // Evaluate probe ladder R_1 < R_2 < ... <= max_r_inaccess and record per-voxel R_inaccess(x).
    const r_inaccess_grid = try allocator.alloc(f64, total);
    defer allocator.free(r_inaccess_grid);
    @memset(r_inaccess_grid, 0.0);

    const pocket_mask = try allocator.alloc(u8, total);
    defer allocator.free(pocket_mask);
    @memset(pocket_mask, 0);

    for (eff_probes) |rk| {
        try vg.morphologicalCloseFromEdt(
            allocator,
            grid,
            protein_edt_sq,
            rk,
            true,
            n_threads,
            closed_k,
            scratch_mask,
            scratch_ext,
            scratch_edt,
        );

        for (0..total) |i| {
            if (closed_k[i] != 0 and closed_min[i] == 0) {
                pocket_mask[i] = 1;
                if (r_inaccess_grid[i] == 0.0) {
                    r_inaccess_grid[i] = rk;
                }
            }
        }
    }

    // Restrict pocket cores to water-accessible space (dist(x, P) > R_min) so
    // sub-1.4 A exterior surface-dimple skins cannot bridge distinct pockets,
    // split cores at steric necks via persistence-guided watershed on exact
    // continuous clearance, then re-expand each sub-pocket core by R_min within
    // `pocket_mask` to recover exact SES cavity volume without merging clusters.
    const h2 = grid.spacing * grid.spacing;
    const r_min_sq = params.r_min * params.r_min;
    const core_mask = scratch_mask;
    var core_dom: std.ArrayList(u32) = .empty;
    defer core_dom.deinit(allocator);
    for (0..total) |i| {
        const d2 = protein_edt_sq[i];
        const fits_small = (d2 >= vg.edt_inf) or (@as(f64, @floatFromInt(d2)) * h2 > r_min_sq);
        const is_core = (pocket_mask[i] != 0 and fits_small);
        core_mask[i] = if (is_core) 1 else 0;
        if (is_core) try core_dom.append(allocator, @intCast(i));
    }

    const core_rclear = try vg.computeExactClearance(allocator, grid, atoms, core_dom.items, r_max, n_threads);
    defer allocator.free(core_rclear);

    var ws = try watershed.decompose(allocator, grid, core_dom.items, core_rclear, .{
        .tau_pers = 0.65,
        .eta_max = 0.78,
        .v_min_sub = 15.0,
        .enable_split = true,
    });
    defer ws.deinit();

    // Assign watershed sub-pocket labels (1..n_comp) to core voxels, then propagate
    // into non-core boundary voxels in `pocket_mask` within R_min of core.
    const final_labels = try allocator.alloc(u32, total);
    defer allocator.free(final_labels);
    @memset(final_labels, 0);

    const n_comp = ws.sub_pockets.len;
    for (ws.sub_pockets, 0..) |sp, si| {
        const lbl: u32 = @intCast(si + 1);
        for (sp.dom_indices) |di| {
            final_labels[core_dom.items[di]] = lbl;
        }
    }

    if (n_comp > 0) {
        try vg.computeSquaredEdtInto(allocator, grid, core_mask, n_threads, scratch_edt);

        var bfs_q: std.ArrayList(u32) = .empty;
        defer bfs_q.deinit(allocator);
        try bfs_q.ensureTotalCapacity(allocator, core_dom.items.len);
        for (core_dom.items) |vi| {
            if (final_labels[vi] != 0) bfs_q.appendAssumeCapacity(vi);
        }

        var head: usize = 0;
        while (head < bfs_q.items.len) : (head += 1) {
            const cur = bfs_q.items[head];
            const lbl = final_labels[cur];
            const c = grid.coordsFromIndex(cur);
            const ix: i64 = c[0];
            const iy: i64 = c[1];
            const iz: i64 = c[2];
            const n6 = [6][3]i64{
                .{ ix - 1, iy, iz }, .{ ix + 1, iy, iz },
                .{ ix, iy - 1, iz }, .{ ix, iy + 1, iz },
                .{ ix, iy, iz - 1 }, .{ ix, iy, iz + 1 },
            };
            for (n6) |nb| {
                if (!grid.inBounds(nb[0], nb[1], nb[2])) continue;
                const nfi = grid.flatIndex(@intCast(nb[0]), @intCast(nb[1]), @intCast(nb[2]));
                if (final_labels[nfi] != 0 or pocket_mask[nfi] == 0) continue;
                const d2_core = scratch_edt[nfi];
                if (d2_core < vg.edt_inf and @as(f64, @floatFromInt(d2_core)) * h2 <= r_min_sq) {
                    final_labels[nfi] = lbl;
                    try bfs_q.append(allocator, @intCast(nfi));
                }
            }
        }
    }

    // Collect expanded component voxel slices in canonical ascending flat-index order.
    const comp_sizes = try allocator.alloc(usize, n_comp);
    defer allocator.free(comp_sizes);
    @memset(comp_sizes, 0);
    for (final_labels) |lbl| {
        if (lbl > 0) comp_sizes[lbl - 1] += 1;
    }

    const components = try allocator.alloc([]u32, n_comp);
    defer {
        for (components) |comp| if (comp.len > 0) allocator.free(comp);
        allocator.free(components);
    }
    for (components) |*comp| comp.* = &.{};
    for (comp_sizes, 0..) |sz, ci| {
        components[ci] = try allocator.alloc(u32, sz);
    }
    const cursors = try allocator.alloc(usize, n_comp);
    defer allocator.free(cursors);
    @memset(cursors, 0);
    for (final_labels, 0..) |lbl, idx| {
        if (lbl == 0) continue;
        const ci = lbl - 1;
        components[ci][cursors[ci]] = @intCast(idx);
        cursors[ci] += 1;
    }
    lap.mark(.clustering);

    var atom_index = try vg.AtomSpatialIndex.init(allocator, atoms, params.lining_margin);
    defer atom_index.deinit();

    var out: std.ArrayList(candidate.PocketCandidate) = .empty;
    errdefer {
        for (out.items) |*p| p.deinit(allocator);
        out.deinit(allocator);
    }
    var raw_lining: std.ArrayList(u32) = .empty;
    defer raw_lining.deinit(allocator);

    const vox_vol = grid.voxelVolume();
    for (components) |comp| {
        const vol = @as(f64, @floatFromInt(comp.len)) * vox_vol;
        if (vol < params.min_volume) continue;

        const r_inacc = try allocator.alloc(f64, comp.len);
        errdefer allocator.free(r_inacc);
        var pocketness_sum: f64 = 0.0;
        for (comp, r_inacc) |vi, *dst| {
            const rv = r_inaccess_grid[vi];
            dst.* = rv;
            if (rv > 0.0) pocketness_sum += params.r_min / rv;
        }
        const pocketness = pocketness_sum / @as(f64, @floatFromInt(comp.len));

        const cand = try vg.buildPocketCandidate(
            allocator,
            grid,
            atoms,
            &atom_index,
            .ghecom,
            comp,
            .{
                .r_inaccess = r_inacc,
                .pocketness = pocketness,
            },
            &raw_lining,
        );
        try out.append(allocator, cand);
    }

    lap.mark(.pocket_assignment);
    if (timing) |t| t.counts.atoms = atoms.atomCount();
    return out.toOwnedSlice(allocator);
}

/// Run KVFinder dual-probe + bulk-frontier erosion (`removal_distance`) detection on `atoms`.
pub fn detectKvFinder(
    allocator: Allocator,
    atoms: sv.StructureView,
    params: params_mod.KvFinderParams,
    n_threads: u32,
    timing: ?*timing_mod.Timing,
) vg.GridError![]candidate.PocketCandidate {
    if (atoms.atomCount() == 0) return try allocator.alloc(candidate.PocketCandidate, 0);

    var lap = timing_mod.Lap.start(timing);
    const padding = params.probe_out + params.removal_distance + 2.0 * params.grid_spacing;
    const grid = try vg.VoxelGrid.initFromAtoms(atoms, params.grid_spacing, padding);
    const total = grid.totalVoxels();
    if (total == 0) return try allocator.alloc(candidate.PocketCandidate, 0);

    // Pass 1: rasterize protein VdW mask P and compute EDT(P).
    const protein_mask = try vg.rasterizeAtoms(allocator, grid, atoms, 0.0);
    defer allocator.free(protein_mask);

    const protein_edt_sq = try vg.computeSquaredEdt(allocator, grid, protein_mask, n_threads);
    defer allocator.free(protein_edt_sq);

    const closed_in = try allocator.alloc(u8, total);
    defer allocator.free(closed_in);
    const closed_out = try allocator.alloc(u8, total);
    defer allocator.free(closed_out);
    const scratch_mask = try allocator.alloc(u8, total);
    defer allocator.free(scratch_mask);
    const scratch_ext = try allocator.alloc(u8, total);
    defer allocator.free(scratch_ext);
    const scratch_edt = try allocator.alloc(u32, total);
    defer allocator.free(scratch_edt);

    // Small-probe closing C_{r_in}(P): protein + sub-water crevices.
    try vg.morphologicalCloseFromEdt(
        allocator,
        grid,
        protein_edt_sq,
        params.probe_in,
        false,
        n_threads,
        closed_in,
        scratch_mask,
        null,
        scratch_edt,
    );

    // Pass 2: exterior large-probe closing C_{r_out}^{ext}(P): protein + cavities + voids.
    try vg.morphologicalCloseFromEdt(
        allocator,
        grid,
        protein_edt_sq,
        params.probe_out,
        true,
        n_threads,
        closed_out,
        scratch_mask,
        scratch_ext,
        scratch_edt,
    );

    // Bulk solvent mask: ~C_{r_out}^{ext}(P).
    const bulk_mask = scratch_mask;
    for (0..total) |i| {
        bulk_mask[i] = if (closed_out[i] == 0) 1 else 0;
    }

    // Pass 3: exact 3D EDT from bulk solvent frontier ~C_{r_out}^{ext}(P).
    const frontier_edt_sq = scratch_edt;
    try vg.computeSquaredEdtInto(allocator, grid, bulk_mask, n_threads, frontier_edt_sq);

    // Trim shallow rims within `removal_distance` of bulk solvent frontier.
    const h = grid.spacing;
    const h2 = h * h;
    const rem_sq = params.removal_distance * params.removal_distance;

    const raw_cavity_mask = scratch_ext;
    const pocket_mask = try allocator.alloc(u8, total);
    defer allocator.free(pocket_mask);

    for (0..total) |i| {
        const is_raw_cavity = (closed_out[i] != 0 and closed_in[i] == 0);
        raw_cavity_mask[i] = if (is_raw_cavity) 1 else 0;
        if (!is_raw_cavity) {
            pocket_mask[i] = 0;
            continue;
        }
        if (params.removal_distance <= 0.0) {
            pocket_mask[i] = 1;
        } else {
            const d2 = frontier_edt_sq[i];
            const deep_enough = (d2 >= vg.edt_inf) or (@as(f64, @floatFromInt(d2)) * h2 > rem_sq);
            pocket_mask[i] = if (deep_enough) 1 else 0;
        }
    }

    // Label raw cavities to determine which surviving pockets are sealed internal voids
    // (zero 6-neighbors in bulk_mask on their raw pre-trim component).
    var raw_cc = try vg.labelConnectedComponents(allocator, grid, raw_cavity_mask, .conn26);
    defer raw_cc.deinit();

    const raw_is_void = try allocator.alloc(bool, raw_cc.components.len);
    defer allocator.free(raw_is_void);
    for (raw_cc.components, 0..) |rcomp, ri| {
        var touches_bulk = false;
        for (rcomp) |vi| {
            const c = grid.coordsFromIndex(vi);
            const ix: i64 = c[0];
            const iy: i64 = c[1];
            const iz: i64 = c[2];
            const n6 = [6][3]i64{
                .{ ix - 1, iy, iz }, .{ ix + 1, iy, iz },
                .{ ix, iy - 1, iz }, .{ ix, iy + 1, iz },
                .{ ix, iy, iz - 1 }, .{ ix, iy, iz + 1 },
            };
            for (n6) |nb| {
                if (!grid.inBounds(nb[0], nb[1], nb[2])) continue;
                const nfi = grid.flatIndex(@intCast(nb[0]), @intCast(nb[1]), @intCast(nb[2]));
                if (bulk_mask[nfi] != 0) {
                    touches_bulk = true;
                    break;
                }
            }
            if (touches_bulk) break;
        }
        raw_is_void[ri] = !touches_bulk;
    }

    var cc = try vg.labelConnectedComponents(allocator, grid, pocket_mask, .conn26);
    defer cc.deinit();
    lap.mark(.clustering);

    var atom_index = try vg.AtomSpatialIndex.init(allocator, atoms, params.lining_margin);
    defer atom_index.deinit();

    var out: std.ArrayList(candidate.PocketCandidate) = .empty;
    errdefer {
        for (out.items) |*p| p.deinit(allocator);
        out.deinit(allocator);
    }
    var raw_lining: std.ArrayList(u32) = .empty;
    defer raw_lining.deinit(allocator);

    const vox_vol = grid.voxelVolume();
    for (cc.components) |comp| {
        const vol = @as(f64, @floatFromInt(comp.len)) * vox_vol;
        if (vol < params.min_volume) continue;

        const depths = try allocator.alloc(f64, comp.len);
        errdefer allocator.free(depths);
        for (comp, depths) |vi, *dst| {
            const d2 = frontier_edt_sq[vi];
            dst.* = if (d2 >= vg.edt_inf) 0.0 else @sqrt(@as(f64, @floatFromInt(d2))) * h;
        }

        const raw_lbl = raw_cc.labels[comp[0]];
        const is_void = if (raw_lbl > 0) raw_is_void[raw_lbl - 1] else false;

        const cand = try vg.buildPocketCandidate(
            allocator,
            grid,
            atoms,
            &atom_index,
            .kvfinder,
            comp,
            .{
                .depths = depths,
                .is_void = is_void,
            },
            &raw_lining,
        );
        try out.append(allocator, cand);
    }

    lap.mark(.pocket_assignment);
    if (timing) |t| t.counts.atoms = atoms.atomCount();
    return out.toOwnedSlice(allocator);
}

// ===== Tests =====

const grid_ray = @import("grid_ray.zig");

/// Build a synthetic protein slab with two deep chambers at `x = -6` and `x = +6`
/// connected across the top by a shallow rim/channel whose depth from the
/// `r_out = 4.0 A` bulk solvent frontier is < 2.4 A.
fn buildDumbbellTwoChamberAtoms(allocator: Allocator) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(allocator);

    var seq: i32 = 1;
    // Solid rectangular block x in [-12, 12], y in [-8, 8], z in [-8, 4] (step 2.0 A).
    // Carve:
    //   1. Left deep chamber centered at (-6, 0, -2.5), radius 3.8 A (deep below z=4 top face)
    //   2. Right deep chamber centered at (+6, 0, -2.5), radius 3.8 A
    //   3. Vertical mouths from each chamber up to z = 4 (radius 2.2 A at x = +-6)
    //   4. Shallow connecting rim/trough between x in [-6, +6], |y| <= 2.2, z in [1.5, 4.0]
    //      (depth <= 2.5 A from top face, so r_out = 4.0 bridges over it, merging
    //      both chambers when removal_distance = 0, while removal_distance = 2.4 trims
    //      the shallow rim and splits them cleanly into 2 separate pockets!).
    var ix: i32 = -6;
    while (ix <= 6) : (ix += 1) {
        const x = @as(f64, @floatFromInt(ix)) * 2.0;
        var iy: i32 = -4;
        while (iy <= 4) : (iy += 1) {
            const y = @as(f64, @floatFromInt(iy)) * 2.0;
            var iz: i32 = -4;
            while (iz <= 2) : (iz += 1) {
                const z = @as(f64, @floatFromInt(iz)) * 2.0;

                const d_left = @sqrt((x + 6.0) * (x + 6.0) + y * y + (z + 2.0) * (z + 2.0));
                const d_right = @sqrt((x - 6.0) * (x - 6.0) + y * y + (z + 2.0) * (z + 2.0));
                const in_left_mouth = (@abs(x + 6.0) <= 2.2 and @abs(y) <= 2.2 and z >= -2.0);
                const in_right_mouth = (@abs(x - 6.0) <= 2.2 and @abs(y) <= 2.2 and z >= -2.0);
                const in_shallow_rim = (@abs(x) <= 6.2 and @abs(y) <= 2.2 and z >= 2.0);

                if (d_left < 4.2 or d_right < 4.2 or in_left_mouth or in_right_mouth or in_shallow_rim) {
                    continue;
                }

                try b.append(allocator, .{
                    .x = x,
                    .y = y,
                    .z = z,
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
    }
    return b.toOwned(allocator);
}

test "GHECOM & KVFinder: closed-form 120-atom hollow spherical shell" {
    const alloc = std.testing.allocator;
    const center = [3]f64{ 10.0, 20.0, 30.0 };
    const r_shell: f64 = 7.5;
    const r_in = r_shell - 1.7; // 5.8 A
    const expected_vol = (4.0 / 3.0) * std.math.pi * r_in * r_in * r_in; // ~817.3 A^3

    var owned = try grid_ray.buildHollowSphereTestAtoms(alloc, center, r_shell, 120);
    defer owned.deinit();
    const view = owned.view();

    // 1. GHECOM
    const ghe = try detectGhecom(alloc, view, .{}, 2, null);
    defer {
        for (ghe) |*p| p.deinit(alloc);
        alloc.free(ghe);
    }
    try std.testing.expectEqual(@as(usize, 1), ghe.len);
    for (0..3) |d| try std.testing.expectApproxEqAbs(center[d], ghe[0].centroid[d], 0.5);
    const ghe_vg = ghe[0].geometry.voxels;
    const ghe_vol = @as(f64, @floatFromInt(ghe_vg.points.len)) * ghe_vg.voxel_size * ghe_vg.voxel_size * ghe_vg.voxel_size;
    try std.testing.expect(ghe_vol > expected_vol * 0.75 and ghe_vol < expected_vol * 1.30);
    try std.testing.expect(ghe_vg.r_inaccess != null);
    try std.testing.expect(ghe_vg.pocketness.? > 0.5 and ghe_vg.pocketness.? <= 1.0);
    try std.testing.expect(ghe[0].lining_atoms.len >= 100);

    // 2. KVFinder
    const kvf = try detectKvFinder(alloc, view, .{}, 2, null);
    defer {
        for (kvf) |*p| p.deinit(alloc);
        alloc.free(kvf);
    }
    try std.testing.expectEqual(@as(usize, 1), kvf.len);
    try std.testing.expect(kvf[0].is_void);
    for (0..3) |d| try std.testing.expectApproxEqAbs(center[d], kvf[0].centroid[d], 0.5);
    const kvf_vg = kvf[0].geometry.voxels;
    const kvf_vol = @as(f64, @floatFromInt(kvf_vg.points.len)) * kvf_vg.voxel_size * kvf_vg.voxel_size * kvf_vg.voxel_size;
    try std.testing.expect(kvf_vol > expected_vol * 0.75 and kvf_vol < expected_vol * 1.30);
    try std.testing.expect(kvf_vg.depths != null);
    try std.testing.expect(kvf[0].lining_atoms.len >= 100);
}

test "GHECOM: detects open shallow groove cleanly" {
    const alloc = std.testing.allocator;
    var owned = try grid_ray.buildOpenGrooveTestAtoms(alloc);
    defer owned.deinit();

    const pockets = try detectGhecom(alloc, owned.view(), .{}, 2, null);
    defer {
        for (pockets) |*p| p.deinit(alloc);
        alloc.free(pockets);
    }
    try std.testing.expect(pockets.len >= 1);
    var best_idx: usize = 0;
    for (pockets, 0..) |p, idx| {
        if (p.geometry.elementCount() > pockets[best_idx].geometry.elementCount()) best_idx = idx;
    }
    const best = pockets[best_idx];
    try std.testing.expect(@abs(best.centroid[0]) < 2.0);
    try std.testing.expect(@abs(best.centroid[1]) < 2.0);
    try std.testing.expect(best.centroid[2] > -0.5 and best.centroid[2] < 5.0);
}

test "KVFinder: removal_distance trims shallow rim and splits dumbbell two-chamber cavity" {
    const alloc = std.testing.allocator;
    var owned = try buildDumbbellTwoChamberAtoms(alloc);
    defer owned.deinit();
    const view = owned.view();

    // With minimal bulk-frontier erosion (removal_distance = 0.8 A, stripping only
    // sub-Angstrom exterior lattice dimples), the ~2.3 A shallow connecting channel
    // merges both chambers into 1 single connected dumbbell pocket.
    const merged = try detectKvFinder(alloc, view, .{ .removal_distance = 0.8 }, 2, null);
    defer {
        for (merged) |*p| p.deinit(alloc);
        alloc.free(merged);
    }
    try std.testing.expectEqual(@as(usize, 1), merged.len);
    const merged_voxels = merged[0].geometry.voxels.points.len;

    // With default removal_distance = 2.4 A, the shallow rim is eroded away and
    // the two deep chambers split cleanly into 2 distinct pockets at x ≈ -6 and x ≈ +6.
    const split = try detectKvFinder(alloc, view, .{ .removal_distance = 2.4 }, 2, null);
    defer {
        for (split) |*p| p.deinit(alloc);
        alloc.free(split);
    }
    try std.testing.expectEqual(@as(usize, 2), split.len);

    const total_split_voxels = split[0].geometry.voxels.points.len + split[1].geometry.voxels.points.len;
    try std.testing.expect(total_split_voxels < merged_voxels);

    // One chamber near x = -6, the other near x = +6; both have depth > removal_distance.
    const x0 = split[0].centroid[0];
    const x1 = split[1].centroid[0];
    const lo_x = @min(x0, x1);
    const hi_x = @max(x0, x1);
    try std.testing.expectApproxEqAbs(-6.0, lo_x, 1.5);
    try std.testing.expectApproxEqAbs(6.0, hi_x, 1.5);

    for (split) |p| {
        const depths = p.geometry.voxels.depths.?;
        var max_d: f64 = 0.0;
        for (depths) |d| max_d = @max(max_d, d);
        try std.testing.expect(max_d > 2.4);
    }
}
