//! Engine 3: Grid & Ray-Casting Pocket Detectors (LIGSITE & PocketPicker).
//!
//! 1. **LIGSITE** (Hendlich et al., 1997, J. Mol. Graph. Model. 15:359):
//!    - 3D regular grid (default spacing `1.0 A`), protein VdW rasterization.
//!    - 7 bidirectional scan lines (3 Cartesian axes + 4 cube body diagonals),
//!      computing exact PSP (Protein-Solvent-Protein) event counts `0..7` in
//!      linear `O(N_grid)` time per direction, parallelized across disjoint lines.
//!    - Solvent voxels with `PSP >= threshold` (default `5`) clustered by 26-CC.
//!
//! 2. **PocketPicker** (Weisel, Proschak & Schneider, 2007, Chem. Cent. J. 1:7):
//!    - Surface-shell solvent voxels (outside protein VdW, within `4.5 A` of
//!      protein surface via exact 3D EDT).
//!    - **30 isotropic search rays** (exact vertices of the icosidodecahedron /
//!      face normals of the rhombic triacontahedron: 6 axial + 24 golden-ratio
//!      edge midpoints of a regular icosahedron, full `I_h` symmetry, exact
//!      isotropy tensor `sum v_i v_i^T = 10 I_3`, uniform 36 deg nearest-neighbor
//!      angular spacing).
//!    - Ray march length `10.0 A` with `0.9 A` corridor radius (exceeding the
//!      `sqrt(3)/2 = 0.866 A` unit-voxel circumradius so diagonal rays never
//!      tunnel through a 1-voxel protein wall), buriedness index `0..30`,
//!      configurable pocket band (default `16..26`), 26-CC clustering.

const std = @import("std");
const Allocator = std.mem.Allocator;
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const vg = @import("../geom/voxel_grid.zig");
const watershed = @import("../geom/watershed.zig");
const timing_mod = @import("../timing.zig");

/// 7 bidirectional scan directions for LIGSITE:
/// 3 Cartesian axes + 4 cube body diagonals.
const ligsite_dirs = [7][3]i32{
    .{ 1, 0, 0 },
    .{ 0, 1, 0 },
    .{ 0, 0, 1 },
    .{ 1, 1, 1 },
    .{ 1, 1, -1 },
    .{ 1, -1, 1 },
    .{ 1, -1, -1 },
};

/// 30 exact isotropic unit search rays for PocketPicker:
/// The 30 vertices of the icosidodecahedron (equivalently the 30 normalized
/// edge midpoints of a regular icosahedron / 30 face normals of the rhombic
/// triacontahedron):
///   - 6 axial unit vectors: permutations of (+-1, 0, 0)
///   - 24 golden unit vectors: cyclic permutations of (+-1/(2*phi), +-1/2, +-phi/2)
///     where phi = (1 + sqrt(5)) / 2.
/// Properties:
///   - Exact unit length (`|v| = 1`, since `(1/(2*phi))^2 + (1/2)^2 + (phi/2)^2 = 1`)
///   - Antipodally symmetric (15 opposite pairs), zero mean
///   - Full icosahedral `I_h` symmetry: every ray has 4 nearest neighbors at exact 36 deg
///   - Exact second-moment isotropy: `sum_k v_k v_k^T = 10 * I_3`.
pub const pocketpicker_rays_30: [30][3]f64 = blk: {
    const phi: f64 = (1.0 + @sqrt(5.0)) * 0.5;
    const a: f64 = 0.5 / phi; // (sqrt(5) - 1) / 4 ≈ 0.3090169943749474
    const b: f64 = 0.5;
    const c: f64 = 0.5 * phi; // (sqrt(5) + 1) / 4 ≈ 0.8090169943749474

    var rays: [30][3]f64 = undefined;
    var k: usize = 0;

    // 6 axial directions.
    rays[k] = .{ 1.0, 0.0, 0.0 };
    k += 1;
    rays[k] = .{ -1.0, 0.0, 0.0 };
    k += 1;
    rays[k] = .{ 0.0, 1.0, 0.0 };
    k += 1;
    rays[k] = .{ 0.0, -1.0, 0.0 };
    k += 1;
    rays[k] = .{ 0.0, 0.0, 1.0 };
    k += 1;
    rays[k] = .{ 0.0, 0.0, -1.0 };
    k += 1;

    // 24 cyclic permutations of (+-a, +-b, +-c).
    const signs = [2]f64{ 1.0, -1.0 };
    for (signs) |sx| {
        for (signs) |sy| {
            for (signs) |sz| {
                rays[k] = .{ sx * a, sy * b, sz * c };
                k += 1;
                rays[k] = .{ sx * b, sy * c, sz * a };
                k += 1;
                rays[k] = .{ sx * c, sy * a, sz * b };
                k += 1;
            }
        }
    }
    std.debug.assert(k == 30);
    break :blk rays;
};

/// Run LIGSITE 7-direction PSP pocket detection on `atoms`.
pub fn detectLigsite(
    allocator: Allocator,
    atoms: sv.StructureView,
    params: params_mod.LigsiteParams,
    n_threads: u32,
    timing: ?*timing_mod.Timing,
) vg.GridError![]candidate.PocketCandidate {
    if (atoms.atomCount() == 0) return try allocator.alloc(candidate.PocketCandidate, 0);

    var lap = timing_mod.Lap.start(timing);
    const grid = try vg.VoxelGrid.initFromAtoms(atoms, params.grid_spacing, params.grid_padding);
    const total = grid.totalVoxels();
    if (total == 0) return try allocator.alloc(candidate.PocketCandidate, 0);

    const raw_protein_mask = try vg.rasterizeAtoms(allocator, grid, atoms, 0.0);
    defer allocator.free(raw_protein_mask);

    // Close sub-water (< 1.4 A) interstitial packing gaps inside heavy-atom
    // structures via exact 3D-EDT morphological closing C_{1.4}(P) (SES interior),
    // preventing percolating hydrophobic-core artifacts while keeping all
    // water-accessible cavities and clefts open to their exact VdW walls.
    const protein_mask = try vg.morphologicalClose(allocator, grid, raw_protein_mask, 1.4, false, n_threads);
    defer allocator.free(protein_mask);

    const psp_counts = try allocator.alloc(u8, total);
    defer allocator.free(psp_counts);
    @memset(psp_counts, 0);

    // Collect starting voxels for each direction (all boundary voxels whose
    // predecessor `p - dir` lies outside the grid). Parallel lines are strictly
    // vertex-disjoint, so processing lines in parallel has zero data races.
    var starts: std.ArrayList([3]u32) = .empty;
    defer starts.deinit(allocator);

    for (ligsite_dirs) |dir| {
        starts.clearRetainingCapacity();
        for (0..grid.nx) |ix_u| {
            const ix: i64 = @intCast(ix_u);
            for (0..grid.ny) |iy_u| {
                const iy: i64 = @intCast(iy_u);
                for (0..grid.nz) |iz_u| {
                    const iz: i64 = @intCast(iz_u);
                    if (!grid.inBounds(ix - dir[0], iy - dir[1], iz - dir[2])) {
                        try starts.append(allocator, .{ @intCast(ix_u), @intCast(iy_u), @intCast(iz_u) });
                    }
                }
            }
        }

        const ScanCtx = struct {
            grid: vg.VoxelGrid,
            dir: [3]i32,
            starts: []const [3]u32,
            protein: []const u8,
            psp: []u8,

            fn run(c: @This(), s_idx: usize, e_idx: usize) void {
                for (s_idx..e_idx) |li| {
                    const st = c.starts[li];
                    var x: i64 = st[0];
                    var y: i64 = st[1];
                    var z: i64 = st[2];

                    // Walk line once to find first & last protein steps.
                    var step: i64 = 0;
                    var first_p: i64 = -1;
                    var last_p: i64 = -1;
                    while (c.grid.inBounds(x, y, z)) : (step += 1) {
                        const fi = c.grid.flatIndex(@intCast(x), @intCast(y), @intCast(z));
                        if (c.protein[fi] != 0) {
                            if (first_p < 0) first_p = step;
                            last_p = step;
                        }
                        x += c.dir[0];
                        y += c.dir[1];
                        z += c.dir[2];
                    }

                    if (first_p < 0 or last_p <= first_p + 1) continue;

                    // Every solvent voxel strictly between first_p and last_p
                    // has protein in both -dir and +dir (exact PSP event).
                    var k: i64 = first_p + 1;
                    while (k < last_p) : (k += 1) {
                        const px: u32 = @intCast(@as(i64, st[0]) + k * c.dir[0]);
                        const py: u32 = @intCast(@as(i64, st[1]) + k * c.dir[1]);
                        const pz: u32 = @intCast(@as(i64, st[2]) + k * c.dir[2]);
                        const fi = c.grid.flatIndex(px, py, pz);
                        if (c.protein[fi] == 0) {
                            c.psp[fi] += 1;
                        }
                    }
                }
            }
        };

        try vg.runParallel(allocator, starts.items.len, n_threads, ScanCtx{
            .grid = grid,
            .dir = dir,
            .starts = starts.items,
            .protein = protein_mask,
            .psp = psp_counts,
        }, ScanCtx.run);
    }

    // Collect solvent voxels passing PSP >= psp_threshold and split at steric necks
    // via persistence-guided watershed on exact continuous clearance (prevents 26-CC
    // percolation across shallow surface shells while keeping single-chamber voids intact).
    var dom_voxels: std.ArrayList(u32) = .empty;
    defer dom_voxels.deinit(allocator);
    for (0..total) |i| {
        if (protein_mask[i] == 0 and psp_counts[i] >= params.psp_threshold) {
            try dom_voxels.append(allocator, @intCast(i));
        }
    }

    const dom_rclear = try vg.computeExactClearance(allocator, grid, atoms, dom_voxels.items, 8.0, n_threads);
    defer allocator.free(dom_rclear);

    var ws = try watershed.decompose(allocator, grid, dom_voxels.items, dom_rclear, .{
        .tau_pers = 0.65,
        .eta_max = 0.78,
        .v_min_sub = 15.0,
        .enable_split = true,
    });
    defer ws.deinit();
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
    for (ws.sub_pockets) |sp| {
        if (sp.dom_indices.len < params.min_voxels) continue;
        const vol = @as(f64, @floatFromInt(sp.dom_indices.len)) * vox_vol;
        if (vol < params.min_volume) continue;

        const comp = try allocator.alloc(u32, sp.dom_indices.len);
        defer allocator.free(comp);
        const burial = try allocator.alloc(u16, sp.dom_indices.len);
        errdefer allocator.free(burial);
        for (sp.dom_indices, comp, burial) |di, *g_dst, *b_dst| {
            const vi = dom_voxels.items[di];
            g_dst.* = vi;
            b_dst.* = psp_counts[vi];
        }

        const cand = try vg.buildPocketCandidate(
            allocator,
            grid,
            atoms,
            &atom_index,
            .ligsite,
            comp,
            .{ .burial_counts = burial },
            &raw_lining,
        );
        try out.append(allocator, cand);
    }

    lap.mark(.pocket_assignment);
    if (timing) |t| t.counts.atoms = atoms.atomCount();
    return out.toOwnedSlice(allocator);
}

/// Test whether a ray starting at voxel center `origin_pt` along unit vector `dir`
/// of length `ray_length` hits any protein voxel within a corridor of total width
/// `corridor_width` (perpendicular radius `corridor_width / 2`) strictly ahead of
/// `origin_pt` (`0 < proj <= ray_length`).
fn rayHitsProteinCorridor(
    grid: vg.VoxelGrid,
    protein_mask: []const u8,
    origin_pt: [3]f64,
    dir: [3]f64,
    ray_length: f64,
    corridor_width: f64,
) bool {
    const h = grid.spacing;
    const inv_h = 1.0 / h;
    const step = 0.5 * h;
    const corridor_r = 0.5 * corridor_width;
    const corr_sq = corridor_r * corridor_r;
    const rad_vox: i64 = @max(1, @as(i64, @intFromFloat(@ceil(corridor_r * inv_h))));

    var t: f64 = step;
    while (t <= ray_length + 1e-9) : (t += step) {
        const qx = origin_pt[0] + t * dir[0];
        const qy = origin_pt[1] + t * dir[1];
        const qz = origin_pt[2] + t * dir[2];

        const fx = (qx - grid.origin[0]) * inv_h;
        const fy = (qy - grid.origin[1]) * inv_h;
        const fz = (qz - grid.origin[2]) * inv_h;

        // If the entire corridor around q has exited the grid, the ray escapes to bulk.
        if (fx < -@as(f64, @floatFromInt(rad_vox)) or
            fy < -@as(f64, @floatFromInt(rad_vox)) or
            fz < -@as(f64, @floatFromInt(rad_vox)) or
            fx >= @as(f64, @floatFromInt(grid.nx)) + @as(f64, @floatFromInt(rad_vox)) or
            fy >= @as(f64, @floatFromInt(grid.ny)) + @as(f64, @floatFromInt(rad_vox)) or
            fz >= @as(f64, @floatFromInt(grid.nz)) + @as(f64, @floatFromInt(rad_vox)))
        {
            return false;
        }

        const cx: i64 = @intFromFloat(@floor(fx));
        const cy: i64 = @intFromFloat(@floor(fy));
        const cz: i64 = @intFromFloat(@floor(fz));

        // Fast check on the nearest bracketing cell [cx..cx+1] x [cy..cy+1] x [cz..cz+1],
        // expanded to rad_vox when corridor_r > spacing.
        const lo_x = @max(0, cx - (rad_vox - 1));
        const hi_x = @min(@as(i64, grid.nx) - 1, cx + rad_vox);
        const lo_y = @max(0, cy - (rad_vox - 1));
        const hi_y = @min(@as(i64, grid.ny) - 1, cy + rad_vox);
        const lo_z = @max(0, cz - (rad_vox - 1));
        const hi_z = @min(@as(i64, grid.nz) - 1, cz + rad_vox);

        var ix = lo_x;
        while (ix <= hi_x) : (ix += 1) {
            const vx = grid.origin[0] + @as(f64, @floatFromInt(ix)) * h - origin_pt[0];
            var iy = lo_y;
            while (iy <= hi_y) : (iy += 1) {
                const vy = grid.origin[1] + @as(f64, @floatFromInt(iy)) * h - origin_pt[1];
                var iz = lo_z;
                while (iz <= hi_z) : (iz += 1) {
                    const fi = grid.flatIndex(@intCast(ix), @intCast(iy), @intCast(iz));
                    if (protein_mask[fi] == 0) continue;

                    const vz = grid.origin[2] + @as(f64, @floatFromInt(iz)) * h - origin_pt[2];
                    const proj = vx * dir[0] + vy * dir[1] + vz * dir[2];
                    if (proj <= 0.0 or proj > ray_length) continue;
                    const dist_sq = vx * vx + vy * vy + vz * vz;
                    const perp_sq = dist_sq - proj * proj;
                    if (perp_sq <= corr_sq) return true;
                }
            }
        }
    }
    return false;
}

/// Run PocketPicker 30-isotropic-ray surface-shell buriedness pocket detection on `atoms`.
pub fn detectPocketPicker(
    allocator: Allocator,
    atoms: sv.StructureView,
    params: params_mod.PocketPickerParams,
    n_threads: u32,
    timing: ?*timing_mod.Timing,
) vg.GridError![]candidate.PocketCandidate {
    if (atoms.atomCount() == 0) return try allocator.alloc(candidate.PocketCandidate, 0);

    var lap = timing_mod.Lap.start(timing);
    const grid = try vg.VoxelGrid.initFromAtoms(atoms, params.grid_spacing, params.grid_padding);
    const total = grid.totalVoxels();
    if (total == 0) return try allocator.alloc(candidate.PocketCandidate, 0);

    const raw_protein_mask = try vg.rasterizeAtoms(allocator, grid, atoms, 0.0);
    defer allocator.free(raw_protein_mask);

    // Close sub-water (< 1.4 A) interstitial packing gaps inside heavy-atom
    // structures via exact 3D-EDT morphological closing C_{1.4}(P) (SES interior).
    const protein_mask = try vg.morphologicalClose(allocator, grid, raw_protein_mask, 1.4, false, n_threads);
    defer allocator.free(protein_mask);

    // Exact 3D EDT from protein SES mask to identify the surface shell (<= 4.5 A).
    const protein_edt_sq = try vg.computeSquaredEdt(allocator, grid, protein_mask, n_threads);
    defer allocator.free(protein_edt_sq);

    const h2 = grid.spacing * grid.spacing;
    const shell_sq = params.surface_shell_distance * params.surface_shell_distance;

    var shell_voxels: std.ArrayList(u32) = .empty;
    defer shell_voxels.deinit(allocator);
    for (0..total) |i| {
        if (protein_mask[i] != 0) continue;
        const d2 = protein_edt_sq[i];
        if (d2 < vg.edt_inf and @as(f64, @floatFromInt(d2)) * h2 <= shell_sq) {
            try shell_voxels.append(allocator, @intCast(i));
        }
    }

    if (shell_voxels.items.len == 0) return try allocator.alloc(candidate.PocketCandidate, 0);

    const shell_burial = try allocator.alloc(u16, shell_voxels.items.len);
    defer allocator.free(shell_burial);

    // Cast all 30 isotropic rays per surface-shell voxel in parallel.
    const RayCtx = struct {
        grid: vg.VoxelGrid,
        protein: []const u8,
        shell_voxels: []const u32,
        ray_length: f64,
        corridor_width: f64,
        burial: []u16,

        fn run(c: @This(), start: usize, end: usize) void {
            for (start..end) |k| {
                const pt = c.grid.voxelCenterFromIndex(c.shell_voxels[k]);
                var hits: u16 = 0;
                for (pocketpicker_rays_30) |dir| {
                    if (rayHitsProteinCorridor(c.grid, c.protein, pt, dir, c.ray_length, c.corridor_width)) {
                        hits += 1;
                    }
                }
                c.burial[k] = hits;
            }
        }
    };

    try vg.runParallel(allocator, shell_voxels.items.len, n_threads, RayCtx{
        .grid = grid,
        .protein = protein_mask,
        .shell_voxels = shell_voxels.items,
        .ray_length = params.ray_length,
        .corridor_width = params.corridor_width,
        .burial = shell_burial,
    }, RayCtx.run);

    // Collect surface-shell voxels in buriedness band [min_buriedness, max_buriedness]
    // and split via persistence-guided watershed on exact continuous clearance so
    // pockets remain localized rather than percolating across surface shells.
    var dom_voxels: std.ArrayList(u32) = .empty;
    defer dom_voxels.deinit(allocator);
    var dom_burial: std.ArrayList(u16) = .empty;
    defer dom_burial.deinit(allocator);

    for (shell_voxels.items, shell_burial) |vi, b| {
        if (b >= params.min_buriedness and b <= params.max_buriedness) {
            try dom_voxels.append(allocator, vi);
            try dom_burial.append(allocator, b);
        }
    }

    const dom_rclear = try vg.computeExactClearance(allocator, grid, atoms, dom_voxels.items, params.surface_shell_distance + 2.0, n_threads);
    defer allocator.free(dom_rclear);

    var ws = try watershed.decompose(allocator, grid, dom_voxels.items, dom_rclear, .{
        .tau_pers = 0.65,
        .eta_max = 0.78,
        .v_min_sub = 15.0,
        .enable_split = true,
    });
    defer ws.deinit();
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
    for (ws.sub_pockets) |sp| {
        if (sp.dom_indices.len < params.min_voxels) continue;
        const vol = @as(f64, @floatFromInt(sp.dom_indices.len)) * vox_vol;
        if (vol < params.min_volume) continue;

        const comp = try allocator.alloc(u32, sp.dom_indices.len);
        defer allocator.free(comp);
        const burial = try allocator.alloc(u16, sp.dom_indices.len);
        errdefer allocator.free(burial);
        for (sp.dom_indices, comp, burial) |di, *g_dst, *b_dst| {
            g_dst.* = dom_voxels.items[di];
            b_dst.* = dom_burial.items[di];
        }

        const cand = try vg.buildPocketCandidate(
            allocator,
            grid,
            atoms,
            &atom_index,
            .pocketpicker,
            comp,
            .{ .burial_counts = burial },
            &raw_lining,
        );
        try out.append(allocator, cand);
    }

    lap.mark(.pocket_assignment);
    if (timing) |t| t.counts.atoms = atoms.atomCount();
    return out.toOwnedSlice(allocator);
}

// ===== Tests =====

test "PocketPicker 30 search rays: unit length, exact isotropy, zero mean, 36 deg nearest neighbors" {
    var mean = [3]f64{ 0, 0, 0 };
    var cov = [3][3]f64{
        .{ 0, 0, 0 },
        .{ 0, 0, 0 },
        .{ 0, 0, 0 },
    };

    for (pocketpicker_rays_30, 0..) |r, i| {
        const norm = @sqrt(r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
        try std.testing.expectApproxEqAbs(1.0, norm, 1e-14);
        for (0..3) |d| mean[d] += r[d];
        for (0..3) |a| {
            for (0..3) |b| cov[a][b] += r[a] * r[b];
        }

        // Check nearest-neighbor dot product is cos(36 deg) = phi / 2 ≈ 0.80901699.
        var max_dot: f64 = -2.0;
        var nn_count: usize = 0;
        for (pocketpicker_rays_30, 0..) |o, j| {
            if (i == j) continue;
            const dot = r[0] * o[0] + r[1] * o[1] + r[2] * o[2];
            if (dot > max_dot) max_dot = dot;
        }
        const expected_cos36 = (1.0 + @sqrt(5.0)) * 0.25;
        try std.testing.expectApproxEqAbs(expected_cos36, max_dot, 1e-12);
        for (pocketpicker_rays_30, 0..) |o, j| {
            if (i == j) continue;
            const dot = r[0] * o[0] + r[1] * o[1] + r[2] * o[2];
            if (@abs(dot - expected_cos36) < 1e-12) nn_count += 1;
        }
        try std.testing.expectEqual(@as(usize, 4), nn_count);
    }

    for (0..3) |d| try std.testing.expectApproxEqAbs(0.0, mean[d], 1e-14);
    for (0..3) |a| {
        for (0..3) |b| {
            const expected: f64 = if (a == b) 10.0 else 0.0;
            try std.testing.expectApproxEqAbs(expected, cov[a][b], 1e-12);
        }
    }
}

/// Helper: build a watertight 120-atom Fibonacci hollow spherical shell.
pub fn buildHollowSphereTestAtoms(allocator: Allocator, center: [3]f64, radius: f64, n_atoms: usize) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(allocator);
    try b.ensureTotalCapacity(allocator, n_atoms);

    const golden_angle = std.math.pi * (3.0 - @sqrt(5.0));
    for (0..n_atoms) |k| {
        const kf: f64 = @floatFromInt(k);
        const nf: f64 = @floatFromInt(n_atoms);
        const y = 1.0 - (kf + 0.5) * (2.0 / nf);
        const r = @sqrt(@max(0.0, 1.0 - y * y));
        const theta = golden_angle * kf;
        const x = @cos(theta) * r;
        const z = @sin(theta) * r;
        try b.append(allocator, .{
            .x = center[0] + radius * x,
            .y = center[1] + radius * y,
            .z = center[2] + radius * z,
            .vdw_radius = 1.7,
            .element = 6,
            .is_polar = false,
            .atom_name = "CA",
            .comp_id = "ALA",
            .label_asym_id = "A",
            .label_seq_id = @intCast(k + 1),
            .auth_asym_id = "A",
            .auth_seq_id = @intCast(k + 1),
        });
    }
    return b.toOwned(allocator);
}

/// Helper: build a solid protein slab with an open U-shaped shallow groove on top (+z).
pub fn buildOpenGrooveTestAtoms(allocator: Allocator) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(allocator);

    var seq: i32 = 1;
    // Solid rectangular block x in [-10, 10], y in [-10, 10], z in [-4, 4] (step 2.0 A),
    // with an open-top groove carved out at x in [-6, 6], y in [-3, 3], z > -1.0.
    var ix: i32 = -5;
    while (ix <= 5) : (ix += 1) {
        const x = @as(f64, @floatFromInt(ix)) * 2.0;
        var iy: i32 = -5;
        while (iy <= 5) : (iy += 1) {
            const y = @as(f64, @floatFromInt(iy)) * 2.0;
            var iz: i32 = -2;
            while (iz <= 2) : (iz += 1) {
                const z = @as(f64, @floatFromInt(iz)) * 2.0;
                // Carve open-top groove along X: |x| <= 5, |y| <= 3.5, z >= 0.0.
                const in_groove = (@abs(x) <= 5.0 and @abs(y) <= 3.5 and z >= 0.0);
                if (in_groove) continue;
                try b.append(allocator, .{
                    .x = x,
                    .y = y,
                    .z = z,
                    .vdw_radius = 1.7,
                    .element = 6,
                    .is_polar = false,
                    .atom_name = "CA",
                    .comp_id = "LEU",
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

test "LIGSITE & PocketPicker: closed-form 120-atom hollow spherical shell" {
    const alloc = std.testing.allocator;
    const center = [3]f64{ 10.0, 20.0, 30.0 };
    const r_shell: f64 = 7.5;
    const r_in = r_shell - 1.7; // 5.8 A
    const expected_vol = (4.0 / 3.0) * std.math.pi * r_in * r_in * r_in; // ~817.3 A^3

    var owned = try buildHollowSphereTestAtoms(alloc, center, r_shell, 120);
    defer owned.deinit();
    const view = owned.view();

    // 1. LIGSITE
    const lig = try detectLigsite(alloc, view, .{}, 2, null);
    defer {
        for (lig) |*p| p.deinit(alloc);
        alloc.free(lig);
    }
    try std.testing.expectEqual(@as(usize, 1), lig.len);
    for (0..3) |d| try std.testing.expectApproxEqAbs(center[d], lig[0].centroid[d], 0.5);
    const lig_vol = @as(f64, @floatFromInt(lig[0].geometry.voxels.points.len)) * 1.0;
    try std.testing.expect(lig_vol > expected_vol * 0.70 and lig_vol < expected_vol * 1.35);
    try std.testing.expect(lig[0].lining_atoms.len >= 100);

    // 2. PocketPicker (max_buriedness = 30 to include completely sealed topological voids,
    // whose 30/30 rays all intersect the surrounding shell).
    const pp = try detectPocketPicker(alloc, view, .{ .max_buriedness = 30 }, 2, null);
    defer {
        for (pp) |*p| p.deinit(alloc);
        alloc.free(pp);
    }
    try std.testing.expectEqual(@as(usize, 1), pp.len);
    for (0..3) |d| try std.testing.expectApproxEqAbs(center[d], pp[0].centroid[d], 0.5);
    const pp_vol = @as(f64, @floatFromInt(pp[0].geometry.voxels.points.len)) * 1.0;
    try std.testing.expect(pp_vol > expected_vol * 0.70 and pp_vol < expected_vol * 1.35);
    try std.testing.expect(pp[0].lining_atoms.len >= 100);
}

test "PocketPicker: detects open shallow groove cleanly with default 16..26 band" {
    const alloc = std.testing.allocator;
    var owned = try buildOpenGrooveTestAtoms(alloc);
    defer owned.deinit();

    const pockets = try detectPocketPicker(alloc, owned.view(), .{}, 2, null);
    defer {
        for (pockets) |*p| p.deinit(alloc);
        alloc.free(pockets);
    }
    try std.testing.expect(pockets.len >= 1);
    // Largest pocket must sit inside the carved groove near (0, 0, ~1..3).
    var best_idx: usize = 0;
    for (pockets, 0..) |p, idx| {
        if (p.geometry.elementCount() > pockets[best_idx].geometry.elementCount()) best_idx = idx;
    }
    const best = pockets[best_idx];
    try std.testing.expect(@abs(best.centroid[0]) < 2.0);
    try std.testing.expect(@abs(best.centroid[1]) < 2.0);
    try std.testing.expect(best.centroid[2] > -0.5 and best.centroid[2] < 5.0);
}
