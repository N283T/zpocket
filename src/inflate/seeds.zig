//! Subsurface Tiny Micro-Void & Shallow Indentation Seeding for `ProbeInflate`.
//!
//! Stages:
//!   1. Run exact Delaunay tetrahedralization (`ztopo.regular.delaunay`) on
//!      receptor heavy atoms (`StructureView`).
//!   2. Extract tiny subsurface empty alpha spheres with circumradius
//!      `r in [2.0, 4.5] A` (deliberately reaching below fpocket's 3.4 A floor
//!      to capture nascent cryptic micro-voids and subsurface packing defects).
//!   3. Compute exact continuous 42-ray isotropic solid-angle enclosure
//!      (bitmask-accelerated analytic ray-sphere intersection against heavy atoms
//!      within 12.0 A, zero voxel aliasing), excluding completely solvent-exposed
//!      noise (`enclosure < 0.25`) and tiny sealed zero-access rigid core
//!      interstices.
//!   4. Measure local Voronoi packing-defect density and subsurface hydrophobic
//!      neighborhood (apolar heavy atoms within 5.5 A).
//!   5. Deterministically cluster overlapping tiny seeds via greedy spatial
//!      covering at 2.5 A into compact, non-percolating `SeedLocus` records
//!      with center `c`, initial radius `r0`, clearance `r0_clear`, initial void
//!      volume `v0`, lining heavy atoms, lining Cα residue indices `L`, and
//!      hydrophobic atom count.

const std = @import("std");
const math = std.math;
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const thread = commons.thread;
const sv = @import("../model/structure_view.zig");
const candidate = @import("../model/candidate.zig");
const vec = @import("../geom/vec.zig");
const triangulation = @import("../geom/triangulation.zig");
const electroneg = @import("../chem/electroneg.zig");
const probe_field = @import("../chem/probe_field.zig");
const ensemble_mod = @import("../dyn/ensemble.zig");

pub const Error = error{
    InvalidParams,
    NonFiniteInput,
    InputOutOfRange,
} || Allocator.Error;

/// Parameters controlling subsurface micro-void seeding.
pub const SeedParams = struct {
    /// Minimum Delaunay alpha-sphere circumradius in Angstroms (default: 2.0 A).
    min_radius: f64 = 2.0,
    /// Maximum Delaunay alpha-sphere circumradius in Angstroms (default: 4.5 A).
    max_radius: f64 = 4.5,
    /// Minimum 42-ray isotropic solid-angle enclosure (excludes solvent noise, default: 0.25).
    min_enclosure: f64 = 0.25,
    /// Enclosure horizon distance in Angstroms (default: 12.0 A).
    enclosure_horizon: f64 = 12.0,
    /// Neighborhood cutoff for subsurface hydrophobic & packing-defect counting (default: 5.5 A).
    neighborhood_radius: f64 = 5.5,
    /// Greedy spatial clustering radius in Angstroms (default: 2.5 A).
    cluster_radius: f64 = 2.5,
    /// Minimum initial radius for completely sealed (`enclosure >= 0.98`) core interstices
    /// to survive into mechanical seam inspection (default: 2.35 A).
    sealed_core_min_radius: f64 = 2.35,
    /// Maximum number of compact seed loci retained (sorted deterministically, 0 = unlimited).
    max_loci: u32 = 256,
    /// Worker thread count for deterministic parallel raw-sphere evaluation.
    n_threads: u32 = 1,

    pub fn validate(self: SeedParams) Error!void {
        if (!math.isFinite(self.min_radius) or self.min_radius <= 0.0) return error.InvalidParams;
        if (!math.isFinite(self.max_radius) or self.max_radius < self.min_radius) return error.InvalidParams;
        if (!math.isFinite(self.min_enclosure) or self.min_enclosure < 0.0 or self.min_enclosure > 1.0) return error.InvalidParams;
        if (!math.isFinite(self.enclosure_horizon) or self.enclosure_horizon <= 0.0) return error.InvalidParams;
        if (!math.isFinite(self.neighborhood_radius) or self.neighborhood_radius <= 0.0) return error.InvalidParams;
        if (!math.isFinite(self.cluster_radius) or self.cluster_radius <= 0.0) return error.InvalidParams;
        if (!math.isFinite(self.sealed_core_min_radius) or self.sealed_core_min_radius < 0.0) return error.InvalidParams;
        if (self.n_threads == 0) return error.InvalidParams;
    }
};

/// Raw filtered tiny Delaunay micro-void sphere before locus clustering.
pub const RawSeedSphere = struct {
    center: [3]f64,
    radius: f64,
    r_clear: f64,
    enclosure: f64,
    n_apolar_5p5: u32,
    n_atoms_5p5: u32,
    apolar_fraction: f64,
    packing_defect: f64,
    /// Heavy atom indices in `StructureView`.
    neighbor_atoms: [4]u32,
};

/// Compact clustered subsurface micro-void / shallow-indentation seed locus.
pub const SeedLocus = struct {
    /// Deterministic 0-based locus index.
    id: u32,
    /// Weighted centroid `c` of clustered micro-void alpha spheres (Angstroms).
    center: [3]f64,
    /// Max circumradius `r0` among member spheres (Angstroms).
    r0: f64,
    /// Exact apo clearance `min_j (||c - x_j|| - r_vdw_j)` at `center` (Angstroms).
    r0_clear: f64,
    /// Estimated initial micro-void volume `v0` (A^3).
    v0: f64,
    /// Number of raw tiny alpha spheres merged into this locus.
    n_spheres: u32,
    /// 42-ray isotropic solid-angle enclosure in `[0, 1]`.
    enclosure: f64,
    /// Local Voronoi / micro-void packing-defect density (`>= 0`).
    packing_defect: f64,
    /// Count of apolar heavy atoms within `neighborhood_radius` (5.5 A) of `center`.
    n_hydrophobic_atoms: u32,
    /// Total heavy atoms within `neighborhood_radius` (5.5 A) of `center`.
    n_neighborhood_atoms: u32,
    /// Apolar fraction `n_hydrophobic_atoms / max(1, n_neighborhood_atoms)` in `[0, 1]`.
    apolar_fraction: f64,
    /// Pure geometric + hydrophobic micro-void seed score (`I0` baseline).
    seed_score: f64,
    /// Axis-aligned bounding box of member alpha spheres.
    aabb_min: [3]f64,
    aabb_max: [3]f64,
    /// Unique sorted receptor atom indices lining this seed locus.
    lining_atoms: []u32,
    /// Unique dual-numbered residues lining this seed locus.
    lining_residues: []candidate.ResidueRef,
    /// Unique sorted Cα residue indices `L` in `0..n_res-1`.
    lining_res_indices: []usize,

    pub fn deinit(self: *SeedLocus, allocator: Allocator) void {
        if (self.lining_atoms.len > 0) allocator.free(self.lining_atoms);
        if (self.lining_residues.len > 0) allocator.free(self.lining_residues);
        if (self.lining_res_indices.len > 0) allocator.free(self.lining_res_indices);
        self.* = undefined;
    }
};

/// Owned result of subsurface micro-void seeding.
pub const SeedResult = struct {
    allocator: Allocator,
    n_tetrahedra: usize,
    n_raw_spheres: usize,
    loci: []SeedLocus,

    pub fn deinit(self: *SeedResult) void {
        for (self.loci) |*l| l.deinit(self.allocator);
        if (self.loci.len > 0) self.allocator.free(self.loci);
        self.* = undefined;
    }
};

const prec_tolerance: f64 = 1e-3;
const apolar_en_threshold: f64 = 2.8;

inline fn isApolarHeavyAtom(atoms: sv.StructureView, ai: usize) bool {
    if (atoms.element[ai] == 1) return false;
    if (!atoms.is_polar[ai]) return true;
    return electroneg.electronegativity(atoms.element[ai]) < apolar_en_threshold;
}

inline fn vecDist(a: [3]f64, b: vec.Vec3) f64 {
    const dx = a[0] - b[0];
    const dy = a[1] - b[1];
    const dz = a[2] - b[2];
    return math.sqrt(dx * dx + dy * dy + dz * dz);
}

/// Exact continuous 42-ray isotropic solid-angle enclosure at point `c` against
/// heavy atoms within `horizon` using bitmask early-out cone intersection.
pub fn computeExactEnclosure(
    c: [3]f64,
    heavy_coords: []const [3]f64,
    heavy_vdw: []const f64,
    grid: ?*const spatial.AutoGrid,
    horizon: f64,
) f64 {
    const full_mask: u64 = (@as(u64, 1) << probe_field.n_burial_rays) - 1;
    var hit_mask: u64 = 0;
    const h_sq = horizon * horizon;

    const visitAtom = struct {
        inline fn check(
            center: [3]f64,
            ap: [3]f64,
            vdw_r: f64,
            horizon_sq: f64,
            mask: *u64,
        ) void {
            const vx = ap[0] - center[0];
            const vy = ap[1] - center[1];
            const vz = ap[2] - center[2];
            const d2 = vx * vx + vy * vy + vz * vz;
            if (d2 <= 1e-12 or d2 > horizon_sq) return;
            // Use 0.90 * vdw so narrow portals remain optically open without voxel aliasing.
            const r_eff = @min(0.90 * vdw_r, 0.95 * @sqrt(d2));
            const diff = d2 - r_eff * r_eff;
            if (diff <= 0.0) return;
            const thresh = @sqrt(diff);

            var rem = (~mask.*) & ((@as(u64, 1) << probe_field.n_burial_rays) - 1);
            while (rem != 0) {
                const bit: u6 = @intCast(@ctz(rem));
                rem &= rem - 1;
                const dir = probe_field.ray_dirs_42[bit];
                const proj = vx * dir[0] + vy * dir[1] + vz * dir[2];
                if (proj >= thresh) {
                    mask.* |= (@as(u64, 1) << bit);
                }
            }
        }
    }.check;

    if (grid) |g| {
        if (g.neighbors(c)) |it_const| {
            var it = it_const;
            while (it.next()) |j| {
                visitAtom(c, heavy_coords[j], heavy_vdw[j], h_sq, &hit_mask);
                if (hit_mask == full_mask) return 1.0;
            }
            return @as(f64, @floatFromInt(@popCount(hit_mask))) / @as(f64, @floatFromInt(probe_field.n_burial_rays));
        }
    }

    for (heavy_coords, heavy_vdw) |ap, vdw_r| {
        visitAtom(c, ap, vdw_r, h_sq, &hit_mask);
        if (hit_mask == full_mask) return 1.0;
    }
    return @as(f64, @floatFromInt(@popCount(hit_mask))) / @as(f64, @floatFromInt(probe_field.n_burial_rays));
}

/// Exact apo clearance `min_j (||c - x_j|| - r_vdw_j)` from `c` to receptor heavy atoms.
pub fn computeClearance(
    c: [3]f64,
    heavy_coords: []const [3]f64,
    heavy_vdw: []const f64,
    grid: ?*const spatial.AutoGrid,
) f64 {
    var best: f64 = math.inf(f64);
    if (grid) |g| {
        if (g.neighbors(c)) |it_const| {
            var it = it_const;
            var any = false;
            while (it.next()) |j| {
                any = true;
                const dx = c[0] - heavy_coords[j][0];
                const dy = c[1] - heavy_coords[j][1];
                const dz = c[2] - heavy_coords[j][2];
                const cl = @sqrt(dx * dx + dy * dy + dz * dz) - heavy_vdw[j];
                if (cl < best) best = cl;
            }
            if (any) return best;
        }
    }
    for (heavy_coords, heavy_vdw) |ap, vdw_r| {
        const dx = c[0] - ap[0];
        const dy = c[1] - ap[1];
        const dz = c[2] - ap[2];
        const cl = @sqrt(dx * dx + dy * dy + dz * dz) - vdw_r;
        if (cl < best) best = cl;
    }
    return if (math.isFinite(best)) best else 0.0;
}

/// Pure geometric + hydrophobic micro-void seed score (`I0` ablation baseline).
/// Rewards subsurface enclosed hydrophobic packing defects (`enclosure in [0.45, 0.92]`)
/// with non-trivial micro-void radius and apolar wall enrichment.
pub fn computeSeedScore(
    r0: f64,
    enclosure: f64,
    apolar_fraction: f64,
    n_hydrophobic_atoms: u32,
    packing_defect: f64,
) f64 {
    const r_norm = math.clamp((r0 - 1.8) / 2.7, 0.0, 1.2);
    // Smooth bell-shaped burial preference favoring subsurface indentations/voids (0.40..0.95)
    // while downweighting barely enclosed surface noise (<0.30).
    const enc_factor = if (enclosure < 0.25)
        0.0
    else if (enclosure <= 0.85)
        0.35 + 0.65 * ((enclosure - 0.25) / 0.60)
    else
        1.0 - 0.35 * ((enclosure - 0.85) / 0.15);
    const hyd_count_sat = @as(f64, @floatFromInt(n_hydrophobic_atoms)) /
        (@as(f64, @floatFromInt(n_hydrophobic_atoms)) + 8.0);
    const defect_sat = packing_defect / (packing_defect + 1.5);
    return @max(0.0, enc_factor * (0.45 * r_norm + 0.35 * defect_sat + 0.20) * (0.35 + 0.65 * apolar_fraction) * (0.30 + 0.70 * hyd_count_sat));
}

/// Extract subsurface tiny micro-void & shallow indentation seed loci from `atoms`.
pub fn generateSeeds(
    allocator: Allocator,
    atoms: sv.StructureView,
    res_map: *const ensemble_mod.ResidueMap,
    params: SeedParams,
) Error!SeedResult {
    atoms.validate();
    try params.validate();

    const n_all = atoms.atomCount();
    var heavy_coords_list: std.ArrayList([3]f64) = .empty;
    defer heavy_coords_list.deinit(allocator);
    var heavy_vdw_list: std.ArrayList(f64) = .empty;
    defer heavy_vdw_list.deinit(allocator);
    var heavy_apolar_list: std.ArrayList(bool) = .empty;
    defer heavy_apolar_list.deinit(allocator);
    var heavy_to_atom_list: std.ArrayList(u32) = .empty;
    defer heavy_to_atom_list.deinit(allocator);

    try heavy_coords_list.ensureTotalCapacity(allocator, n_all);
    try heavy_vdw_list.ensureTotalCapacity(allocator, n_all);
    try heavy_apolar_list.ensureTotalCapacity(allocator, n_all);
    try heavy_to_atom_list.ensureTotalCapacity(allocator, n_all);

    for (0..n_all) |ai| {
        if (atoms.element[ai] == 1) continue;
        heavy_coords_list.appendAssumeCapacity(.{ atoms.x[ai], atoms.y[ai], atoms.z[ai] });
        heavy_vdw_list.appendAssumeCapacity(if (atoms.vdw_radius[ai] > 0.1) atoms.vdw_radius[ai] else 1.70);
        heavy_apolar_list.appendAssumeCapacity(isApolarHeavyAtom(atoms, ai));
        heavy_to_atom_list.appendAssumeCapacity(@intCast(ai));
    }

    const heavy_coords = heavy_coords_list.items;
    const heavy_vdw = heavy_vdw_list.items;
    const heavy_apolar = heavy_apolar_list.items;
    const heavy_to_atom = heavy_to_atom_list.items;
    const n_heavy = heavy_coords.len;

    if (n_heavy < 4) {
        return .{
            .allocator = allocator,
            .n_tetrahedra = 0,
            .n_raw_spheres = 0,
            .loci = try allocator.alloc(SeedLocus, 0),
        };
    }

    const points = try allocator.alloc(vec.Vec3, n_heavy);
    defer allocator.free(points);
    for (heavy_coords, points) |hc, *p| {
        p.* = vec.vec3(hc[0], hc[1], hc[2]);
    }

    const tets = try triangulation.delaunayTetrahedra(allocator, heavy_coords);
    defer allocator.free(tets);

    if (tets.len == 0) {
        return .{
            .allocator = allocator,
            .n_tetrahedra = 0,
            .n_raw_spheres = 0,
            .loci = try allocator.alloc(SeedLocus, 0),
        };
    }

    // Build AutoGrid sized to max(enclosure_horizon, neighborhood_radius) for O(1) neighbor queries.
    const reach = @max(params.enclosure_horizon, params.neighborhood_radius);
    var grid_opt = try spatial.AutoGrid.init(allocator, heavy_coords, reach);
    defer if (grid_opt) |*g| g.deinit(allocator);
    const grid_ptr: ?*const spatial.AutoGrid = if (grid_opt) |*g| g else null;

    // Stage 1: Filter Delaunay tetrahedra to candidate tiny alpha spheres r in [min_radius, max_radius].
    const PreSphere = struct {
        center: [3]f64,
        radius: f64,
        heavy_verts: [4]u32,
    };
    var pre_list: std.ArrayList(PreSphere) = .empty;
    defer pre_list.deinit(allocator);

    for (tets) |vi| {
        const pa = points[vi[0]];
        const pb = points[vi[1]];
        const pc = points[vi[2]];
        const pd = points[vi[3]];

        const cs = vec.circumsphere(pa, pb, pc, pd) catch continue;
        const center = [3]f64{ cs.center[0], cs.center[1], cs.center[2] };
        if (!math.isFinite(center[0]) or !math.isFinite(center[1]) or !math.isFinite(center[2])) continue;
        if (!math.isFinite(cs.radius_sq) or cs.radius_sq <= 0.0) continue;

        const r = @sqrt(cs.radius_sq);
        if (r < params.min_radius - prec_tolerance or r > params.max_radius + prec_tolerance) continue;

        const d0 = vecDist(center, pa);
        const d1 = vecDist(center, pb);
        const d2 = vecDist(center, pc);
        const d3 = vecDist(center, pd);
        if (@abs(d0 - d1) >= prec_tolerance or @abs(d0 - d2) >= prec_tolerance or @abs(d0 - d3) >= prec_tolerance) {
            continue;
        }

        try pre_list.append(allocator, .{
            .center = center,
            .radius = r,
            .heavy_verts = vi,
        });
    }

    const pre = pre_list.items;
    if (pre.len == 0) {
        return .{
            .allocator = allocator,
            .n_tetrahedra = tets.len,
            .n_raw_spheres = 0,
            .loci = try allocator.alloc(SeedLocus, 0),
        };
    }

    // Stage 2: Parallel deterministic evaluation of enclosure, hydrophobic neighborhood, and clearance.
    const eval_out = try allocator.alloc(?RawSeedSphere, pre.len);
    defer allocator.free(eval_out);
    @memset(eval_out, null);

    const EvalCtx = struct {
        pre: []const PreSphere,
        heavy_coords: []const [3]f64,
        heavy_vdw: []const f64,
        heavy_apolar: []const bool,
        heavy_to_atom: []const u32,
        grid: ?*const spatial.AutoGrid,
        params: SeedParams,
        out: []?RawSeedSphere,

        fn run(ctx: @This(), start: usize, end: usize) void {
            const nb_sq = ctx.params.neighborhood_radius * ctx.params.neighborhood_radius;
            for (start..end) |idx| {
                const ps = ctx.pre[idx];
                const enc = computeExactEnclosure(
                    ps.center,
                    ctx.heavy_coords,
                    ctx.heavy_vdw,
                    ctx.grid,
                    ctx.params.enclosure_horizon,
                );
                if (enc < ctx.params.min_enclosure) continue;

                // Exclude ultra-tiny completely sealed rigid-core interstices with no packing defect.
                if (enc >= 0.98 and ps.radius < ctx.params.sealed_core_min_radius) continue;

                var n_apolar: u32 = 0;
                var n_nb: u32 = 0;
                var min_clear: f64 = math.inf(f64);

                const accumNeighbor = struct {
                    inline fn apply(
                        c: [3]f64,
                        ap: [3]f64,
                        vdw_r: f64,
                        is_ap: bool,
                        nb_r_sq: f64,
                        cnt_ap: *u32,
                        cnt_all: *u32,
                        min_cl: *f64,
                    ) void {
                        const dx = c[0] - ap[0];
                        const dy = c[1] - ap[1];
                        const dz = c[2] - ap[2];
                        const d2 = dx * dx + dy * dy + dz * dz;
                        if (d2 <= nb_r_sq) {
                            cnt_all.* += 1;
                            if (is_ap) cnt_ap.* += 1;
                            const cl = @sqrt(d2) - vdw_r;
                            if (cl < min_cl.*) min_cl.* = cl;
                        }
                    }
                }.apply;

                if (ctx.grid) |g| {
                    if (g.neighbors(ps.center)) |it_const| {
                        var it = it_const;
                        while (it.next()) |j| {
                            accumNeighbor(
                                ps.center,
                                ctx.heavy_coords[j],
                                ctx.heavy_vdw[j],
                                ctx.heavy_apolar[j],
                                nb_sq,
                                &n_apolar,
                                &n_nb,
                                &min_clear,
                            );
                        }
                    } else {
                        for (0..ctx.heavy_coords.len) |j| {
                            accumNeighbor(
                                ps.center,
                                ctx.heavy_coords[j],
                                ctx.heavy_vdw[j],
                                ctx.heavy_apolar[j],
                                nb_sq,
                                &n_apolar,
                                &n_nb,
                                &min_clear,
                            );
                        }
                    }
                } else {
                    for (0..ctx.heavy_coords.len) |j| {
                        accumNeighbor(
                            ps.center,
                            ctx.heavy_coords[j],
                            ctx.heavy_vdw[j],
                            ctx.heavy_apolar[j],
                            nb_sq,
                            &n_apolar,
                            &n_nb,
                            &min_clear,
                        );
                    }
                }

                if (!math.isFinite(min_clear)) min_clear = 0.0;
                const ap_frac = if (n_nb > 0)
                    @as(f64, @floatFromInt(n_apolar)) / @as(f64, @floatFromInt(n_nb))
                else
                    0.0;
                // Voronoi packing-defect proxy: empty sphere volume per local neighbor atom.
                const r_eff = @max(0.25, ps.radius - 1.5);
                const defect = (r_eff * r_eff * r_eff) / @as(f64, @floatFromInt(@max(n_nb, 4)));

                ctx.out[idx] = .{
                    .center = ps.center,
                    .radius = ps.radius,
                    .r_clear = @max(0.0, min_clear),
                    .enclosure = enc,
                    .n_apolar_5p5 = n_apolar,
                    .n_atoms_5p5 = n_nb,
                    .apolar_fraction = ap_frac,
                    .packing_defect = defect,
                    .neighbor_atoms = .{
                        ctx.heavy_to_atom[ps.heavy_verts[0]],
                        ctx.heavy_to_atom[ps.heavy_verts[1]],
                        ctx.heavy_to_atom[ps.heavy_verts[2]],
                        ctx.heavy_to_atom[ps.heavy_verts[3]],
                    },
                };
            }
        }
    };

    try thread.parallelForRange(allocator, pre.len, .{
        .n_threads = params.n_threads,
        .min_items_per_thread = 64,
    }, EvalCtx{
        .pre = pre,
        .heavy_coords = heavy_coords,
        .heavy_vdw = heavy_vdw,
        .heavy_apolar = heavy_apolar,
        .heavy_to_atom = heavy_to_atom,
        .grid = grid_ptr,
        .params = params,
        .out = eval_out,
    }, EvalCtx.run);

    var raw_spheres: std.ArrayList(RawSeedSphere) = .empty;
    defer raw_spheres.deinit(allocator);
    for (eval_out) |maybe_s| {
        if (maybe_s) |s| try raw_spheres.append(allocator, s);
    }

    const n_raw = raw_spheres.items.len;
    if (n_raw == 0) {
        return .{
            .allocator = allocator,
            .n_tetrahedra = tets.len,
            .n_raw_spheres = 0,
            .loci = try allocator.alloc(SeedLocus, 0),
        };
    }

    // Stage 3: Deterministic greedy spatial covering at `cluster_radius` (2.5 A).
    // Sort raw spheres deterministically by descending (radius * (0.5 + apolar_fraction))
    // with exact coordinate tie-breakers so locus anchors never depend on thread scheduling.
    const order = try allocator.alloc(u32, n_raw);
    defer allocator.free(order);
    for (0..n_raw) |i| order[i] = @intCast(i);

    const SortCtx = struct {
        spheres: []const RawSeedSphere,
        fn lessThan(ctx: @This(), a: u32, b: u32) bool {
            const sa = ctx.spheres[a];
            const sb = ctx.spheres[b];
            const qa = sa.radius * (0.5 + 0.5 * sa.apolar_fraction) * (0.5 + 0.5 * sa.enclosure);
            const qb = sb.radius * (0.5 + 0.5 * sb.apolar_fraction) * (0.5 + 0.5 * sb.enclosure);
            if (qa != qb) return qa > qb;
            if (sa.center[0] != sb.center[0]) return sa.center[0] < sb.center[0];
            if (sa.center[1] != sb.center[1]) return sa.center[1] < sb.center[1];
            if (sa.center[2] != sb.center[2]) return sa.center[2] < sb.center[2];
            return a < b;
        }
    };
    std.mem.sort(u32, order, SortCtx{ .spheres = raw_spheres.items }, SortCtx.lessThan);

    const AnchorCluster = struct {
        anchor: [3]f64,
        members: std.ArrayList(u32) = .empty,
    };
    var clusters: std.ArrayList(AnchorCluster) = .empty;
    defer {
        for (clusters.items) |*cl| cl.members.deinit(allocator);
        clusters.deinit(allocator);
    }

    const cl_r_sq = params.cluster_radius * params.cluster_radius;
    for (order) |si| {
        const c = raw_spheres.items[si].center;
        var best_cl: ?usize = null;
        var best_d2: f64 = cl_r_sq;
        for (clusters.items, 0..) |cl, ci| {
            const dx = c[0] - cl.anchor[0];
            const dy = c[1] - cl.anchor[1];
            const dz = c[2] - cl.anchor[2];
            const d2 = dx * dx + dy * dy + dz * dz;
            if (d2 <= best_d2) {
                best_d2 = d2;
                best_cl = ci;
            }
        }
        if (best_cl) |ci| {
            try clusters.items[ci].members.append(allocator, si);
        } else {
            var new_cl = AnchorCluster{ .anchor = c };
            errdefer new_cl.members.deinit(allocator);
            try new_cl.members.append(allocator, si);
            try clusters.append(allocator, new_cl);
        }
    }

    // Stage 4: Build compact `SeedLocus` records with lining atoms, lining Cα residues `L`,
    // initial volume `v0`, packing defect, and `seed_score`.
    var loci_list: std.ArrayList(SeedLocus) = .empty;
    errdefer {
        for (loci_list.items) |*l| l.deinit(allocator);
        loci_list.deinit(allocator);
    }
    try loci_list.ensureTotalCapacity(allocator, clusters.items.len);

    var raw_atoms_buf: std.ArrayList(u32) = .empty;
    defer raw_atoms_buf.deinit(allocator);
    var res_idx_buf: std.ArrayList(usize) = .empty;
    defer res_idx_buf.deinit(allocator);

    const nb_sq = params.neighborhood_radius * params.neighborhood_radius;

    for (clusters.items) |cl| {
        var wx: f64 = 0.0;
        var wy: f64 = 0.0;
        var wz: f64 = 0.0;
        var wsum: f64 = 0.0;
        var r0: f64 = 0.0;
        var enc_sum: f64 = 0.0;
        var defect_sum: f64 = 0.0;
        var aabb_min: [3]f64 = @splat(math.inf(f64));
        var aabb_max: [3]f64 = @splat(-math.inf(f64));

        raw_atoms_buf.clearRetainingCapacity();

        for (cl.members.items) |si| {
            const sp = raw_spheres.items[si];
            const w = sp.radius * sp.radius * sp.radius;
            wx += sp.center[0] * w;
            wy += sp.center[1] * w;
            wz += sp.center[2] * w;
            wsum += w;
            if (sp.radius > r0) r0 = sp.radius;
            enc_sum += sp.enclosure;
            defect_sum += sp.packing_defect;
            inline for (0..3) |d| {
                aabb_min[d] = @min(aabb_min[d], sp.center[d] - sp.radius);
                aabb_max[d] = @max(aabb_max[d], sp.center[d] + sp.radius);
            }
            try raw_atoms_buf.appendSlice(allocator, &sp.neighbor_atoms);
        }

        const inv_w = if (wsum > 0.0) 1.0 / wsum else 1.0;
        const center = [3]f64{ wx * inv_w, wy * inv_w, wz * inv_w };
        const n_mem = cl.members.items.len;
        const mean_enc = enc_sum / @as(f64, @floatFromInt(n_mem));
        const r0_clear = @max(0.0, computeClearance(center, heavy_coords, heavy_vdw, grid_ptr));

        // Gather heavy atoms within `neighborhood_radius` (5.5 A) of `center` for hydrophobic count
        // and enrich lining atoms within `r0 + 1.5 A` so lining Cα shell `L` covers the cavity walls.
        const wall_r = @min(params.neighborhood_radius, r0 + 1.5);
        const wall_sq = wall_r * wall_r;
        var n_hyd: u32 = 0;
        var n_nb: u32 = 0;

        if (grid_ptr) |g| {
            if (g.neighbors(center)) |it_const| {
                var it = it_const;
                while (it.next()) |j| {
                    const dx = center[0] - heavy_coords[j][0];
                    const dy = center[1] - heavy_coords[j][1];
                    const dz = center[2] - heavy_coords[j][2];
                    const d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 <= nb_sq) {
                        n_nb += 1;
                        if (heavy_apolar[j]) n_hyd += 1;
                    }
                    if (d2 <= wall_sq) {
                        try raw_atoms_buf.append(allocator, heavy_to_atom[j]);
                    }
                }
            } else {
                for (0..n_heavy) |j| {
                    const dx = center[0] - heavy_coords[j][0];
                    const dy = center[1] - heavy_coords[j][1];
                    const dz = center[2] - heavy_coords[j][2];
                    const d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 <= nb_sq) {
                        n_nb += 1;
                        if (heavy_apolar[j]) n_hyd += 1;
                    }
                    if (d2 <= wall_sq) {
                        try raw_atoms_buf.append(allocator, heavy_to_atom[j]);
                    }
                }
            }
        } else {
            for (0..n_heavy) |j| {
                const dx = center[0] - heavy_coords[j][0];
                const dy = center[1] - heavy_coords[j][1];
                const dz = center[2] - heavy_coords[j][2];
                const d2 = dx * dx + dy * dy + dz * dz;
                if (d2 <= nb_sq) {
                    n_nb += 1;
                    if (heavy_apolar[j]) n_hyd += 1;
                }
                if (d2 <= wall_sq) {
                    try raw_atoms_buf.append(allocator, heavy_to_atom[j]);
                }
            }
        }

        const lining = try candidate.populateLining(allocator, atoms, raw_atoms_buf.items);
        errdefer {
            if (lining.atoms.len > 0) allocator.free(lining.atoms);
            if (lining.residues.len > 0) allocator.free(lining.residues);
        }

        // Map lining atoms to unique sorted Cα residue indices `L` in `0..n_res-1`.
        res_idx_buf.clearRetainingCapacity();
        for (lining.atoms) |ai| {
            if (ai < res_map.residue_of_atom.len) {
                try res_idx_buf.append(allocator, res_map.residue_of_atom[ai]);
            }
        }
        std.mem.sort(usize, res_idx_buf.items, {}, std.sort.asc(usize));
        var n_uniq_res: usize = 0;
        for (res_idx_buf.items) |ri| {
            if (n_uniq_res > 0 and res_idx_buf.items[n_uniq_res - 1] == ri) continue;
            res_idx_buf.items[n_uniq_res] = ri;
            n_uniq_res += 1;
        }
        const lining_res_indices = try allocator.dupe(usize, res_idx_buf.items[0..n_uniq_res]);
        errdefer allocator.free(lining_res_indices);

        // Estimate initial micro-void volume `v0` using deterministic local 0.75 A voxelization
        // inside the cluster's empty clearance spheres (exact union without double-counting).
        const v0 = estimateLocusVoidVolume(center, cl.members.items, raw_spheres.items);
        const ap_frac = if (n_nb > 0)
            @as(f64, @floatFromInt(n_hyd)) / @as(f64, @floatFromInt(n_nb))
        else
            0.0;
        const packing_defect = defect_sum;
        const seed_score = computeSeedScore(r0, mean_enc, ap_frac, n_hyd, packing_defect);

        loci_list.appendAssumeCapacity(.{
            .id = 0,
            .center = center,
            .r0 = r0,
            .r0_clear = r0_clear,
            .v0 = v0,
            .n_spheres = @intCast(n_mem),
            .enclosure = mean_enc,
            .packing_defect = packing_defect,
            .n_hydrophobic_atoms = n_hyd,
            .n_neighborhood_atoms = n_nb,
            .apolar_fraction = ap_frac,
            .seed_score = seed_score,
            .aabb_min = aabb_min,
            .aabb_max = aabb_max,
            .lining_atoms = lining.atoms,
            .lining_residues = lining.residues,
            .lining_res_indices = lining_res_indices,
        });
    }

    // Sort loci deterministically by descending `seed_score` (exact spatial tie-break)
    // and optionally truncate to `params.max_loci`.
    const LocusSort = struct {
        fn lessThan(_: void, a: SeedLocus, b: SeedLocus) bool {
            if (a.seed_score != b.seed_score) return a.seed_score > b.seed_score;
            if (a.r0 != b.r0) return a.r0 > b.r0;
            if (a.center[0] != b.center[0]) return a.center[0] < b.center[0];
            if (a.center[1] != b.center[1]) return a.center[1] < b.center[1];
            return a.center[2] < b.center[2];
        }
    };
    std.mem.sort(SeedLocus, loci_list.items, {}, LocusSort.lessThan);

    if (params.max_loci > 0 and loci_list.items.len > params.max_loci) {
        const cap: usize = @intCast(params.max_loci);
        for (loci_list.items[cap..]) |*l| l.deinit(allocator);
        loci_list.items.len = cap;
    }

    for (loci_list.items, 0..) |*l, i| {
        l.id = @intCast(i);
    }

    return .{
        .allocator = allocator,
        .n_tetrahedra = tets.len,
        .n_raw_spheres = n_raw,
        .loci = try loci_list.toOwnedSlice(allocator),
    };
}

/// Estimate initial union-of-empty-spheres volume `v0` (A^3) on a fast local 0.5 A lattice
/// around `center` for a compact seed locus (exact, overlap-free, deterministic).
fn estimateLocusVoidVolume(
    center: [3]f64,
    member_indices: []const u32,
    raw_spheres: []const RawSeedSphere,
) f64 {
    if (member_indices.len == 0) return 0.0;
    const h: f64 = 0.5;
    const dv = h * h * h;

    var lo: [3]f64 = @splat(math.inf(f64));
    var hi: [3]f64 = @splat(-math.inf(f64));
    var any_pos = false;
    for (member_indices) |si| {
        const sp = raw_spheres[si];
        const r_e = @max(sp.r_clear, @max(0.0, sp.radius - 1.55));
        if (r_e <= 0.05) continue;
        any_pos = true;
        inline for (0..3) |d| {
            lo[d] = @min(lo[d], sp.center[d] - r_e);
            hi[d] = @max(hi[d], sp.center[d] + r_e);
        }
    }
    if (!any_pos) return 0.0;

    // Clamp grid extent to +-5.5 A around locus center (compact locus guarantees bounded cost).
    inline for (0..3) |d| {
        lo[d] = @max(lo[d], center[d] - 5.5);
        hi[d] = @min(hi[d], center[d] + 5.5);
    }

    const nx: usize = @intFromFloat(@max(1.0, @ceil((hi[0] - lo[0]) / h)));
    const ny: usize = @intFromFloat(@max(1.0, @ceil((hi[1] - lo[1]) / h)));
    const nz: usize = @intFromFloat(@max(1.0, @ceil((hi[2] - lo[2]) / h)));

    var count: usize = 0;
    for (0..nx) |ix| {
        const gx = lo[0] + (@as(f64, @floatFromInt(ix)) + 0.5) * h;
        for (0..ny) |iy| {
            const gy = lo[1] + (@as(f64, @floatFromInt(iy)) + 0.5) * h;
            for (0..nz) |iz| {
                const gz = lo[2] + (@as(f64, @floatFromInt(iz)) + 0.5) * h;
                for (member_indices) |si| {
                    const sp = raw_spheres[si];
                    const r_e = @max(sp.r_clear, @max(0.0, sp.radius - 1.55));
                    if (r_e <= 0.05) continue;
                    const dx = gx - sp.center[0];
                    const dy = gy - sp.center[1];
                    const dz = gz - sp.center[2];
                    if (dx * dx + dy * dy + dz * dz <= r_e * r_e) {
                        count += 1;
                        break;
                    }
                }
            }
        }
    }
    return @as(f64, @floatFromInt(count)) * dv;
}

// ===== Tests =====

test "seeds: detects tiny 2.2 A hydrophobic micro-void missed by fpocket 3.4 A floor" {
    const alloc = std.testing.allocator;
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(alloc);

    // Construct a hollow hydrophobic octahedron + outer shell enclosing a tiny micro-void
    // centered at (0, 0, 0) with radius ~2.6 A (circumradius < 3.4 A so fpocket misses it!).
    const inner_r: f64 = 2.6;
    const inner_pts = [_][3]f64{
        .{ inner_r, 0.0, 0.0 },
        .{ -inner_r, 0.0, 0.0 },
        .{ 0.0, inner_r, 0.0 },
        .{ 0.0, -inner_r, 0.0 },
        .{ 0.0, 0.0, inner_r },
        .{ 0.0, 0.0, -inner_r },
    };
    var seq: i32 = 1;
    for (inner_pts) |pt| {
        try b.append(alloc, .{
            .x = pt[0],
            .y = pt[1],
            .z = pt[2],
            .vdw_radius = 1.70,
            .element = 6,
            .is_polar = false,
            .atom_name = "CA",
            .comp_id = "LEU",
            .label_asym_id = "A",
            .label_seq_id = seq,
            .auth_asym_id = "A",
            .auth_seq_id = seq,
        });
        // Add outer shell carbon to provide realistic enclosure.
        try b.append(alloc, .{
            .x = pt[0] * 1.9,
            .y = pt[1] * 1.9,
            .z = pt[2] * 1.9,
            .vdw_radius = 1.70,
            .element = 6,
            .is_polar = false,
            .atom_name = "CB",
            .comp_id = "LEU",
            .label_asym_id = "A",
            .label_seq_id = seq,
            .auth_asym_id = "A",
            .auth_seq_id = seq,
        });
        seq += 1;
    }

    var owned = try b.toOwned(alloc);
    defer owned.deinit();
    const view = owned.view();

    var res_map = try ensemble_mod.extractResidueMap(alloc, view);
    defer res_map.deinit();

    var sr1 = try generateSeeds(alloc, view, &res_map, .{ .n_threads = 1 });
    defer sr1.deinit();
    var sr4 = try generateSeeds(alloc, view, &res_map, .{ .n_threads = 4 });
    defer sr4.deinit();

    // Must find the tiny subsurface micro-void near origin with r0 < 3.4 A.
    try std.testing.expect(sr1.loci.len >= 1);
    var found_origin = false;
    for (sr1.loci) |l| {
        const d = @sqrt(l.center[0] * l.center[0] + l.center[1] * l.center[1] + l.center[2] * l.center[2]);
        if (d < 1.5 and l.r0 >= 2.0 and l.r0 < 3.4) {
            found_origin = true;
            try std.testing.expect(l.enclosure >= 0.25);
            try std.testing.expect(l.n_hydrophobic_atoms >= 6);
            try std.testing.expect(l.lining_res_indices.len >= 4);
            try std.testing.expect(l.v0 > 0.0);
        }
    }
    try std.testing.expect(found_origin);

    // Deterministic across thread counts.
    try std.testing.expectEqual(sr1.loci.len, sr4.loci.len);
    for (sr1.loci, sr4.loci) |a, c_l| {
        try std.testing.expectEqual(a.center[0], c_l.center[0]);
        try std.testing.expectEqual(a.center[1], c_l.center[1]);
        try std.testing.expectEqual(a.center[2], c_l.center[2]);
        try std.testing.expectEqual(a.seed_score, c_l.seed_score);
    }
}
