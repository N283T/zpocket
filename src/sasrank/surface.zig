//! Fast Deterministic Solvent-Accessible Surface (SAS) Point Generator for `zpocket sasrank`.
//!
//! For every heavy receptor atom `i` (`element != 1`), samples `points_per_atom`
//! Fibonacci-sphere points on radius `r_i = r_vdw_i + probe_radius` (default `1.4 A`,
//! `points_per_atom = 24`), and prunes points buried inside any other heavy atom's
//! SAS sphere (`||p - x_j||^2 < (r_vdw_j + probe_radius)^2 - eps`) using
//! `zbiokit_commons.spatial.AutoGrid` in parallel (`parallelForRange`).
//!
//! Determinism guarantee:
//!   Two-pass parallel generation (Pass 1 computes per-atom exposed bitmasks/counts
//!   in parallel with disjoint writes; serial prefix sum assigns exact canonical output
//!   offsets; Pass 2 materializes `SasPoint` records in canonical `(heavy_atom, sphere_pt)`
//!   order). Output arrays are bit-identical across `--threads 1` vs `--threads N`.

const std = @import("std");
const math = std.math;
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const thread = commons.thread;
const sv = @import("../model/structure_view.zig");
const electroneg = @import("../chem/electroneg.zig");
const ensemble_mod = @import("../dyn/ensemble.zig");

pub const Error = error{
    InvalidParams,
} || Allocator.Error;

/// Parameters controlling SAS point sampling.
pub const SurfaceParams = struct {
    /// Solvent probe radius in Angstroms (default: 1.4 A).
    probe_radius: f64 = 1.4,
    /// Fibonacci-sphere sample points per heavy atom (default: 24, yielding ~2,500-4,000
    /// exposed SAS points on a typical 300-aa protein).
    points_per_atom: u32 = 24,
    /// Worker thread count (1 = sequential).
    n_threads: u32 = 1,

    pub fn validate(self: SurfaceParams) Error!void {
        if (!math.isFinite(self.probe_radius) or self.probe_radius < 0.0) return error.InvalidParams;
        if (self.points_per_atom == 0 or self.points_per_atom > 4096) return error.InvalidParams;
        if (self.n_threads == 0) return error.InvalidParams;
    }
};

/// Single exposed Solvent-Accessible Surface point.
pub const SasPoint = struct {
    x: f64,
    y: f64,
    z: f64,
    nx: f64,
    ny: f64,
    nz: f64,
    /// Heavy atom index into the input `StructureView` (`0..atoms.atomCount()-1`).
    owner_atom: u32,
    /// Residue index into `ResidueMap` (`0..res_map.residueCount()-1`).
    owner_res: u32,

    pub inline fn pos(self: SasPoint) [3]f64 {
        return .{ self.x, self.y, self.z };
    }
};

/// Owned SAS surface point cloud and pre-extracted heavy-atom arrays for downstream feature queries.
pub const SasSurface = struct {
    allocator: Allocator,
    points: []SasPoint,
    /// Heavy-atom coordinates (`element != 1`), indexed `0..n_heavy-1`.
    heavy_coords: [][3]f64,
    /// Heavy-atom vdW radii in Angstroms, indexed `0..n_heavy-1`.
    heavy_vdw: []f64,
    /// Mapping `heavy_idx -> atoms index` in `StructureView`.
    heavy_to_atom: []u32,
    /// Mapping `heavy_idx -> residue index` in `ResidueMap`.
    heavy_res: []u32,

    pub fn deinit(self: *SasSurface) void {
        if (self.points.len > 0) self.allocator.free(self.points);
        if (self.heavy_coords.len > 0) self.allocator.free(self.heavy_coords);
        if (self.heavy_vdw.len > 0) self.allocator.free(self.heavy_vdw);
        if (self.heavy_to_atom.len > 0) self.allocator.free(self.heavy_to_atom);
        if (self.heavy_res.len > 0) self.allocator.free(self.heavy_res);
        self.* = undefined;
    }
};

/// Generate `n` deterministic unit vectors uniformly distributed on S^2 via a golden-angle Fibonacci spiral.
pub fn fibonacciSphereUnit(allocator: Allocator, n: usize) Allocator.Error![][3]f64 {
    const dirs = try allocator.alloc([3]f64, n);
    const golden_angle: f64 = math.pi * (3.0 - @sqrt(5.0));
    const nf: f64 = @floatFromInt(n);
    for (0..n) |k| {
        const kf: f64 = @floatFromInt(k);
        const z = 1.0 - (2.0 * kf + 1.0) / nf;
        const r = @sqrt(@max(0.0, 1.0 - z * z));
        const theta = kf * golden_angle;
        dirs[k] = .{ r * @cos(theta), r * @sin(theta), z };
    }
    return dirs;
}

const NeighborSphere = struct {
    x: f64,
    y: f64,
    z: f64,
    r_sq: f64,
};

const burial_eps: f64 = 1e-9;

/// Check whether candidate SAS point `p` (belonging to heavy atom `self_hi`) is buried
/// inside any other heavy atom's SAS sphere.
inline fn isPointBuried(
    p: [3]f64,
    self_hi: usize,
    local_nbs: []const NeighborSphere,
    overflow: bool,
    heavy_coords: []const [3]f64,
    sas_radii: []const f64,
    grid: ?*const spatial.AutoGrid,
    self_coord: [3]f64,
) bool {
    if (!overflow) {
        for (local_nbs) |nb| {
            const dx = p[0] - nb.x;
            const dy = p[1] - nb.y;
            const dz = p[2] - nb.z;
            if (dx * dx + dy * dy + dz * dz < nb.r_sq) return true;
        }
        return false;
    }

    // Rare overflow fallback (>256 overlapping heavy neighbors around a single atom).
    if (grid) |g| {
        if (g.neighbors(self_coord)) |it_const| {
            var it = it_const;
            while (it.next()) |j| {
                if (j == self_hi) continue;
                const dx = p[0] - heavy_coords[j][0];
                const dy = p[1] - heavy_coords[j][1];
                const dz = p[2] - heavy_coords[j][2];
                const rj = sas_radii[j];
                if (dx * dx + dy * dy + dz * dz < rj * rj - burial_eps) return true;
            }
            return false;
        }
    }

    for (heavy_coords, sas_radii, 0..) |c, rj, j| {
        if (j == self_hi) continue;
        const dx = p[0] - c[0];
        const dy = p[1] - c[1];
        const dz = p[2] - c[2];
        if (dx * dx + dy * dy + dz * dz < rj * rj - burial_eps) return true;
    }
    return false;
}

/// Collect overlapping SAS-sphere neighbors for heavy atom `hi` into stack storage.
fn collectOverlappingNeighbors(
    hi: usize,
    heavy_coords: []const [3]f64,
    sas_radii: []const f64,
    grid: ?*const spatial.AutoGrid,
    buf: *[256]NeighborSphere,
) struct { len: usize, overflow: bool } {
    const ci = heavy_coords[hi];
    const ri = sas_radii[hi];
    var count: usize = 0;
    var overflow = false;

    const consider = struct {
        inline fn add(
            j: usize,
            self_i: usize,
            c_i: [3]f64,
            r_i: f64,
            coords: []const [3]f64,
            radii: []const f64,
            out_buf: *[256]NeighborSphere,
            cnt: *usize,
            ovf: *bool,
        ) void {
            if (j == self_i) return;
            const cj = coords[j];
            const rj = radii[j];
            const sum_r = r_i + rj;
            const dx = cj[0] - c_i[0];
            const dy = cj[1] - c_i[1];
            const dz = cj[2] - c_i[2];
            if (dx * dx + dy * dy + dz * dz >= sum_r * sum_r) return;
            if (cnt.* < out_buf.len) {
                out_buf[cnt.*] = .{
                    .x = cj[0],
                    .y = cj[1],
                    .z = cj[2],
                    .r_sq = rj * rj - burial_eps,
                };
                cnt.* += 1;
            } else {
                ovf.* = true;
            }
        }
    }.add;

    if (grid) |g| {
        if (g.neighbors(ci)) |it_const| {
            var it = it_const;
            while (it.next()) |j| {
                consider(j, hi, ci, ri, heavy_coords, sas_radii, buf, &count, &overflow);
            }
            return .{ .len = count, .overflow = overflow };
        }
    }

    for (0..heavy_coords.len) |j| {
        consider(j, hi, ci, ri, heavy_coords, sas_radii, buf, &count, &overflow);
    }
    return .{ .len = count, .overflow = overflow };
}

/// Generate deterministic exposed SAS points over all heavy atoms in `atoms`.
/// Results are bit-identical across `--threads 1` and `--threads N`.
pub fn generateSurface(
    allocator: Allocator,
    atoms: sv.StructureView,
    res_map: *const ensemble_mod.ResidueMap,
    params: SurfaceParams,
) Error!SasSurface {
    atoms.validate();
    try params.validate();

    const n_all = atoms.atomCount();
    var hc_list: std.ArrayList([3]f64) = .empty;
    errdefer hc_list.deinit(allocator);
    var hv_list: std.ArrayList(f64) = .empty;
    errdefer hv_list.deinit(allocator);
    var h2a_list: std.ArrayList(u32) = .empty;
    errdefer h2a_list.deinit(allocator);
    var hr_list: std.ArrayList(u32) = .empty;
    errdefer hr_list.deinit(allocator);

    try hc_list.ensureTotalCapacity(allocator, n_all);
    try hv_list.ensureTotalCapacity(allocator, n_all);
    try h2a_list.ensureTotalCapacity(allocator, n_all);
    try hr_list.ensureTotalCapacity(allocator, n_all);

    var max_sas_r: f64 = 0.0;
    for (0..n_all) |ai| {
        if (atoms.element[ai] == 1) continue;
        const vdw = if (atoms.vdw_radius[ai] > 0.1) atoms.vdw_radius[ai] else electroneg.vdwRadius(atoms.element[ai]);
        const sas_r = vdw + params.probe_radius;
        if (sas_r > max_sas_r) max_sas_r = sas_r;
        hc_list.appendAssumeCapacity(.{ atoms.x[ai], atoms.y[ai], atoms.z[ai] });
        hv_list.appendAssumeCapacity(vdw);
        h2a_list.appendAssumeCapacity(@intCast(ai));
        const res_idx: u32 = if (ai < res_map.residue_of_atom.len) @intCast(res_map.residue_of_atom[ai]) else 0;
        hr_list.appendAssumeCapacity(res_idx);
    }

    const heavy_coords = try hc_list.toOwnedSlice(allocator);
    errdefer allocator.free(heavy_coords);
    const heavy_vdw = try hv_list.toOwnedSlice(allocator);
    errdefer allocator.free(heavy_vdw);
    const heavy_to_atom = try h2a_list.toOwnedSlice(allocator);
    errdefer allocator.free(heavy_to_atom);
    const heavy_res = try hr_list.toOwnedSlice(allocator);
    errdefer allocator.free(heavy_res);

    const n_heavy = heavy_coords.len;
    if (n_heavy == 0) {
        return .{
            .allocator = allocator,
            .points = try allocator.alloc(SasPoint, 0),
            .heavy_coords = heavy_coords,
            .heavy_vdw = heavy_vdw,
            .heavy_to_atom = heavy_to_atom,
            .heavy_res = heavy_res,
        };
    }

    const sas_radii = try allocator.alloc(f64, n_heavy);
    defer allocator.free(sas_radii);
    for (heavy_vdw, sas_radii) |vdw, *sr| {
        sr.* = vdw + params.probe_radius;
    }

    const unit_dirs = try fibonacciSphereUnit(allocator, params.points_per_atom);
    defer allocator.free(unit_dirs);

    // Two atoms overlap in SAS space iff ||x_i - x_j|| < r_i + r_j <= 2 * max_sas_r.
    const grid_reach = @max(2.0 * max_sas_r + 1e-4, 1.0);
    var grid_opt = try spatial.AutoGrid.init(allocator, heavy_coords, grid_reach);
    defer if (grid_opt) |*g| g.deinit(allocator);
    const grid_ptr: ?*const spatial.AutoGrid = if (grid_opt) |*g| g else null;

    if (params.points_per_atom <= 64) {
        // Fast path: 1 u64 bitmask per heavy atom, zero dynamic allocation in workers.
        const masks = try allocator.alloc(u64, n_heavy);
        defer allocator.free(masks);
        @memset(masks, 0);

        const MaskCtx = struct {
            heavy_coords: []const [3]f64,
            sas_radii: []const f64,
            unit_dirs: []const [3]f64,
            grid: ?*const spatial.AutoGrid,
            masks: []u64,

            fn run(ctx: @This(), start: usize, end: usize) void {
                var nb_buf: [256]NeighborSphere = undefined;
                for (start..end) |hi| {
                    const ci = ctx.heavy_coords[hi];
                    const ri = ctx.sas_radii[hi];
                    const nbs = collectOverlappingNeighbors(hi, ctx.heavy_coords, ctx.sas_radii, ctx.grid, &nb_buf);
                    const local = nb_buf[0..nbs.len];
                    var mask: u64 = 0;
                    for (ctx.unit_dirs, 0..) |dir, k| {
                        const p = [3]f64{
                            ci[0] + ri * dir[0],
                            ci[1] + ri * dir[1],
                            ci[2] + ri * dir[2],
                        };
                        if (!isPointBuried(p, hi, local, nbs.overflow, ctx.heavy_coords, ctx.sas_radii, ctx.grid, ci)) {
                            mask |= (@as(u64, 1) << @intCast(k));
                        }
                    }
                    ctx.masks[hi] = mask;
                }
            }
        };

        try thread.parallelForRange(allocator, n_heavy, .{
            .n_threads = params.n_threads,
            .min_items_per_thread = 16,
        }, MaskCtx{
            .heavy_coords = heavy_coords,
            .sas_radii = sas_radii,
            .unit_dirs = unit_dirs,
            .grid = grid_ptr,
            .masks = masks,
        }, MaskCtx.run);

        // Prefix sum for exact deterministic output array.
        var total_exposed: usize = 0;
        for (masks) |m| total_exposed += @popCount(m);

        const points = try allocator.alloc(SasPoint, total_exposed);
        errdefer allocator.free(points);

        var out_idx: usize = 0;
        for (0..n_heavy) |hi| {
            var m = masks[hi];
            if (m == 0) continue;
            const ci = heavy_coords[hi];
            const ri = sas_radii[hi];
            const oa = heavy_to_atom[hi];
            const or_idx = heavy_res[hi];
            while (m != 0) {
                const bit: u6 = @intCast(@ctz(m));
                m &= m - 1;
                const dir = unit_dirs[bit];
                points[out_idx] = .{
                    .x = ci[0] + ri * dir[0],
                    .y = ci[1] + ri * dir[1],
                    .z = ci[2] + ri * dir[2],
                    .nx = dir[0],
                    .ny = dir[1],
                    .nz = dir[2],
                    .owner_atom = oa,
                    .owner_res = or_idx,
                };
                out_idx += 1;
            }
        }
        std.debug.assert(out_idx == total_exposed);

        return .{
            .allocator = allocator,
            .points = points,
            .heavy_coords = heavy_coords,
            .heavy_vdw = heavy_vdw,
            .heavy_to_atom = heavy_to_atom,
            .heavy_res = heavy_res,
        };
    }

    // General path for points_per_atom > 64: two-pass count -> prefix sum -> fill.
    const counts = try allocator.alloc(u32, n_heavy);
    defer allocator.free(counts);
    @memset(counts, 0);

    const CountCtx = struct {
        heavy_coords: []const [3]f64,
        sas_radii: []const f64,
        unit_dirs: []const [3]f64,
        grid: ?*const spatial.AutoGrid,
        counts: []u32,

        fn run(ctx: @This(), start: usize, end: usize) void {
            var nb_buf: [256]NeighborSphere = undefined;
            for (start..end) |hi| {
                const ci = ctx.heavy_coords[hi];
                const ri = ctx.sas_radii[hi];
                const nbs = collectOverlappingNeighbors(hi, ctx.heavy_coords, ctx.sas_radii, ctx.grid, &nb_buf);
                const local = nb_buf[0..nbs.len];
                var cnt: u32 = 0;
                for (ctx.unit_dirs) |dir| {
                    const p = [3]f64{
                        ci[0] + ri * dir[0],
                        ci[1] + ri * dir[1],
                        ci[2] + ri * dir[2],
                    };
                    if (!isPointBuried(p, hi, local, nbs.overflow, ctx.heavy_coords, ctx.sas_radii, ctx.grid, ci)) {
                        cnt += 1;
                    }
                }
                ctx.counts[hi] = cnt;
            }
        }
    };

    try thread.parallelForRange(allocator, n_heavy, .{
        .n_threads = params.n_threads,
        .min_items_per_thread = 16,
    }, CountCtx{
        .heavy_coords = heavy_coords,
        .sas_radii = sas_radii,
        .unit_dirs = unit_dirs,
        .grid = grid_ptr,
        .counts = counts,
    }, CountCtx.run);

    const offsets = try allocator.alloc(usize, n_heavy);
    defer allocator.free(offsets);
    var total_exposed: usize = 0;
    for (counts, offsets) |c, *off| {
        off.* = total_exposed;
        total_exposed += c;
    }

    const points = try allocator.alloc(SasPoint, total_exposed);
    errdefer allocator.free(points);

    const FillCtx = struct {
        heavy_coords: []const [3]f64,
        sas_radii: []const f64,
        heavy_to_atom: []const u32,
        heavy_res: []const u32,
        unit_dirs: []const [3]f64,
        grid: ?*const spatial.AutoGrid,
        counts: []const u32,
        offsets: []const usize,
        points: []SasPoint,

        fn run(ctx: @This(), start: usize, end: usize) void {
            var nb_buf: [256]NeighborSphere = undefined;
            for (start..end) |hi| {
                if (ctx.counts[hi] == 0) continue;
                const ci = ctx.heavy_coords[hi];
                const ri = ctx.sas_radii[hi];
                const nbs = collectOverlappingNeighbors(hi, ctx.heavy_coords, ctx.sas_radii, ctx.grid, &nb_buf);
                const local = nb_buf[0..nbs.len];
                var dst = ctx.offsets[hi];
                for (ctx.unit_dirs) |dir| {
                    const p = [3]f64{
                        ci[0] + ri * dir[0],
                        ci[1] + ri * dir[1],
                        ci[2] + ri * dir[2],
                    };
                    if (!isPointBuried(p, hi, local, nbs.overflow, ctx.heavy_coords, ctx.sas_radii, ctx.grid, ci)) {
                        ctx.points[dst] = .{
                            .x = p[0],
                            .y = p[1],
                            .z = p[2],
                            .nx = dir[0],
                            .ny = dir[1],
                            .nz = dir[2],
                            .owner_atom = ctx.heavy_to_atom[hi],
                            .owner_res = ctx.heavy_res[hi],
                        };
                        dst += 1;
                    }
                }
            }
        }
    };

    try thread.parallelForRange(allocator, n_heavy, .{
        .n_threads = params.n_threads,
        .min_items_per_thread = 16,
    }, FillCtx{
        .heavy_coords = heavy_coords,
        .sas_radii = sas_radii,
        .heavy_to_atom = heavy_to_atom,
        .heavy_res = heavy_res,
        .unit_dirs = unit_dirs,
        .grid = grid_ptr,
        .counts = counts,
        .offsets = offsets,
        .points = points,
    }, FillCtx.run);

    return .{
        .allocator = allocator,
        .points = points,
        .heavy_coords = heavy_coords,
        .heavy_vdw = heavy_vdw,
        .heavy_to_atom = heavy_to_atom,
        .heavy_res = heavy_res,
    };
}

// ===== Tests =====

const loader = @import("../io/loader.zig");

test "surface: single sphere emits all N Fibonacci points on exact SAS radius" {
    const alloc = std.testing.allocator;
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(alloc);
    try b.append(alloc, .{
        .x = 1.5,
        .y = -2.0,
        .z = 3.0,
        .vdw_radius = 1.70,
        .element = 6,
        .is_polar = false,
        .atom_name = "CA",
        .comp_id = "ALA",
        .label_asym_id = "A",
        .label_seq_id = 1,
        .auth_asym_id = "A",
        .auth_seq_id = 1,
    });
    var owned = try b.toOwned(alloc);
    defer owned.deinit();

    var rmap = try ensemble_mod.extractResidueMap(alloc, owned.view());
    defer rmap.deinit();

    var surf = try generateSurface(alloc, owned.view(), &rmap, .{
        .probe_radius = 1.4,
        .points_per_atom = 24,
        .n_threads = 1,
    });
    defer surf.deinit();

    try std.testing.expectEqual(@as(usize, 24), surf.points.len);
    const expected_r: f64 = 1.70 + 1.4;
    for (surf.points) |pt| {
        const dx = pt.x - 1.5;
        const dy = pt.y - (-2.0);
        const dz = pt.z - 3.0;
        const dist = @sqrt(dx * dx + dy * dy + dz * dz);
        try std.testing.expectApproxEqAbs(expected_r, dist, 1e-12);
        const nlen = @sqrt(pt.nx * pt.nx + pt.ny * pt.ny + pt.nz * pt.nz);
        try std.testing.expectApproxEqAbs(@as(f64, 1.0), nlen, 1e-12);
        try std.testing.expectEqual(@as(u32, 0), pt.owner_atom);
        try std.testing.expectEqual(@as(u32, 0), pt.owner_res);
    }
}

test "surface: two overlapping spheres prune all buried intersection points" {
    const alloc = std.testing.allocator;
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(alloc);
    // Two carbons separated by 2.0 A; each SAS radius = 3.1 A so spheres overlap heavily.
    try b.append(alloc, .{
        .x = 0.0,
        .y = 0.0,
        .z = 0.0,
        .vdw_radius = 1.70,
        .element = 6,
        .is_polar = false,
        .atom_name = "CA",
        .comp_id = "ALA",
        .label_asym_id = "A",
        .label_seq_id = 1,
        .auth_asym_id = "A",
        .auth_seq_id = 1,
    });
    try b.append(alloc, .{
        .x = 2.0,
        .y = 0.0,
        .z = 0.0,
        .vdw_radius = 1.70,
        .element = 6,
        .is_polar = false,
        .atom_name = "CA",
        .comp_id = "ALA",
        .label_asym_id = "A",
        .label_seq_id = 2,
        .auth_asym_id = "A",
        .auth_seq_id = 2,
    });
    var owned = try b.toOwned(alloc);
    defer owned.deinit();

    var rmap = try ensemble_mod.extractResidueMap(alloc, owned.view());
    defer rmap.deinit();

    var surf = try generateSurface(alloc, owned.view(), &rmap, .{
        .probe_radius = 1.4,
        .points_per_atom = 42,
        .n_threads = 1,
    });
    defer surf.deinit();

    // Must prune a significant fraction of the 84 total points, and NO surviving point may lie inside the other sphere.
    try std.testing.expect(surf.points.len > 20 and surf.points.len < 84);
    const r_sas = 1.70 + 1.4;
    for (surf.points) |pt| {
        const other_x: f64 = if (pt.owner_atom == 0) 2.0 else 0.0;
        const dx = pt.x - other_x;
        const dy = pt.y;
        const dz = pt.z;
        const d = @sqrt(dx * dx + dy * dy + dz * dz);
        try std.testing.expect(d >= r_sas - 1e-6);
    }
}

test "surface: bit-identical SAS points across threads 1 vs 8 on small.pdb" {
    const alloc = std.testing.allocator;
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    var rmap = try ensemble_mod.extractResidueMap(alloc, loaded.detectionView());
    defer rmap.deinit();

    var s1 = try generateSurface(alloc, loaded.detectionView(), &rmap, .{ .n_threads = 1 });
    defer s1.deinit();
    var s8 = try generateSurface(alloc, loaded.detectionView(), &rmap, .{ .n_threads = 8 });
    defer s8.deinit();

    try std.testing.expect(s1.points.len > 100);
    try std.testing.expectEqualSlices(SasPoint, s1.points, s8.points);

    // Also test general >64 points_per_atom path determinism.
    var g1 = try generateSurface(alloc, loaded.detectionView(), &rmap, .{ .points_per_atom = 80, .n_threads = 1 });
    defer g1.deinit();
    var g8 = try generateSurface(alloc, loaded.detectionView(), &rmap, .{ .points_per_atom = 80, .n_threads = 8 });
    defer g8.deinit();
    try std.testing.expectEqualSlices(SasPoint, g1.points, g8.points);
}
