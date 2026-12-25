//! Shared 3D regular voxel grid, exact linear-time 3D Euclidean Distance
//! Transform (squared EDT), morphological closing, connected component labeling,
//! and unified `PocketCandidate` extraction.
//!
//! Reusable across LIGSITE, PocketPicker, GHECOM, KVFinder, and TopoField.
//!
//! Algorithm details:
//! - Exact squared EDT uses the separable 3-pass Felzenszwalb-Huttenlocher /
//!   Meijster lower-envelope parabola algorithm in exact `i64` arithmetic
//!   (`O(N_grid)` independent of probe radius, 0 integer mismatch vs brute force).
//! - Parallelized deterministically across disjoint slices via
//!   `zbiokit_commons.thread.parallelForRange`.
//! - Connected component labeling (6- and 26-connected) scans in deterministic
//!   ascending flat-index order so component IDs and voxel coordinate arrays
//!   are canonical and bit-identical across runs and thread counts.

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const thread = commons.thread;
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");

/// Sentinel squared voxel distance representing +infinity (no feature voxels).
/// Strictly larger than `3 * max_grid_dim^2` (~8.05e8 < 1.07e9).
pub const edt_inf: u32 = 0x3FFF_FFFF;

/// Maximum allowed dimension along any single axis (guarantees `3 * dim^2 < edt_inf`).
pub const max_grid_dim: u32 = 16_384;

/// Maximum total voxel count to guard against pathological/unbounded coordinates.
pub const max_total_voxels: usize = 250_000_000;

/// Default fallback VdW radius when an input atom has `vdw_radius <= 0`.
pub const default_vdw_radius: f64 = 1.7;

/// Grid connectivity for connected-component labeling.
pub const Connectivity = enum {
    conn6,
    conn26,
};

pub const GridError = error{
    NonFiniteInput,
    InputOutOfRange,
    OutOfMemory,
};

/// World-aligned 3D regular cubic voxel grid.
/// Voxel `(ix, iy, iz)` has world-space center `origin + (ix, iy, iz) * spacing`
/// and flat index `(ix * ny + iy) * nz + iz`.
pub const VoxelGrid = struct {
    origin: [3]f64,
    spacing: f64,
    nx: u32,
    ny: u32,
    nz: u32,

    /// Construct a world-aligned grid covering all atoms in `atoms` (including
    /// their VdW radii) padded by `padding` Angstroms on every side.
    pub fn initFromAtoms(atoms: sv.StructureView, spacing: f64, padding: f64) GridError!VoxelGrid {
        if (!std.math.isFinite(spacing) or spacing <= 0.0) return error.InputOutOfRange;
        if (!std.math.isFinite(padding) or padding < 0.0) return error.InputOutOfRange;
        const n = atoms.atomCount();
        if (n == 0) {
            return .{ .origin = .{ 0, 0, 0 }, .spacing = spacing, .nx = 0, .ny = 0, .nz = 0 };
        }

        var lo = [3]f64{ std.math.inf(f64), std.math.inf(f64), std.math.inf(f64) };
        var hi = [3]f64{ -std.math.inf(f64), -std.math.inf(f64), -std.math.inf(f64) };

        for (0..n) |i| {
            const px = atoms.x[i];
            const py = atoms.y[i];
            const pz = atoms.z[i];
            const r_raw = atoms.vdw_radius[i];
            if (!std.math.isFinite(px) or !std.math.isFinite(py) or !std.math.isFinite(pz) or !std.math.isFinite(r_raw)) {
                return error.NonFiniteInput;
            }
            const r = if (r_raw > 0.0) r_raw else default_vdw_radius;
            lo[0] = @min(lo[0], px - r);
            lo[1] = @min(lo[1], py - r);
            lo[2] = @min(lo[2], pz - r);
            hi[0] = @max(hi[0], px + r);
            hi[1] = @max(hi[1], py + r);
            hi[2] = @max(hi[2], pz + r);
        }

        var origin: [3]f64 = undefined;
        var dims: [3]u32 = undefined;
        inline for (0..3) |d| {
            const min_c = lo[d] - padding;
            const max_c = hi[d] + padding;
            // Snap origin to world-aligned multiple of spacing.
            origin[d] = @floor(min_c / spacing) * spacing;
            const span = (max_c - origin[d]) / spacing;
            if (!std.math.isFinite(span) or span < 0.0) return error.InputOutOfRange;
            const count_f = @ceil(span) + 1.0;
            if (count_f > @as(f64, @floatFromInt(max_grid_dim))) return error.InputOutOfRange;
            dims[d] = @intFromFloat(count_f);
        }

        const total = @as(usize, dims[0]) * @as(usize, dims[1]) * @as(usize, dims[2]);
        if (total > max_total_voxels) return error.InputOutOfRange;

        return .{
            .origin = origin,
            .spacing = spacing,
            .nx = dims[0],
            .ny = dims[1],
            .nz = dims[2],
        };
    }

    pub inline fn totalVoxels(self: VoxelGrid) usize {
        return @as(usize, self.nx) * @as(usize, self.ny) * @as(usize, self.nz);
    }

    pub inline fn voxelVolume(self: VoxelGrid) f64 {
        return self.spacing * self.spacing * self.spacing;
    }

    pub inline fn flatIndex(self: VoxelGrid, ix: u32, iy: u32, iz: u32) usize {
        return (@as(usize, ix) * @as(usize, self.ny) + @as(usize, iy)) * @as(usize, self.nz) + @as(usize, iz);
    }

    pub inline fn coordsFromIndex(self: VoxelGrid, idx: usize) [3]u32 {
        const nyz = @as(usize, self.ny) * @as(usize, self.nz);
        const ix: u32 = @intCast(idx / nyz);
        const rem = idx % nyz;
        const iy: u32 = @intCast(rem / @as(usize, self.nz));
        const iz: u32 = @intCast(rem % @as(usize, self.nz));
        return .{ ix, iy, iz };
    }

    pub inline fn voxelCenter(self: VoxelGrid, ix: u32, iy: u32, iz: u32) [3]f64 {
        return .{
            self.origin[0] + @as(f64, @floatFromInt(ix)) * self.spacing,
            self.origin[1] + @as(f64, @floatFromInt(iy)) * self.spacing,
            self.origin[2] + @as(f64, @floatFromInt(iz)) * self.spacing,
        };
    }

    pub inline fn voxelCenterFromIndex(self: VoxelGrid, idx: usize) [3]f64 {
        const c = self.coordsFromIndex(idx);
        return self.voxelCenter(c[0], c[1], c[2]);
    }

    pub inline fn inBounds(self: VoxelGrid, ix: i64, iy: i64, iz: i64) bool {
        return ix >= 0 and iy >= 0 and iz >= 0 and
            ix < @as(i64, self.nx) and iy < @as(i64, self.ny) and iz < @as(i64, self.nz);
    }
};

/// Run a parallel range loop deterministically; falls back to sequential execution
/// if `n_threads <= 1` or OS thread spawning is unavailable (propagates `OutOfMemory`).
pub fn runParallel(
    allocator: Allocator,
    count: usize,
    n_threads: u32,
    ctx: anytype,
    comptime func: fn (@TypeOf(ctx), usize, usize) void,
) Allocator.Error!void {
    if (count == 0) return;
    if (n_threads <= 1 or count == 1) {
        func(ctx, 0, count);
        return;
    }
    const threads: usize = @min(@as(usize, n_threads), count);
    try thread.parallelForRange(
        allocator,
        count,
        .{ .n_threads = threads, .chunk_size = 1 },
        ctx,
        func,
    );
}

/// Rasterize protein atoms into a binary occupancy mask (`1` = inside any atom
/// sphere of radius `vdw_radius[i] + extra_radius`, `0` = solvent).
/// Uses tight per-atom bounding-box stamping in `O(N_atoms * (2R/h)^3)`.
pub fn rasterizeAtoms(
    allocator: Allocator,
    grid: VoxelGrid,
    atoms: sv.StructureView,
    extra_radius: f64,
) Allocator.Error![]u8 {
    const total = grid.totalVoxels();
    const mask = try allocator.alloc(u8, total);
    errdefer allocator.free(mask);
    @memset(mask, 0);

    if (total == 0 or atoms.atomCount() == 0) return mask;

    const inv_h = 1.0 / grid.spacing;
    const nx_i: i64 = @intCast(grid.nx);
    const ny_i: i64 = @intCast(grid.ny);
    const nz_i: i64 = @intCast(grid.nz);

    for (0..atoms.atomCount()) |i| {
        const ax = atoms.x[i];
        const ay = atoms.y[i];
        const az = atoms.z[i];
        const base_r = if (atoms.vdw_radius[i] > 0.0) atoms.vdw_radius[i] else default_vdw_radius;
        const r = base_r + extra_radius;
        if (r <= 0.0) continue;
        const r_sq = r * r;

        const ix0: i64 = @max(0, @as(i64, @intFromFloat(@floor((ax - r - grid.origin[0]) * inv_h))));
        const ix1: i64 = @min(nx_i - 1, @as(i64, @intFromFloat(@ceil((ax + r - grid.origin[0]) * inv_h))));
        const iy0: i64 = @max(0, @as(i64, @intFromFloat(@floor((ay - r - grid.origin[1]) * inv_h))));
        const iy1: i64 = @min(ny_i - 1, @as(i64, @intFromFloat(@ceil((ay + r - grid.origin[1]) * inv_h))));
        const iz0: i64 = @max(0, @as(i64, @intFromFloat(@floor((az - r - grid.origin[2]) * inv_h))));
        const iz1: i64 = @min(nz_i - 1, @as(i64, @intFromFloat(@ceil((az + r - grid.origin[2]) * inv_h))));
        if (ix0 > ix1 or iy0 > iy1 or iz0 > iz1) continue;

        var ix = ix0;
        while (ix <= ix1) : (ix += 1) {
            const dx = (grid.origin[0] + @as(f64, @floatFromInt(ix)) * grid.spacing) - ax;
            const dx2 = dx * dx;
            if (dx2 > r_sq) continue;
            const x_off = @as(usize, @intCast(ix)) * @as(usize, grid.ny);

            var iy = iy0;
            while (iy <= iy1) : (iy += 1) {
                const dy = (grid.origin[1] + @as(f64, @floatFromInt(iy)) * grid.spacing) - ay;
                const dxy2 = dx2 + dy * dy;
                if (dxy2 > r_sq) continue;
                const xy_off = (x_off + @as(usize, @intCast(iy))) * @as(usize, grid.nz);

                var iz = iz0;
                while (iz <= iz1) : (iz += 1) {
                    const dz = (grid.origin[2] + @as(f64, @floatFromInt(iz)) * grid.spacing) - az;
                    if (dxy2 + dz * dz <= r_sq) {
                        mask[xy_off + @as(usize, @intCast(iz))] = 1;
                    }
                }
            }
        }
    }

    return mask;
}

/// Exact integer separation coordinate `ceil((u^2 - i^2 + gu - gi) / (2*(u - i)))`
/// where parabola `u` (`(x - u)^2 + gu`) becomes `<=` parabola `i` (`(x - i)^2 + gi`),
/// given `0 <= i < u`.
inline fn parabolaSepCeil(i: i64, u: i64, gi: i64, gu: i64) i64 {
    if (gi == gu) return (u + i + 1) >> 1;
    const num = u * u - i * i + gu - gi;
    const den = 2 * (u - i);
    return @divFloor(num + den - 1, den);
}

/// Exact 1D squared Euclidean Distance Transform (Meijster / Felzenszwalb-Huttenlocher).
/// Input `g[0..m]` holds squared distances from prior axes (or `edt_inf` for +inf).
/// Output `out[0..m]` holds `min_{0 <= q < m} ((p - q)^2 + g[q])` (capped at `edt_inf`).
/// `s` and `t` are scratch buffers of length `>= m`.
pub fn edt1dExact(g: []const u32, out: []u32, s: []i64, t: []i64) void {
    const m = g.len;
    if (m == 0) return;

    var k: usize = 0;
    const m_i64: i64 = @intCast(m);

    for (0..m) |u_usize| {
        const gu_u32 = g[u_usize];
        if (gu_u32 >= edt_inf) continue;
        const u: i64 = @intCast(u_usize);
        const gu: i64 = @intCast(gu_u32);

        while (k > 0) {
            const prev = s[k - 1];
            const gi: i64 = @intCast(g[@intCast(prev)]);
            const w = parabolaSepCeil(prev, u, gi, gu);
            if (w <= t[k - 1]) {
                k -= 1;
            } else {
                if (w < m_i64) {
                    s[k] = u;
                    t[k] = w;
                    k += 1;
                }
                break;
            }
        }
        if (k == 0) {
            s[0] = u;
            t[0] = 0;
            k = 1;
        }
    }

    if (k == 0) {
        @memset(out, edt_inf);
        return;
    }

    var idx: usize = 0;
    for (0..m) |p_usize| {
        const p: i64 = @intCast(p_usize);
        while (idx + 1 < k and t[idx + 1] <= p) : (idx += 1) {}
        const best = s[idx];
        const d = p - best;
        const val = d * d + @as(i64, @intCast(g[@intCast(best)]));
        out[p_usize] = if (val >= edt_inf) edt_inf else @intCast(val);
    }
}

/// Compute exact 3D squared Euclidean Distance Transform in voxel units:
/// `out[x, y, z] = min_{(fx,fy,fz): feature_mask != 0} ((x-fx)^2 + (y-fy)^2 + (z-fz)^2)`.
///
/// Runs in `O(N_grid)` independent of radius, parallelized deterministically
/// across slices via `zbiokit_commons.thread.parallelForRange`.
pub fn computeSquaredEdt(
    allocator: Allocator,
    grid: VoxelGrid,
    feature_mask: []const u8,
    n_threads: u32,
) Allocator.Error![]u32 {
    const total = grid.totalVoxels();
    std.debug.assert(feature_mask.len == total);
    const out = try allocator.alloc(u32, total);
    errdefer allocator.free(out);
    try computeSquaredEdtInto(allocator, grid, feature_mask, n_threads, out);
    return out;
}

/// In-place buffer version of `computeSquaredEdt` (avoids reallocating `out`).
pub fn computeSquaredEdtInto(
    allocator: Allocator,
    grid: VoxelGrid,
    feature_mask: []const u8,
    n_threads: u32,
    out: []u32,
) Allocator.Error!void {
    const total = grid.totalVoxels();
    std.debug.assert(feature_mask.len == total);
    std.debug.assert(out.len == total);
    if (total == 0) return;

    const nx: usize = grid.nx;
    const ny: usize = grid.ny;
    const nz: usize = grid.nz;

    // Pass 1: exact 1D distance along Z (contiguous in memory) via forward+backward scan.
    const PassZ = struct {
        ny: usize,
        nz: usize,
        mask: []const u8,
        out: []u32,

        fn run(c: @This(), start_ix: usize, end_ix: usize) void {
            const inf_1d: u32 = 32_767;
            for (start_ix..end_ix) |ix| {
                const x_off = ix * c.ny;
                for (0..c.ny) |iy| {
                    const base = (x_off + iy) * c.nz;
                    const mrow = c.mask[base .. base + c.nz];
                    const row = c.out[base .. base + c.nz];

                    var d: u32 = inf_1d;
                    for (0..c.nz) |iz| {
                        if (mrow[iz] != 0) {
                            d = 0;
                        } else if (d < inf_1d) {
                            d += 1;
                        }
                        row[iz] = d;
                    }

                    d = inf_1d;
                    var iz: usize = c.nz;
                    while (iz > 0) {
                        iz -= 1;
                        if (mrow[iz] != 0) {
                            d = 0;
                        } else if (d < inf_1d) {
                            d += 1;
                        }
                        const best = @min(row[iz], d);
                        row[iz] = if (best >= inf_1d) edt_inf else best * best;
                    }
                }
            }
        }
    };
    try runParallel(allocator, nx, n_threads, PassZ{
        .ny = ny,
        .nz = nz,
        .mask = feature_mask,
        .out = out,
    }, PassZ.run);

    // Pass 2: exact 1D parabola envelope along Y (parallel over X slices, tiled along Z for cache locality).
    if (ny > 1) {
        var oom = std.atomic.Value(bool).init(false);
        const PassY = struct {
            allocator: Allocator,
            ny: usize,
            nz: usize,
            out: []u32,
            oom: *std.atomic.Value(bool),

            fn run(c: @This(), start_ix: usize, end_ix: usize) void {
                const tile_z = 16;
                const stack_cap = 256;
                var stack_g: [tile_z * stack_cap]u32 = undefined;
                var stack_o: [tile_z * stack_cap]u32 = undefined;
                var stack_s: [stack_cap]i64 = undefined;
                var stack_t: [stack_cap]i64 = undefined;

                var heap_g: []u32 = &.{};
                var heap_o: []u32 = &.{};
                var heap_s: []i64 = &.{};
                var heap_t: []i64 = &.{};
                defer {
                    if (heap_g.len > 0) c.allocator.free(heap_g);
                    if (heap_o.len > 0) c.allocator.free(heap_o);
                    if (heap_s.len > 0) c.allocator.free(heap_s);
                    if (heap_t.len > 0) c.allocator.free(heap_t);
                }

                const g_all: []u32 = if (c.ny <= stack_cap) stack_g[0 .. tile_z * c.ny] else blk: {
                    heap_g = c.allocator.alloc(u32, tile_z * c.ny) catch {
                        c.oom.store(true, .release);
                        return;
                    };
                    break :blk heap_g;
                };
                const o_all: []u32 = if (c.ny <= stack_cap) stack_o[0 .. tile_z * c.ny] else blk: {
                    heap_o = c.allocator.alloc(u32, tile_z * c.ny) catch {
                        c.oom.store(true, .release);
                        return;
                    };
                    break :blk heap_o;
                };
                const s_buf: []i64 = if (c.ny <= stack_cap) stack_s[0..c.ny] else blk: {
                    heap_s = c.allocator.alloc(i64, c.ny) catch {
                        c.oom.store(true, .release);
                        return;
                    };
                    break :blk heap_s;
                };
                const t_buf: []i64 = if (c.ny <= stack_cap) stack_t[0..c.ny] else blk: {
                    heap_t = c.allocator.alloc(i64, c.ny) catch {
                        c.oom.store(true, .release);
                        return;
                    };
                    break :blk heap_t;
                };

                for (start_ix..end_ix) |ix| {
                    const x_base = ix * c.ny * c.nz;
                    var iz0: usize = 0;
                    while (iz0 < c.nz) : (iz0 += tile_z) {
                        const tz = @min(tile_z, c.nz - iz0);
                        var all_zero: [tile_z]bool = @splat(true);
                        var all_inf: [tile_z]bool = @splat(true);
                        for (0..c.ny) |iy| {
                            const row = c.out[x_base + iy * c.nz + iz0 ..][0..tz];
                            for (0..tz) |t| {
                                const v = row[t];
                                g_all[t * c.ny + iy] = v;
                                if (v != 0) all_zero[t] = false;
                                if (v < edt_inf) all_inf[t] = false;
                            }
                        }
                        var any_active = false;
                        for (0..tz) |t| {
                            if (all_zero[t] or all_inf[t]) continue;
                            any_active = true;
                            edt1dExact(g_all[t * c.ny ..][0..c.ny], o_all[t * c.ny ..][0..c.ny], s_buf, t_buf);
                        }
                        if (any_active) {
                            for (0..c.ny) |iy| {
                                const row = c.out[x_base + iy * c.nz + iz0 ..][0..tz];
                                for (0..tz) |t| {
                                    if (!all_zero[t] and !all_inf[t]) row[t] = o_all[t * c.ny + iy];
                                }
                            }
                        }
                    }
                }
            }
        };
        try runParallel(allocator, nx, n_threads, PassY{
            .allocator = allocator,
            .ny = ny,
            .nz = nz,
            .out = out,
            .oom = &oom,
        }, PassY.run);
        if (oom.load(.acquire)) return error.OutOfMemory;
    }

    // Pass 3: exact 1D parabola envelope along X (parallel over Y slices, tiled along Z for cache-line utilization).
    if (nx > 1) {
        var oom = std.atomic.Value(bool).init(false);
        const PassX = struct {
            allocator: Allocator,
            nx: usize,
            ny: usize,
            nz: usize,
            out: []u32,
            oom: *std.atomic.Value(bool),

            fn run(c: @This(), start_iy: usize, end_iy: usize) void {
                const tile_z = 16;
                const stack_cap = 256;
                var stack_g: [tile_z * stack_cap]u32 = undefined;
                var stack_o: [tile_z * stack_cap]u32 = undefined;
                var stack_s: [stack_cap]i64 = undefined;
                var stack_t: [stack_cap]i64 = undefined;

                var heap_g: []u32 = &.{};
                var heap_o: []u32 = &.{};
                var heap_s: []i64 = &.{};
                var heap_t: []i64 = &.{};
                defer {
                    if (heap_g.len > 0) c.allocator.free(heap_g);
                    if (heap_o.len > 0) c.allocator.free(heap_o);
                    if (heap_s.len > 0) c.allocator.free(heap_s);
                    if (heap_t.len > 0) c.allocator.free(heap_t);
                }

                const g_all: []u32 = if (c.nx <= stack_cap) stack_g[0 .. tile_z * c.nx] else blk: {
                    heap_g = c.allocator.alloc(u32, tile_z * c.nx) catch {
                        c.oom.store(true, .release);
                        return;
                    };
                    break :blk heap_g;
                };
                const o_all: []u32 = if (c.nx <= stack_cap) stack_o[0 .. tile_z * c.nx] else blk: {
                    heap_o = c.allocator.alloc(u32, tile_z * c.nx) catch {
                        c.oom.store(true, .release);
                        return;
                    };
                    break :blk heap_o;
                };
                const s_buf: []i64 = if (c.nx <= stack_cap) stack_s[0..c.nx] else blk: {
                    heap_s = c.allocator.alloc(i64, c.nx) catch {
                        c.oom.store(true, .release);
                        return;
                    };
                    break :blk heap_s;
                };
                const t_buf: []i64 = if (c.nx <= stack_cap) stack_t[0..c.nx] else blk: {
                    heap_t = c.allocator.alloc(i64, c.nx) catch {
                        c.oom.store(true, .release);
                        return;
                    };
                    break :blk heap_t;
                };

                const stride_x = c.ny * c.nz;
                for (start_iy..end_iy) |iy| {
                    const y_off = iy * c.nz;
                    var iz0: usize = 0;
                    while (iz0 < c.nz) : (iz0 += tile_z) {
                        const tz = @min(tile_z, c.nz - iz0);
                        var all_zero: [tile_z]bool = @splat(true);
                        var all_inf: [tile_z]bool = @splat(true);
                        for (0..c.nx) |ix| {
                            const row = c.out[ix * stride_x + y_off + iz0 ..][0..tz];
                            for (0..tz) |t| {
                                const v = row[t];
                                g_all[t * c.nx + ix] = v;
                                if (v != 0) all_zero[t] = false;
                                if (v < edt_inf) all_inf[t] = false;
                            }
                        }
                        var any_active = false;
                        for (0..tz) |t| {
                            if (all_zero[t] or all_inf[t]) continue;
                            any_active = true;
                            edt1dExact(g_all[t * c.nx ..][0..c.nx], o_all[t * c.nx ..][0..c.nx], s_buf, t_buf);
                        }
                        if (any_active) {
                            for (0..c.nx) |ix| {
                                const row = c.out[ix * stride_x + y_off + iz0 ..][0..tz];
                                for (0..tz) |t| {
                                    if (!all_zero[t] and !all_inf[t]) row[t] = o_all[t * c.nx + ix];
                                }
                            }
                        }
                    }
                }
            }
        };
        try runParallel(allocator, ny, n_threads, PassX{
            .allocator = allocator,
            .nx = nx,
            .ny = ny,
            .nz = nz,
            .out = out,
            .oom = &oom,
        }, PassX.run);
        if (oom.load(.acquire)) return error.OutOfMemory;
    }
}

/// Restrict a binary solvent mask to voxels 6-connected to the outer boundary
/// faces of the grid (excluding isolated interior voids unreachable by an
/// exterior probe). Uses a 1-voxel padded sentinel halo so the 6-neighbor BFS
/// executes with zero bounds checks, zero integer divisions, and zero reallocations.
pub fn markExteriorConnected(
    allocator: Allocator,
    grid: VoxelGrid,
    open_mask: []const u8,
    out_exterior: []u8,
) Allocator.Error!void {
    const total = grid.totalVoxels();
    std.debug.assert(open_mask.len == total);
    std.debug.assert(out_exterior.len == total);
    @memset(out_exterior, 0);
    if (total == 0) return;

    const nx: usize = grid.nx;
    const ny: usize = grid.ny;
    const nz: usize = grid.nz;
    const pnx = nx + 2;
    const pny = ny + 2;
    const pnz = nz + 2;
    const pnyz = pny * pnz;
    const ptotal = pnx * pnyz;

    // Padded state: 0 = unvisited open voxel, 1 = closed/halo/already-visited, 2 = exterior-visited.
    const state = try allocator.alloc(u8, ptotal);
    defer allocator.free(state);
    @memset(state, 1);

    for (0..nx) |ix| {
        const src_x = ix * ny * nz;
        const dst_x = (ix + 1) * pnyz;
        for (0..ny) |iy| {
            const src_row = open_mask[src_x + iy * nz ..][0..nz];
            const dst_row = state[dst_x + (iy + 1) * pnz + 1 ..][0..nz];
            for (src_row, dst_row) |m, *st| {
                if (m != 0) st.* = 0;
            }
        }
    }

    const queue = try allocator.alloc(u32, total);
    defer allocator.free(queue);
    var tail: usize = 0;

    // Seed all 6 boundary faces directly without scanning interior voxels.
    const pushIfOpen = struct {
        inline fn apply(st: []u8, q: []u32, t: *usize, pi: usize) void {
            if (st[pi] == 0) {
                st[pi] = 2;
                q[t.*] = @intCast(pi);
                t.* += 1;
            }
        }
    }.apply;

    // X = 0 and X = nx - 1 faces.
    for (0..ny) |iy| {
        const row0 = 1 * pnyz + (iy + 1) * pnz + 1;
        const row1 = nx * pnyz + (iy + 1) * pnz + 1;
        for (0..nz) |iz| {
            pushIfOpen(state, queue, &tail, row0 + iz);
            pushIfOpen(state, queue, &tail, row1 + iz);
        }
    }
    // Y = 0 and Y = ny - 1 faces (remaining interior X).
    if (nx > 2) {
        for (1..nx - 1) |ix| {
            const xb = (ix + 1) * pnyz;
            const row0 = xb + 1 * pnz + 1;
            const row1 = xb + ny * pnz + 1;
            for (0..nz) |iz| {
                pushIfOpen(state, queue, &tail, row0 + iz);
                pushIfOpen(state, queue, &tail, row1 + iz);
            }
        }
    }
    // Z = 0 and Z = nz - 1 faces (remaining interior X, Y).
    if (nx > 2 and ny > 2) {
        for (1..nx - 1) |ix| {
            const xb = (ix + 1) * pnyz;
            for (1..ny - 1) |iy| {
                const yb = xb + (iy + 1) * pnz;
                pushIfOpen(state, queue, &tail, yb + 1);
                pushIfOpen(state, queue, &tail, yb + nz);
            }
        }
    }

    var head: usize = 0;
    while (head < tail) : (head += 1) {
        const cur: usize = queue[head];
        const n0 = cur - pnyz;
        if (state[n0] == 0) {
            state[n0] = 2;
            queue[tail] = @intCast(n0);
            tail += 1;
        }
        const n1 = cur + pnyz;
        if (state[n1] == 0) {
            state[n1] = 2;
            queue[tail] = @intCast(n1);
            tail += 1;
        }
        const n2 = cur - pnz;
        if (state[n2] == 0) {
            state[n2] = 2;
            queue[tail] = @intCast(n2);
            tail += 1;
        }
        const n3 = cur + pnz;
        if (state[n3] == 0) {
            state[n3] = 2;
            queue[tail] = @intCast(n3);
            tail += 1;
        }
        const n4 = cur - 1;
        if (state[n4] == 0) {
            state[n4] = 2;
            queue[tail] = @intCast(n4);
            tail += 1;
        }
        const n5 = cur + 1;
        if (state[n5] == 0) {
            state[n5] = 2;
            queue[tail] = @intCast(n5);
            tail += 1;
        }
    }

    for (0..nx) |ix| {
        const src_x = (ix + 1) * pnyz;
        const dst_x = ix * ny * nz;
        for (0..ny) |iy| {
            const src_row = state[src_x + (iy + 1) * pnz + 1 ..][0..nz];
            const dst_row = out_exterior[dst_x + iy * nz ..][0..nz];
            for (src_row, dst_row) |st, *dst| {
                if (st == 2) dst.* = 1;
            }
        }
    }
}

/// Exact integer squared-voxel threshold `T` such that `d2 * h^2 > r^2` iff `d2 >= edt_inf or d2 > T`.
inline fn maxInsideSquaredVoxels(radius: f64, spacing: f64) u32 {
    const h2 = spacing * spacing;
    const r2 = radius * radius;
    const ratio = r2 / h2;
    if (!std.math.isFinite(ratio) or ratio >= @as(f64, @floatFromInt(edt_inf - 1))) return edt_inf - 1;
    var thr: u32 = @intFromFloat(@floor(ratio));
    // Guard floating-point rounding boundary so `(d2 * h2 > r2)` is bit-exact.
    while (thr + 1 < edt_inf and @as(f64, @floatFromInt(thr + 1)) * h2 <= r2) : (thr += 1) {}
    while (thr > 0 and @as(f64, @floatFromInt(thr)) * h2 > r2) : (thr -= 1) {}
    return thr;
}

/// Morphological closing `C_R(P) = (P ⊕ S(R)) ⊖ S(R)` computed from an
/// already-computed `protein_edt_sq = EDT(P)`.
///
/// - Dilation: `D = { x | protein_edt_sq[x] * h^2 <= R^2 }`.
/// - Complement: `~D = { x | protein_edt_sq[x] * h^2 > R^2 }`.
///   When `exterior_only == true`, `~D` is restricted to voxels connected to the
///   outer grid boundary (preventing a large exterior probe from teleporting
///   into a sealed internal void).
/// - Erosion: `C_R(P) = { x | EDT(~D)[x] * h^2 > R^2 }`.
///   Strict inequality guarantees exact extensivity (`P ⊆ C_R(P)`) and
///   idempotence on isolated voxels (`C_R({x}) = {x}`).
pub fn morphologicalCloseFromEdt(
    allocator: Allocator,
    grid: VoxelGrid,
    protein_edt_sq: []const u32,
    radius: f64,
    exterior_only: bool,
    n_threads: u32,
    out_closed: []u8,
    scratch_mask: []u8,
    scratch_ext: ?[]u8,
    scratch_edt: []u32,
) Allocator.Error!void {
    const total = grid.totalVoxels();
    std.debug.assert(protein_edt_sq.len == total);
    std.debug.assert(out_closed.len == total);
    std.debug.assert(scratch_mask.len == total);
    std.debug.assert(scratch_edt.len == total);
    if (total == 0) return;

    const max_in_d2 = maxInsideSquaredVoxels(radius, grid.spacing);

    // Build complement of dilated set: ~D = { x | dist(x, P) > R }.
    for (protein_edt_sq, scratch_mask) |d2_vox, *dst| {
        dst.* = if (d2_vox > max_in_d2) 1 else 0;
    }

    const seed_mask: []const u8 = if (exterior_only) blk: {
        const ext = scratch_ext orelse unreachable;
        try markExteriorConnected(allocator, grid, scratch_mask, ext);
        break :blk ext;
    } else scratch_mask;

    // Second EDT pass: exact distance from ~D.
    try computeSquaredEdtInto(allocator, grid, seed_mask, n_threads, scratch_edt);

    // Erode: x in C_R(P) iff dist(x, ~D) > R.
    for (scratch_edt, out_closed) |d2_vox, *dst| {
        dst.* = if (d2_vox > max_in_d2) 1 else 0;
    }
}

/// Compute exact continuous clearance `min_i (||p - c_i|| - r_i^vdw)` for every
/// voxel in `voxels` in parallel using a 2-tier `AutoGrid` (tight 3.5 A clearance
/// fast path with squared-distance culling before `@sqrt`, falling back to a
/// wider grid only for rare deep-chamber voxels > 3.5 A from all walls).
pub fn computeExactClearance(
    allocator: Allocator,
    grid: VoxelGrid,
    atoms: sv.StructureView,
    voxels: []const u32,
    max_search_clearance: f64,
    n_threads: u32,
) Allocator.Error![]f64 {
    const out = try allocator.alloc(f64, voxels.len);
    errdefer allocator.free(out);
    if (voxels.len == 0) return out;

    const n = atoms.atomCount();
    if (n == 0) {
        @memset(out, std.math.inf(f64));
        return out;
    }

    const atom_coords = try allocator.alloc([3]f64, n);
    defer allocator.free(atom_coords);
    const atom_vdw = try allocator.alloc(f64, n);
    defer allocator.free(atom_vdw);
    var max_vdw: f64 = default_vdw_radius;
    for (0..n) |i| {
        atom_coords[i] = atoms.pos(i);
        const r = if (atoms.vdw_radius[i] > 0.0) atoms.vdw_radius[i] else default_vdw_radius;
        atom_vdw[i] = r;
        max_vdw = @max(max_vdw, r);
    }

    const fast_clear_limit: f64 = 3.5;
    var small_grid = try spatial.AutoGrid.init(allocator, atom_coords, max_vdw + fast_clear_limit);
    defer if (small_grid) |*g| g.deinit(allocator);
    var wide_grid = if (max_search_clearance > fast_clear_limit)
        try spatial.AutoGrid.init(allocator, atom_coords, max_vdw + max_search_clearance + 1.0)
    else
        null;
    defer if (wide_grid) |*g| g.deinit(allocator);

    const Ctx = struct {
        grid: VoxelGrid,
        atom_coords: []const [3]f64,
        atom_vdw: []const f64,
        max_vdw: f64,
        fast_limit: f64,
        small_grid: ?*const spatial.AutoGrid,
        wide_grid: ?*const spatial.AutoGrid,
        voxels: []const u32,
        out: []f64,

        inline fn evalGrid(
            c: @This(),
            p: [3]f64,
            g: *const spatial.AutoGrid,
        ) ?f64 {
            var it = g.neighbors(p) orelse return null;
            var min_c: f64 = std.math.inf(f64);
            var upper_sq: f64 = std.math.inf(f64);
            while (it.next()) |ai| {
                const a = c.atom_coords[ai];
                const dx = p[0] - a[0];
                const dy = p[1] - a[1];
                const dz = p[2] - a[2];
                const d2 = dx * dx + dy * dy + dz * dz;
                if (d2 >= upper_sq) continue;
                const clear = @sqrt(d2) - c.atom_vdw[ai];
                if (clear < min_c) {
                    min_c = clear;
                    const u = min_c + c.max_vdw;
                    upper_sq = if (u > 0.0) u * u else 0.0;
                }
            }
            return if (std.math.isFinite(min_c)) min_c else null;
        }

        fn run(c: @This(), start: usize, end: usize) void {
            for (start..end) |i| {
                const p = c.grid.voxelCenterFromIndex(c.voxels[i]);
                if (c.small_grid) |sg| {
                    if (c.evalGrid(p, sg)) |mc| {
                        if (mc <= c.fast_limit) {
                            c.out[i] = mc;
                            continue;
                        }
                    }
                }
                if (c.wide_grid) |wg| {
                    if (c.evalGrid(p, wg)) |mc| {
                        c.out[i] = mc;
                        continue;
                    }
                }
                var min_c: f64 = std.math.inf(f64);
                var upper_sq: f64 = std.math.inf(f64);
                for (c.atom_coords, c.atom_vdw) |a, r| {
                    const dx = p[0] - a[0];
                    const dy = p[1] - a[1];
                    const dz = p[2] - a[2];
                    const d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 >= upper_sq) continue;
                    const clear = @sqrt(d2) - r;
                    if (clear < min_c) {
                        min_c = clear;
                        const u = min_c + c.max_vdw;
                        upper_sq = if (u > 0.0) u * u else 0.0;
                    }
                }
                c.out[i] = min_c;
            }
        }
    };

    try runParallel(allocator, voxels.len, n_threads, Ctx{
        .grid = grid,
        .atom_coords = atom_coords,
        .atom_vdw = atom_vdw,
        .max_vdw = max_vdw,
        .fast_limit = fast_clear_limit,
        .small_grid = if (small_grid) |*g| g else null,
        .wide_grid = if (wide_grid) |*g| g else null,
        .voxels = voxels,
        .out = out,
    }, Ctx.run);

    return out;
}

/// Standalone two-pass morphological closing `C_R(P) = (P ⊕ S(R)) ⊖ S(R)` on a binary mask.
pub fn morphologicalClose(
    allocator: Allocator,
    grid: VoxelGrid,
    binary_mask: []const u8,
    radius: f64,
    exterior_only: bool,
    n_threads: u32,
) Allocator.Error![]u8 {
    const total = grid.totalVoxels();
    const edt1 = try computeSquaredEdt(allocator, grid, binary_mask, n_threads);
    defer allocator.free(edt1);

    const out = try allocator.alloc(u8, total);
    errdefer allocator.free(out);
    const scratch_mask = try allocator.alloc(u8, total);
    defer allocator.free(scratch_mask);
    const scratch_ext: ?[]u8 = if (exterior_only) try allocator.alloc(u8, total) else null;
    defer if (scratch_ext) |se| allocator.free(se);
    const scratch_edt = try allocator.alloc(u32, total);
    defer allocator.free(scratch_edt);

    try morphologicalCloseFromEdt(
        allocator,
        grid,
        edt1,
        radius,
        exterior_only,
        n_threads,
        out,
        scratch_mask,
        scratch_ext,
        scratch_edt,
    );
    return out;
}

/// Deterministic connected-component labeling result.
/// Components are numbered `1..n_components` in ascending order of their minimum
/// flat voxel index; each component's voxel index list is sorted ascending.
pub const ComponentResult = struct {
    allocator: Allocator,
    /// Per-voxel component label (`0` = background, `1..components.len` = component ID).
    labels: []u32,
    /// Per-component flat voxel index slices (0-indexed: `components[id - 1]`).
    components: [][]u32,

    pub fn deinit(self: *ComponentResult) void {
        if (self.labels.len > 0) self.allocator.free(self.labels);
        for (self.components) |c| {
            if (c.len > 0) self.allocator.free(c);
        }
        if (self.components.len > 0) self.allocator.free(self.components);
        self.* = undefined;
    }
};

const offsets_6 = [6][3]i32{
    .{ -1, 0, 0 }, .{ 1, 0, 0 },
    .{ 0, -1, 0 }, .{ 0, 1, 0 },
    .{ 0, 0, -1 }, .{ 0, 0, 1 },
};

const offsets_26 = blk: {
    var arr: [26][3]i32 = undefined;
    var k: usize = 0;
    var dx: i32 = -1;
    while (dx <= 1) : (dx += 1) {
        var dy: i32 = -1;
        while (dy <= 1) : (dy += 1) {
            var dz: i32 = -1;
            while (dz <= 1) : (dz += 1) {
                if (dx == 0 and dy == 0 and dz == 0) continue;
                arr[k] = .{ dx, dy, dz };
                k += 1;
            }
        }
    }
    break :blk arr;
};

/// Label 6-connected or 26-connected components of `mask` (`!= 0`) in
/// deterministic ascending grid-index order.
pub fn labelConnectedComponents(
    allocator: Allocator,
    grid: VoxelGrid,
    mask: []const u8,
    connectivity: Connectivity,
) Allocator.Error!ComponentResult {
    const total = grid.totalVoxels();
    std.debug.assert(mask.len == total);

    const labels = try allocator.alloc(u32, total);
    errdefer allocator.free(labels);
    @memset(labels, 0);

    var queue: std.ArrayList(u32) = .empty;
    defer queue.deinit(allocator);
    var sizes: std.ArrayList(u32) = .empty;
    defer sizes.deinit(allocator);

    const offsets: []const [3]i32 = switch (connectivity) {
        .conn6 => &offsets_6,
        .conn26 => &offsets_26,
    };

    var next_label: u32 = 0;
    for (0..total) |start_idx| {
        if (mask[start_idx] == 0 or labels[start_idx] != 0) continue;
        next_label += 1;
        labels[start_idx] = next_label;

        queue.clearRetainingCapacity();
        try queue.append(allocator, @intCast(start_idx));

        var head: usize = 0;
        while (head < queue.items.len) : (head += 1) {
            const cur = queue.items[head];
            const c = grid.coordsFromIndex(cur);
            const ix: i64 = @intCast(c[0]);
            const iy: i64 = @intCast(c[1]);
            const iz: i64 = @intCast(c[2]);

            for (offsets) |off| {
                const nx_i = ix + off[0];
                const ny_i = iy + off[1];
                const nz_i = iz + off[2];
                if (!grid.inBounds(nx_i, ny_i, nz_i)) continue;
                const ni = grid.flatIndex(@intCast(nx_i), @intCast(ny_i), @intCast(nz_i));
                if (mask[ni] != 0 and labels[ni] == 0) {
                    labels[ni] = next_label;
                    try queue.append(allocator, @intCast(ni));
                }
            }
        }
        try sizes.append(allocator, @intCast(queue.items.len));
    }

    const n_comp = sizes.items.len;
    const components = try allocator.alloc([]u32, n_comp);
    errdefer {
        for (components) |comp| if (comp.len > 0) allocator.free(comp);
        allocator.free(components);
    }
    for (components) |*comp| comp.* = &.{};

    for (sizes.items, 0..) |sz, ci| {
        components[ci] = try allocator.alloc(u32, sz);
    }

    // Second linear scan in ascending flat-index order populates each component's
    // voxel list in strictly ascending canonical order without sorting.
    const cursors = try allocator.alloc(usize, n_comp);
    defer allocator.free(cursors);
    @memset(cursors, 0);

    for (labels, 0..) |lbl, idx| {
        if (lbl == 0) continue;
        const ci = lbl - 1;
        components[ci][cursors[ci]] = @intCast(idx);
        cursors[ci] += 1;
    }

    return .{
        .allocator = allocator,
        .labels = labels,
        .components = components,
    };
}

/// Spatial index over detection atoms for fast lining-atom queries via
/// `zbiokit_commons.spatial.AutoGrid`.
pub const AtomSpatialIndex = struct {
    allocator: Allocator,
    coords: [][3]f64,
    grid: ?spatial.AutoGrid,
    lining_margin: f64,

    pub fn init(allocator: Allocator, atoms: sv.StructureView, lining_margin: f64) Allocator.Error!AtomSpatialIndex {
        const n = atoms.atomCount();
        const coords = try allocator.alloc([3]f64, n);
        errdefer allocator.free(coords);

        var max_r: f64 = default_vdw_radius;
        for (0..n) |i| {
            coords[i] = atoms.pos(i);
            const r = if (atoms.vdw_radius[i] > 0.0) atoms.vdw_radius[i] else default_vdw_radius;
            max_r = @max(max_r, r);
        }

        const reach = max_r + lining_margin;
        const grid = try spatial.AutoGrid.init(allocator, coords, reach);
        return .{
            .allocator = allocator,
            .coords = coords,
            .grid = grid,
            .lining_margin = lining_margin,
        };
    }

    pub fn deinit(self: *AtomSpatialIndex) void {
        if (self.grid) |*g| g.deinit(self.allocator);
        if (self.coords.len > 0) self.allocator.free(self.coords);
        self.* = undefined;
    }

    /// Collect all atom indices within `vdw_radius[ai] + lining_margin` of any
    /// point in `points`, appending raw (unsorted, possibly duplicate) indices to `out`.
    pub fn collectLiningRaw(
        self: *const AtomSpatialIndex,
        allocator: Allocator,
        atoms: sv.StructureView,
        points: []const [3]f64,
        out: *std.ArrayList(u32),
    ) Allocator.Error!void {
        out.clearRetainingCapacity();
        for (points) |pt| {
            if (self.grid) |*g| {
                if (g.neighbors(pt)) |it_const| {
                    var it = it_const;
                    while (it.next()) |ai| {
                        const r = (if (atoms.vdw_radius[ai] > 0.0) atoms.vdw_radius[ai] else default_vdw_radius) + self.lining_margin;
                        const dx = pt[0] - atoms.x[ai];
                        const dy = pt[1] - atoms.y[ai];
                        const dz = pt[2] - atoms.z[ai];
                        if (dx * dx + dy * dy + dz * dz <= r * r) {
                            try out.append(allocator, @intCast(ai));
                        }
                    }
                    continue;
                }
            }
            for (0..atoms.atomCount()) |ai| {
                const r = (if (atoms.vdw_radius[ai] > 0.0) atoms.vdw_radius[ai] else default_vdw_radius) + self.lining_margin;
                const dx = pt[0] - atoms.x[ai];
                const dy = pt[1] - atoms.y[ai];
                const dz = pt[2] - atoms.z[ai];
                if (dx * dx + dy * dy + dz * dz <= r * r) {
                    try out.append(allocator, @intCast(ai));
                }
            }
        }
    }
};

/// Optional per-voxel payloads attached when constructing a voxel `PocketCandidate`.
pub const CandidateVoxelExtras = struct {
    burial_counts: ?[]u16 = null,
    depths: ?[]f64 = null,
    r_inaccess: ?[]f64 = null,
    pocketness: ?f64 = null,
    is_void: bool = false,
};

/// Convert a connected voxel component into a unified `PocketCandidate`
/// (`.voxels` geometry payload, centroid, padded voxel AABB, bounding radius,
/// deduplicated sorted lining atoms, and dual-numbered lining residues).
/// Takes ownership of any non-null slices inside `extras`.
pub fn buildPocketCandidate(
    allocator: Allocator,
    grid: VoxelGrid,
    atoms: sv.StructureView,
    atom_index: *const AtomSpatialIndex,
    detector: params_mod.DetectorKind,
    voxel_indices: []const u32,
    extras: CandidateVoxelExtras,
    raw_lining_scratch: *std.ArrayList(u32),
) Allocator.Error!candidate.PocketCandidate {
    const n = voxel_indices.len;
    const points = try allocator.alloc([3]f64, n);
    errdefer allocator.free(points);

    var cx: f64 = 0.0;
    var cy: f64 = 0.0;
    var cz: f64 = 0.0;
    var aabb_min: [3]f64 = @splat(std.math.inf(f64));
    var aabb_max: [3]f64 = @splat(-std.math.inf(f64));
    const half_h = 0.5 * grid.spacing;

    for (voxel_indices, points) |vi, *dst| {
        const p = grid.voxelCenterFromIndex(vi);
        dst.* = p;
        cx += p[0];
        cy += p[1];
        cz += p[2];
        inline for (0..3) |d| {
            aabb_min[d] = @min(aabb_min[d], p[d] - half_h);
            aabb_max[d] = @max(aabb_max[d], p[d] + half_h);
        }
    }

    const nf: f64 = if (n > 0) @floatFromInt(n) else 1.0;
    const centroid = [3]f64{ cx / nf, cy / nf, cz / nf };
    if (n == 0) {
        aabb_min = .{ 0, 0, 0 };
        aabb_max = .{ 0, 0, 0 };
    }

    const half_diag = half_h * @sqrt(3.0);
    var bounding_r: f64 = 0.0;
    for (points) |p| {
        const dx = p[0] - centroid[0];
        const dy = p[1] - centroid[1];
        const dz = p[2] - centroid[2];
        bounding_r = @max(bounding_r, @sqrt(dx * dx + dy * dy + dz * dz) + half_diag);
    }

    try atom_index.collectLiningRaw(allocator, atoms, points, raw_lining_scratch);
    const lining = try candidate.populateLining(allocator, atoms, raw_lining_scratch.items);
    errdefer {
        if (lining.atoms.len > 0) allocator.free(lining.atoms);
        if (lining.residues.len > 0) allocator.free(lining.residues);
    }

    return .{
        .detector = detector,
        .geometry = .{ .voxels = .{
            .points = points,
            .voxel_size = grid.spacing,
            .burial_counts = extras.burial_counts,
            .depths = extras.depths,
            .r_inaccess = extras.r_inaccess,
            .pocketness = extras.pocketness,
        } },
        .lining_atoms = lining.atoms,
        .lining_residues = lining.residues,
        .centroid = centroid,
        .aabb_min = aabb_min,
        .aabb_max = aabb_max,
        .bounding_radius = bounding_r,
        .is_void = extras.is_void,
    };
}

// ===== Tests =====

fn bruteForceSquaredEdt(allocator: Allocator, grid: VoxelGrid, mask: []const u8) ![]u32 {
    const total = grid.totalVoxels();
    const out = try allocator.alloc(u32, total);
    errdefer allocator.free(out);

    var seeds: std.ArrayList([3]i32) = .empty;
    defer seeds.deinit(allocator);
    for (0..grid.nx) |ix| {
        for (0..grid.ny) |iy| {
            for (0..grid.nz) |iz| {
                const fi = grid.flatIndex(@intCast(ix), @intCast(iy), @intCast(iz));
                if (mask[fi] != 0) {
                    try seeds.append(allocator, .{ @intCast(ix), @intCast(iy), @intCast(iz) });
                }
            }
        }
    }

    if (seeds.items.len == 0) {
        @memset(out, edt_inf);
        return out;
    }

    for (0..grid.nx) |ix| {
        for (0..grid.ny) |iy| {
            for (0..grid.nz) |iz| {
                var best: u32 = edt_inf;
                const x: i32 = @intCast(ix);
                const y: i32 = @intCast(iy);
                const z: i32 = @intCast(iz);
                for (seeds.items) |s| {
                    const dx = x - s[0];
                    const dy = y - s[1];
                    const dz = z - s[2];
                    const d2: u32 = @intCast(dx * dx + dy * dy + dz * dz);
                    if (d2 < best) best = d2;
                }
                out[grid.flatIndex(@intCast(ix), @intCast(iy), @intCast(iz))] = best;
            }
        }
    }
    return out;
}

test "3D squared EDT: exact 0 integer mismatch vs brute-force on random grids and edge cases" {
    const alloc = std.testing.allocator;
    const cases = [_]struct { nx: u32, ny: u32, nz: u32, prob: f64, seed: u64 }{
        .{ .nx = 7, .ny = 11, .nz = 13, .prob = 0.08, .seed = 101 },
        .{ .nx = 12, .ny = 9, .nz = 15, .prob = 0.35, .seed = 202 },
        .{ .nx = 10, .ny = 10, .nz = 10, .prob = 0.005, .seed = 303 },
        .{ .nx = 8, .ny = 6, .nz = 9, .prob = 0.0, .seed = 404 }, // all zero
        .{ .nx = 6, .ny = 7, .nz = 5, .prob = 1.0, .seed = 505 }, // all one
        .{ .nx = 1, .ny = 13, .nz = 9, .prob = 0.2, .seed = 606 }, // thin X
        .{ .nx = 9, .ny = 1, .nz = 11, .prob = 0.2, .seed = 707 }, // thin Y
        .{ .nx = 11, .ny = 8, .nz = 1, .prob = 0.2, .seed = 808 }, // thin Z
    };

    for (cases) |tc| {
        const grid = VoxelGrid{
            .origin = .{ 0, 0, 0 },
            .spacing = 1.0,
            .nx = tc.nx,
            .ny = tc.ny,
            .nz = tc.nz,
        };
        const total = grid.totalVoxels();
        const mask = try alloc.alloc(u8, total);
        defer alloc.free(mask);

        var prng = std.Random.DefaultPrng.init(tc.seed);
        const rng = prng.random();
        for (mask) |*m| {
            m.* = if (rng.float(f64) < tc.prob) 1 else 0;
        }

        const expected = try bruteForceSquaredEdt(alloc, grid, mask);
        defer alloc.free(expected);

        for ([_]u32{ 1, 4 }) |nt| {
            const actual = try computeSquaredEdt(alloc, grid, mask, nt);
            defer alloc.free(actual);
            try std.testing.expectEqualSlices(u32, expected, actual);
        }
    }
}

test "morphological closing: extensivity, single-voxel idempotence, and gap closing" {
    const alloc = std.testing.allocator;
    const grid = VoxelGrid{ .origin = .{ 0, 0, 0 }, .spacing = 1.0, .nx = 19, .ny = 19, .nz = 19 };
    const total = grid.totalVoxels();
    const mask = try alloc.alloc(u8, total);
    defer alloc.free(mask);
    @memset(mask, 0);

    // Single isolated voxel at center -> C_R({x}) == {x} for R = 3.0.
    const center_idx = grid.flatIndex(9, 9, 9);
    mask[center_idx] = 1;

    const closed = try morphologicalClose(alloc, grid, mask, 3.0, false, 2);
    defer alloc.free(closed);
    for (closed, 0..) |v, i| {
        try std.testing.expectEqual(@as(u8, if (i == center_idx) 1 else 0), v);
    }

    // Two opposing slabs separated by 3-voxel gap (x <= 7 and x >= 11) in interior y,z in [5..13]:
    // R = 2.5 closes the 3-voxel gap, while R = 1.0 leaves it open.
    @memset(mask, 0);
    for (5..14) |iy| {
        for (5..14) |iz| {
            for (5..8) |ix| mask[grid.flatIndex(@intCast(ix), @intCast(iy), @intCast(iz))] = 1;
            for (11..14) |ix| mask[grid.flatIndex(@intCast(ix), @intCast(iy), @intCast(iz))] = 1;
        }
    }
    const closed_small = try morphologicalClose(alloc, grid, mask, 1.0, false, 2);
    defer alloc.free(closed_small);
    try std.testing.expectEqual(@as(u8, 0), closed_small[center_idx]);

    const closed_large = try morphologicalClose(alloc, grid, mask, 2.5, false, 2);
    defer alloc.free(closed_large);
    try std.testing.expectEqual(@as(u8, 1), closed_large[center_idx]);
    // Extensivity: P subset C_R(P).
    for (mask, closed_large) |p, c| {
        if (p != 0) try std.testing.expectEqual(@as(u8, 1), c);
    }
}

test "connected components: 6-connected vs 26-connected diagonal voxels" {
    const alloc = std.testing.allocator;
    const grid = VoxelGrid{ .origin = .{ 0, 0, 0 }, .spacing = 1.0, .nx = 5, .ny = 5, .nz = 5 };
    const mask = try alloc.alloc(u8, grid.totalVoxels());
    defer alloc.free(mask);
    @memset(mask, 0);
    mask[grid.flatIndex(1, 1, 1)] = 1;
    mask[grid.flatIndex(2, 2, 2)] = 1; // diagonally adjacent only

    var cc6 = try labelConnectedComponents(alloc, grid, mask, .conn6);
    defer cc6.deinit();
    try std.testing.expectEqual(@as(usize, 2), cc6.components.len);

    var cc26 = try labelConnectedComponents(alloc, grid, mask, .conn26);
    defer cc26.deinit();
    try std.testing.expectEqual(@as(usize, 1), cc26.components.len);
    try std.testing.expectEqual(@as(usize, 2), cc26.components[0].len);
    try std.testing.expect(cc26.components[0][0] < cc26.components[0][1]);
}
