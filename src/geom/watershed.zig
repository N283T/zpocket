//! Two-pass persistence-guided sub-pocket decomposition (Stage 2 of `TopoField`).
//!
//! Operates on the active cavity domain `D` (a sparse subset of a 3D `VoxelGrid`)
//! equipped with exact continuous clearance `r_clear[u]` (`u in 0..|D|-1`) and
//! 26-neighbor connectivity.
//!
//! 1. **Pass 1 (Exact Unconstrained Elder-Rule Superlevel Merge Tree — 0D H0*)**:
//!    Sweep voxels in strict total descending order `u > v` defined by
//!    `(r_clear desc, grid_idx asc)`. Each component tracks its birth peak and
//!    voxel count. At every merge saddle `v`, non-elder roots die with exact
//!    persistence `p = r_clear(peak) - r_clear(v)`, neck ratio
//!    `eta = r_clear(v) / r_clear(peak)`, and death volume `V_death = size * h^3`.
//!    A local maximum survives as a persistent seed in `M*` iff it is a global
//!    component maximum OR `(p >= tau_pers && eta <= eta_max && V_death >= V_min_sub)`.
//! 2. **Pass 2 (Locked-Seed Watershed Partition + Pocket-Portal Graph)**:
//!    Re-scan the already-sorted order: unlocked roots merge into their elder or
//!    locked neighbor; when `>= 2` locked roots meet at saddle `v`, they do NOT
//!    merge — instead an inter-pocket portal `(a, b, v, r_clear(v))` is recorded
//!    (retaining the widest saddle per pair) and `v` is assigned to its
//!    steepest-ascent locked 26-neighbor (tie-broken by `>`).
//!
//! Guarantees:
//! - Exact connected partition of `D` (every sub-pocket contains exactly 1 seed).
//! - Any connected cavity with a unique local maximum produces 1 sub-pocket.
//! - Bit-identical determinism (strict total order on `(r_clear, grid_idx)`).

const std = @import("std");
const Allocator = std.mem.Allocator;
const vg = @import("voxel_grid.zig");

const no_dom: u32 = std.math.maxInt(u32);

pub const WatershedParams = struct {
    /// Persistence threshold in Angstroms (default: 0.65 A).
    tau_pers: f64 = 0.65,
    /// Maximum relative neck ratio `r_saddle / r_peak` (default: 0.78).
    eta_max: f64 = 0.78,
    /// Minimum probe-center volume at death in A^3 (default: 15.0 A^3).
    v_min_sub: f64 = 15.0,
    /// If false, only global component maxima are locked (reduces to exact 26-CC).
    enable_split: bool = true,
};

pub const SubPocket = struct {
    /// Index into `domain_voxels` of this sub-pocket's persistent peak seed.
    seed_dom_idx: u32,
    /// Indices into `domain_voxels` belonging to this sub-pocket (sorted ascending by grid_idx).
    dom_indices: []u32,
};

pub const PortalEdge = struct {
    /// 0-based sub-pocket indices (`a < b`).
    a: u32,
    b: u32,
    /// Index into `domain_voxels` of the widest saddle voxel between `a` and `b`.
    saddle_dom_idx: u32,
    /// Exact continuous clearance at the saddle voxel (Angstroms).
    portal_radius: f64,
};

pub const Result = struct {
    allocator: Allocator,
    sub_pockets: []SubPocket,
    portals: []PortalEdge,

    pub fn deinit(self: *Result) void {
        for (self.sub_pockets) |sp| {
            if (sp.dom_indices.len > 0) self.allocator.free(sp.dom_indices);
        }
        if (self.sub_pockets.len > 0) self.allocator.free(self.sub_pockets);
        if (self.portals.len > 0) self.allocator.free(self.portals);
        self.* = undefined;
    }
};

const Neighbor26 = struct {
    dx: i32,
    dy: i32,
    dz: i32,
    inv_dist_unit: f64,
};

const neighbors_26: [26]Neighbor26 = blk: {
    var arr: [26]Neighbor26 = undefined;
    var k: usize = 0;
    var dx: i32 = -1;
    while (dx <= 1) : (dx += 1) {
        var dy: i32 = -1;
        while (dy <= 1) : (dy += 1) {
            var dz: i32 = -1;
            while (dz <= 1) : (dz += 1) {
                if (dx == 0 and dy == 0 and dz == 0) continue;
                const d2: f64 = @floatFromInt(dx * dx + dy * dy + dz * dz);
                arr[k] = .{ .dx = dx, .dy = dy, .dz = dz, .inv_dist_unit = 1.0 / @sqrt(d2) };
                k += 1;
            }
        }
    }
    break :blk arr;
};

fn ufFind(parent: []u32, x: u32) u32 {
    var r = x;
    while (parent[r] != r) r = parent[r];
    var c = x;
    while (parent[c] != r) {
        const next = parent[c];
        parent[c] = r;
        c = next;
    }
    return r;
}

/// Run two-pass persistence-guided watershed decomposition on `domain_voxels`.
/// `domain_voxels[i]` is the flat index into `grid`, and `r_clear[i]` is its
/// exact continuous clearance in Angstroms.
pub fn decompose(
    allocator: Allocator,
    grid: vg.VoxelGrid,
    domain_voxels: []const u32,
    r_clear: []const f64,
    params: WatershedParams,
) Allocator.Error!Result {
    const m = domain_voxels.len;
    std.debug.assert(r_clear.len == m);
    if (m == 0) {
        return .{
            .allocator = allocator,
            .sub_pockets = &.{},
            .portals = &.{},
        };
    }

    const total = grid.totalVoxels();
    const voxel_to_dom = try allocator.alloc(u32, total);
    defer allocator.free(voxel_to_dom);
    @memset(voxel_to_dom, no_dom);
    for (domain_voxels, 0..) |gidx, di| {
        voxel_to_dom[gidx] = @intCast(di);
    }

    // Build canonical descending sort order: (r_clear desc, grid_idx asc).
    const order = try allocator.alloc(u32, m);
    defer allocator.free(order);
    for (0..m) |i| order[i] = @intCast(i);

    const SortCtx = struct {
        r_clear: []const f64,
        domain_voxels: []const u32,

        fn lessThan(ctx: @This(), a: u32, b: u32) bool {
            const ra = ctx.r_clear[a];
            const rb = ctx.r_clear[b];
            if (ra != rb) return ra > rb;
            return ctx.domain_voxels[a] < ctx.domain_voxels[b];
        }
    };
    std.sort.block(u32, order, SortCtx{
        .r_clear = r_clear,
        .domain_voxels = domain_voxels,
    }, SortCtx.lessThan);

    // rank[u] = position in sorted order (smaller rank = strictly higher in > order).
    const rank = try allocator.alloc(u32, m);
    defer allocator.free(rank);
    for (order, 0..) |u, pos| rank[u] = @intCast(pos);

    // Union-Find and per-node persistence tracking buffers.
    const parent = try allocator.alloc(u32, m);
    defer allocator.free(parent);
    const peak = try allocator.alloc(u32, m);
    defer allocator.free(peak);
    const comp_size = try allocator.alloc(u32, m);
    defer allocator.free(comp_size);
    const active = try allocator.alloc(bool, m);
    defer allocator.free(active);
    @memset(active, false);

    const is_local_max = try allocator.alloc(bool, m);
    defer allocator.free(is_local_max);
    @memset(is_local_max, false);

    const died = try allocator.alloc(bool, m);
    defer allocator.free(died);
    @memset(died, false);

    const death_height = try allocator.alloc(f64, m);
    defer allocator.free(death_height);
    @memset(death_height, -std.math.inf(f64));

    const death_size = try allocator.alloc(u32, m);
    defer allocator.free(death_size);
    @memset(death_size, 0);

    // ===== Pass 1: Exact Unconstrained Elder-Rule Superlevel Merge Tree =====
    for (order) |u| {
        active[u] = true;
        parent[u] = u;
        peak[u] = u;
        comp_size[u] = 1;

        const c = grid.coordsFromIndex(domain_voxels[u]);
        const ix: i64 = @intCast(c[0]);
        const iy: i64 = @intCast(c[1]);
        const iz: i64 = @intCast(c[2]);

        var nb_roots: [26]u32 = undefined;
        var n_roots: usize = 0;

        for (neighbors_26) |off| {
            const nx_i = ix + off.dx;
            const ny_i = iy + off.dy;
            const nz_i = iz + off.dz;
            if (!grid.inBounds(nx_i, ny_i, nz_i)) continue;
            const ng = grid.flatIndex(@intCast(nx_i), @intCast(ny_i), @intCast(nz_i));
            const nb = voxel_to_dom[ng];
            if (nb == no_dom or !active[nb]) continue;

            const r = ufFind(parent, nb);
            var dup = false;
            for (nb_roots[0..n_roots]) |existing| {
                if (existing == r) {
                    dup = true;
                    break;
                }
            }
            if (!dup) {
                nb_roots[n_roots] = r;
                n_roots += 1;
            }
        }

        if (n_roots == 0) {
            is_local_max[u] = true;
            continue;
        }

        // Elder rule: root whose birth peak has smallest rank (highest in > order) survives.
        var elder_idx: usize = 0;
        var elder_peak_rank = rank[peak[nb_roots[0]]];
        for (1..n_roots) |ri| {
            const pr = rank[peak[nb_roots[ri]]];
            if (pr < elder_peak_rank) {
                elder_peak_rank = pr;
                elder_idx = ri;
            }
        }
        const r_elder = nb_roots[elder_idx];

        // All non-elder roots die at saddle `u`.
        for (nb_roots[0..n_roots], 0..) |r_other, ri| {
            if (ri == elder_idx) continue;
            const p_other = peak[r_other];
            died[p_other] = true;
            death_height[p_other] = r_clear[u];
            death_size[p_other] = comp_size[r_other];
            parent[r_other] = r_elder;
            comp_size[r_elder] += comp_size[r_other];
        }

        parent[u] = r_elder;
        comp_size[r_elder] += 1;
    }

    // ===== Persistent Seed Selection M* =====
    const is_seed = try allocator.alloc(bool, m);
    defer allocator.free(is_seed);
    @memset(is_seed, false);

    const voxel_vol = grid.voxelVolume();
    for (0..m) |u| {
        if (!is_local_max[u]) continue;
        if (!died[u]) {
            // Global maximum of its connected component: always survives.
            is_seed[u] = true;
        } else if (params.enable_split) {
            const r_peak = r_clear[u];
            const d_val = death_height[u];
            const pers = r_peak - d_val;
            const eta = if (r_peak > 0.0) d_val / r_peak else 1.0;
            const v_death = @as(f64, @floatFromInt(death_size[u])) * voxel_vol;
            if (pers >= params.tau_pers and eta <= params.eta_max and v_death >= params.v_min_sub) {
                is_seed[u] = true;
            }
        }
    }

    // ===== Pass 2: Locked-Seed Watershed Partition + Portal Graph =====
    const locked = try allocator.alloc(bool, m);
    defer allocator.free(locked);
    @memset(locked, false);
    @memset(active, false);

    const PortalKey = struct { a: u32, b: u32 };
    const PortalVal = struct { saddle_dom_idx: u32, radius: f64 };
    var portal_map: std.AutoHashMapUnmanaged(PortalKey, PortalVal) = .empty;
    defer portal_map.deinit(allocator);

    for (order) |u| {
        active[u] = true;
        parent[u] = u;
        peak[u] = u;
        locked[u] = is_seed[u];

        const c = grid.coordsFromIndex(domain_voxels[u]);
        const ix: i64 = @intCast(c[0]);
        const iy: i64 = @intCast(c[1]);
        const iz: i64 = @intCast(c[2]);

        var locked_roots: [26]u32 = undefined;
        var n_locked: usize = 0;
        var unlocked_roots: [26]u32 = undefined;
        var n_unlocked: usize = 0;

        // Track steepest-ascent locked neighbor in case `n_locked >= 2`.
        var best_locked_root: u32 = no_dom;
        var best_slope: f64 = -std.math.inf(f64);
        var best_nb_rank: u32 = no_dom;

        for (neighbors_26) |off| {
            const nx_i = ix + off.dx;
            const ny_i = iy + off.dy;
            const nz_i = iz + off.dz;
            if (!grid.inBounds(nx_i, ny_i, nz_i)) continue;
            const ng = grid.flatIndex(@intCast(nx_i), @intCast(ny_i), @intCast(nz_i));
            const nb = voxel_to_dom[ng];
            if (nb == no_dom or !active[nb]) continue;

            const r = ufFind(parent, nb);
            if (locked[r]) {
                var dup = false;
                for (locked_roots[0..n_locked]) |ex| {
                    if (ex == r) {
                        dup = true;
                        break;
                    }
                }
                if (!dup) {
                    locked_roots[n_locked] = r;
                    n_locked += 1;
                }
                const slope = (r_clear[nb] - r_clear[u]) * off.inv_dist_unit;
                if (slope > best_slope or (slope == best_slope and rank[nb] < best_nb_rank)) {
                    best_slope = slope;
                    best_nb_rank = rank[nb];
                    best_locked_root = r;
                }
            } else {
                var dup = false;
                for (unlocked_roots[0..n_unlocked]) |ex| {
                    if (ex == r) {
                        dup = true;
                        break;
                    }
                }
                if (!dup) {
                    unlocked_roots[n_unlocked] = r;
                    n_unlocked += 1;
                }
            }
        }

        if (n_locked == 0) {
            if (n_unlocked == 0) continue;
            // Merge all unlocked roots and `u` into the elder unlocked root.
            var elder_r = unlocked_roots[0];
            var elder_pr = rank[peak[elder_r]];
            for (unlocked_roots[1..n_unlocked]) |r| {
                const pr = rank[peak[r]];
                if (pr < elder_pr) {
                    elder_pr = pr;
                    elder_r = r;
                }
            }
            for (unlocked_roots[0..n_unlocked]) |r| {
                if (r != elder_r) parent[r] = elder_r;
            }
            parent[u] = elder_r;
        } else if (n_locked == 1) {
            const r_lock = locked_roots[0];
            for (unlocked_roots[0..n_unlocked]) |r| parent[r] = r_lock;
            parent[u] = r_lock;
        } else {
            // Two or more locked basins meet at saddle `u`: DO NOT merge!
            // Record widest saddle portal for every distinct pair of locked peaks.
            for (0..n_locked) |ai| {
                const pa = peak[locked_roots[ai]];
                for (ai + 1..n_locked) |bi| {
                    const pb = peak[locked_roots[bi]];
                    const key: PortalKey = if (pa < pb) .{ .a = pa, .b = pb } else .{ .a = pb, .b = pa };
                    const gop = try portal_map.getOrPut(allocator, key);
                    if (!gop.found_existing or
                        r_clear[u] > gop.value_ptr.radius or
                        (r_clear[u] == gop.value_ptr.radius and domain_voxels[u] < domain_voxels[gop.value_ptr.saddle_dom_idx]))
                    {
                        gop.value_ptr.* = .{ .saddle_dom_idx = u, .radius = r_clear[u] };
                    }
                }
            }
            // Attach `u` (and any touching unlocked roots) to steepest-ascent locked basin.
            parent[u] = best_locked_root;
            for (unlocked_roots[0..n_unlocked]) |r| parent[r] = best_locked_root;
        }
    }

    // ===== Collect Sub-Pockets in Canonical Order (ascending seed grid_idx) =====
    var seed_to_sub: std.AutoHashMapUnmanaged(u32, u32) = .empty;
    defer seed_to_sub.deinit(allocator);
    var seed_list: std.ArrayList(u32) = .empty;
    defer seed_list.deinit(allocator);

    for (0..m) |u| {
        const r = ufFind(parent, @intCast(u));
        const p = peak[r];
        const gop = try seed_to_sub.getOrPut(allocator, p);
        if (!gop.found_existing) {
            gop.value_ptr.* = 0; // reassigned after sorting seeds
            try seed_list.append(allocator, p);
        }
    }

    // Sort seeds by ascending domain grid_idx for canonical sub-pocket numbering.
    std.sort.block(u32, seed_list.items, domain_voxels, struct {
        fn lessThan(dv: []const u32, a: u32, b: u32) bool {
            return dv[a] < dv[b];
        }
    }.lessThan);

    const n_sub = seed_list.items.len;
    for (seed_list.items, 0..) |p, si| {
        seed_to_sub.putAssumeCapacity(p, @intCast(si));
    }

    const counts = try allocator.alloc(usize, n_sub);
    defer allocator.free(counts);
    @memset(counts, 0);
    for (0..m) |u| {
        const p = peak[ufFind(parent, @intCast(u))];
        counts[seed_to_sub.get(p).?] += 1;
    }

    const sub_pockets = try allocator.alloc(SubPocket, n_sub);
    errdefer {
        for (sub_pockets) |sp| if (sp.dom_indices.len > 0) allocator.free(sp.dom_indices);
        allocator.free(sub_pockets);
    }
    for (sub_pockets, 0..) |*sp, si| {
        sp.* = .{ .seed_dom_idx = seed_list.items[si], .dom_indices = &.{} };
    }
    for (sub_pockets, counts) |*sp, cnt| {
        sp.dom_indices = try allocator.alloc(u32, cnt);
    }

    const cursors = try allocator.alloc(usize, n_sub);
    defer allocator.free(cursors);
    @memset(cursors, 0);

    // Fill in ascending `u` order (caller passes `domain_voxels` sorted ascending by grid_idx,
    // and we also sort each sub-pocket's `dom_indices` by `domain_voxels[i]` to be unconditional).
    for (0..m) |u| {
        const p = peak[ufFind(parent, @intCast(u))];
        const si = seed_to_sub.get(p).?;
        sub_pockets[si].dom_indices[cursors[si]] = @intCast(u);
        cursors[si] += 1;
    }
    for (sub_pockets) |sp| {
        std.sort.block(u32, sp.dom_indices, domain_voxels, struct {
            fn lessThan(dv: []const u32, a: u32, b: u32) bool {
                return dv[a] < dv[b];
            }
        }.lessThan);
    }

    // Extract sorted portal list.
    var portals_list: std.ArrayList(PortalEdge) = .empty;
    errdefer portals_list.deinit(allocator);
    var pit = portal_map.iterator();
    while (pit.next()) |entry| {
        const sa = seed_to_sub.get(entry.key_ptr.a) orelse continue;
        const sb = seed_to_sub.get(entry.key_ptr.b) orelse continue;
        if (sa == sb) continue;
        try portals_list.append(allocator, .{
            .a = @min(sa, sb),
            .b = @max(sa, sb),
            .saddle_dom_idx = entry.value_ptr.saddle_dom_idx,
            .portal_radius = entry.value_ptr.radius,
        });
    }
    std.sort.block(PortalEdge, portals_list.items, {}, struct {
        fn lessThan(_: void, lhs: PortalEdge, rhs: PortalEdge) bool {
            if (lhs.a != rhs.a) return lhs.a < rhs.a;
            return lhs.b < rhs.b;
        }
    }.lessThan);

    return .{
        .allocator = allocator,
        .sub_pockets = sub_pockets,
        .portals = try portals_list.toOwnedSlice(allocator),
    };
}

// ===== Tests =====

test "watershed: single peak produces 1 sub-pocket and 0 portals" {
    const alloc = std.testing.allocator;
    const grid = vg.VoxelGrid{
        .origin = .{ 0, 0, 0 },
        .spacing = 1.0,
        .nx = 9,
        .ny = 9,
        .nz = 9,
    };
    var dom: std.ArrayList(u32) = .empty;
    defer dom.deinit(alloc);
    var rc: std.ArrayList(f64) = .empty;
    defer rc.deinit(alloc);

    for (1..8) |ix| {
        for (1..8) |iy| {
            for (1..8) |iz| {
                const dx = @as(f64, @floatFromInt(ix)) - 4.0;
                const dy = @as(f64, @floatFromInt(iy)) - 4.0;
                const dz = @as(f64, @floatFromInt(iz)) - 4.0;
                const d = @sqrt(dx * dx + dy * dy + dz * dz);
                if (d <= 3.2) {
                    try dom.append(alloc, @intCast(grid.flatIndex(@intCast(ix), @intCast(iy), @intCast(iz))));
                    try rc.append(alloc, 4.0 - d);
                }
            }
        }
    }

    var res = try decompose(alloc, grid, dom.items, rc.items, .{});
    defer res.deinit();
    try std.testing.expectEqual(@as(usize, 1), res.sub_pockets.len);
    try std.testing.expectEqual(@as(usize, 0), res.portals.len);
    try std.testing.expectEqual(dom.items.len, res.sub_pockets[0].dom_indices.len);
}

test "watershed: two peaks separated by narrow neck split into 2 sub-pockets + 1 portal" {
    const alloc = std.testing.allocator;
    const grid = vg.VoxelGrid{
        .origin = .{ -10.0, -5.0, -5.0 },
        .spacing = 1.0,
        .nx = 21,
        .ny = 11,
        .nz = 11,
    };
    var dom: std.ArrayList(u32) = .empty;
    defer dom.deinit(alloc);
    var rc: std.ArrayList(f64) = .empty;
    defer rc.deinit(alloc);

    // Two spherical chambers at x = -5 (R=4.2) and x = +5 (R=3.8) connected by a neck of radius 1.9 at x = 0.
    for (0..grid.nx) |ix| {
        for (0..grid.ny) |iy| {
            for (0..grid.nz) |iz| {
                const p = grid.voxelCenter(@intCast(ix), @intCast(iy), @intCast(iz));
                const d_a = @sqrt((p[0] + 5.0) * (p[0] + 5.0) + p[1] * p[1] + p[2] * p[2]);
                const d_b = @sqrt((p[0] - 5.0) * (p[0] - 5.0) + p[1] * p[1] + p[2] * p[2]);
                const r_a = 4.2 - d_a;
                const r_b = 3.8 - d_b;
                const r_cyl = if (@abs(p[0]) <= 5.0)
                    (1.9 + 0.05 * p[0] * p[0]) - @sqrt(p[1] * p[1] + p[2] * p[2])
                else
                    -10.0;
                const clear = @max(r_a, @max(r_b, r_cyl));
                if (clear >= 1.25) {
                    try dom.append(alloc, @intCast(grid.flatIndex(@intCast(ix), @intCast(iy), @intCast(iz))));
                    try rc.append(alloc, clear);
                }
            }
        }
    }

    // With splitting disabled (26-CC): 1 merged pocket.
    var merged = try decompose(alloc, grid, dom.items, rc.items, .{ .enable_split = false });
    defer merged.deinit();
    try std.testing.expectEqual(@as(usize, 1), merged.sub_pockets.len);
    try std.testing.expectEqual(@as(usize, 0), merged.portals.len);

    // With persistence splitting enabled: 2 sub-pockets + 1 portal near x=0, r~1.9.
    var split = try decompose(alloc, grid, dom.items, rc.items, .{ .enable_split = true });
    defer split.deinit();
    try std.testing.expectEqual(@as(usize, 2), split.sub_pockets.len);
    try std.testing.expectEqual(@as(usize, 1), split.portals.len);
    try std.testing.expectEqual(dom.items.len, split.sub_pockets[0].dom_indices.len + split.sub_pockets[1].dom_indices.len);
    const saddle_pt = grid.voxelCenterFromIndex(dom.items[split.portals[0].saddle_dom_idx]);
    try std.testing.expect(@abs(saddle_pt[0]) <= 1.5);
    try std.testing.expectApproxEqAbs(@as(f64, 1.9), split.portals[0].portal_radius, 0.25);
}
