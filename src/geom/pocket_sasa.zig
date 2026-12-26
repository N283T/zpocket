//! Pocket-facing solvent accessible surface area (f64), backed by
//! `zbiokit_commons.spatial.Grid` (Lean 4 `ZpocketProofs.any_grid_eq_float`).
//!
//! Preserves every invariant from `proofs/`:
//! - Self-burial is skipped via `Structure.self_index`.
//! - Surrounding-atom search uses identical f64 `dist2 < threshold * threshold`
//!   in both `collectSurroundingAtomsGrid` and brute-force oracle `collectSurroundingAtoms`.
//! - Per-pocket `AtomSasaLog` records writes deterministically and replays in pocket order.

const std = @import("std");
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const thread = commons.thread;
const sv = @import("../model/structure_view.zig");
const candidate = @import("../model/candidate.zig");
const timing_mod = @import("../timing.zig");

const n_points: usize = 100;
const padding: f64 = 1.0;

pub const no_self: u32 = std.math.maxInt(u32);

pub const SasaResult = struct {
    surf_pol: f64,
    surf_apol: f64,
    surf_total: f64,
};

pub const FullSasaResult = struct {
    sasa14: SasaResult,
    sasa22: SasaResult,
    n_abpa: u32,
};

pub const Structure = struct {
    atoms: sv.StructureView,
    sasa_atoms: sv.StructureView,
    sasa_grid: ?*const spatial.Grid,
    self_index: []const u32,
};

fn spherePoints() [n_points][3]f64 {
    @setEvalBranchQuota(10_000);
    var pts: [n_points][3]f64 = undefined;
    const inc = std.math.pi * (3.0 - @sqrt(5.0));
    const off = 2.0 / @as(f64, n_points);
    for (&pts, 0..) |*p, k| {
        const kf: f64 = @floatFromInt(k);
        const y = kf * off - 1.0 + off / 2.0;
        const r = @sqrt(1.0 - y * y);
        const phi = kf * inc;
        p.* = .{ @cos(phi) * r, y, @sin(phi) * r };
    }
    return pts;
}

const unit_points = spherePoints();

/// Index in `sasa_atoms` of each detection atom: identity when both views
/// share the same backing coordinate slice, otherwise matched by
/// (x, y, z, atom_name, auth_seq_id, auth_asym_id).
pub fn selfIndex(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
    sasa_atoms: sv.StructureView,
) ![]u32 {
    const n = atoms.atomCount();
    const out = try allocator.alloc(u32, n);
    errdefer allocator.free(out);
    if (atoms.x.ptr == sasa_atoms.x.ptr and n == sasa_atoms.atomCount()) {
        for (out, 0..) |*o, i| o.* = @intCast(i);
        return out;
    }
    const Key = struct { x: u64, y: u64, z: u64, name: [8]u8, res: i32, chain: [8]u8 };
    const key = struct {
        fn of(d: sv.StructureView, i: usize) Key {
            return .{
                .x = @bitCast(d.x[i]),
                .y = @bitCast(d.y[i]),
                .z = @bitCast(d.z[i]),
                .name = candidate.ShortStr.fromSlice(d.atom_name[i]).data,
                .res = d.auth_seq_id[i],
                .chain = candidate.ShortStr.fromSlice(d.auth_asym_id[i]).data,
            };
        }
    }.of;
    var map: std.AutoHashMapUnmanaged(Key, u32) = .empty;
    defer map.deinit(allocator);
    try map.ensureTotalCapacity(allocator, @intCast(sasa_atoms.atomCount()));
    for (0..sasa_atoms.atomCount()) |j| {
        const gop = map.getOrPutAssumeCapacity(key(sasa_atoms, j));
        if (!gop.found_existing) gop.value_ptr.* = @intCast(j);
    }
    for (out, 0..) |*o, i| o.* = map.get(key(atoms, i)) orelse no_self;
    return out;
}

/// Grid over `sasa_atoms` for the surrounding-atom search, built once per structure.
pub fn buildGrid(
    allocator: std.mem.Allocator,
    sasa_atoms: sv.StructureView,
    spheres: []const candidate.AlphaSphere,
) !?spatial.Grid {
    var reach: f64 = padding;
    for (spheres) |sp| reach = @max(reach, sp.radius + padding);
    const pts = try allocator.alloc([3]f64, sasa_atoms.atomCount());
    defer allocator.free(pts);
    for (pts, 0..) |*p, i| p.* = .{ sasa_atoms.x[i], sasa_atoms.y[i], sasa_atoms.z[i] };
    return spatial.Grid.init(allocator, pts, reach);
}

/// Grid over `sasa_atoms` for generic non-sphere pockets with a fixed neighbor reach.
pub fn buildGridWithReach(
    allocator: std.mem.Allocator,
    sasa_atoms: sv.StructureView,
    reach: f64,
) !?spatial.Grid {
    const pts = try allocator.alloc([3]f64, sasa_atoms.atomCount());
    defer allocator.free(pts);
    for (pts, 0..) |*p, i| p.* = .{ sasa_atoms.x[i], sasa_atoms.y[i], sasa_atoms.z[i] };
    return spatial.Grid.init(allocator, pts, reach);
}

pub const AtomSasaWrite = struct {
    atom: u32,
    value: candidate.AtomSasa,
    full: bool,
};

pub const AtomSasaLog = struct {
    writes: std.ArrayList(AtomSasaWrite) = .empty,

    pub fn deinit(self: *AtomSasaLog, allocator: std.mem.Allocator) void {
        self.writes.deinit(allocator);
    }

    pub fn apply(self: *const AtomSasaLog, atom_sasa: []candidate.AtomSasa) void {
        for (self.writes.items) |wr| {
            if (wr.atom >= atom_sasa.len) continue;
            if (wr.full) {
                atom_sasa[wr.atom] = wr.value;
            } else {
                atom_sasa[wr.atom].abpa_prob = wr.value.abpa_prob;
            }
        }
    }
};

/// Alpha-sphere pocket-facing SASA with both 1.4 A and 2.2 A probes + ABPA count.
pub fn calcPocketSasaFull(
    allocator: std.mem.Allocator,
    structure: Structure,
    spheres: []const candidate.AlphaSphere,
    indices: []const u32,
    log: ?*AtomSasaLog,
    timing: ?*timing_mod.Timing,
) !FullSasaResult {
    const zero: SasaResult = .{ .surf_pol = 0.0, .surf_apol = 0.0, .surf_total = 0.0 };
    if (indices.len == 0) return .{ .sasa14 = zero, .sasa22 = zero, .n_abpa = 0 };
    const atoms = structure.atoms;
    var lap = timing_mod.Lap.start(timing);

    const unique_atoms = try uniqueAtoms(allocator, spheres, indices);
    defer allocator.free(unique_atoms);

    const sa_list = if (structure.sasa_grid) |g|
        try collectSurroundingAtomsGrid(allocator, spheres, indices, structure.sasa_atoms, g)
    else
        try collectSurroundingAtoms(allocator, spheres, indices, structure.sasa_atoms);
    defer allocator.free(sa_list);
    lap.mark(.desc_sasa_surrounding);

    var near_spheres: std.ArrayList(u32) = .empty;
    defer near_spheres.deinit(allocator);

    const area14 = try allocator.alloc(f64, unique_atoms.len);
    defer allocator.free(area14);
    const prob14 = try allocator.alloc(f64, unique_atoms.len);
    defer allocator.free(prob14);

    var s14: SasaResult = zero;
    for (unique_atoms, area14, prob14) |atom_idx, *area, *prob| {
        const r = try atomSasa(allocator, structure, spheres, indices, sa_list, &near_spheres, atom_idx, 1.4);
        area.* = r.area;
        prob.* = r.abpa_prob;
        if (log) |l| try l.writes.append(allocator, .{ .atom = atom_idx, .value = .{ .abpa_prob = r.abpa_prob }, .full = false });
        addArea(&s14, atoms.is_polar[atom_idx], r.area);
    }
    lap.mark(.desc_sasa14);

    var s22: SasaResult = zero;
    var n_abpa: u32 = 0;
    for (unique_atoms, area14, prob14) |atom_idx, a14, p14| {
        const r = try atomSasa(allocator, structure, spheres, indices, sa_list, &near_spheres, atom_idx, 2.2);
        const polar = atoms.is_polar[atom_idx];
        if (polar and r.area < a14 and a14 <= 10.0 and r.area >= 0.0) {
            n_abpa += 1;
            if (log) |l| try l.writes.append(allocator, .{
                .atom = atom_idx,
                .value = .{ .a0 = a14, .abpa_prob = p14, .abpa = true },
                .full = true,
            });
        }
        addArea(&s22, polar, r.area);
    }
    lap.mark(.desc_sasa22);

    return .{ .sasa14 = s14, .sasa22 = s22, .n_abpa = n_abpa };
}

/// Detector-agnostic pocket SASA over explicit `lining_atoms` (1.4 A and 2.2 A probes),
/// counting test points that are exposed to solvent (unburied by neighboring atoms).
pub fn calcLiningSasaFull(
    allocator: std.mem.Allocator,
    structure: Structure,
    lining_atoms: []const u32,
) !FullSasaResult {
    const zero: SasaResult = .{ .surf_pol = 0.0, .surf_apol = 0.0, .surf_total = 0.0 };
    if (lining_atoms.len == 0) return .{ .sasa14 = zero, .sasa22 = zero, .n_abpa = 0 };

    const atoms = structure.atoms;
    const sasa_atoms = structure.sasa_atoms;

    var s14: SasaResult = zero;
    var s22: SasaResult = zero;
    var n_abpa: u32 = 0;

    var nbrs: std.ArrayList(u32) = .empty;
    defer nbrs.deinit(allocator);

    for (lining_atoms) |ai| {
        if (ai >= atoms.atomCount()) continue;
        const self = structure.self_index[ai];
        const a = atoms.pos(ai);
        const max_cutoff = atoms.vdw_radius[ai] + 2.2 + 2.5; // generous neighbor reach

        nbrs.clearRetainingCapacity();
        if (structure.sasa_grid) |g| {
            if (max_cutoff <= g.reach) {
                if (g.neighbors(a)) |it_const| {
                    var it = it_const;
                    while (it.next()) |j| {
                        if (j == self or sasa_atoms.element[j] == 1) continue;
                        if (dist2(a, sasa_atoms.pos(j)) < max_cutoff * max_cutoff) {
                            try nbrs.append(allocator, j);
                        }
                    }
                } else {
                    for (0..sasa_atoms.atomCount()) |j| {
                        if (j == self or sasa_atoms.element[j] == 1) continue;
                        if (dist2(a, sasa_atoms.pos(j)) < max_cutoff * max_cutoff) {
                            try nbrs.append(allocator, @intCast(j));
                        }
                    }
                }
            } else {
                for (0..sasa_atoms.atomCount()) |j| {
                    if (j == self or sasa_atoms.element[j] == 1) continue;
                    if (dist2(a, sasa_atoms.pos(j)) < max_cutoff * max_cutoff) {
                        try nbrs.append(allocator, @intCast(j));
                    }
                }
            }
        } else {
            for (0..sasa_atoms.atomCount()) |j| {
                if (j == self or sasa_atoms.element[j] == 1) continue;
                if (dist2(a, sasa_atoms.pos(j)) < max_cutoff * max_cutoff) {
                    try nbrs.append(allocator, @intCast(j));
                }
            }
        }

        const a14 = singleAtomExposedArea(a, atoms.vdw_radius[ai], 1.4, sasa_atoms, nbrs.items);
        const a22 = singleAtomExposedArea(a, atoms.vdw_radius[ai], 2.2, sasa_atoms, nbrs.items);
        const polar = atoms.is_polar[ai];
        addArea(&s14, polar, a14);
        addArea(&s22, polar, a22);
        if (polar and a22 < a14 and a14 <= 10.0 and a22 >= 0.0) n_abpa += 1;
    }

    return .{ .sasa14 = s14, .sasa22 = s22, .n_abpa = n_abpa };
}

/// Deterministic parallel total protein SASA (1.4 A probe, heavy atoms only) in A^2.
/// Sums per-atom areas in canonical index order so output is bit-identical across thread counts.
pub fn calcProteinSasa(
    allocator: std.mem.Allocator,
    structure: Structure,
    n_threads: u32,
) !f64 {
    const n = structure.atoms.atomCount();
    if (n == 0) return 0.0;

    const areas = try allocator.alloc(f64, n);
    defer allocator.free(areas);
    @memset(areas, 0.0);

    const Ctx = struct {
        structure: Structure,
        areas: []f64,

        fn run(ctx: @This(), start: usize, end: usize) void {
            const atoms = ctx.structure.atoms;
            const sasa_atoms = ctx.structure.sasa_atoms;
            var stack_nbrs: [256]u32 = undefined;

            for (start..end) |ai| {
                if (atoms.element[ai] == 1) continue;
                const self = ctx.structure.self_index[ai];
                const a = atoms.pos(ai);
                const r_i = atoms.vdw_radius[ai] + 1.4;
                const max_cutoff = r_i + 1.4 + 2.5;
                const max_cut2 = max_cutoff * max_cutoff;

                var nb_len: usize = 0;
                var overflow = false;
                if (ctx.structure.sasa_grid) |g| {
                    if (max_cutoff <= g.reach) {
                        if (g.neighbors(a)) |it_const| {
                            var it = it_const;
                            while (it.next()) |j| {
                                if (j == self or sasa_atoms.element[j] == 1) continue;
                                if (dist2(a, sasa_atoms.pos(j)) < max_cut2) {
                                    if (nb_len < stack_nbrs.len) {
                                        stack_nbrs[nb_len] = j;
                                        nb_len += 1;
                                    } else {
                                        overflow = true;
                                    }
                                }
                            }
                        } else {
                            overflow = true;
                        }
                    } else {
                        overflow = true;
                    }
                } else {
                    for (0..sasa_atoms.atomCount()) |j| {
                        if (j == self or sasa_atoms.element[j] == 1) continue;
                        if (dist2(a, sasa_atoms.pos(j)) < max_cut2) {
                            if (nb_len < stack_nbrs.len) {
                                stack_nbrs[nb_len] = @intCast(j);
                                nb_len += 1;
                            } else {
                                overflow = true;
                            }
                        }
                    }
                }

                if (!overflow) {
                    ctx.areas[ai] = singleAtomExposedArea(a, atoms.vdw_radius[ai], 1.4, sasa_atoms, stack_nbrs[0..nb_len]);
                } else {
                    // Rare ultra-dense fallback: scan all atoms directly.
                    var n_exposed: u32 = 0;
                    for (unit_points) |u| {
                        const t = [3]f64{ a[0] + u[0] * r_i, a[1] + u[1] * r_i, a[2] + u[2] * r_i };
                        const buried = for (0..sasa_atoms.atomCount()) |j| {
                            if (j == self or sasa_atoms.element[j] == 1) continue;
                            const e = sasa_atoms.vdw_radius[j] + 1.4;
                            if (dist2(t, sasa_atoms.pos(j)) < e * e) break true;
                        } else false;
                        if (!buried) n_exposed += 1;
                    }
                    ctx.areas[ai] = 4.0 * std.math.pi * r_i * r_i / @as(f64, n_points) * @as(f64, @floatFromInt(n_exposed));
                }
            }
        }
    };

    try thread.parallelForRange(allocator, n, .{
        .n_threads = @max(1, n_threads),
        .min_items_per_thread = 32,
    }, Ctx{
        .structure = structure,
        .areas = areas,
    }, Ctx.run);

    var total: f64 = 0.0;
    for (areas) |a| total += a;
    return total;
}

/// Count unique residues in `atoms` keyed by `(auth_asym_id, auth_seq_id, ins_code)`.
pub fn countUniqueResidues(allocator: std.mem.Allocator, atoms: sv.StructureView) !u32 {
    const Key = struct { chain: [8]u8, seq: i32, ins: u8 };
    var seen: std.AutoHashMapUnmanaged(Key, void) = .empty;
    defer seen.deinit(allocator);
    for (0..atoms.atomCount()) |i| {
        const k: Key = .{
            .chain = candidate.ShortStr.fromSlice(atoms.auth_asym_id[i]).data,
            .seq = atoms.auth_seq_id[i],
            .ins = atoms.ins_code[i],
        };
        try seen.put(allocator, k, {});
    }
    return @intCast(seen.count());
}

fn singleAtomExposedArea(
    a: [3]f64,
    vdw: f64,
    probe: f64,
    sasa_atoms: sv.StructureView,
    nbrs: []const u32,
) f64 {
    const expanded = vdw + probe;
    var n_exposed: u32 = 0;
    for (unit_points) |u| {
        const t = [3]f64{ a[0] + u[0] * expanded, a[1] + u[1] * expanded, a[2] + u[2] * expanded };
        const buried = for (nbrs) |j| {
            const e = sasa_atoms.vdw_radius[j] + probe;
            if (dist2(t, sasa_atoms.pos(j)) < e * e) break true;
        } else false;
        if (!buried) n_exposed += 1;
    }
    return 4.0 * std.math.pi * expanded * expanded / @as(f64, n_points) * @as(f64, @floatFromInt(n_exposed));
}

fn addArea(s: *SasaResult, polar: bool, area: f64) void {
    if (polar) s.surf_pol += area else s.surf_apol += area;
    s.surf_total = s.surf_pol + s.surf_apol;
}

fn uniqueAtoms(allocator: std.mem.Allocator, spheres: []const candidate.AlphaSphere, indices: []const u32) ![]u32 {
    var list = try allocator.alloc(u32, indices.len * 4);
    errdefer allocator.free(list);
    for (indices, 0..) |idx, i| @memcpy(list[4 * i ..][0..4], &spheres[idx].neighbor_atoms);
    std.mem.sort(u32, list, {}, std.sort.asc(u32));
    var n: usize = 0;
    for (list) |a| {
        if (n > 0 and list[n - 1] == a) continue;
        list[n] = a;
        n += 1;
    }
    return allocator.realloc(list, n);
}

const AtomSasaCalc = struct {
    area: f64,
    abpa_prob: f64,
};

fn atomSasa(
    allocator: std.mem.Allocator,
    structure: Structure,
    spheres: []const candidate.AlphaSphere,
    indices: []const u32,
    sa_list: []const u32,
    near_spheres: *std.ArrayList(u32),
    atom_idx: u32,
    probe_radius: f64,
) !AtomSasaCalc {
    const atoms = structure.atoms;
    const sasa_atoms = structure.sasa_atoms;
    const self = structure.self_index[atom_idx];
    const a = [3]f64{ atoms.x[atom_idx], atoms.y[atom_idx], atoms.z[atom_idx] };
    const expanded = atoms.vdw_radius[atom_idx] + probe_radius;

    near_spheres.clearRetainingCapacity();
    for (indices) |sphere_idx| {
        if (std.mem.indexOfScalar(u32, &spheres[sphere_idx].neighbor_atoms, atom_idx) != null) {
            try near_spheres.append(allocator, sphere_idx);
        }
    }

    var n_exposed: u32 = 0;
    var n_apol_burying: u32 = 0;
    var n_pol_burying: u32 = 0;
    for (unit_points) |u| {
        const t = [3]f64{ a[0] + u[0] * expanded, a[1] + u[1] * expanded, a[2] + u[2] * expanded };

        const facing = for (near_spheres.items) |sphere_idx| {
            const s = &spheres[sphere_idx];
            if (dist2(t, s.center) <= s.radius * s.radius) break true;
        } else false;
        if (!facing) continue;

        const burier = for (sa_list) |sa_idx| {
            if (sa_idx == self) continue;
            const e = sasa_atoms.vdw_radius[sa_idx] + probe_radius;
            if (dist2(t, .{ sasa_atoms.x[sa_idx], sasa_atoms.y[sa_idx], sasa_atoms.z[sa_idx] }) < e * e) break sa_idx;
        } else null;
        if (burier) |b| {
            if (sasa_atoms.is_polar[b]) n_pol_burying += 1 else n_apol_burying += 1;
        } else {
            n_exposed += 1;
        }
    }

    const area = 4.0 * std.math.pi * expanded * expanded / @as(f64, n_points) * @as(f64, @floatFromInt(n_exposed));
    const n_burying = n_apol_burying + n_pol_burying;
    const abpa_prob: f64 = if (n_burying > 0)
        @as(f64, @floatFromInt(n_apol_burying)) / @as(f64, @floatFromInt(n_burying))
    else
        0.0;
    return .{ .area = area, .abpa_prob = abpa_prob };
}

inline fn dist2(p: [3]f64, q: [3]f64) f64 {
    const dx = p[0] - q[0];
    const dy = p[1] - q[1];
    const dz = p[2] - q[2];
    return dx * dx + dy * dy + dz * dz;
}

/// Exact test expression shared by brute-force and grid surrounding-atom scans
/// (`ZpocketProofs.any_grid_eq_float`, `filter_filter_of_imp`).
inline fn surrounds(atoms: sv.StructureView, ai: u32, c: [3]f64, threshold: f64) bool {
    if (atoms.element[ai] == 1) return false;
    return dist2(.{ atoms.x[ai], atoms.y[ai], atoms.z[ai] }, c) < threshold * threshold;
}

fn collectSurroundingAtoms(
    allocator: std.mem.Allocator,
    spheres: []const candidate.AlphaSphere,
    indices: []const u32,
    atoms: sv.StructureView,
) ![]u32 {
    var found: std.ArrayList(u32) = .empty;
    defer found.deinit(allocator);
    for (0..atoms.atomCount()) |ai| {
        for (indices) |idx| {
            const s = &spheres[idx];
            if (surrounds(atoms, @intCast(ai), s.center, s.radius + padding)) {
                try found.append(allocator, @intCast(ai));
                break;
            }
        }
    }
    return found.toOwnedSlice(allocator);
}

fn collectSurroundingAtomsGrid(
    allocator: std.mem.Allocator,
    spheres: []const candidate.AlphaSphere,
    indices: []const u32,
    atoms: sv.StructureView,
    grid: *const spatial.Grid,
) ![]u32 {
    var found: std.ArrayList(u32) = .empty;
    defer found.deinit(allocator);

    for (indices) |idx| {
        const s = &spheres[idx];
        const threshold = s.radius + padding;
        std.debug.assert(threshold <= grid.reach);
        if (grid.neighbors(s.center)) |it_const| {
            var it = it_const;
            while (it.next()) |ai| {
                if (surrounds(atoms, ai, s.center, threshold)) try found.append(allocator, ai);
            }
        } else {
            for (0..atoms.atomCount()) |ai| {
                if (surrounds(atoms, @intCast(ai), s.center, threshold)) try found.append(allocator, @intCast(ai));
            }
        }
    }

    std.mem.sort(u32, found.items, {}, std.sort.asc(u32));
    var n: usize = 0;
    for (found.items) |ai| {
        if (n > 0 and found.items[n - 1] == ai) continue;
        found.items[n] = ai;
        n += 1;
    }
    found.shrinkRetainingCapacity(n);
    return found.toOwnedSlice(allocator);
}

// ===== Tests =====

const testing = std.testing;

fn makeSasaTestAtoms(allocator: std.mem.Allocator, n: usize) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(allocator);
    try b.ensureTotalCapacity(allocator, n);
    for (0..n) |i| {
        try b.append(allocator, .{
            .x = 0.0,
            .y = 0.0,
            .z = 0.0,
            .vdw_radius = 1.7,
            .bfactor = 0.0,
            .element = 6,
            .is_polar = false,
            .atom_name = "CA",
            .comp_id = "ALA",
            .label_asym_id = "A",
            .label_seq_id = @intCast(i + 1),
            .auth_asym_id = "A",
            .auth_seq_id = @intCast(i),
        });
    }
    return b.toOwned(allocator);
}

fn sphere(c: [3]f64, r: f64, n: [4]u32) candidate.AlphaSphere {
    return .{ .center = c, .radius = r, .neighbor_atoms = n, .is_apolar = false };
}

test "pocket_sasa: lone atom is not buried by itself" {
    var owned = try makeSasaTestAtoms(testing.allocator, 1);
    defer owned.deinit();
    const v = owned.view();
    const spheres = [_]candidate.AlphaSphere{sphere(.{ 0.5, 0, 0 }, 6.0, .{ 0, 0, 0, 0 })};
    const r = try calcPocketSasaFull(testing.allocator, .{ .atoms = v, .sasa_atoms = v, .sasa_grid = null, .self_index = &.{0} }, &spheres, &.{0}, null, null);
    const e14 = 1.7 + 1.4;
    const e22 = 1.7 + 2.2;
    try testing.expectApproxEqRel(4.0 * std.math.pi * e14 * e14, r.sasa14.surf_apol, 1e-12);
    try testing.expectApproxEqRel(4.0 * std.math.pi * e22 * e22, r.sasa22.surf_apol, 1e-12);
}

test "pocket_sasa: grid matches brute-force scan bit-for-bit" {
    const allocator = testing.allocator;
    var prng = std.Random.DefaultPrng.init(23);
    const rng = prng.random();
    const n = 300;
    var owned = try makeSasaTestAtoms(allocator, n);
    defer owned.deinit();
    for (0..n) |i| {
        owned.x[i] = rng.float(f64) * 18.0;
        owned.y[i] = rng.float(f64) * 18.0;
        owned.z[i] = rng.float(f64) * 18.0;
        owned.vdw_radius[i] = 1.5 + rng.float(f64) * 0.4;
        owned.is_polar[i] = i % 3 == 0;
        if (i % 17 == 0) owned.element[i] = 1;
    }
    const v = owned.view();
    var spheres: [60]candidate.AlphaSphere = undefined;
    for (&spheres) |*sp| {
        const a = rng.uintLessThan(u32, n - 4);
        sp.* = sphere(.{ v.x[a] + 1.0, v.y[a] - 0.5, v.z[a] + 0.7 }, 3.4 + rng.float(f64) * 2.8, .{ a, a + 1, a + 2, a + 3 });
    }
    var indices: [40]u32 = undefined;
    for (&indices, 0..) |*x, i| x.* = @intCast(i + 10);
    const si = try selfIndex(allocator, v, v);
    defer allocator.free(si);

    var grid = (try buildGrid(allocator, v, &spheres)).?;
    defer grid.deinit(allocator);
    var log_grid: AtomSasaLog = .{};
    defer log_grid.deinit(allocator);
    var log_full: AtomSasaLog = .{};
    defer log_full.deinit(allocator);
    const with_grid = try calcPocketSasaFull(allocator, .{ .atoms = v, .sasa_atoms = v, .sasa_grid = &grid, .self_index = si }, &spheres, &indices, &log_grid, null);
    const full = try calcPocketSasaFull(allocator, .{ .atoms = v, .sasa_atoms = v, .sasa_grid = null, .self_index = si }, &spheres, &indices, &log_full, null);
    try testing.expect(full.sasa14.surf_total > 0.0);
    try testing.expectEqual(full, with_grid);
    try testing.expectEqualSlices(AtomSasaWrite, log_full.writes.items, log_grid.writes.items);
}
