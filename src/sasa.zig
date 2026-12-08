//! Pocket-facing solvent accessible surface area (fpocket's `set_ASA()`,
//! asa.c), in f64.
//!
//! For each atom in contact with a pocket's alpha spheres:
//!   - 100 test points on a golden-spiral sphere of radius vdW + probe;
//!   - a point counts only if it lies inside one of the pocket's alpha
//!     spheres that has this atom as a Delaunay neighbour (the surface that
//!     faces the pocket, fpocket's `vrefburried` check);
//!   - it is exposed unless another surrounding atom's probe-expanded sphere
//!     contains it.
//! Two probe radii are used: 1.4 A and 2.2 A.
//!
//! Difference from fpocket: fpocket means to skip the atom itself in the
//! burial check (`a != cura`), but compares pointers into two different
//! atom lists, so the skip never fires and every test point, which lies
//! exactly on the atom's own expanded sphere, is "buried" by the atom
//! itself about half of the time, depending on rounding. Here the atom
//! itself is skipped (`Structure.self_index`).

const std = @import("std");
const types = @import("types.zig");
const timing_mod = @import("timing.zig");
const spatial = @import("spatial.zig");

/// Number of test points on each atom's sphere.
const n_points: usize = 100;

/// Padding of the surrounding-atom selection (A): an atom surrounds a pocket
/// if it is within `radius + padding` of one of its alpha sphere centres.
const padding: f64 = 1.0;

/// Marks a detection atom with no counterpart in the surrounding atoms.
pub const no_self: u32 = std.math.maxInt(u32);

// ===== Public types =====

/// Result of SASA calculation for a single probe radius.
pub const SasaResult = struct {
    /// Polar van der Waals SASA (atoms where is_polar == true).
    surf_pol: f64,
    /// Apolar van der Waals SASA (atoms where is_polar == false).
    surf_apol: f64,
    /// Total SASA (surf_pol + surf_apol).
    surf_total: f64,
};

/// Combined SASA result for both 1.4 A and 2.2 A probes.
pub const FullSasaResult = struct {
    sasa14: SasaResult,
    sasa22: SasaResult,
    /// Number of Alpha Binding Pocket Atoms.
    n_abpa: u32,
};

/// The structure-wide inputs of the SASA calculation, shared by all pockets.
pub const Structure = struct {
    /// Detection atoms; the atoms whose SASA is computed index into these.
    atoms: types.AtomData,
    /// Surrounding atoms for the burial check (ATOM + non-water HETATM,
    /// fpocket's pdb_w_lig).
    sasa_atoms: types.AtomData,
    /// Grid over `sasa_atoms` (see `buildGrid`); null scans all atoms.
    sasa_grid: ?*const spatial.Grid,
    /// For each detection atom, its index in `sasa_atoms` (`no_self` if
    /// absent); see `selfIndex`.
    self_index: []const u32,
};

/// Unit-sphere test points: fpocket's golden spiral
/// (`get_points_on_sphere()`), computed in f64.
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

/// Index in `sasa_atoms` of each detection atom: the surrounding atom with
/// the same coordinates, atom name, residue number and chain. When both
/// lists are the same data, the identity.
pub fn selfIndex(
    allocator: std.mem.Allocator,
    atoms: types.AtomData,
    sasa_atoms: types.AtomData,
) ![]u32 {
    const n = atoms.atomCount();
    const out = try allocator.alloc(u32, n);
    errdefer allocator.free(out);
    if (atoms.x.ptr == sasa_atoms.x.ptr and n == sasa_atoms.atomCount()) {
        for (out, 0..) |*o, i| o.* = @intCast(i);
        return out;
    }
    const Key = struct { x: u64, y: u64, z: u64, name: [4]u8, res: i32, chain: [4]u8 };
    const key = struct {
        fn of(d: types.AtomData, i: usize) Key {
            return .{
                .x = @bitCast(d.x[i]),
                .y = @bitCast(d.y[i]),
                .z = @bitCast(d.z[i]),
                .name = d.atom_name[i].data,
                .res = d.residue_num[i],
                .chain = d.chain_id[i].data,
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

/// Grid over `sasa_atoms` for the surrounding-atom search, built once per
/// structure. Its reach is the largest accept distance `radius + padding`
/// over `spheres`, so it serves every pocket. Null if no proven grid exists
/// (see `spatial.Grid`).
pub fn buildGrid(
    allocator: std.mem.Allocator,
    sasa_atoms: types.AtomData,
    spheres: []const types.AlphaSphere,
) !?spatial.Grid {
    var reach: f64 = padding;
    for (spheres) |sp| reach = @max(reach, sp.radius + padding);
    const pts = try allocator.alloc([3]f64, sasa_atoms.atomCount());
    defer allocator.free(pts);
    for (pts, 0..) |*p, i| p.* = .{ sasa_atoms.x[i], sasa_atoms.y[i], sasa_atoms.z[i] };
    return spatial.Grid.init(allocator, pts, reach);
}

/// One write of a pocket into the per-atom SASA table.
pub const AtomSasaWrite = struct {
    atom: u32,
    value: types.AtomSasa,
    /// Replace the whole record; otherwise only `abpa_prob` is written.
    full: bool,
};

/// The per-atom SASA writes of one pocket, in the order the sequential
/// code makes them. Pockets write to shared atoms, so each pocket logs its
/// writes and the logs are applied in pocket order (`apply`), which gives
/// the same table whichever order the pockets were computed in.
pub const AtomSasaLog = struct {
    writes: std.ArrayList(AtomSasaWrite) = .empty,

    pub fn deinit(self: *AtomSasaLog, allocator: std.mem.Allocator) void {
        self.writes.deinit(allocator);
    }

    /// Replay the writes onto `atom_sasa`. Atoms outside it are skipped.
    pub fn apply(self: *const AtomSasaLog, atom_sasa: []types.AtomSasa) void {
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

/// Pocket-facing SASA with both probes (1.4 A, 2.2 A) and the per-atom
/// ABPA data (fpocket's `set_ASA()`).
///
/// ABPA condition (fpocket asa.c:390-392): a polar atom with
/// area22 < area14 <= 10 and area22 >= 0. Each pocket overwrites the ABPA
/// probability of all its atoms (1.4 A pass) and the full record of its
/// ABPA atoms; these writes are appended to `log` (if given), in order.
pub fn calcPocketSasaFull(
    allocator: std.mem.Allocator,
    structure: Structure,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    log: ?*AtomSasaLog,
    timing: ?*timing_mod.Timing,
) !FullSasaResult {
    const zero: SasaResult = .{ .surf_pol = 0.0, .surf_apol = 0.0, .surf_total = 0.0 };
    if (indices.len == 0) return .{ .sasa14 = zero, .sasa22 = zero, .n_abpa = 0 };
    const atoms = structure.atoms;
    var lap = timing_mod.Lap.start(timing);

    // Atoms in contact: the Delaunay neighbours of the pocket's spheres.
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

fn addArea(s: *SasaResult, polar: bool, area: f64) void {
    if (polar) s.surf_pol += area else s.surf_apol += area;
    s.surf_total = s.surf_pol + s.surf_apol;
}

/// The Delaunay neighbours of the pocket's spheres, ascending, unique.
fn uniqueAtoms(allocator: std.mem.Allocator, spheres: []const types.AlphaSphere, indices: []const u32) ![]u32 {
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
    /// Proportion of apolar atoms among those burying this atom's test
    /// points (fpocket's abpa_sourrounding_prob).
    abpa_prob: f64,
};

/// Pocket-facing SASA of one atom with one probe radius.
fn atomSasa(
    allocator: std.mem.Allocator,
    structure: Structure,
    spheres: []const types.AlphaSphere,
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

    // The pocket spheres that have this atom as a Delaunay neighbour: the
    // only ones the pocket-facing check looks at.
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

        // Pocket-facing: inside one of the atom's alpha spheres.
        const facing = for (near_spheres.items) |sphere_idx| {
            const s = &spheres[sphere_idx];
            if (dist2(t, s.center) <= s.radius * s.radius) break true;
        } else false;
        if (!facing) continue;

        // Buried by another surrounding atom (the first one decides the
        // polarity that is counted, fpocket asa.c:314-327).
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

// ===== Surrounding atoms =====

/// The test of the surrounding-atom search: is heavy atom `ai` within
/// `threshold` of the sphere centre `c` (fpocket's
/// get_surrounding_atoms_idx())? The one expression used by the full scan
/// and the grid scan.
inline fn surrounds(atoms: types.AtomData, ai: u32, c: [3]f64, threshold: f64) bool {
    if (atoms.element[ai] == 1) return false;
    return dist2(.{ atoms.x[ai], atoms.y[ai], atoms.z[ai] }, c) < threshold * threshold;
}

/// All heavy atoms within `radius + padding` of any pocket sphere centre,
/// ascending. The full scan.
fn collectSurroundingAtoms(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    atoms: types.AtomData,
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

/// `collectSurroundingAtoms` through the grid: the same test on the atoms
/// of the 27 cells around each sphere centre, then sorted and deduplicated.
///
/// The grid's reach is at least every sphere's `radius + padding`
/// (`buildGrid`), so every atom the test accepts is among the candidates
/// (`ZpocketProofs.any_grid_eq_float`, f64 distances), and the result, a
/// set, equals the full scan (`ZpocketProofs.filter_filter_of_imp`).
fn collectSurroundingAtomsGrid(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    atoms: types.AtomData,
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
            // Outside the grid's proven box: scan all atoms for this sphere.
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

fn makeSasaTestAtoms(allocator: std.mem.Allocator, n: usize) !types.AtomData {
    var data = types.AtomData{
        .x = try allocator.alloc(f64, n),
        .y = try allocator.alloc(f64, n),
        .z = try allocator.alloc(f64, n),
        .vdw_radius = try allocator.alloc(f64, n),
        .bfactor = try allocator.alloc(f64, n),
        .atom_name = try allocator.alloc(types.FixedString4, n),
        .residue_name = try allocator.alloc(types.FixedString5, n),
        .chain_id = try allocator.alloc(types.FixedString4, n),
        .residue_num = try allocator.alloc(i32, n),
        .element = try allocator.alloc(u8, n),
        .is_polar = try allocator.alloc(bool, n),
        .allocator = allocator,
    };
    for (0..n) |i| {
        data.x[i] = 0.0;
        data.y[i] = 0.0;
        data.z[i] = 0.0;
        data.vdw_radius[i] = 1.7;
        data.bfactor[i] = 0.0;
        data.atom_name[i] = types.FixedString4.fromSlice("CA");
        data.residue_name[i] = types.FixedString5.fromSlice("ALA");
        data.chain_id[i] = types.FixedString4.fromSlice("A");
        data.residue_num[i] = @intCast(i);
        data.element[i] = 6;
        data.is_polar[i] = false;
    }
    return data;
}

/// Structure over `atoms` used both as detection and surrounding atoms.
fn testStructure(atoms: types.AtomData, self_index: []const u32, grid: ?*const spatial.Grid) Structure {
    return .{ .atoms = atoms, .sasa_atoms = atoms, .sasa_grid = grid, .self_index = self_index };
}

fn sphere(c: [3]f64, r: f64, n: [4]u32) types.AlphaSphere {
    return .{ .center = c, .radius = r, .neighbor_atoms = n, .is_apolar = false };
}

test "spherePoints: 100 unit vectors" {
    for (unit_points) |p| {
        try testing.expectApproxEqAbs(1.0, @sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]), 1e-12);
    }
}

test "calcPocketSasaFull: empty pocket" {
    var atoms = try makeSasaTestAtoms(testing.allocator, 1);
    defer atoms.deinit();
    const r = try calcPocketSasaFull(testing.allocator, testStructure(atoms, &.{0}, null), &.{}, &.{}, null, null);
    try testing.expectEqual(@as(f64, 0.0), r.sasa14.surf_total);
    try testing.expectEqual(@as(u32, 0), r.n_abpa);
}

test "calcPocketSasaFull: a lone atom is not buried by itself" {
    // One atom inside a large alpha sphere: every test point faces the
    // pocket and nothing else is around, so the whole expanded sphere is
    // exposed. (fpocket counts the atom itself as burying about half.)
    var atoms = try makeSasaTestAtoms(testing.allocator, 1);
    defer atoms.deinit();
    const spheres = [_]types.AlphaSphere{sphere(.{ 0.5, 0, 0 }, 6.0, .{ 0, 0, 0, 0 })};
    const r = try calcPocketSasaFull(testing.allocator, testStructure(atoms, &.{0}, null), &spheres, &.{0}, null, null);
    const e14 = 1.7 + 1.4;
    const e22 = 1.7 + 2.2;
    try testing.expectApproxEqRel(4.0 * std.math.pi * e14 * e14, r.sasa14.surf_apol, 1e-12);
    try testing.expectApproxEqRel(4.0 * std.math.pi * e22 * e22, r.sasa22.surf_apol, 1e-12);
    try testing.expectEqual(@as(f64, 0.0), r.sasa14.surf_pol);

    // Without the self skip (no counterpart in the surrounding atoms is the
    // same as a different atom at the same place): half or so is buried.
    var other = try makeSasaTestAtoms(testing.allocator, 1);
    defer other.deinit();
    const r2 = try calcPocketSasaFull(testing.allocator, .{ .atoms = atoms, .sasa_atoms = other, .sasa_grid = null, .self_index = &.{no_self} }, &spheres, &.{0}, null, null);
    try testing.expect(r2.sasa14.surf_apol < r.sasa14.surf_apol);
}

test "calcPocketSasaFull: only the pocket-facing part counts" {
    // A small alpha sphere touching one side of the atom.
    var atoms = try makeSasaTestAtoms(testing.allocator, 1);
    defer atoms.deinit();
    const spheres = [_]types.AlphaSphere{sphere(.{ 4.0, 0, 0 }, 3.4, .{ 0, 0, 0, 0 })};
    const r = try calcPocketSasaFull(testing.allocator, testStructure(atoms, &.{0}, null), &spheres, &.{0}, null, null);
    const e14 = 1.7 + 1.4;
    try testing.expect(r.sasa14.surf_apol > 0.0);
    try testing.expect(r.sasa14.surf_apol < 0.5 * 4.0 * std.math.pi * e14 * e14);
}

test "calcPocketSasaFull: a neighbour buries part of the surface, polarity goes to surf_pol" {
    var atoms = try makeSasaTestAtoms(testing.allocator, 2);
    defer atoms.deinit();
    atoms.x[1] = 2.0;
    atoms.is_polar[0] = true;
    const spheres = [_]types.AlphaSphere{sphere(.{ 1.0, 0, 0 }, 6.0, .{ 0, 1, 0, 1 })};
    const alone = [_]types.AlphaSphere{sphere(.{ 1.0, 0, 0 }, 6.0, .{ 0, 0, 0, 0 })};
    var lone = try makeSasaTestAtoms(testing.allocator, 1);
    defer lone.deinit();
    lone.is_polar[0] = true;
    const r = try calcPocketSasaFull(testing.allocator, testStructure(atoms, &.{ 0, 1 }, null), &spheres, &.{0}, null, null);
    const r_lone = try calcPocketSasaFull(testing.allocator, testStructure(lone, &.{0}, null), &alone, &.{0}, null, null);
    try testing.expect(r.sasa14.surf_pol > 0.0);
    try testing.expect(r.sasa14.surf_pol < r_lone.sasa14.surf_pol);
    try testing.expect(r.sasa14.surf_apol > 0.0);
}

test "selfIndex: identity, matching across lists, missing atoms" {
    const allocator = testing.allocator;
    var atoms = try makeSasaTestAtoms(allocator, 3);
    defer atoms.deinit();
    for (0..3) |i| atoms.x[i] = @floatFromInt(i);
    const same = try selfIndex(allocator, atoms, atoms);
    defer allocator.free(same);
    try testing.expectEqualSlices(u32, &.{ 0, 1, 2 }, same);

    // Surrounding atoms: a ligand atom first, then atoms 2 and 0.
    var sa = try makeSasaTestAtoms(allocator, 3);
    defer sa.deinit();
    sa.x[0] = 9.0;
    sa.residue_num[0] = 99;
    sa.x[1] = 2.0;
    sa.residue_num[1] = 2;
    sa.x[2] = 0.0;
    sa.residue_num[2] = 0;
    const idx = try selfIndex(allocator, atoms, sa);
    defer allocator.free(idx);
    try testing.expectEqualSlices(u32, &.{ 2, no_self, 1 }, idx);
}

fn randomStructure(allocator: std.mem.Allocator, rng: std.Random, n: usize) !types.AtomData {
    var atoms = try makeSasaTestAtoms(allocator, n);
    for (0..n) |i| {
        atoms.x[i] = rng.float(f64) * 18.0;
        atoms.y[i] = rng.float(f64) * 18.0;
        atoms.z[i] = rng.float(f64) * 18.0;
        atoms.vdw_radius[i] = 1.5 + rng.float(f64) * 0.4;
        atoms.is_polar[i] = i % 3 == 0;
        if (i % 17 == 0) atoms.element[i] = 1;
    }
    return atoms;
}

test "collectSurroundingAtomsGrid matches the full scan" {
    const allocator = testing.allocator;
    var prng = std.Random.DefaultPrng.init(11);
    const rng = prng.random();
    var atoms = try randomStructure(allocator, rng, 400);
    defer atoms.deinit();
    var spheres: [40]types.AlphaSphere = undefined;
    for (&spheres, 0..) |*sp, i| sp.* = sphere(
        .{ atoms.x[i * 7], atoms.y[i * 7] + 0.5, atoms.z[i * 7] - 0.3 },
        3.4 + rng.float(f64) * 2.8,
        .{ 0, 1, 2, 3 },
    );
    var grid = (try buildGrid(allocator, atoms, &spheres)).?;
    defer grid.deinit(allocator);
    const some = [_]u32{ 0, 3, 5, 6, 7, 11, 20, 21, 39 };
    const expected = try collectSurroundingAtoms(allocator, &spheres, &some, atoms);
    defer allocator.free(expected);
    const got = try collectSurroundingAtomsGrid(allocator, &spheres, &some, atoms, &grid);
    defer allocator.free(got);
    try testing.expect(expected.len > 0);
    try testing.expectEqualSlices(u32, expected, got);
}

test "collectSurroundingAtomsGrid matches the full scan: adversarial input" {
    const allocator = testing.allocator;
    // Spheres with radius 3.5 (accept distance 4.5); atoms exactly at the
    // accept distance along each axis, just inside and outside it,
    // coincident atoms, and a long thin row of atoms.
    const n = 6 * 3 + 10 + 200;
    var atoms = try makeSasaTestAtoms(allocator, n);
    defer atoms.deinit();
    var spheres: [3]types.AlphaSphere = undefined;
    for (&spheres, 0..) |*sp, i| sp.* = sphere(.{ @as(f64, @floatFromInt(i)) * 9.0, 0.0, 0.0 }, 3.5, .{ 0, 1, 2, 3 });
    var k: usize = 0;
    for (spheres) |sp| {
        for ([_]f64{ 4.5, -4.5, 4.5 * (1.0 - 1e-15), -4.5 * (1.0 + 1e-15), 4.5, -4.5 }, 0..) |off, j| {
            var p = sp.center;
            p[j % 3] += off;
            atoms.x[k] = p[0];
            atoms.y[k] = p[1];
            atoms.z[k] = p[2];
            k += 1;
        }
    }
    for (0..10) |_| {
        atoms.x[k] = 1.0;
        atoms.y[k] = 2.0;
        atoms.z[k] = -1.0;
        k += 1;
    }
    for (0..200) |i| {
        atoms.x[k] = -20.0 + @as(f64, @floatFromInt(i)) * 0.25;
        atoms.y[k] = 4.4;
        atoms.z[k] = 0.0;
        k += 1;
    }
    var grid = (try buildGrid(allocator, atoms, &spheres)).?;
    defer grid.deinit(allocator);
    const all = [_]u32{ 0, 1, 2 };
    const expected = try collectSurroundingAtoms(allocator, &spheres, &all, atoms);
    defer allocator.free(expected);
    const got = try collectSurroundingAtomsGrid(allocator, &spheres, &all, atoms, &grid);
    defer allocator.free(got);
    try testing.expect(expected.len > 10);
    try testing.expectEqualSlices(u32, expected, got);
}

test "calcPocketSasaFull: grid and full scan give the same result" {
    const allocator = testing.allocator;
    var prng = std.Random.DefaultPrng.init(23);
    const rng = prng.random();
    const n = 300;
    var atoms = try randomStructure(allocator, rng, n);
    defer atoms.deinit();
    var spheres: [60]types.AlphaSphere = undefined;
    for (&spheres) |*sp| {
        const a = rng.uintLessThan(u32, n - 4);
        sp.* = sphere(.{ atoms.x[a] + 1.0, atoms.y[a] - 0.5, atoms.z[a] + 0.7 }, 3.4 + rng.float(f64) * 2.8, .{ a, a + 1, a + 2, a + 3 });
    }
    var indices: [40]u32 = undefined;
    for (&indices, 0..) |*x, i| x.* = @intCast(i + 10);
    const self_index = try selfIndex(allocator, atoms, atoms);
    defer allocator.free(self_index);

    var grid = (try buildGrid(allocator, atoms, &spheres)).?;
    defer grid.deinit(allocator);
    var log_grid: AtomSasaLog = .{};
    defer log_grid.deinit(allocator);
    var log_full: AtomSasaLog = .{};
    defer log_full.deinit(allocator);
    const with_grid = try calcPocketSasaFull(allocator, testStructure(atoms, self_index, &grid), &spheres, &indices, &log_grid, null);
    const full = try calcPocketSasaFull(allocator, testStructure(atoms, self_index, null), &spheres, &indices, &log_full, null);
    try testing.expect(full.sasa14.surf_total > 0.0);
    try testing.expectEqual(full, with_grid);
    try testing.expectEqualSlices(AtomSasaWrite, log_full.writes.items, log_grid.writes.items);
}
