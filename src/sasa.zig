//! SASA (Solvent Accessible Surface Area) calculation — fpocket asa.c equivalent.
//!
//! Computes pocket-facing SASA for atoms neighboring alpha spheres.
//! Uses the fpocket algorithm:
//!   - Fibonacci spiral test points (100 per atom)
//!   - vrefburried filtering: only count surface facing the pocket cavity
//!   - Neighbor atom burial check with probe-expanded VdW spheres
//!   - Two probe sizes: 1.4 Å and 2.2 Å
//!
//! The algorithm closely follows fpocket's `set_ASA()` in asa.c.

const std = @import("std");
const types = @import("types.zig");
const timing_mod = @import("timing.zig");
const spatial = @import("spatial.zig");

// ===== Constants (matching fpocket asa.h) =====

/// Number of test points on each atom's sphere surface.
const M_NSPIRAL: usize = 100;

/// Padding distance for surrounding-atom selection (Å).
const M_PADDING: f64 = 1.0;

// ===== Public Types =====

/// Result of SASA calculation for a single probe radius.
pub const SasaResult = struct {
    /// Polar van der Waals SASA (atoms where is_polar == true).
    surf_pol: f64,
    /// Apolar van der Waals SASA (atoms where is_polar == false).
    surf_apol: f64,
    /// Total SASA (surf_pol + surf_apol).
    surf_total: f64,
};

/// Combined SASA result for both 1.4 Å and 2.2 Å probes, including per-atom data.
pub const FullSasaResult = struct {
    /// SASA with 1.4 Å probe.
    sasa14: SasaResult,
    /// SASA with 2.2 Å probe.
    sasa22: SasaResult,
    /// Number of Alpha Binding Pocket Atoms.
    n_abpa: u32,
};

// ===== Test Point Generation =====

/// Generate M_NSPIRAL points on the unit sphere, matching fpocket's
/// `get_points_on_sphere()` in asa.c. fpocket uses `float` (f32) storage
/// with mixed float/double intermediate arithmetic. We replicate this
/// exactly to ensure identical self-burial patterns.
fn getPointsOnSphere() [M_NSPIRAL][3]f32 {
    @setEvalBranchQuota(10_000);
    var pts: [M_NSPIRAL][3]f32 = undefined;
    // fpocket: float inc = M_PI * (3.0 - sqrt(5.0));  (double → float)
    const inc: f32 = @floatCast(std.math.pi * (3.0 - @sqrt(5.0)));
    // fpocket: float off = 2.0 / (float)nop;
    const off: f32 = 2.0 / @as(f32, @floatFromInt(M_NSPIRAL));

    for (0..M_NSPIRAL) |k| {
        const kf: f32 = @floatFromInt(k);
        // fpocket: y = ((float)k) * off - 1.0 + (off / 2.0);
        // In C: kf*off is float, -1.0 promotes to double, +off/2.0 in double, stored as float.
        const y: f32 = @floatCast(@as(f64, kf * off) - 1.0 + (@as(f64, off) / 2.0));
        // fpocket: r = sqrt(1.0 - y*y); y*y is float*float (rounded to f32), then promoted to
        // double for the subtraction. NOT double*double — clang compiles as fmul.s then fcvt.
        const yy: f32 = y * y;
        const r: f32 = @floatCast(@sqrt(1.0 - @as(f64, yy)));
        // fpocket: phi = k * inc; (int * float = float)
        const phi: f32 = @as(f32, @floatFromInt(k)) * inc;
        // fpocket: cos(phi)*r and sin(phi)*r — cos/sin promote to double, *r promotes r, stored as float.
        pts[k] = .{
            @floatCast(@cos(@as(f64, phi)) * @as(f64, r)),
            y,
            @floatCast(@sin(@as(f64, phi)) * @as(f64, r)),
        };
    }
    return pts;
}

// ===== Public API =====

/// The structure-wide inputs of the SASA calculation, shared by all pockets.
pub const Structure = struct {
    /// Detection atoms; the atoms whose SASA is computed index into these.
    atoms: types.AtomData,
    /// Surrounding atoms for the burial check (fpocket's pdb_w_lig).
    sasa_atoms: types.AtomData,
    /// Grid over `sasa_atoms` (see `buildGrid`); null scans all atoms.
    sasa_grid: ?*const spatial.Grid,
};

/// The f32 coordinates the SASA tests use, as f64 (exact). Grids are built
/// on these, so that cell indices and tests see the same points.
fn f32Point(x: f64, y: f64, z: f64) [3]f64 {
    return .{
        @as(f64, @as(f32, @floatCast(x))),
        @as(f64, @as(f32, @floatCast(y))),
        @as(f64, @as(f32, @floatCast(z))),
    };
}

/// Grid over the (f32-rounded) coordinates of `sasa_atoms` for the
/// surrounding-atom search, built once per structure. Its reach is the
/// largest accept distance `f32(radius) + M_PADDING` over `spheres`, so it
/// serves every pocket. Null if no proven grid exists (see `spatial.Grid`).
pub fn buildGrid(
    allocator: std.mem.Allocator,
    sasa_atoms: types.AtomData,
    spheres: []const types.AlphaSphere,
) !?spatial.Grid {
    var reach: f64 = M_PADDING;
    for (spheres) |sp| {
        const sray: f32 = @floatCast(sp.radius);
        reach = @max(reach, @as(f64, sray) + M_PADDING);
    }
    const pts = try allocator.alloc([3]f64, sasa_atoms.atomCount());
    defer allocator.free(pts);
    for (pts, 0..) |*p, i| p.* = f32Point(sasa_atoms.x[i], sasa_atoms.y[i], sasa_atoms.z[i]);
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
/// fpocket code makes them. Pockets write to shared atoms, so each pocket
/// logs its writes and the logs are applied in pocket order (`apply`),
/// which gives the same table whichever order the pockets were computed in.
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

/// Compute pocket-facing SASA for a pocket.
///
/// This implements fpocket's `set_ASA()` algorithm:
///   1. Collect unique atoms (Delaunay neighbors of pocket alpha spheres).
///   2. Collect surrounding atoms (all heavy atoms within sphere.radius + 1.0 Å
///      of any pocket alpha sphere center).
///   3. For each unique atom, generate 100 test points on the probe-expanded sphere.
///   4. vrefburried filter: only consider test points that fall inside an alpha
///      sphere where the current atom is a Delaunay neighbor (pocket-facing surface).
///   5. Burial check: discard test points inside another atom's probe-expanded sphere.
///   6. Accumulate area by polarity (polar vs apolar).
///
/// `probe_radius`: 1.4 Å for vdw14, 2.2 Å for vdw22.
pub fn calcPocketSasa(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    atoms: types.AtomData,
    sasa_atoms: types.AtomData,
    probe_radius: f64,
) !SasaResult {
    if (indices.len == 0) return .{ .surf_pol = 0.0, .surf_apol = 0.0, .surf_total = 0.0 };

    // Validate indices in debug/safe builds.
    if (std.debug.runtime_safety) {
        for (indices) |idx| {
            std.debug.assert(idx < spheres.len);
        }
    }

    const pts = comptime getPointsOnSphere();

    // Step 1: Collect unique atoms (Delaunay neighbors of pocket spheres).
    // fpocket: get_unique_atoms_DEPRECATED()
    var unique_set: std.AutoHashMapUnmanaged(u32, void) = .empty;
    defer unique_set.deinit(allocator);

    for (indices) |idx| {
        for (spheres[idx].neighbor_atoms) |atom_idx| {
            std.debug.assert(atom_idx < atoms.atomCount());
            try unique_set.put(allocator, atom_idx, {});
        }
    }

    // Convert to sorted slice for deterministic iteration.
    const unique_atoms = try allocator.alloc(u32, unique_set.count());
    defer allocator.free(unique_atoms);
    {
        var iter = unique_set.keyIterator();
        var i: usize = 0;
        while (iter.next()) |key| {
            unique_atoms[i] = key.*;
            i += 1;
        }
    }
    std.mem.sort(u32, unique_atoms, {}, std.sort.asc(u32));

    // Step 2: Collect surrounding atoms (within sphere.radius + M_PADDING of any sphere).
    // fpocket: get_surrounding_atoms_idx()
    // fpocket uses pdb_w_lig (ATOM + non-water HETATM) for surrounding atoms.
    const sa_list = try collectSurroundingAtoms(allocator, spheres, indices, sasa_atoms);
    defer allocator.free(sa_list);

    // Step 3: SASA loop over unique atoms.
    // fpocket uses float (f32) for atom data and sphere points, but C's
    // implicit promotion with double constants (M_PROBE_SIZE = 1.4, M_PI)
    // means many intermediate computations are done in double before being
    // stored as float. We replicate these promotions exactly.
    //
    // probe_radius stays f64 to match C's `M_PROBE_SIZE` (double literal 1.4).

    // Accumulate in f32 to match fpocket's `desc->surf_*` (float).
    var surf_pol_f32: f32 = 0.0;
    var surf_apol_f32: f32 = 0.0;

    for (unique_atoms) |atom_idx| {
        // fpocket: cura->x, cura->radius are float.
        const ax: f32 = @floatCast(atoms.x[atom_idx]);
        const ay: f32 = @floatCast(atoms.y[atom_idx]);
        const az: f32 = @floatCast(atoms.z[atom_idx]);
        const radius_f32: f32 = @floatCast(atoms.vdw_radius[atom_idx]);

        var nnexposed: u32 = 0;

        for (pts) |pt| {
            // fpocket: tx = cura->x + curpts[3*k] * (cura->radius + M_PROBE_SIZE);
            // M_PROBE_SIZE is double 1.4, so:
            //   (cura->radius + M_PROBE_SIZE) → float + double = double
            //   curpts[3*k] * double → float * double = double
            //   cura->x + double → float + double = double
            //   tx = double → stored as float
            // fpocket: tx = cura->x + curpts[3*k] * (cura->radius + M_PROBE_SIZE)
            // Clang -O2 on ARM64 contracts this to fmadd d0, pt, expanded, cura_x
            // (FMA in double: pt * expanded + cura_x without rounding intermediate product).
            // Replicate with @mulAdd to match rounding behavior on boundary cases.
            const expanded: f64 = @as(f64, radius_f32) + probe_radius;
            const tx: f32 = @floatCast(@mulAdd(f64, @as(f64, pt[0]), expanded, @as(f64, ax)));
            const ty: f32 = @floatCast(@mulAdd(f64, @as(f64, pt[1]), expanded, @as(f64, ay)));
            const tz: f32 = @floatCast(@mulAdd(f64, @as(f64, pt[2]), expanded, @as(f64, az)));

            // vrefburried check (fpocket asa.c:305-312).
            // ddist(tx,ty,tz, tvert->x, tvert->y, tvert->z) uses all float args.
            // Comparison: ddist_result <= tvert->ray * tvert->ray (float <= float).
            var vrefburried: bool = true;
            for (indices) |sphere_idx| {
                const s = &spheres[sphere_idx];
                var is_neighbor = false;
                for (s.neighbor_atoms) |n| {
                    if (n == atom_idx) {
                        is_neighbor = true;
                        break;
                    }
                }
                if (is_neighbor) {
                    const sx: f32 = @floatCast(s.center[0]);
                    const sy: f32 = @floatCast(s.center[1]);
                    const sz: f32 = @floatCast(s.center[2]);
                    const sray: f32 = @floatCast(s.radius);
                    // ddist: all float arithmetic (FMA to match clang ARM64)
                    const dx = tx - sx;
                    const dy = ty - sy;
                    const dz = tz - sz;
                    const dsq = @mulAdd(f32, dz, dz, @mulAdd(f32, dx, dx, dy * dy));
                    if (dsq <= sray * sray) {
                        vrefburried = false;
                        break;
                    }
                }
            }

            if (vrefburried) continue;

            // Burial check (fpocket asa.c:314-327):
            // fpocket has `if(a!=cura)` to skip self-atom. However, cura
            // comes from pdb->latoms (detection PDB) while a comes from
            // pdb_w_lig->latoms (HETATM-inclusive PDB) — separate
            // allocations, so the pointer comparison never matches and the
            // skip never fires. We omit it for clarity.
            //
            // ddist(tx,ty,tz, a->x,a->y,a->z) → all float → returns float dsq.
            // Comparison: dsq < (a->radius + M_PROBE_SIZE)² where M_PROBE_SIZE
            // is double, so the right side is computed in double, and dsq is
            // promoted to double for the comparison.
            var burried = false;
            for (sa_list) |sa_idx| {
                // ddist returns float (f32).
                // sa_list indices reference sasa_atoms (ATOM + HETATM).
                const sa_x: f32 = @floatCast(sasa_atoms.x[sa_idx]);
                const sa_y: f32 = @floatCast(sasa_atoms.y[sa_idx]);
                const sa_z: f32 = @floatCast(sasa_atoms.z[sa_idx]);
                const dx = tx - sa_x;
                const dy = ty - sa_y;
                const dz = tz - sa_z;
                // fpocket's ddist() compiles to: fmul s1,ydif,ydif; fmadd s0,xdif,xdif,s1; fmadd s0,zdif,zdif,s0
                // Replicate with @mulAdd to match FMA rounding on ARM64 boundary cases.
                const dsq: f32 = @mulAdd(f32, dz, dz, @mulAdd(f32, dx, dx, dy * dy));
                // (a->radius + M_PROBE_SIZE) is float + double = double.
                // double * double = double. dsq is promoted to double for <.
                const sa_r: f32 = @floatCast(sasa_atoms.vdw_radius[sa_idx]);
                const sa_expanded_f64: f64 = @as(f64, sa_r) + probe_radius;
                if (@as(f64, dsq) < sa_expanded_f64 * sa_expanded_f64) {
                    burried = true;
                    break;
                }
            }

            if (!burried) nnexposed += 1;
        }

        // fpocket: area = (4*M_PI*(cura->radius+M_PROBE_SIZE)*(cura->radius+M_PROBE_SIZE)
        //                   /(float)M_NSPIRAL) * nnburried;
        // All in double (M_PI is double), stored as float.
        const expanded_f64: f64 = @as(f64, radius_f32) + probe_radius;
        const area: f32 = @floatCast((4.0 * std.math.pi * expanded_f64 * expanded_f64 /
            @as(f64, @as(f32, @floatFromInt(M_NSPIRAL)))) * @as(f64, @floatFromInt(nnexposed)));

        if (atoms.is_polar[atom_idx]) {
            surf_pol_f32 += area;
        } else {
            surf_apol_f32 += area;
        }
    }

    return .{
        .surf_pol = @as(f64, surf_pol_f32),
        .surf_apol = @as(f64, surf_apol_f32),
        .surf_total = @as(f64, surf_pol_f32) + @as(f64, surf_apol_f32),
    };
}

/// Combined SASA calculation for both 1.4 Å and 2.2 Å probes.
///
/// Computes per-atom a0 (1.4 Å area), dA (2.2 Å area - 1.4 Å area), and ABPA flag.
/// Appends this pocket's per-atom SASA writes to `log` (if given), in order.
/// Matches fpocket's `set_ASA()` in asa.c which processes both probes in one function.
///
/// ABPA condition (fpocket asa.c:390-392): polar atom where
///   area22 < area14 && area14 <= 10.0 && area22 >= 0.0
pub fn calcPocketSasaFull(
    allocator: std.mem.Allocator,
    structure: Structure,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    log: ?*AtomSasaLog,
    timing: ?*timing_mod.Timing,
) !FullSasaResult {
    const atoms = structure.atoms;
    const sasa_atoms = structure.sasa_atoms;
    var lap = timing_mod.Lap.start(timing);
    if (indices.len == 0) return .{
        .sasa14 = .{ .surf_pol = 0.0, .surf_apol = 0.0, .surf_total = 0.0 },
        .sasa22 = .{ .surf_pol = 0.0, .surf_apol = 0.0, .surf_total = 0.0 },
        .n_abpa = 0,
    };

    const pts = comptime getPointsOnSphere();

    // Step 1: Collect unique atoms.
    // Validate indices — out-of-bounds is a programming error in the pipeline.
    if (std.debug.runtime_safety) {
        for (indices) |idx| std.debug.assert(idx < spheres.len);
    }

    var unique_set: std.AutoHashMapUnmanaged(u32, void) = .empty;
    defer unique_set.deinit(allocator);
    for (indices) |idx| {
        for (spheres[idx].neighbor_atoms) |atom_idx| {
            std.debug.assert(atom_idx < atoms.atomCount());
            try unique_set.put(allocator, atom_idx, {});
        }
    }

    const unique_atoms = try allocator.alloc(u32, unique_set.count());
    defer allocator.free(unique_atoms);
    {
        var iter = unique_set.keyIterator();
        var i: usize = 0;
        while (iter.next()) |key| {
            unique_atoms[i] = key.*;
            i += 1;
        }
    }
    std.mem.sort(u32, unique_atoms, {}, std.sort.asc(u32));

    // Step 2: Collect surrounding atoms.
    const sa_list = if (structure.sasa_grid) |g|
        try collectSurroundingAtomsGrid(allocator, spheres, indices, sasa_atoms, g)
    else
        try collectSurroundingAtoms(allocator, spheres, indices, sasa_atoms);
    defer allocator.free(sa_list);
    lap.mark(.desc_sasa_surrounding);

    var scratch: Scratch = .{ .allocator = allocator };
    defer scratch.deinit();

    // Step 3: Per-atom area and ABPA prob storage for 1.4 Å pass.
    const area14_buf = try allocator.alloc(f32, unique_atoms.len);
    defer allocator.free(area14_buf);
    const prob_buf = try allocator.alloc(f32, unique_atoms.len);
    defer allocator.free(prob_buf);

    // --- Pass 1: 1.4 Å probe ---
    var surf14_pol: f32 = 0.0;
    var surf14_apol: f32 = 0.0;

    for (unique_atoms, 0..) |atom_idx, ui| {
        const result = try calcAtomSasa(atoms, sasa_atoms, spheres, indices, sa_list, &scratch, &pts, atom_idx, 1.4);
        area14_buf[ui] = result.area;
        prob_buf[ui] = result.abpa_prob;
        if (log) |l| {
            // Match fpocket: abpa_sourrounding_prob is overwritten on every
            // 1.4A pocket pass, even when the atom does not end up flagged ABPA.
            try l.writes.append(allocator, .{ .atom = atom_idx, .value = .{ .abpa_prob = result.abpa_prob }, .full = false });
        }
        if (atoms.is_polar[atom_idx]) {
            surf14_pol += result.area;
        } else {
            surf14_apol += result.area;
        }
    }

    lap.mark(.desc_sasa14);

    // --- Pass 2: 2.2 Å probe + ABPA determination ---
    var surf22_pol: f32 = 0.0;
    var surf22_apol: f32 = 0.0;
    var n_abpa: u32 = 0;

    for (unique_atoms, 0..) |atom_idx, ui| {
        const result = try calcAtomSasa(atoms, sasa_atoms, spheres, indices, sa_list, &scratch, &pts, atom_idx, 2.2);
        if (!atoms.is_polar[atom_idx]) {
            surf22_apol += result.area;
        } else {
            // ABPA check: polar atom where SASA decreased within threshold.
            // fpocket asa.c:390: if(area < abpatmp[i] && abpatmp[i] <= 10.0 && area >= 0.0)
            if (result.area < area14_buf[ui] and area14_buf[ui] <= 10.0 and result.area >= 0.0) {
                n_abpa += 1;
                if (log) |l| try l.writes.append(allocator, .{
                    .atom = atom_idx,
                    .value = .{ .a0 = area14_buf[ui], .abpa_prob = prob_buf[ui], .abpa = true },
                    .full = true,
                });
            }
            surf22_pol += result.area;
        }
    }

    lap.mark(.desc_sasa22);

    return .{
        .sasa14 = .{
            .surf_pol = @as(f64, surf14_pol),
            .surf_apol = @as(f64, surf14_apol),
            .surf_total = @as(f64, surf14_pol) + @as(f64, surf14_apol),
        },
        .sasa22 = .{
            .surf_pol = @as(f64, surf22_pol),
            .surf_apol = @as(f64, surf22_apol),
            .surf_total = @as(f64, surf22_pol) + @as(f64, surf22_apol),
        },
        .n_abpa = n_abpa,
    };
}

/// Result of per-atom SASA calculation.
const AtomSasaCalc = struct {
    area: f32,
    /// Proportion of apolar surrounding atoms that bury test points (fpocket abpa_sourrounding_prob).
    abpa_prob: f32,
};

/// Per-pocket scratch buffer of `calcAtomSasa`: the pocket spheres that
/// have the current atom as a Delaunay neighbour.
const Scratch = struct {
    allocator: std.mem.Allocator,
    near_spheres: std.ArrayList(u32) = .empty,

    fn deinit(self: *Scratch) void {
        self.near_spheres.deinit(self.allocator);
    }
};

/// Compute SASA for a single atom with a given probe radius.
/// Also tracks the polarity of burying atoms for ABPA probability.
fn calcAtomSasa(
    atoms: types.AtomData,
    sasa_atoms: types.AtomData,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    sa_list: []const u32,
    scratch: *Scratch,
    pts: *const [M_NSPIRAL][3]f32,
    atom_idx: u32,
    probe_radius: f64,
) !AtomSasaCalc {
    const ax: f32 = @floatCast(atoms.x[atom_idx]);
    const ay: f32 = @floatCast(atoms.y[atom_idx]);
    const az: f32 = @floatCast(atoms.z[atom_idx]);
    const radius_f32: f32 = @floatCast(atoms.vdw_radius[atom_idx]);

    // The pocket spheres that have this atom as a Delaunay neighbour, in
    // `indices` order: the only spheres the vrefburried check looks at.
    scratch.near_spheres.clearRetainingCapacity();
    for (indices) |sphere_idx| {
        if (std.mem.indexOfScalar(u32, &spheres[sphere_idx].neighbor_atoms, atom_idx) != null) {
            try scratch.near_spheres.append(scratch.allocator, sphere_idx);
        }
    }

    var nnexposed: u32 = 0;
    // Track polarity of burying atoms for ABPA probability.
    // fpocket asa.c:319-320: counts apolar/polar surrounding atoms that bury test points.
    var n_apol_burying: f32 = 0.0;
    var n_pol_burying: f32 = 0.0;

    for (pts) |pt| {
        const expanded: f64 = @as(f64, radius_f32) + probe_radius;
        const tx: f32 = @floatCast(@mulAdd(f64, @as(f64, pt[0]), expanded, @as(f64, ax)));
        const ty: f32 = @floatCast(@mulAdd(f64, @as(f64, pt[1]), expanded, @as(f64, ay)));
        const tz: f32 = @floatCast(@mulAdd(f64, @as(f64, pt[2]), expanded, @as(f64, az)));

        // vrefburried check
        var vrefburried: bool = true;
        for (scratch.near_spheres.items) |sphere_idx| {
            const s = &spheres[sphere_idx];
            const sx: f32 = @floatCast(s.center[0]);
            const sy: f32 = @floatCast(s.center[1]);
            const sz: f32 = @floatCast(s.center[2]);
            const sray: f32 = @floatCast(s.radius);
            const dx = tx - sx;
            const dy = ty - sy;
            const dz = tz - sz;
            const dsq = @mulAdd(f32, dz, dz, @mulAdd(f32, dx, dx, dy * dy));
            if (dsq <= sray * sray) {
                vrefburried = false;
                break;
            }
        }

        if (vrefburried) continue;

        // Burial check (fpocket asa.c:314-327) — also track polarity of the
        // first burying atom.
        //
        // fpocket has `if(a!=cura)` to skip self-atom. However, cura comes
        // from pdb->latoms (detection PDB) while a comes from
        // pdb_w_lig->latoms (HETATM-inclusive PDB), separate allocations,
        // so the pointer comparison never matches and the skip never fires.
        // We omit it for clarity.
        //
        // sa_list is pocket-local and short (about 50 atoms on average), so
        // a grid in front of this scan costs more than it saves.
        var burried = false;
        for (sa_list) |sa_idx| {
            // ddist returns float (f32).
            const sa_x: f32 = @floatCast(sasa_atoms.x[sa_idx]);
            const sa_y: f32 = @floatCast(sasa_atoms.y[sa_idx]);
            const sa_z: f32 = @floatCast(sasa_atoms.z[sa_idx]);
            const dx2 = tx - sa_x;
            const dy2 = ty - sa_y;
            const dz2 = tz - sa_z;
            // fpocket's ddist() compiles to: fmul s1,ydif,ydif; fmadd s0,xdif,xdif,s1;
            // fmadd s0,zdif,zdif,s0. Replicate with @mulAdd.
            const dsq2: f32 = @mulAdd(f32, dz2, dz2, @mulAdd(f32, dx2, dx2, dy2 * dy2));
            // (a->radius + M_PROBE_SIZE) is float + double = double; dsq is promoted.
            const sa_r: f32 = @floatCast(sasa_atoms.vdw_radius[sa_idx]);
            const sa_expanded_f64: f64 = @as(f64, sa_r) + probe_radius;
            if (@as(f64, dsq2) < sa_expanded_f64 * sa_expanded_f64) {
                burried = true;
                // fpocket asa.c:319: if(a->electroneg<2.8) n_abpa_apol_sourrounding++
                if (!sasa_atoms.is_polar[sa_idx]) {
                    n_apol_burying += 1;
                } else {
                    n_pol_burying += 1;
                }
                break;
            }
        }

        if (!burried) nnexposed += 1;
    }

    const expanded_f64: f64 = @as(f64, radius_f32) + probe_radius;
    const area: f32 = @floatCast((4.0 * std.math.pi * expanded_f64 * expanded_f64 /
        @as(f64, @as(f32, @floatFromInt(M_NSPIRAL)))) * @as(f64, @floatFromInt(nnexposed)));

    // fpocket asa.c:337: abpa_sourrounding_prob = n_apol / (n_apol + n_pol)
    const total_burying = n_apol_burying + n_pol_burying;
    const abpa_prob: f32 = if (total_burying > 0.0) n_apol_burying / total_burying else 0.0;

    return .{ .area = area, .abpa_prob = abpa_prob };
}

// ===== Internal Helpers =====

/// Collect surrounding atoms: all heavy atoms within (sphere.radius + M_PADDING)
/// of any pocket alpha sphere center. Matches fpocket's get_surrounding_atoms_idx().
///
/// fpocket: ddist(a->x,...,tvert->x,...) returns float. The comparison is
/// `ddist_f32 < (tvert->ray + M_PADDING)²` where M_PADDING=1.0 (double),
/// so the right side is double and ddist is promoted to double.
fn collectSurroundingAtoms(
    allocator: std.mem.Allocator,
    spheres: []const types.AlphaSphere,
    indices: []const u32,
    atoms: types.AtomData,
) ![]u32 {
    var surrounding: std.AutoHashMapUnmanaged(u32, void) = .empty;
    defer surrounding.deinit(allocator);

    for (0..atoms.atomCount()) |ai| {
        // Skip hydrogen atoms (element 1).
        if (atoms.element[ai] == 1) continue;

        // fpocket atom coords are float.
        const ax: f32 = @floatCast(atoms.x[ai]);
        const ay: f32 = @floatCast(atoms.y[ai]);
        const az: f32 = @floatCast(atoms.z[ai]);

        for (indices) |idx| {
            const s = &spheres[idx];
            // fpocket: ddist(a->x,a->y,a->z, tvert->x,tvert->y,tvert->z) → float.
            const sx: f32 = @floatCast(s.center[0]);
            const sy: f32 = @floatCast(s.center[1]);
            const sz: f32 = @floatCast(s.center[2]);
            const dx = ax - sx;
            const dy = ay - sy;
            const dz = az - sz;
            // fpocket ddist(): plain float multiply+add.
            const dsq: f32 = (dx * dx) + (dy * dy) + (dz * dz);
            // fpocket: (tvert->ray + M_PADDING) → float + double(1.0) = double.
            // Comparison: (double)dsq < double * double.
            const sray: f32 = @floatCast(s.radius);
            const threshold: f64 = @as(f64, sray) + M_PADDING;
            if (@as(f64, dsq) < threshold * threshold) {
                try surrounding.put(allocator, @intCast(ai), {});
                break; // atom already added, move to next
            }
        }
    }

    const result = try allocator.alloc(u32, surrounding.count());
    var iter = surrounding.keyIterator();
    var i: usize = 0;
    while (iter.next()) |key| {
        result[i] = key.*;
        i += 1;
    }
    // Sort for deterministic iteration order (matches unique_atoms sorting).
    std.mem.sort(u32, result, {}, std.sort.asc(u32));
    return result;
}

/// The test of `collectSurroundingAtoms`: is heavy atom `ai` within
/// `threshold` of the sphere centre (sx, sy, sz)? Same expression, same
/// operand order.
inline fn surrounds(atoms: types.AtomData, ai: u32, sx: f32, sy: f32, sz: f32, threshold: f64) bool {
    if (atoms.element[ai] == 1) return false;
    const dx = @as(f32, @floatCast(atoms.x[ai])) - sx;
    const dy = @as(f32, @floatCast(atoms.y[ai])) - sy;
    const dz = @as(f32, @floatCast(atoms.z[ai])) - sz;
    const dsq: f32 = (dx * dx) + (dy * dy) + (dz * dz);
    return @as(f64, dsq) < threshold * threshold;
}

/// `collectSurroundingAtoms` through the grid: the same atoms (the same
/// f32 test, atom minus sphere centre), found by querying the 27 cells
/// around each sphere instead of scanning every atom for every sphere.
///
/// The grid is built on the f32-rounded atom coordinates and queried at the
/// f32-rounded sphere centre, the values the test uses, with reach at least
/// every sphere's `f32(radius) + M_PADDING` (`buildGrid`). Every atom the
/// test accepts is then among the candidates
/// (`ZpocketProofs.Rounding.accept_adjacent_concrete_plain` with f32
/// distances), and the result is a set (sorted, deduplicated), so it equals
/// the full scan (`ZpocketProofs.filter_filter_of_imp`, the set form of
/// `any_grid_eq_float`).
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
        const sx: f32 = @floatCast(s.center[0]);
        const sy: f32 = @floatCast(s.center[1]);
        const sz: f32 = @floatCast(s.center[2]);
        const sray: f32 = @floatCast(s.radius);
        const threshold: f64 = @as(f64, sray) + M_PADDING;
        std.debug.assert(threshold <= grid.reach);
        if (grid.neighbors(.{ sx, sy, sz })) |it_const| {
            var it = it_const;
            while (it.next()) |ai| {
                if (surrounds(atoms, ai, sx, sy, sz, threshold)) try found.append(allocator, ai);
            }
        } else {
            // Outside the grid's proven box: scan all atoms for this sphere.
            for (0..atoms.atomCount()) |ai| {
                if (surrounds(atoms, @intCast(ai), sx, sy, sz, threshold)) try found.append(allocator, @intCast(ai));
            }
        }
    }

    // Sorted and without duplicates, like the full scan.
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

test "getPointsOnSphere: 100 points on unit sphere" {
    const pts = comptime getPointsOnSphere();

    // Points are f32 (matching fpocket's float). Magnitudes should be ≈ 1.0
    // within f32 precision (~6e-8 tolerance).
    for (pts) |p| {
        const mag = @sqrt(@as(f64, p[0]) * @as(f64, p[0]) +
            @as(f64, p[1]) * @as(f64, p[1]) +
            @as(f64, p[2]) * @as(f64, p[2]));
        try std.testing.expectApproxEqAbs(@as(f64, 1.0), mag, 1e-6);
    }
}

test "calcPocketSasa: empty pocket returns zeros" {
    const allocator = std.testing.allocator;

    const atoms = makeSasaTestAtoms(allocator, 1) catch unreachable;
    defer @constCast(&atoms).deinit();

    const result = try calcPocketSasa(allocator, &.{}, &.{}, atoms, atoms, 1.4);
    try std.testing.expectEqual(@as(f64, 0.0), result.surf_pol);
    try std.testing.expectEqual(@as(f64, 0.0), result.surf_apol);
    try std.testing.expectEqual(@as(f64, 0.0), result.surf_total);
}

test "calcPocketSasa: single atom with large sphere has nonzero SASA" {
    const allocator = std.testing.allocator;

    // Single atom at origin, VDW radius 1.7.
    var atoms_mut = try makeSasaTestAtoms(allocator, 1);
    defer atoms_mut.deinit();
    atoms_mut.x[0] = 0.0;
    atoms_mut.y[0] = 0.0;
    atoms_mut.z[0] = 0.0;
    atoms_mut.vdw_radius[0] = 1.7;
    atoms_mut.element[0] = 6; // Carbon = apolar
    atoms_mut.is_polar[0] = false;

    // Alpha sphere centered at (3, 0, 0) with radius 5.0 — encompasses the atom's surface.
    // Atom 0 is a Delaunay neighbor.
    const spheres = [_]types.AlphaSphere{.{
        .center = .{ 3.0, 0.0, 0.0 },
        .radius = 5.0,
        .neighbor_atoms = .{ 0, 0, 0, 0 },
        .is_apolar = true,
    }};
    const indices = [_]u32{0};

    const result = try calcPocketSasa(allocator, &spheres, &indices, atoms_mut, atoms_mut, 1.4);

    // With a large sphere covering the atom, many test points should be exposed.
    try std.testing.expect(result.surf_apol > 0.0);
    try std.testing.expect(result.surf_pol == 0.0); // Carbon is apolar.
    try std.testing.expect(result.surf_total == result.surf_apol);
}

test "calcPocketSasa: vrefburried filters points outside alpha spheres" {
    const allocator = std.testing.allocator;

    // Atom at origin with a small alpha sphere far away — most test points
    // won't fall inside the alpha sphere, so SASA should be much less than
    // the full theoretical area.
    var atoms_mut = try makeSasaTestAtoms(allocator, 1);
    defer atoms_mut.deinit();
    atoms_mut.x[0] = 0.0;
    atoms_mut.y[0] = 0.0;
    atoms_mut.z[0] = 0.0;
    atoms_mut.vdw_radius[0] = 1.7;
    atoms_mut.element[0] = 6;
    atoms_mut.is_polar[0] = false;

    // Small sphere far from atom — very few test points will be inside it.
    const spheres = [_]types.AlphaSphere{.{
        .center = .{ 10.0, 0.0, 0.0 },
        .radius = 3.5,
        .neighbor_atoms = .{ 0, 0, 0, 0 },
        .is_apolar = true,
    }};
    const indices = [_]u32{0};

    const result = try calcPocketSasa(allocator, &spheres, &indices, atoms_mut, atoms_mut, 1.4);

    // Full sphere area = 4π(1.7+1.4)² ≈ 120.8 Å². With vrefburried,
    // only a small fraction of points should be exposed.
    const full_area = 4.0 * std.math.pi * 3.1 * 3.1;
    try std.testing.expect(result.surf_total < full_area * 0.5);
}

test "calcPocketSasa: polar atom accumulates surf_pol only" {
    const allocator = std.testing.allocator;

    // Single polar atom (Nitrogen, element=7) at origin.
    var atoms_mut = try makeSasaTestAtoms(allocator, 1);
    defer atoms_mut.deinit();
    atoms_mut.element[0] = 7; // Nitrogen
    atoms_mut.is_polar[0] = true;

    // Large alpha sphere encompassing the atom surface.
    const spheres = [_]types.AlphaSphere{.{
        .center = .{ 3.0, 0.0, 0.0 },
        .radius = 5.0,
        .neighbor_atoms = .{ 0, 0, 0, 0 },
        .is_apolar = false,
    }};
    const indices = [_]u32{0};

    const result = try calcPocketSasa(allocator, &spheres, &indices, atoms_mut, atoms_mut, 1.4);

    try std.testing.expect(result.surf_pol > 0.0);
    try std.testing.expect(result.surf_apol == 0.0);
    try std.testing.expect(result.surf_total == result.surf_pol);
}

test "calcPocketSasa: burial check reduces SASA for nearby atoms" {
    const allocator = std.testing.allocator;

    // Two atoms close together: atom 0 at origin, atom 1 at (2.0, 0, 0).
    // Both have VDW radius 1.7. Their probe-expanded spheres overlap,
    // so each should bury some of the other's test points.
    var atoms_mut = try makeSasaTestAtoms(allocator, 2);
    defer atoms_mut.deinit();
    atoms_mut.x[0] = 0.0;
    atoms_mut.y[0] = 0.0;
    atoms_mut.z[0] = 0.0;
    atoms_mut.x[1] = 2.0;
    atoms_mut.y[1] = 0.0;
    atoms_mut.z[1] = 0.0;

    // Large alpha sphere that encompasses both atoms.
    // Both atoms are Delaunay neighbors.
    const spheres = [_]types.AlphaSphere{.{
        .center = .{ 1.0, 0.0, 0.0 },
        .radius = 8.0,
        .neighbor_atoms = .{ 0, 1, 0, 1 },
        .is_apolar = true,
    }};
    const indices = [_]u32{0};

    const result_pair = try calcPocketSasa(allocator, &spheres, &indices, atoms_mut, atoms_mut, 1.4);

    // Now compute SASA for a single isolated atom with its own sphere.
    var atoms_single = try makeSasaTestAtoms(allocator, 1);
    defer atoms_single.deinit();
    const spheres_single = [_]types.AlphaSphere{.{
        .center = .{ 1.0, 0.0, 0.0 },
        .radius = 8.0,
        .neighbor_atoms = .{ 0, 0, 0, 0 },
        .is_apolar = true,
    }};
    const result_single = try calcPocketSasa(allocator, &spheres_single, &indices, atoms_single, atoms_single, 1.4);

    // The pair SASA should be less than 2x the single-atom SASA due to burial.
    try std.testing.expect(result_pair.surf_total < 2.0 * result_single.surf_total);
    // But still positive (some surface is exposed).
    try std.testing.expect(result_pair.surf_total > 0.0);
}

/// Helper: create minimal AtomData with n atoms for SASA tests.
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

test "collectSurroundingAtomsGrid matches the full scan" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(11);
    const rng = prng.random();
    const n = 400;
    var atoms = try makeSasaTestAtoms(allocator, n);
    defer atoms.deinit();
    for (0..n) |i| {
        atoms.x[i] = rng.float(f64) * 30.0 + 10.0;
        atoms.y[i] = rng.float(f64) * 30.0 - 40.0;
        atoms.z[i] = rng.float(f64) * 30.0;
        if (i % 17 == 0) atoms.element[i] = 1; // hydrogens are skipped
    }
    var spheres: [40]types.AlphaSphere = undefined;
    for (&spheres, 0..) |*sp, i| sp.* = .{
        .center = .{ atoms.x[i * 7], atoms.y[i * 7] + 0.5, atoms.z[i * 7] - 0.3 },
        .radius = 3.4 + rng.float(f64) * 2.8,
        .neighbor_atoms = .{ 0, 1, 2, 3 },
        .is_apolar = false,
    };
    var grid = (try buildGrid(allocator, atoms, &spheres)).?;
    defer grid.deinit(allocator);
    const all = [_]u32{ 0, 3, 5, 6, 7, 11, 20, 21, 39 };
    const expected = try collectSurroundingAtoms(allocator, &spheres, &all, atoms);
    defer allocator.free(expected);
    const got = try collectSurroundingAtomsGrid(allocator, &spheres, &all, atoms, &grid);
    defer allocator.free(got);
    try std.testing.expect(expected.len > 0);
    try std.testing.expectEqualSlices(u32, expected, got);
}

test "calcPocketSasaFull matches the brute-force calcPocketSasa" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(23);
    const rng = prng.random();
    const n = 300;
    var atoms = try makeSasaTestAtoms(allocator, n);
    defer atoms.deinit();
    for (0..n) |i| {
        atoms.x[i] = rng.float(f64) * 18.0;
        atoms.y[i] = rng.float(f64) * 18.0;
        atoms.z[i] = rng.float(f64) * 18.0;
        atoms.vdw_radius[i] = 1.5 + rng.float(f64) * 0.4;
        atoms.is_polar[i] = i % 3 == 0;
    }
    var spheres: [60]types.AlphaSphere = undefined;
    for (&spheres) |*sp| {
        const a = rng.uintLessThan(u32, n - 4);
        sp.* = .{
            .center = .{ atoms.x[a] + 1.0, atoms.y[a] - 0.5, atoms.z[a] + 0.7 },
            .radius = 3.4 + rng.float(f64) * 2.8,
            .neighbor_atoms = .{ a, a + 1, a + 2, a + 3 },
            .is_apolar = false,
        };
    }
    var indices: [40]u32 = undefined;
    for (&indices, 0..) |*x, i| x.* = @intCast(i + 10);

    var grid = (try buildGrid(allocator, atoms, &spheres)).?;
    defer grid.deinit(allocator);
    for ([_]?*const spatial.Grid{ &grid, null }) |g| {
        const full = try calcPocketSasaFull(allocator, .{ .atoms = atoms, .sasa_atoms = atoms, .sasa_grid = g }, &spheres, &indices, null, null);
        const ref14 = try calcPocketSasa(allocator, &spheres, &indices, atoms, atoms, 1.4);
        const ref22 = try calcPocketSasa(allocator, &spheres, &indices, atoms, atoms, 2.2);
        try std.testing.expect(ref14.surf_total > 0.0);
        try std.testing.expectEqual(ref14, full.sasa14);
        try std.testing.expectEqual(ref22, full.sasa22);
    }
}

test "collectSurroundingAtomsGrid matches the full scan: adversarial input" {
    const allocator = std.testing.allocator;
    // Spheres with radius 3.5 (accept distance 4.5); atoms exactly at the
    // accept distance along each axis, just inside and outside it,
    // coincident atoms, and a long thin row of atoms.
    const n = 6 * 3 + 10 + 200;
    var atoms = try makeSasaTestAtoms(allocator, n);
    defer atoms.deinit();
    var spheres: [3]types.AlphaSphere = undefined;
    for (&spheres, 0..) |*sp, i| sp.* = .{
        .center = .{ @as(f64, @floatFromInt(i)) * 9.0, 0.0, 0.0 },
        .radius = 3.5,
        .neighbor_atoms = .{ 0, 1, 2, 3 },
        .is_apolar = false,
    };
    var k: usize = 0;
    for (spheres) |sp| {
        for ([_]f64{ 4.5, -4.5, 4.5 * (1.0 - 1e-7), -4.5 * (1.0 + 1e-7), 4.5, -4.5 }, 0..) |off, j| {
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
    try std.testing.expect(expected.len > 10);
    try std.testing.expectEqualSlices(u32, expected, got);
}
