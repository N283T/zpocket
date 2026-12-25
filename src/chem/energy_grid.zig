//! Electrostatic and van der Waals energy grid calculation.
//!
//! Uses `zbiokit_commons.spatial.AutoGrid` with `reach = interaction_cutoff` (8.5 A),
//! guaranteeing every atom within the LJ & Coulomb interaction radius is visited
//! (fixing the legacy 1.0 A 3x3x3 cell truncation bug).
//!
//! Parallelized deterministically across grid slices via `zbiokit_commons.thread.parallelForRange`.

const std = @import("std");
const commons = @import("zbiokit_commons");
const spatial = commons.spatial;
const thread = commons.thread;
const candidate = @import("../model/candidate.zig");
const sv = @import("../model/structure_view.zig");
const topology = @import("topology.zig");
const ff_params = @import("ff_params.zig");

/// Default energy grid resolution in Angstroms.
pub const grid_resolution: f32 = 0.3;

const kb: f32 = 0.0019872041;
const temperature: f32 = 310.0;
const kbt: f32 = kb * temperature;

const eps: f32 = 78.4;
const dielectric_A: f32 = -8.5525;
const dielectric_B: f32 = eps - dielectric_A;
const dielectric_lambda: f32 = 0.003627;
const dielectric_k: f32 = 7.7839;

const clash_distance: f32 = 1.4;
/// Interaction cutoff in Angstroms for both VdW and electrostatics.
pub const interaction_cutoff: f64 = 8.5;
const elec_cutoff: f32 = 8.5;
const clash_penalty: f32 = 100.0;
const grid_init_value: f32 = -0.001;
const probe_radius: f32 = 1.4;

pub const acc_threshold: f32 = -0.05;
pub const don_threshold: f32 = 0.05;

pub const EnergyGrid = struct {
    values: []f32,
    origin: [3]f32,
    nx: u32,
    ny: u32,
    nz: u32,
    resolution: f32,
    allocator: std.mem.Allocator,

    pub fn deinit(self: *EnergyGrid) void {
        if (self.values.len > 0) self.allocator.free(self.values);
        self.* = undefined;
    }

    pub fn flatIndex(self: EnergyGrid, ix: u32, iy: u32, iz: u32) usize {
        return @as(usize, ix) * @as(usize, self.ny) * @as(usize, self.nz) +
            @as(usize, iy) * @as(usize, self.nz) +
            @as(usize, iz);
    }

    pub fn getValue(self: EnergyGrid, x: f32, y: f32, z: f32) ?f32 {
        const fx = (x - self.origin[0]) / self.resolution + 0.5;
        const fy = (y - self.origin[1]) / self.resolution + 0.5;
        const fz = (z - self.origin[2]) / self.resolution + 0.5;
        if (fx < 0.0 or fy < 0.0 or fz < 0.0) return null;
        const gx: u32 = @intFromFloat(fx);
        const gy: u32 = @intFromFloat(fy);
        const gz: u32 = @intFromFloat(fz);
        if (gx >= self.nx or gy >= self.ny or gz >= self.nz) return null;
        return self.values[self.flatIndex(gx, gy, gz)];
    }
};

pub const EnergySummary = struct {
    vdw_min: f64,
    vdw_mean: f64,
    elec_min: f64,
    elec_mean: f64,
};

pub const PocketEnergyGrids = struct {
    vdw: EnergyGrid,
    elec: EnergyGrid,
    summary: EnergySummary,

    pub fn deinit(self: *PocketEnergyGrids) void {
        self.vdw.deinit();
        self.elec.deinit();
    }
};

pub const SphereClass = enum { acc, don, neutral };

pub fn classifySphere(e: f32) SphereClass {
    std.debug.assert(!std.math.isNan(e));
    if (e <= acc_threshold) return .acc;
    if (e >= don_threshold) return .don;
    return .neutral;
}

/// Spatial index over atoms with valid FF parameters, sized to `interaction_cutoff` (8.5 A).
pub const AtomEnergyIndex = struct {
    allocator: std.mem.Allocator,
    coords: [][3]f64,
    atom_indices: []u32,
    grid: ?spatial.AutoGrid,

    pub fn init(
        allocator: std.mem.Allocator,
        atoms: sv.StructureView,
        ff_atoms: []const topology.AtomFF,
    ) !AtomEnergyIndex {
        std.debug.assert(atoms.atomCount() == ff_atoms.len);
        var coords: std.ArrayList([3]f64) = .empty;
        errdefer coords.deinit(allocator);
        var indices: std.ArrayList(u32) = .empty;
        errdefer indices.deinit(allocator);

        for (0..atoms.atomCount()) |i| {
            if (!ff_atoms[i].has_well_depth) continue;
            try coords.append(allocator, atoms.pos(i));
            try indices.append(allocator, @intCast(i));
        }
        const owned_coords = try coords.toOwnedSlice(allocator);
        errdefer allocator.free(owned_coords);
        const owned_indices = try indices.toOwnedSlice(allocator);
        errdefer allocator.free(owned_indices);

        const grid = try spatial.AutoGrid.init(allocator, owned_coords, interaction_cutoff);
        return .{
            .allocator = allocator,
            .coords = owned_coords,
            .atom_indices = owned_indices,
            .grid = grid,
        };
    }

    pub fn deinit(self: *AtomEnergyIndex) void {
        if (self.grid) |*g| g.deinit(self.allocator);
        self.allocator.free(self.coords);
        self.allocator.free(self.atom_indices);
        self.* = undefined;
    }
};

/// Compute VdW and electrostatic energy grids for all detected pockets.
/// Updates `spheres[*].electrostatic_energy` (for alpha-sphere pockets) and
/// populates `pocket.descriptors.{energy_vdw_*, energy_elec_*}`.
pub fn calculatePocketEnergyGrids(
    allocator: std.mem.Allocator,
    pockets: []candidate.PocketCandidate,
    spheres: []candidate.AlphaSphere,
    atoms: sv.StructureView,
    ff_atoms: []const topology.AtomFF,
    n_threads: u32,
) ![]PocketEnergyGrids {
    var index = try AtomEnergyIndex.init(allocator, atoms, ff_atoms);
    defer index.deinit();

    const grids = try allocator.alloc(PocketEnergyGrids, pockets.len);
    errdefer {
        for (grids) |*g| g.deinit();
        allocator.free(grids);
    }
    for (grids) |*g| {
        g.vdw = .{ .values = &.{}, .origin = .{ 0, 0, 0 }, .nx = 0, .ny = 0, .nz = 0, .resolution = grid_resolution, .allocator = allocator };
        g.elec = .{ .values = &.{}, .origin = .{ 0, 0, 0 }, .nx = 0, .ny = 0, .nz = 0, .resolution = grid_resolution, .allocator = allocator };
        g.summary = .{ .vdw_min = 0, .vdw_mean = 0, .elec_min = 0, .elec_mean = 0 };
    }

    for (pockets, 0..) |*p, pi| {
        grids[pi] = try calculateSinglePocketGrids(allocator, p.*, &index, ff_atoms, atoms, n_threads);
        if (p.descriptors) |*d| {
            d.energy_vdw_min = grids[pi].summary.vdw_min;
            d.energy_vdw_mean = grids[pi].summary.vdw_mean;
            d.energy_elec_min = grids[pi].summary.elec_min;
            d.energy_elec_mean = grids[pi].summary.elec_mean;
        }
        switch (p.geometry) {
            .alpha_spheres => |as| {
                for (as.sphere_indices) |si| {
                    if (si >= spheres.len) continue;
                    const cx: f32 = @floatCast(spheres[si].center[0]);
                    const cy: f32 = @floatCast(spheres[si].center[1]);
                    const cz: f32 = @floatCast(spheres[si].center[2]);
                    spheres[si].electrostatic_energy = grids[pi].elec.getValue(cx, cy, cz) orelse grid_init_value;
                }
            },
            else => {},
        }
    }

    return grids;
}

fn calculateSinglePocketGrids(
    allocator: std.mem.Allocator,
    p: candidate.PocketCandidate,
    index: *const AtomEnergyIndex,
    ff_atoms: []const topology.AtomFF,
    atoms: sv.StructureView,
    n_threads: u32,
) !PocketEnergyGrids {
    var xmin: f32 = @floatCast(p.aabb_min[0]);
    var xmax: f32 = @floatCast(p.aabb_max[0]);
    var ymin: f32 = @floatCast(p.aabb_min[1]);
    var ymax: f32 = @floatCast(p.aabb_max[1]);
    var zmin: f32 = @floatCast(p.aabb_min[2]);
    var zmax: f32 = @floatCast(p.aabb_max[2]);

    if (xmin > xmax or !std.math.isFinite(xmin) or !std.math.isFinite(xmax)) {
        xmin = 0;
        xmax = 0;
        ymin = 0;
        ymax = 0;
        zmin = 0;
        zmax = 0;
    }

    const nx: u32 = 1 + @as(u32, @intFromFloat(@max(0.0, (xmax - xmin) / grid_resolution)));
    const ny: u32 = 1 + @as(u32, @intFromFloat(@max(0.0, (ymax - ymin) / grid_resolution)));
    const nz: u32 = 1 + @as(u32, @intFromFloat(@max(0.0, (zmax - zmin) / grid_resolution)));

    const max_grid_dim: u32 = 10_000;
    if (nx > max_grid_dim or ny > max_grid_dim or nz > max_grid_dim) {
        return error.GridDimensionTooLarge;
    }

    const total = @as(usize, nx) * @as(usize, ny) * @as(usize, nz);
    const vdw_values = try allocator.alloc(f32, total);
    errdefer allocator.free(vdw_values);
    @memset(vdw_values, grid_init_value);

    const elec_values = try allocator.alloc(f32, total);
    errdefer allocator.free(elec_values);
    @memset(elec_values, grid_init_value);

    const Ctx = struct {
        xmin: f32,
        ymin: f32,
        zmin: f32,
        ny: u32,
        nz: u32,
        index: *const AtomEnergyIndex,
        ff_atoms: []const topology.AtomFF,
        atoms: sv.StructureView,
        vdw_values: []f32,
        elec_values: []f32,

        fn run(c: @This(), start_ix: usize, end_ix: usize) void {
            const cutoff_sq: f64 = interaction_cutoff * interaction_cutoff;
            for (start_ix..end_ix) |ix| {
                const gx = c.xmin + @as(f32, @floatFromInt(ix)) * grid_resolution;
                for (0..c.ny) |iy| {
                    const gy = c.ymin + @as(f32, @floatFromInt(iy)) * grid_resolution;
                    for (0..c.nz) |iz| {
                        const gz = c.zmin + @as(f32, @floatFromInt(iz)) * grid_resolution;
                        const fi = ix * @as(usize, c.ny) * @as(usize, c.nz) + iy * @as(usize, c.nz) + iz;
                        const gp = [3]f64{ @floatCast(gx), @floatCast(gy), @floatCast(gz) };
                        var vdw: f32 = grid_init_value;
                        var elec: f32 = grid_init_value;

                        if (c.index.grid) |*g| {
                            if (g.neighbors(gp)) |it_const| {
                                var it = it_const;
                                while (it.next()) |local_i| {
                                    const pt = c.index.coords[local_i];
                                    const ddx = gp[0] - pt[0];
                                    const ddy = gp[1] - pt[1];
                                    const ddz = gp[2] - pt[2];
                                    if (ddx * ddx + ddy * ddy + ddz * ddz > cutoff_sq) continue;
                                    const ai = c.index.atom_indices[local_i];
                                    if (accumulateAtomEnergy(gx, gy, gz, ai, c.ff_atoms, c.atoms, &vdw, &elec)) break;
                                }
                            } else {
                                for (c.index.atom_indices) |ai| {
                                    if (accumulateAtomEnergy(gx, gy, gz, ai, c.ff_atoms, c.atoms, &vdw, &elec)) break;
                                }
                            }
                        } else {
                            for (c.index.atom_indices) |ai| {
                                if (accumulateAtomEnergy(gx, gy, gz, ai, c.ff_atoms, c.atoms, &vdw, &elec)) break;
                            }
                        }
                        c.vdw_values[fi] = vdw;
                        c.elec_values[fi] = elec;
                    }
                }
            }
        }
    };

    try thread.parallelForRange(
        allocator,
        nx,
        .{ .n_threads = n_threads, .chunk_size = 1 },
        Ctx{
            .xmin = xmin,
            .ymin = ymin,
            .zmin = zmin,
            .ny = ny,
            .nz = nz,
            .index = index,
            .ff_atoms = ff_atoms,
            .atoms = atoms,
            .vdw_values = vdw_values,
            .elec_values = elec_values,
        },
        Ctx.run,
    );

    var vdw_min: f64 = std.math.inf(f64);
    var elec_min: f64 = std.math.inf(f64);
    var vdw_sum: f64 = 0.0;
    var elec_sum: f64 = 0.0;
    var n_nonclash: usize = 0;
    for (vdw_values, elec_values) |v, e| {
        if (v >= clash_penalty * 0.5) continue;
        const vf: f64 = @floatCast(v);
        const ef: f64 = @floatCast(e);
        if (vf < vdw_min) vdw_min = vf;
        if (ef < elec_min) elec_min = ef;
        vdw_sum += vf;
        elec_sum += ef;
        n_nonclash += 1;
    }
    const summary: EnergySummary = if (n_nonclash > 0) .{
        .vdw_min = vdw_min,
        .vdw_mean = vdw_sum / @as(f64, @floatFromInt(n_nonclash)),
        .elec_min = elec_min,
        .elec_mean = elec_sum / @as(f64, @floatFromInt(n_nonclash)),
    } else .{
        .vdw_min = 0.0,
        .vdw_mean = 0.0,
        .elec_min = 0.0,
        .elec_mean = 0.0,
    };

    return .{
        .vdw = .{ .values = vdw_values, .origin = .{ xmin, ymin, zmin }, .nx = nx, .ny = ny, .nz = nz, .resolution = grid_resolution, .allocator = allocator },
        .elec = .{ .values = elec_values, .origin = .{ xmin, ymin, zmin }, .nx = nx, .ny = ny, .nz = nz, .resolution = grid_resolution, .allocator = allocator },
        .summary = summary,
    };
}

/// Accumulate VdW and electrostatic energy from atom `idx`. Returns true on clash (early stop).
fn accumulateAtomEnergy(
    gx: f32,
    gy: f32,
    gz: f32,
    idx: u32,
    ff_atoms: []const topology.AtomFF,
    atoms: sv.StructureView,
    vdw_out: *f32,
    elec_out: *f32,
) bool {
    const ff = ff_atoms[idx];
    if (!ff.has_well_depth) return false;

    const ax: f32 = @floatCast(atoms.x[idx]);
    const ay: f32 = @floatCast(atoms.y[idx]);
    const az: f32 = @floatCast(atoms.z[idx]);

    const dx = gx - ax;
    const dy = gy - ay;
    const dz = gz - az;
    const d2 = dx * dx + dy * dy + dz * dz;
    if (d2 >= elec_cutoff * elec_cutoff) return false;

    const d = @sqrt(d2);
    if (d < clash_distance) {
        vdw_out.* += clash_penalty;
        return true;
    }

    const sigma = @sqrt((ff.radius + probe_radius) * ff_params.atom_types[ff_params.wildcard_carbon_index].radius);
    const epsilon = @sqrt(ff.well_depth * ff_params.atom_types[ff_params.default_carbon_index].well_depth);

    const sr = sigma / d;
    const sr6 = sr * sr * sr * sr * sr * sr;
    const sr12 = sr6 * sr6;
    const cur_vdw = 4.0 * epsilon * (sr12 - sr6);
    vdw_out.* += @exp(-cur_vdw / kbt) * cur_vdw;

    const charge = ff.charge;
    if (charge != 0.0 and d < elec_cutoff) {
        const diel = dielectric_A + dielectric_B / (1.0 + dielectric_k * @exp(-dielectric_lambda * dielectric_B * d));
        const cur_elec = charge / (d * diel);
        elec_out.* += @exp(-cur_elec / kbt) * cur_elec;
    }
    return false;
}

// ============================================================================
// Multi-Probe Physical Field Evaluator (AutoSite / SiteMap / Q-SiteFinder)
// ============================================================================

/// Equilibrium 12-10 H-bond well depth (kcal/mol, AutoDock4 convention before W_hbond).
const hb_well_depth_no: f32 = 5.0;
const hb_well_depth_s: f32 = 2.5;
/// Equilibrium H-bond distances in Angstroms.
const hb_dist_explicit_h: f32 = 1.90;
const hb_dist_heavy_donor: f32 = 2.85;

/// Precomputed per-atom physical parameters for fast multi-probe field evaluation.
pub const ReceptorAtom = struct {
    x: f32,
    y: f32,
    z: f32,
    /// AMBER LJ R_min/2 radius in Angstroms.
    ff_radius: f32,
    /// Bondi/structure vdW radius in Angstroms (for steric exclusion shell).
    vdw_radius: f32,
    /// LJ well depth (epsilon) in kcal/mol.
    well_depth: f32,
    /// Partial charge in electron units (AMBER ff14SB).
    charge: f32,
    /// Atomic number (Z).
    element: u8,
    /// H-bond donor/acceptor classification.
    hbond_role: ff_params.HBondRole,
    /// True if this atom is an explicit polar hydrogen (uses 1.90 A H-bond distance).
    is_explicit_h: bool,
    /// True if `hb_axis` holds a valid unit covalent direction vector.
    has_hb_axis: bool,
    /// Outward covalent direction vector (bonded_partner -> this_atom) for directional H-bonding.
    hb_axis: [3]f32,
};

/// Precomputed receptor model with AMBER ff14SB parameters, directional H-bond axes,
/// and an 8.5 A `zbiokit_commons.spatial.AutoGrid` spatial index.
pub const ReceptorFieldModel = struct {
    allocator: std.mem.Allocator,
    atoms: []ReceptorAtom,
    coords: [][3]f64,
    grid: ?spatial.AutoGrid,

    /// Build a physical field model using built-in AMBER ff14SB charges (with automatic
    /// united-atom charge conservation when explicit hydrogens are absent) + elemental fallbacks.
    pub fn initBuiltin(
        allocator: std.mem.Allocator,
        view: sv.StructureView,
    ) !ReceptorFieldModel {
        var topo = try topology.assignFromBuiltinTableForField(allocator, view);
        defer topo.deinit();
        return initWithFF(allocator, view, topo.atoms);
    }

    /// Build a physical field model from explicit `AtomFF` parameters (with elemental fallback
    /// for any atom lacking `has_well_depth`).
    pub fn initWithFF(
        allocator: std.mem.Allocator,
        view: sv.StructureView,
        ff_atoms: []const topology.AtomFF,
    ) !ReceptorFieldModel {
        std.debug.assert(view.atomCount() == ff_atoms.len);
        const n = view.atomCount();

        const rec_atoms = try allocator.alloc(ReceptorAtom, n);
        errdefer allocator.free(rec_atoms);
        const coords = try allocator.alloc([3]f64, n);
        errdefer allocator.free(coords);

        for (0..n) |i| {
            coords[i] = view.pos(i);
            const ff = ff_atoms[i];
            const elem = view.element[i];
            const fb = ff_params.elementalFallback(elem, view.vdw_radius[i]);
            const ff_r = if (ff.has_well_depth and ff.radius > 0.0) ff.radius else fb.radius;
            const eps_val = if (ff.has_well_depth and ff.well_depth > 0.0) ff.well_depth else fb.well_depth;
            const vdw_r: f32 = if (view.vdw_radius[i] > 0.1) @floatCast(view.vdw_radius[i]) else ff_r;

            rec_atoms[i] = .{
                .x = @floatCast(view.x[i]),
                .y = @floatCast(view.y[i]),
                .z = @floatCast(view.z[i]),
                .ff_radius = ff_r,
                .vdw_radius = vdw_r,
                .well_depth = eps_val,
                .charge = ff.charge,
                .element = elem,
                .hbond_role = .none,
                .is_explicit_h = false,
                .has_hb_axis = false,
                .hb_axis = .{ 0, 0, 0 },
            };
        }

        // Build covalent lookup grid (reach = 1.95 A) to detect explicit hydrogens and bond axes.
        var cov_grid = try spatial.AutoGrid.init(allocator, coords, 1.95);
        defer if (cov_grid) |*g| g.deinit(allocator);

        for (0..n) |i| {
            const elem = rec_atoms[i].element;
            if (elem != 1 and elem != 7 and elem != 8 and elem != 16) continue;

            var has_bonded_h = false;
            var bonded_to_polar = false;
            var best_heavy_d2: f64 = 1.90 * 1.90;
            var best_heavy_vec: [3]f64 = .{ 0, 0, 0 };
            var found_heavy = false;

            const pi = coords[i];
            const checkNeighbor = struct {
                fn apply(
                    j: usize,
                    i_idx: usize,
                    pi_c: [3]f64,
                    all_coords: []const [3]f64,
                    all_atoms: []const ReceptorAtom,
                    h_bonded: *bool,
                    pol_bonded: *bool,
                    best_d2: *f64,
                    best_vec: *[3]f64,
                    has_heavy: *bool,
                ) void {
                    if (j == i_idx) return;
                    const pj = all_coords[j];
                    const dx = pi_c[0] - pj[0];
                    const dy = pi_c[1] - pj[1];
                    const dz = pi_c[2] - pj[2];
                    const d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 < 0.16 or d2 > 1.90 * 1.90) return;
                    const je = all_atoms[j].element;
                    if (je == 1) {
                        if (d2 <= 1.28 * 1.28) h_bonded.* = true;
                    } else {
                        if (d2 <= 1.28 * 1.28 and (je == 7 or je == 8 or je == 16)) {
                            pol_bonded.* = true;
                        }
                        if (d2 < best_d2.*) {
                            best_d2.* = d2;
                            best_vec.* = .{ dx, dy, dz };
                            has_heavy.* = true;
                        }
                    }
                }
            }.apply;

            if (cov_grid) |*cg| {
                if (cg.neighbors(pi)) |it_const| {
                    var it = it_const;
                    while (it.next()) |j| {
                        checkNeighbor(j, i, pi, coords, rec_atoms, &has_bonded_h, &bonded_to_polar, &best_heavy_d2, &best_heavy_vec, &found_heavy);
                    }
                } else {
                    for (0..n) |j| {
                        checkNeighbor(j, i, pi, coords, rec_atoms, &has_bonded_h, &bonded_to_polar, &best_heavy_d2, &best_heavy_vec, &found_heavy);
                    }
                }
            } else {
                for (0..n) |j| {
                    checkNeighbor(j, i, pi, coords, rec_atoms, &has_bonded_h, &bonded_to_polar, &best_heavy_d2, &best_heavy_vec, &found_heavy);
                }
            }

            if (found_heavy) {
                const len = @sqrt(best_heavy_d2);
                if (len > 1e-6) {
                    rec_atoms[i].has_hb_axis = true;
                    rec_atoms[i].hb_axis = .{
                        @floatCast(best_heavy_vec[0] / len),
                        @floatCast(best_heavy_vec[1] / len),
                        @floatCast(best_heavy_vec[2] / len),
                    };
                }
            }

            const aname = view.atom_name[i];
            const cid = view.comp_id[i];
            if (elem == 1) {
                if (bonded_to_polar or rec_atoms[i].charge >= 0.15) {
                    rec_atoms[i].hbond_role = .donor;
                    rec_atoms[i].is_explicit_h = true;
                }
            } else if (elem == 7) {
                if (has_bonded_h) {
                    // Explicit H carries donor interaction; unprotonated HIS ring N remains acceptor.
                    if (std.mem.eql(u8, cid, "HIS") and (std.mem.eql(u8, aname, "ND1") or std.mem.eql(u8, aname, "NE2"))) {
                        rec_atoms[i].hbond_role = .acceptor;
                    }
                } else {
                    if (std.mem.eql(u8, cid, "PRO") and std.mem.eql(u8, aname, "N")) {
                        rec_atoms[i].hbond_role = .none;
                    } else if ((std.mem.eql(u8, cid, "HIS") or std.mem.eql(u8, cid, "HID") or std.mem.eql(u8, cid, "HIE")) and
                        (std.mem.eql(u8, aname, "ND1") or std.mem.eql(u8, aname, "NE2")))
                    {
                        rec_atoms[i].hbond_role = .both;
                    } else {
                        rec_atoms[i].hbond_role = .donor;
                    }
                }
            } else if (elem == 8) {
                const is_hydroxyl = std.mem.eql(u8, aname, "OG") or
                    std.mem.eql(u8, aname, "OG1") or
                    std.mem.eql(u8, aname, "OH");
                if (is_hydroxyl and !has_bonded_h) {
                    rec_atoms[i].hbond_role = .both;
                } else {
                    rec_atoms[i].hbond_role = .acceptor;
                }
            } else if (elem == 16) {
                if (std.mem.eql(u8, cid, "CYS") and std.mem.eql(u8, aname, "SG") and !has_bonded_h) {
                    rec_atoms[i].hbond_role = .both;
                } else {
                    rec_atoms[i].hbond_role = .acceptor;
                }
            }
        }

        const grid = try spatial.AutoGrid.init(allocator, coords, interaction_cutoff);
        return .{
            .allocator = allocator,
            .atoms = rec_atoms,
            .coords = coords,
            .grid = grid,
        };
    }

    pub fn deinit(self: *ReceptorFieldModel) void {
        if (self.grid) |*g| g.deinit(self.allocator);
        self.allocator.free(self.atoms);
        self.allocator.free(self.coords);
        self.* = undefined;
    }

    /// Evaluate the interaction energy (kcal/mol) of a single `ProbeSpec` at point `(gx, gy, gz)`.
    /// Returns `clash_penalty` (100.0) if the probe clashes with any receptor atom.
    pub fn evaluateProbe(self: *const ReceptorFieldModel, probe: ff_params.ProbeSpec, gx: f32, gy: f32, gz: f32) f32 {
        const gp = [3]f64{ @floatCast(gx), @floatCast(gy), @floatCast(gz) };
        const cutoff_sq: f32 = @floatCast(interaction_cutoff * interaction_cutoff);
        var total: f32 = 0.0;

        if (self.grid) |*g| {
            if (g.neighbors(gp)) |it_const| {
                var it = it_const;
                while (it.next()) |j| {
                    const contrib = pairEnergy(probe, self.atoms[j], gx, gy, gz, cutoff_sq) orelse return clash_penalty;
                    total += contrib;
                }
                return @min(total, clash_penalty);
            }
        }
        for (self.atoms) |atom| {
            const contrib = pairEnergy(probe, atom, gx, gy, gz, cutoff_sq) orelse return clash_penalty;
            total += contrib;
        }
        return @min(total, clash_penalty);
    }

    /// Simultaneous evaluation of C, OA, and HD probes in a single `AutoGrid` traversal.
    pub const MultiProbeEnergies = struct {
        c: f32,
        oa: f32,
        hd: f32,
        min_atom_dist: f32,
        min_vdw_clearance: f32,
    };

    pub fn evaluateAutoSiteTriple(self: *const ReceptorFieldModel, gx: f32, gy: f32, gz: f32) MultiProbeEnergies {
        const spec_c = ff_params.probeSpec(.C);
        const spec_oa = ff_params.probeSpec(.OA);
        const spec_hd = ff_params.probeSpec(.HD);
        const gp = [3]f64{ @floatCast(gx), @floatCast(gy), @floatCast(gz) };
        const cutoff_sq: f32 = @floatCast(interaction_cutoff * interaction_cutoff);

        var e_c: f32 = 0.0;
        var e_oa: f32 = 0.0;
        var e_hd: f32 = 0.0;
        var clash_c = false;
        var clash_oa = false;
        var clash_hd = false;
        var min_d: f32 = std.math.inf(f32);
        var min_clear: f32 = std.math.inf(f32);

        const Accum = struct {
            inline fn step(
                atom: ReceptorAtom,
                px: f32,
                py: f32,
                pz: f32,
                cut_sq: f32,
                sc: ff_params.ProbeSpec,
                soa: ff_params.ProbeSpec,
                shd: ff_params.ProbeSpec,
                ec: *f32,
                eoa: *f32,
                ehd: *f32,
                cc: *bool,
                coa: *bool,
                chd: *bool,
                md: *f32,
                mc: *f32,
            ) void {
                const dx = px - atom.x;
                const dy = py - atom.y;
                const dz = pz - atom.z;
                const d2 = dx * dx + dy * dy + dz * dz;
                if (d2 >= cut_sq) return;
                const d = @sqrt(d2);
                if (d < md.*) md.* = d;
                const clear = d - atom.vdw_radius;
                if (clear < mc.*) mc.* = clear;
                if (clear < 0.0) {
                    cc.* = true;
                    coa.* = true;
                    chd.* = true;
                    return;
                }
                if (!cc.*) {
                    if (pairEnergyPrecomp(sc, atom, dx, dy, dz, d)) |v| ec.* += v else cc.* = true;
                }
                if (!coa.*) {
                    if (pairEnergyPrecomp(soa, atom, dx, dy, dz, d)) |v| eoa.* += v else coa.* = true;
                }
                if (!chd.*) {
                    if (pairEnergyPrecomp(shd, atom, dx, dy, dz, d)) |v| ehd.* += v else chd.* = true;
                }
            }
        };

        if (self.grid) |*g| {
            if (g.neighbors(gp)) |it_const| {
                var it = it_const;
                while (it.next()) |j| {
                    Accum.step(self.atoms[j], gx, gy, gz, cutoff_sq, spec_c, spec_oa, spec_hd, &e_c, &e_oa, &e_hd, &clash_c, &clash_oa, &clash_hd, &min_d, &min_clear);
                }
                return .{
                    .c = if (clash_c) clash_penalty else @min(e_c, clash_penalty),
                    .oa = if (clash_oa) clash_penalty else @min(e_oa, clash_penalty),
                    .hd = if (clash_hd) clash_penalty else @min(e_hd, clash_penalty),
                    .min_atom_dist = min_d,
                    .min_vdw_clearance = min_clear,
                };
            }
        }
        for (self.atoms) |atom| {
            Accum.step(atom, gx, gy, gz, cutoff_sq, spec_c, spec_oa, spec_hd, &e_c, &e_oa, &e_hd, &clash_c, &clash_oa, &clash_hd, &min_d, &min_clear);
        }
        return .{
            .c = if (clash_c) clash_penalty else @min(e_c, clash_penalty),
            .oa = if (clash_oa) clash_penalty else @min(e_oa, clash_penalty),
            .hd = if (clash_hd) clash_penalty else @min(e_hd, clash_penalty),
            .min_atom_dist = min_d,
            .min_vdw_clearance = min_clear,
        };
    }
};

/// Pairwise probe-atom energy (kcal/mol), or `null` on steric clash.
fn pairEnergy(probe: ff_params.ProbeSpec, atom: ReceptorAtom, gx: f32, gy: f32, gz: f32, cutoff_sq: f32) ?f32 {
    const dx = gx - atom.x;
    const dy = gy - atom.y;
    const dz = gz - atom.z;
    const d2 = dx * dx + dy * dy + dz * dz;
    if (d2 >= cutoff_sq) return 0.0;
    if (d2 < 0.01) return null;
    const d = @sqrt(d2);
    return pairEnergyPrecomp(probe, atom, dx, dy, dz, d);
}

inline fn pairEnergyPrecomp(probe: ff_params.ProbeSpec, atom: ReceptorAtom, dx: f32, dy: f32, dz: f32, d: f32) ?f32 {
    if (d < atom.vdw_radius + probe.min_vdw_clearance) return null;

    const is_hbond_pair = (probe.hbond_role == .donor and atom.hbond_role.isAcceptor()) or
        (probe.hbond_role == .acceptor and atom.hbond_role.isDonor());

    var e_steric: f32 = 0.0;
    if (is_hbond_pair and probe.hbond_weight > 0.0) {
        const r_hb: f32 = if (probe.kind == .HD or atom.is_explicit_h) hb_dist_explicit_h else hb_dist_heavy_donor;
        if (d < 0.65 * r_hb) return null;
        const e_hb0: f32 = if (atom.element == 16) hb_well_depth_s else hb_well_depth_no;
        const ratio = r_hb / d;
        const r2 = ratio * ratio;
        const r4 = r2 * r2;
        const r10 = r4 * r4 * r2;
        const r12 = r10 * r2;
        const raw_hb = @min(@as(f32, 50.0), e_hb0 * (5.0 * r12 - 6.0 * r10));
        var f_dir: f32 = 1.0;
        if (raw_hb < 0.0 and atom.has_hb_axis) {
            const cos_t = (dx * atom.hb_axis[0] + dy * atom.hb_axis[1] + dz * atom.hb_axis[2]) / d;
            if (atom.is_explicit_h) {
                f_dir = if (cos_t > 0.0) cos_t * cos_t else 0.0;
            } else {
                // Lone-pair / heavy-atom donor cone: full weight collinear, smooth taper past 90 deg.
                f_dir = if (cos_t > -0.2) std.math.clamp((cos_t + 0.2) / 1.2, 0.0, 1.0) else 0.0;
            }
        }
        e_steric = probe.hbond_weight * raw_hb * f_dir;
    } else {
        const r_min = probe.radius + atom.ff_radius;
        if (d < 0.60 * r_min) return null;
        const eps_ij = @sqrt(probe.well_depth * atom.well_depth);
        const ratio = r_min / d;
        const r2 = ratio * ratio;
        const r6 = r2 * r2 * r2;
        const r12 = r6 * r6;
        const raw_lj = @min(@as(f32, 50.0), eps_ij * (r12 - 2.0 * r6));
        e_steric = probe.vdw_weight * raw_lj;
    }

    var e_elec: f32 = 0.0;
    if (probe.elec_weight > 0.0 and probe.charge != 0.0 and atom.charge != 0.0) {
        const diel = dielectric_A + dielectric_B / (1.0 + dielectric_k * @exp(-dielectric_lambda * dielectric_B * d));
        const raw_elec = ff_params.coulomb_kcal_angstrom * probe.charge * atom.charge / (d * diel);
        e_elec = probe.elec_weight * raw_elec;
    }

    return e_steric + e_elec;
}

/// Evaluate a single physical probe across an arbitrary 3D Cartesian grid in parallel
/// (deterministic across thread counts via `parallelForRange`).
pub fn evaluateProbeGrid(
    allocator: std.mem.Allocator,
    model: *const ReceptorFieldModel,
    probe: ff_params.ProbeSpec,
    origin: [3]f32,
    nx: u32,
    ny: u32,
    nz: u32,
    spacing: f32,
    n_threads: u32,
) !EnergyGrid {
    const total = @as(usize, nx) * @as(usize, ny) * @as(usize, nz);
    const values = try allocator.alloc(f32, total);
    errdefer allocator.free(values);

    const Ctx = struct {
        model: *const ReceptorFieldModel,
        probe: ff_params.ProbeSpec,
        origin: [3]f32,
        ny: u32,
        nz: u32,
        spacing: f32,
        values: []f32,

        fn run(c: @This(), start_ix: usize, end_ix: usize) void {
            for (start_ix..end_ix) |ix| {
                const gx = c.origin[0] + @as(f32, @floatFromInt(ix)) * c.spacing;
                for (0..c.ny) |iy| {
                    const gy = c.origin[1] + @as(f32, @floatFromInt(iy)) * c.spacing;
                    for (0..c.nz) |iz| {
                        const gz = c.origin[2] + @as(f32, @floatFromInt(iz)) * c.spacing;
                        const fi = ix * @as(usize, c.ny) * @as(usize, c.nz) + iy * @as(usize, c.nz) + iz;
                        c.values[fi] = c.model.evaluateProbe(c.probe, gx, gy, gz);
                    }
                }
            }
        }
    };

    try thread.parallelForRange(
        allocator,
        nx,
        .{ .n_threads = @max(1, n_threads), .chunk_size = 1 },
        Ctx{
            .model = model,
            .probe = probe,
            .origin = origin,
            .ny = ny,
            .nz = nz,
            .spacing = spacing,
            .values = values,
        },
        Ctx.run,
    );

    return .{
        .values = values,
        .origin = origin,
        .nx = nx,
        .ny = ny,
        .nz = nz,
        .resolution = spacing,
        .allocator = allocator,
    };
}

// ===== Tests =====

test "energy_grid: AutoGrid reach captures atoms at 5.0 A (fixes legacy 1-2 A truncation bug)" {
    const alloc = std.testing.allocator;
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(alloc);
    try b.append(alloc, .{
        .x = 0.0,
        .y = 0.0,
        .z = 0.0,
        .vdw_radius = 1.9,
        .element = 7,
        .is_polar = true,
        .atom_name = "N",
        .comp_id = "ALA",
        .label_asym_id = "A",
        .label_seq_id = 1,
        .auth_asym_id = "A",
        .auth_seq_id = 1,
    });
    var owned = try b.toOwned(alloc);
    defer owned.deinit();

    const ff = [_]topology.AtomFF{.{
        .charge = 0.5,
        .radius = 1.824,
        .well_depth = 0.17,
        .has_well_depth = true,
    }};
    var pockets = [_]candidate.PocketCandidate{.{
        .id = 1,
        .detector = .alpha_sphere,
        .geometry = .{ .alpha_spheres = .{ .sphere_indices = &.{}, .n_apolar = 0, .n_polar = 0 } },
        .centroid = .{ 5.0, 0.0, 0.0 },
        .aabb_min = .{ 4.7, -0.3, -0.3 },
        .aabb_max = .{ 5.3, 0.3, 0.3 },
    }};
    const grids = try calculatePocketEnergyGrids(alloc, &pockets, &.{}, owned.view(), &ff, 1);
    defer {
        for (grids) |*g| g.deinit();
        alloc.free(grids);
    }
    // Atom at origin is 5.0 A from grid center (5, 0, 0): must produce non-trivial electrostatic energy!
    const val = grids[0].elec.getValue(5.0, 0.0, 0.0).?;
    try std.testing.expect(@abs(val - grid_init_value) > 1e-4);
}

test "ReceptorFieldModel: negatively charged O vs positively charged N cavity selectivity and determinism" {
    const alloc = std.testing.allocator;
    const n_wall: usize = 24;
    const golden_angle: f64 = std.math.pi * (3.0 - @sqrt(5.0));
    const shell_r: f64 = 4.6;

    const buildCavity = struct {
        fn make(
            a: std.mem.Allocator,
            elem: u8,
            aname: []const u8,
            charge: f32,
            ff_r: f32,
            eps_val: f32,
        ) !struct { owned: sv.OwnedAtoms, ff: []topology.AtomFF } {
            var b: sv.OwnedAtomsBuilder = .{};
            errdefer b.deinit(a);
            const ff = try a.alloc(topology.AtomFF, n_wall);
            errdefer a.free(ff);
            for (0..n_wall) |k| {
                const kf: f64 = @floatFromInt(k);
                const nf: f64 = @floatFromInt(n_wall);
                const z = 1.0 - (2.0 * kf + 1.0) / nf;
                const rr = @sqrt(@max(0.0, 1.0 - z * z));
                const th = kf * golden_angle;
                try b.append(a, .{
                    .x = shell_r * rr * @cos(th),
                    .y = shell_r * rr * @sin(th),
                    .z = shell_r * z,
                    .vdw_radius = @floatCast(ff_r),
                    .element = elem,
                    .is_polar = true,
                    .atom_name = aname,
                    .comp_id = "SYN",
                    .label_asym_id = "A",
                    .label_seq_id = @intCast(k + 1),
                    .auth_asym_id = "A",
                    .auth_seq_id = @intCast(k + 1),
                });
                ff[k] = .{
                    .charge = charge,
                    .radius = ff_r,
                    .well_depth = eps_val,
                    .has_well_depth = true,
                };
            }
            return .{ .owned = try b.toOwned(a), .ff = ff };
        }
    }.make;

    // 1. Negatively charged O cavity (H-bond acceptor wall).
    var cav_o = try buildCavity(alloc, 8, "O", -0.60, 1.6612, 0.2100);
    defer {
        cav_o.owned.deinit();
        alloc.free(cav_o.ff);
    }
    var model_o = try ReceptorFieldModel.initWithFF(alloc, cav_o.owned.view(), cav_o.ff);
    defer model_o.deinit();
    const res_o = model_o.evaluateAutoSiteTriple(0.0, 0.0, 0.0);
    try std.testing.expect(res_o.hd < -0.66);
    try std.testing.expect(res_o.oa > 0.0);

    // 2. Identical geometry lined with positively charged N (H-bond donor wall).
    var cav_n = try buildCavity(alloc, 7, "N", 0.60, 1.8240, 0.1700);
    defer {
        cav_n.owned.deinit();
        alloc.free(cav_n.ff);
    }
    var model_n = try ReceptorFieldModel.initWithFF(alloc, cav_n.owned.view(), cav_n.ff);
    defer model_n.deinit();
    const res_n = model_n.evaluateAutoSiteTriple(0.0, 0.0, 0.0);
    try std.testing.expect(res_n.oa < -0.50);
    try std.testing.expect(res_n.hd > 0.0);

    // 3. Parallel evaluateProbeGrid determinism (1 thread vs 4 threads).
    var g1 = try evaluateProbeGrid(alloc, &model_o, ff_params.probeSpec(.HD), .{ -2.0, -2.0, -2.0 }, 5, 5, 5, 1.0, 1);
    defer g1.deinit();
    var g4 = try evaluateProbeGrid(alloc, &model_o, ff_params.probeSpec(.HD), .{ -2.0, -2.0, -2.0 }, 5, 5, 5, 1.0, 4);
    defer g4.deinit();
    try std.testing.expectEqualSlices(f32, g1.values, g4.values);
}
