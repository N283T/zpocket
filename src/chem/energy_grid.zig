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
