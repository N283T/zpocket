//! Electrostatic and van der Waals energy grid calculation.
//!
//! For each pocket, builds a 0.3 Å resolution 3D grid covering the alpha
//! sphere extent. At every grid point, computes:
//!   - VdW energy: Lennard-Jones 12-6 with Boltzmann weighting
//!   - Electrostatic energy: Coulomb with sigmoidal distance-dependent
//!     dielectric and Boltzmann weighting
//!
//! After grid computation, energy values are assigned to alpha spheres
//! by nearest-grid-point lookup. Spheres are then classified as:
//!   - ACC (acceptor): electrostatic_energy ≤ -0.05
//!   - DON (donor):    electrostatic_energy ≥ +0.05
//!   - Neutral:        otherwise

const std = @import("std");
const types = @import("types.zig");
const topology = @import("topology.zig");
const coord_grid = @import("coord_grid.zig");
const ff_params = @import("ff_params.zig");

// ===== Constants =====

/// Energy grid resolution in Angstroms.
pub const grid_resolution: f32 = 0.3;

/// Boltzmann constant in kcal/(mol·K).
const kb: f32 = 0.0019872041;

/// Temperature in Kelvin (~37°C body temperature).
const temperature: f32 = 310.0;

/// kB * T product.
const kbt: f32 = kb * temperature;

/// Bulk water dielectric constant.
const eps: f32 = 78.4;

/// Sigmoidal dielectric parameter A.
const dielectric_A: f32 = -8.5525;

/// Sigmoidal dielectric parameter B = eps - A.
const dielectric_B: f32 = eps - dielectric_A;

/// Sigmoidal exponential decay constant.
const dielectric_lambda: f32 = 0.003627;

/// Sigmoidal function steepness parameter.
const dielectric_k: f32 = 7.7839;

/// Distance below which atom-probe interaction is repulsive (clash).
const clash_distance: f32 = 1.4;

/// Distance cutoff for electrostatic interactions.
const elec_cutoff: f32 = 8.5;

/// Repulsive VdW penalty for clashing distances.
const clash_penalty: f32 = 100.0;

/// Initial grid value (slight negative bias as in fpocket).
const grid_init_value: f32 = -0.001;

/// Probe radius for sigma calculation (carbon-like probe).
const probe_radius: f32 = 1.4;

/// ACC/DON classification thresholds.
pub const acc_threshold: f32 = -0.05;
pub const don_threshold: f32 = 0.05;

/// Maximum number of neighbor atoms from grid lookup.
const max_neighbor_atoms: usize = 1000;

// ===== Energy Grid Type =====

/// A 3D energy grid covering a pocket's extent.
pub const EnergyGrid = struct {
    /// Flat array of grid values, indexed as [ix * ny * nz + iy * nz + iz].
    values: []f32,
    /// Grid origin in Angstroms.
    origin: [3]f32,
    /// Grid dimensions.
    nx: u32,
    ny: u32,
    nz: u32,
    /// Grid spacing in Angstroms.
    resolution: f32,

    allocator: std.mem.Allocator,

    pub fn deinit(self: *EnergyGrid) void {
        if (self.values.len > 0) {
            self.allocator.free(self.values);
        }
        self.* = undefined;
    }

    pub fn flatIndex(self: EnergyGrid, ix: u32, iy: u32, iz: u32) usize {
        return @as(usize, ix) * @as(usize, self.ny) * @as(usize, self.nz) +
            @as(usize, iy) * @as(usize, self.nz) +
            @as(usize, iz);
    }

    /// Get the grid value at a world-space position (nearest grid point).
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

/// Energy grids for a single pocket (VdW + electrostatic).
pub const PocketEnergyGrids = struct {
    vdw: EnergyGrid,
    elec: EnergyGrid,

    pub fn deinit(self: *PocketEnergyGrids) void {
        self.vdw.deinit();
        self.elec.deinit();
    }
};

// ===== Public API =====

/// Calculate energy grids for all pockets and assign energies to alpha spheres.
///
/// Modifies `spheres` in place (sets `electrostatic_energy`).
/// Returns per-pocket energy grids (caller owns, call deinit on each).
pub fn calculatePocketEnergyGrids(
    allocator: std.mem.Allocator,
    pockets: []const types.Pocket,
    spheres: []types.AlphaSphere,
    atom_grid: coord_grid.CoordGrid,
    ff_atoms: []const topology.AtomFF,
    atom_xs: []const f64,
    atom_ys: []const f64,
    atom_zs: []const f64,
) ![]PocketEnergyGrids {
    const grids = try allocator.alloc(PocketEnergyGrids, pockets.len);
    errdefer {
        for (grids) |*g| g.deinit();
        allocator.free(grids);
    }

    // Initialize to undefined so errdefer knows what to clean up.
    for (grids) |*g| {
        g.vdw = EnergyGrid{
            .values = &.{},
            .origin = .{ 0, 0, 0 },
            .nx = 0,
            .ny = 0,
            .nz = 0,
            .resolution = grid_resolution,
            .allocator = allocator,
        };
        g.elec = EnergyGrid{
            .values = &.{},
            .origin = .{ 0, 0, 0 },
            .nx = 0,
            .ny = 0,
            .nz = 0,
            .resolution = grid_resolution,
            .allocator = allocator,
        };
    }

    for (pockets, 0..) |pocket, pi| {
        grids[pi] = try calculateSinglePocketGrids(
            allocator,
            pocket,
            spheres,
            atom_grid,
            ff_atoms,
            atom_xs,
            atom_ys,
            atom_zs,
        );

        // Assign electrostatic energies to alpha spheres in this pocket.
        for (pocket.sphere_indices) |si| {
            if (si >= spheres.len) continue;
            const cx: f32 = @floatCast(spheres[si].center[0]);
            const cy: f32 = @floatCast(spheres[si].center[1]);
            const cz: f32 = @floatCast(spheres[si].center[2]);
            spheres[si].electrostatic_energy = grids[pi].elec.getValue(cx, cy, cz) orelse grid_init_value;
        }
    }

    return grids;
}

/// Calculate VdW and electrostatic energy grids for a single pocket.
fn calculateSinglePocketGrids(
    allocator: std.mem.Allocator,
    pocket: types.Pocket,
    spheres: []const types.AlphaSphere,
    atom_grid: coord_grid.CoordGrid,
    ff_atoms: []const topology.AtomFF,
    atom_xs: []const f64,
    atom_ys: []const f64,
    atom_zs: []const f64,
) !PocketEnergyGrids {
    // Find bounding box from alpha sphere centers ± radii.
    var xmin: f32 = std.math.inf(f32);
    var xmax: f32 = -std.math.inf(f32);
    var ymin: f32 = std.math.inf(f32);
    var ymax: f32 = -std.math.inf(f32);
    var zmin: f32 = std.math.inf(f32);
    var zmax: f32 = -std.math.inf(f32);

    for (pocket.sphere_indices) |si| {
        if (si >= spheres.len) continue;
        const s = spheres[si];
        const r: f32 = @floatCast(s.radius);
        const cx: f32 = @floatCast(s.center[0]);
        const cy: f32 = @floatCast(s.center[1]);
        const cz: f32 = @floatCast(s.center[2]);
        xmin = @min(xmin, cx - r);
        xmax = @max(xmax, cx + r);
        ymin = @min(ymin, cy - r);
        ymax = @max(ymax, cy + r);
        zmin = @min(zmin, cz - r);
        zmax = @max(zmax, cz + r);
    }

    // Handle degenerate case.
    if (xmin > xmax) {
        xmin = 0;
        xmax = 0;
        ymin = 0;
        ymax = 0;
        zmin = 0;
        zmax = 0;
    }

    const nx: u32 = 1 + @as(u32, @intFromFloat((xmax - xmin) / grid_resolution));
    const ny: u32 = 1 + @as(u32, @intFromFloat((ymax - ymin) / grid_resolution));
    const nz: u32 = 1 + @as(u32, @intFromFloat((zmax - zmin) / grid_resolution));

    // Sanity check: reject absurdly large grids (>10000 cells per axis ≈ 3000 Å).
    const max_grid_dim: u32 = 10_000;
    if (nx > max_grid_dim or ny > max_grid_dim or nz > max_grid_dim) {
        return error.GridDimensionTooLarge;
    }

    const total = @as(usize, nx) * @as(usize, ny) * @as(usize, nz);

    // Allocate VdW and electrostatic grids.
    const vdw_values = try allocator.alloc(f32, total);
    errdefer allocator.free(vdw_values);
    @memset(vdw_values, grid_init_value);

    const elec_values = try allocator.alloc(f32, total);
    errdefer allocator.free(elec_values);
    @memset(elec_values, grid_init_value);

    var vdw_grid = EnergyGrid{
        .values = vdw_values,
        .origin = .{ xmin, ymin, zmin },
        .nx = nx,
        .ny = ny,
        .nz = nz,
        .resolution = grid_resolution,
        .allocator = allocator,
    };

    var elec_grid = EnergyGrid{
        .values = elec_values,
        .origin = .{ xmin, ymin, zmin },
        .nx = nx,
        .ny = ny,
        .nz = nz,
        .resolution = grid_resolution,
        .allocator = allocator,
    };

    // Compute energies at each grid point.
    var neighbor_buf: [max_neighbor_atoms]u32 = undefined;

    for (0..nx) |ix| {
        for (0..ny) |iy| {
            for (0..nz) |iz| {
                const gx = xmin + @as(f32, @floatFromInt(ix)) * grid_resolution;
                const gy = ymin + @as(f32, @floatFromInt(iy)) * grid_resolution;
                const gz = zmin + @as(f32, @floatFromInt(iz)) * grid_resolution;

                const neighbors = atom_grid.getNeighborAtoms(gx, gy, gz, &neighbor_buf);
                const fi = vdw_grid.flatIndex(@intCast(ix), @intCast(iy), @intCast(iz));

                computeGridPointEnergy(
                    gx,
                    gy,
                    gz,
                    neighbors,
                    ff_atoms,
                    atom_xs,
                    atom_ys,
                    atom_zs,
                    &vdw_grid.values[fi],
                    &elec_grid.values[fi],
                );
            }
        }
    }

    return PocketEnergyGrids{
        .vdw = vdw_grid,
        .elec = elec_grid,
    };
}

/// Compute VdW and electrostatic energy at a single grid point.
fn computeGridPointEnergy(
    gx: f32,
    gy: f32,
    gz: f32,
    neighbor_indices: []const u32,
    ff_atoms: []const topology.AtomFF,
    atom_xs: []const f64,
    atom_ys: []const f64,
    atom_zs: []const f64,
    vdw_out: *f32,
    elec_out: *f32,
) void {
    for (neighbor_indices) |idx| {
        const ff = ff_atoms[idx];
        if (!ff.has_well_depth) continue;

        const ax: f32 = @floatCast(atom_xs[idx]);
        const ay: f32 = @floatCast(atom_ys[idx]);
        const az: f32 = @floatCast(atom_zs[idx]);

        const dx = gx - ax;
        const dy = gy - ay;
        const dz = gz - az;
        const d = @sqrt(dx * dx + dy * dy + dz * dz);

        // Clash check: if grid point is inside atom VdW sphere.
        if (d < clash_distance) {
            vdw_out.* += clash_penalty;
            // elec_out unchanged (add 0.0).
            return; // fpocket returns early on clash.
        }

        // LJ 12-6 van der Waals energy.
        // Sigma: geometric mean of (atom_radius + probe_radius) and default C* radius.
        const sigma = @sqrt((ff.radius + probe_radius) * ff_params.atom_types[ff_params.wildcard_carbon_index].radius);
        // Epsilon: geometric mean of atom well_depth and default C well_depth.
        const epsilon = @sqrt(ff.well_depth * ff_params.atom_types[ff_params.default_carbon_index].well_depth);

        const sr = sigma / d;
        const sr6 = sr * sr * sr * sr * sr * sr;
        const sr12 = sr6 * sr6;
        const cur_vdw = 4.0 * epsilon * (sr12 - sr6);

        // Boltzmann-weighted VdW energy.
        vdw_out.* += @exp(-cur_vdw / kbt) * cur_vdw;

        // Electrostatic energy.
        const charge = ff.charge; // Already converted from AMBER units.
        if (charge != 0.0 and d < elec_cutoff) {
            // Distance-dependent sigmoidal dielectric function.
            const diel = dielectric_A + dielectric_B / (1.0 + dielectric_k * @exp(-dielectric_lambda * dielectric_B * d));
            const cur_elec = charge / (d * diel);

            // Boltzmann-weighted electrostatic energy.
            elec_out.* += @exp(-cur_elec / kbt) * cur_elec;
        }
    }
}

/// Classify an alpha sphere based on its electrostatic energy.
pub const SphereClass = enum {
    /// Hydrogen bond acceptor (energy ≤ -0.05).
    acc,
    /// Hydrogen bond donor (energy ≥ +0.05).
    don,
    /// Neutral (apolar/polar without strong electrostatic character).
    neutral,
};

pub fn classifySphere(e: f32) SphereClass {
    std.debug.assert(!std.math.isNan(e));
    if (e <= acc_threshold) return .acc;
    if (e >= don_threshold) return .don;
    return .neutral;
}

// ===== Tests =====

test "classifySphere: thresholds" {
    try std.testing.expectEqual(SphereClass.acc, classifySphere(-0.1));
    try std.testing.expectEqual(SphereClass.acc, classifySphere(-0.05));
    try std.testing.expectEqual(SphereClass.don, classifySphere(0.1));
    try std.testing.expectEqual(SphereClass.don, classifySphere(0.05));
    try std.testing.expectEqual(SphereClass.neutral, classifySphere(0.0));
    try std.testing.expectEqual(SphereClass.neutral, classifySphere(0.04));
    try std.testing.expectEqual(SphereClass.neutral, classifySphere(-0.04));
}

test "computeGridPointEnergy: no neighbors" {
    const ff = [_]topology.AtomFF{};
    const xs = [_]f64{};
    const ys = [_]f64{};
    const zs = [_]f64{};
    const neighbors = [_]u32{};

    var vdw: f32 = 0.0;
    var elec: f32 = 0.0;
    computeGridPointEnergy(0.0, 0.0, 0.0, &neighbors, &ff, &xs, &ys, &zs, &vdw, &elec);

    try std.testing.expectEqual(@as(f32, 0.0), vdw);
    try std.testing.expectEqual(@as(f32, 0.0), elec);
}

test "computeGridPointEnergy: clash returns penalty" {
    const ff = [_]topology.AtomFF{
        .{ .charge = 0.5, .radius = 1.9, .well_depth = 0.1, .has_well_depth = true },
    };
    const xs = [_]f64{0.0};
    const ys = [_]f64{0.0};
    const zs = [_]f64{0.0};
    const neighbors = [_]u32{0};

    var vdw: f32 = 0.0;
    var elec: f32 = 0.0;
    // Grid point at (0.5, 0, 0) is within clash_distance (1.4 Å) of atom at origin.
    computeGridPointEnergy(0.5, 0.0, 0.0, &neighbors, &ff, &xs, &ys, &zs, &vdw, &elec);

    try std.testing.expectEqual(@as(f32, clash_penalty), vdw);
    try std.testing.expectEqual(@as(f32, 0.0), elec);
}

test "computeGridPointEnergy: distant atom produces small energy" {
    const ff = [_]topology.AtomFF{
        .{ .charge = 0.5, .radius = 1.9, .well_depth = 0.1, .has_well_depth = true },
    };
    const xs = [_]f64{0.0};
    const ys = [_]f64{0.0};
    const zs = [_]f64{0.0};
    const neighbors = [_]u32{0};

    var vdw: f32 = 0.0;
    var elec: f32 = 0.0;
    // Grid point at (5.0, 0, 0) is 5 Å away — should produce finite energy.
    computeGridPointEnergy(5.0, 0.0, 0.0, &neighbors, &ff, &xs, &ys, &zs, &vdw, &elec);

    try std.testing.expect(std.math.isFinite(vdw));
    try std.testing.expect(std.math.isFinite(elec));
    // Both should be non-zero for a charged atom.
    try std.testing.expect(vdw != 0.0);
    try std.testing.expect(elec != 0.0);
}

test "EnergyGrid.getValue: out of bounds returns null" {
    const allocator = std.testing.allocator;
    const vals = try allocator.alloc(f32, 8);
    defer allocator.free(vals);
    @memset(vals, 1.0);

    const grid = EnergyGrid{
        .values = vals,
        .origin = .{ 0.0, 0.0, 0.0 },
        .nx = 2,
        .ny = 2,
        .nz = 2,
        .resolution = 1.0,
        .allocator = allocator,
    };

    try std.testing.expect(grid.getValue(-1.0, 0.0, 0.0) == null);
    try std.testing.expect(grid.getValue(0.0, 0.0, 0.0) != null);
    try std.testing.expectEqual(@as(f32, 1.0), grid.getValue(0.0, 0.0, 0.0).?);
}
