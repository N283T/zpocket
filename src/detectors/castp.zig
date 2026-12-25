//! Engine 2: CASTp-style Discrete Flow Pocket, Void, Mouth, and Voronoi Tunnel Detector.
//!
//! Uses `ztopo.flow.analyzeBalls` (exact weighted-alpha discrete flow DAG with
//! certified predicates, Kahn acyclicity check, analytical inclusion-exclusion SA
//! volume/area, and 2D power-cell mouth area/perimeter) plus optional
//! `ztopo.tunnels.findPocketTunnels` (Voronoi dual-graph CAVER/MOLE exit tunnels).

const std = @import("std");
const Allocator = std.mem.Allocator;
const ztopo = @import("ztopo");
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const vg = @import("../geom/voxel_grid.zig");
const timing_mod = @import("../timing.zig");

pub const DetectError = error{
    NonFiniteInput,
    InputOutOfRange,
    OutOfMemory,
};

/// Detect topological pockets, voids, mouths, and optional exit tunnels via
/// discrete flow on the solvent-accessible weighted alpha complex.
pub fn detect(
    allocator: Allocator,
    atoms: sv.StructureView,
    params: params_mod.CastpParams,
    timing: ?*timing_mod.Timing,
) DetectError![]candidate.PocketCandidate {
    var lap = timing_mod.Lap.start(timing);
    const n = atoms.atomCount();
    if (n < 4) return &.{};

    const points = try allocator.alloc(ztopo.Vec3, n);
    defer allocator.free(points);
    const vdw = try allocator.alloc(f64, n);
    defer allocator.free(vdw);
    const weights = try allocator.alloc(f64, n);
    defer allocator.free(weights);

    for (0..n) |i| {
        const px = atoms.x[i];
        const py = atoms.y[i];
        const pz = atoms.z[i];
        const r_raw = atoms.vdw_radius[i];
        if (!std.math.isFinite(px) or !std.math.isFinite(py) or !std.math.isFinite(pz) or !std.math.isFinite(r_raw)) {
            return error.NonFiniteInput;
        }
        const r = if (r_raw > 0.0) r_raw else vg.default_vdw_radius;
        points[i] = .{ px, py, pz };
        vdw[i] = r;
        const rr = r + params.probe_radius;
        weights[i] = rr * rr;
    }

    var an = ztopo.flow.analyzeBalls(allocator, points, vdw, params.probe_radius, .{
        .compute_persistence = params.compute_persistence,
    }) catch |err| switch (err) {
        error.OutOfMemory => return error.OutOfMemory,
        error.NonFiniteInput => return error.NonFiniteInput,
        error.InputOutOfRange => return error.InputOutOfRange,
        else => return &.{},
    };
    defer an.deinit(allocator);
    lap.mark(.triangulation);

    // Optional Voronoi dual-graph tunnel extraction from each pocket's deepest finite sink.
    var tunnel_res_opt: ?ztopo.tunnels.Result = null;
    defer if (tunnel_res_opt) |*tr| tr.deinit(allocator);
    if (params.compute_tunnels and an.result.items.len > 0) {
        const cost_model: ztopo.tunnels.CostModel = switch (params.tunnel_cost_model) {
            .caver => .caver,
            .widest => .widest,
        };
        tunnel_res_opt = ztopo.tunnels.findPocketTunnels(
            allocator,
            points,
            weights,
            vdw,
            an.filtration.simplices,
            an.result,
            0.0,
            .{
                .cost_model = cost_model,
                .min_radius = params.tunnel_min_radius,
            },
        ) catch |err| switch (err) {
            error.OutOfMemory => return error.OutOfMemory,
            error.InvalidInput => null,
        };
    }

    lap = timing_mod.Lap.start(timing);
    var out: std.ArrayList(candidate.PocketCandidate) = .empty;
    errdefer {
        for (out.items) |*p| p.deinit(allocator);
        out.deinit(allocator);
    }

    for (an.result.items, 0..) |fp, idx| {
        if (fp.sa_volume < params.min_volume) continue;

        const tet_indices = try allocator.dupe(u32, fp.tet_simplices);
        errdefer allocator.free(tet_indices);

        const lining = try candidate.populateLining(allocator, atoms, fp.atoms);
        errdefer {
            if (lining.atoms.len > 0) allocator.free(lining.atoms);
            if (lining.residues.len > 0) allocator.free(lining.residues);
        }

        // Convert analytical mouths.
        var mouths: []candidate.Mouth = &.{};
        errdefer if (mouths.len > 0) allocator.free(mouths);
        if (fp.mouths.len > 0) {
            mouths = try allocator.alloc(candidate.Mouth, fp.mouths.len);
            for (fp.mouths, mouths) |m, *dst| {
                const eff_r = if (m.area > 0.0) @sqrt(m.area / std.math.pi) else 0.0;
                dst.* = .{
                    .center = m.centroid,
                    .area = m.area,
                    .effective_radius = eff_r,
                    .n_triangles = m.triangles,
                    .perimeter = m.perimeter,
                    .normal = m.normal,
                };
            }
        }

        // Attach optional tunnel info.
        var tunnels: []candidate.TunnelInfo = &.{};
        errdefer {
            for (tunnels) |*t| t.deinit(allocator);
            if (tunnels.len > 0) allocator.free(tunnels);
        }
        if (tunnel_res_opt) |tr| {
            if (idx < tr.items.len) {
                if (tr.items[idx]) |tun| {
                    tunnels = try allocator.alloc(candidate.TunnelInfo, 1);
                    tunnels[0] = .{};
                    const cl = try allocator.alloc(candidate.TunnelSphere, tun.centerline.len);
                    for (tun.centerline, cl) |cs, *dst| {
                        dst.* = .{ .center = cs.center, .radius = cs.radius };
                    }
                    tunnels[0] = .{
                        .bottleneck_radius = tun.bottleneck_radius,
                        .bottleneck_point = tun.bottleneck_point,
                        .length = tun.length,
                        .straight_length = tun.straight_length,
                        .curvature = tun.curvature,
                        .centerline = cl,
                    };
                }
            }
        }

        // Compute tight AABB and bounding radius from lining atom centers.
        var aabb_min: [3]f64 = @splat(std.math.inf(f64));
        var aabb_max: [3]f64 = @splat(-std.math.inf(f64));
        var max_r2: f64 = 0.0;
        if (lining.atoms.len > 0) {
            for (lining.atoms) |ai| {
                const p = atoms.pos(ai);
                inline for (0..3) |d| {
                    aabb_min[d] = @min(aabb_min[d], p[d]);
                    aabb_max[d] = @max(aabb_max[d], p[d]);
                }
                const dx = p[0] - fp.centroid[0];
                const dy = p[1] - fp.centroid[1];
                const dz = p[2] - fp.centroid[2];
                max_r2 = @max(max_r2, dx * dx + dy * dy + dz * dz);
            }
        } else {
            aabb_min = fp.centroid;
            aabb_max = fp.centroid;
        }

        try out.append(allocator, .{
            .detector = .castp,
            .geometry = .{
                .tetrahedra = .{
                    .tet_indices = tet_indices,
                    .tet_volume = fp.tet_volume,
                    .sa_volume = fp.sa_volume,
                    .sa_area = fp.sa_area,
                    .h2_birth = if (std.math.isFinite(fp.birth)) fp.birth else null,
                    .h2_death = if (std.math.isFinite(fp.death)) fp.death else null,
                },
            },
            .lining_atoms = lining.atoms,
            .lining_residues = lining.residues,
            .centroid = fp.centroid,
            .aabb_min = aabb_min,
            .aabb_max = aabb_max,
            .bounding_radius = @sqrt(max_r2),
            .is_void = (fp.kind == .void),
            .mouths = mouths,
            .tunnels = tunnels,
        });
    }

    lap.mark(.clustering);
    return out.toOwnedSlice(allocator);
}

// ===== Tests =====

const loader = @import("../io/loader.zig");

fn makeFibShell(allocator: Allocator, n_atoms: usize, radius: f64, r_vdw: f64, aperture_z_cutoff: ?f64) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(allocator);
    const golden: f64 = std.math.pi * (3.0 - @sqrt(5.0));
    var seq: i32 = 1;
    for (0..n_atoms) |k| {
        const kf: f64 = @floatFromInt(k);
        const nf: f64 = @floatFromInt(n_atoms);
        const z_unit = 1.0 - (2.0 * kf + 1.0) / nf;
        if (aperture_z_cutoff) |cut| {
            if (z_unit > cut) continue;
        }
        const rr = @sqrt(@max(0.0, 1.0 - z_unit * z_unit));
        const th = kf * golden;
        try b.append(allocator, .{
            .x = radius * rr * @cos(th),
            .y = radius * rr * @sin(th),
            .z = radius * z_unit,
            .vdw_radius = r_vdw,
            .element = 6,
            .is_polar = false,
            .atom_name = "CA",
            .comp_id = "ALA",
            .label_asym_id = "A",
            .label_seq_id = seq,
            .auth_asym_id = "A",
            .auth_seq_id = seq,
        });
        seq += 1;
    }
    return b.toOwned(allocator);
}

test "castp: hollow sphere void has is_void=true, 0 mouths, exact SA volume" {
    const alloc = std.testing.allocator;
    var shell = try makeFibShell(alloc, 120, 6.0, 1.7, null);
    defer shell.deinit();

    const cands = try detect(alloc, shell.view(), .{ .probe_radius = 1.4, .min_volume = 10.0 }, null);
    defer {
        for (cands) |*c| c.deinit(alloc);
        alloc.free(cands);
    }

    try std.testing.expectEqual(@as(usize, 1), cands.len);
    const p = cands[0];
    try std.testing.expect(p.is_void);
    try std.testing.expectEqual(@as(usize, 0), p.mouths.len);
    // SAS inner radius ~ 6.0 - (1.7 + 1.4) = 2.9 A -> ~102 A^3 (spherical cap chord correction gives ~100-115 A^3).
    const sa_vol = p.geometry.tetrahedra.sa_volume;
    try std.testing.expect(sa_vol > 90.0 and sa_vol < 130.0);
    try std.testing.expect(p.geometry.tetrahedra.sa_area > 80.0);
    try std.testing.expect(p.geometry.tetrahedra.h2_birth != null);
    try std.testing.expect(p.geometry.tetrahedra.h2_death != null);
    try std.testing.expect(p.lining_atoms.len >= 50);
    try std.testing.expect(p.lining_residues.len >= 50);
}

test "castp: 1-aperture sphere yields 1 pocket with 1 mouth" {
    const alloc = std.testing.allocator;
    // Open a polar cap above z_unit > 0.72 (~44 deg half-angle aperture) so it's a pocket with 1 mouth.
    var shell = try makeFibShell(alloc, 140, 6.5, 1.7, 0.72);
    defer shell.deinit();

    const cands = try detect(alloc, shell.view(), .{ .probe_radius = 1.4, .min_volume = 10.0, .compute_tunnels = true }, null);
    defer {
        for (cands) |*c| c.deinit(alloc);
        alloc.free(cands);
    }

    try std.testing.expectEqual(@as(usize, 1), cands.len);
    const p = cands[0];
    try std.testing.expect(!p.is_void);
    try std.testing.expectEqual(@as(usize, 1), p.mouths.len);
    try std.testing.expect(p.mouths[0].area > 0.0);
    try std.testing.expect(p.mouths[0].perimeter > 0.0);
    try std.testing.expect(p.mouths[0].normal[2] > 0.5);
    try std.testing.expectEqual(@as(usize, 1), p.tunnels.len);
    try std.testing.expect(p.tunnels[0].bottleneck_radius > 1.0);
    try std.testing.expect(p.tunnels[0].length > 0.0);
    try std.testing.expect(p.tunnels[0].centerline.len >= 2);
}

test "castp: 2-mouth open tube with tunnels recovers both mouths and bottleneck" {
    const alloc = std.testing.allocator;
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(alloc);

    const n_ring: usize = 18;
    const z_vals = [_]f64{ -6.0, -4.5, -3.0, -1.5, 0.0, 1.5, 3.0, 4.5, 6.0 };
    const r_vals = [_]f64{ 4.8, 5.2, 5.2, 4.6, 3.6, 4.6, 5.2, 5.2, 4.8 };
    var seq: i32 = 1;
    for (z_vals, r_vals, 0..) |z, rad, ri| {
        const phase: f64 = if (ri % 2 == 1) std.math.pi / @as(f64, @floatFromInt(n_ring)) else 0.0;
        for (0..n_ring) |ci| {
            const th = phase + 2.0 * std.math.pi * @as(f64, @floatFromInt(ci)) / @as(f64, @floatFromInt(n_ring));
            try b.append(alloc, .{
                .x = rad * @cos(th),
                .y = rad * @sin(th),
                .z = z,
                .vdw_radius = 1.6,
                .element = 6,
                .is_polar = false,
                .atom_name = "CA",
                .comp_id = "ALA",
                .label_asym_id = "A",
                .label_seq_id = seq,
                .auth_asym_id = "A",
                .auth_seq_id = seq,
            });
            seq += 1;
        }
    }
    var tube = try b.toOwned(alloc);
    defer tube.deinit();

    const cands = try detect(alloc, tube.view(), .{
        .probe_radius = 1.4,
        .min_volume = 10.0,
        .compute_persistence = false,
        .compute_tunnels = true,
        .tunnel_cost_model = .widest,
    }, null);
    defer {
        for (cands) |*c| c.deinit(alloc);
        alloc.free(cands);
    }

    try std.testing.expect(cands.len >= 1);
    const p = cands[0];
    try std.testing.expect(!p.is_void);
    // Tube has 2 open mouths (or if split by neck into 2 halves, each has 1 mouth).
    var total_mouths: usize = 0;
    var has_tunnel = false;
    for (cands) |c| {
        total_mouths += c.mouths.len;
        if (c.tunnels.len > 0) {
            has_tunnel = true;
            try std.testing.expect(c.tunnels[0].bottleneck_radius > 1.0);
            try std.testing.expect(c.tunnels[0].curvature >= 1.0 - 1e-6);
        }
    }
    try std.testing.expect(total_mouths >= 2);
    try std.testing.expect(has_tunnel);
}

test "castp: real protein small.pdb detects pockets cleanly" {
    const alloc = std.testing.allocator;
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    const cands = try detect(alloc, loaded.detectionView(), .{
        .probe_radius = 1.4,
        .min_volume = 10.0,
        .compute_tunnels = true,
    }, null);
    defer {
        for (cands) |*c| c.deinit(alloc);
        alloc.free(cands);
    }

    try std.testing.expect(cands.len > 0);
    for (cands) |p| {
        try std.testing.expect(p.geometry.tetrahedra.sa_volume >= 10.0);
        try std.testing.expect(p.lining_atoms.len > 0);
        try std.testing.expect(p.lining_residues.len > 0);
    }
}
