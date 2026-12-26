//! `zpocket.inflate` (`ProbeInflate`): Single-Shot Directed-LRT + Mechanics +
//! Zero-MD Top8000 Side-Chain Rotamer Gate Probe Inflation Engine.
//!
//! Combines:
//!   - `seeds`: Subsurface tiny micro-void & shallow indentation seeding (`r in [2.0, 4.5] A`)
//!   - `rotamer_gate`: Fast Zero-MD Top8000 side-chain rotamer gate opener (14 gatekeepers)
//!   - `engine`: Single-eigensolve `znma.mechanics` (Directed LRT + Binding Leverage +
//!     Fast-DPA + Wall Rigidity Contrast + PRS) + single-shot physical probe inflation
//!     (rigid-residue lifted LRT + clash-free rotamer patch + post-inflation C/OA/HD probes)
//!     + cumulative `I0..I4` ablations + per-residue profiles.

const std = @import("std");
const Allocator = std.mem.Allocator;
const sv = @import("../model/structure_view.zig");
const ensemble_mod = @import("../dyn/ensemble.zig");

pub const seeds = @import("seeds.zig");
pub const rotamer_gate = @import("rotamer_gate.zig");
pub const engine = @import("engine.zig");

pub const SeedParams = seeds.SeedParams;
pub const SeedLocus = seeds.SeedLocus;
pub const SeedResult = seeds.SeedResult;
pub const RotamerParams = rotamer_gate.RotamerParams;
pub const GatekeeperMove = rotamer_gate.GatekeeperMove;
pub const RotamerPatch = rotamer_gate.RotamerPatch;
pub const EnmKind = engine.EnmKind;
pub const DeviceKind = engine.DeviceKind;
pub const LeverageWeighting = engine.LeverageWeighting;
pub const AblationMode = engine.AblationMode;
pub const InflateParams = engine.InflateParams;
pub const InflateSite = engine.InflateSite;
pub const ResidueInflateProfile = engine.ResidueInflateProfile;
pub const OpenedConformation = engine.OpenedConformation;
pub const InflateVolumeMap = engine.InflateVolumeMap;
pub const InflateResult = engine.InflateResult;
pub const runInflate = engine.runInflate;

// ===== 4 Rigorous Synthetic Physics Oracles & Controls =====

/// Oracle 1 (Side-Chain Gate Cryptic Pocket — impossible for rigid Cα NMA!):
/// A rigid hydrophobic cavity (centered around (0, 0, -2.5)) whose interior is
/// completely plugged by a bulky PHE gatekeeper sidechain (`chi1 = -65°`, `chi2 = -85°`)
/// pointing directly into the cavity, with an open escape corridor on the `t80`/`p90` side!
fn buildSidechainGateOracle(allocator: Allocator) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    errdefer b.deinit(allocator);

    // Residue 1: Bulky PHE gatekeeper using exact ideal covalent geometry (from templates.zig).
    // Its aromatic ring (CG..CZ) extends along -z down to (0, 0, -3.7), plugging the cavity!
    // Rotating chi1 to t80 (-177°) or p90 (+63°) swings the ring cleanly out into open solvent (+x/+y)!
    const phe_atoms = [_]struct { name: []const u8, elem: u8, pos: [3]f64 }{
        .{ .name = "N", .elem = 7, .pos = .{ 1.317, 0.962, 1.014 } },
        .{ .name = "CA", .elem = 6, .pos = .{ -0.020, 0.426, 1.300 } },
        .{ .name = "C", .elem = 6, .pos = .{ -0.109, 0.047, 2.756 } },
        .{ .name = "O", .elem = 8, .pos = .{ 0.879, -0.317, 3.346 } },
        .{ .name = "CB", .elem = 6, .pos = .{ -0.270, -0.809, 0.434 } },
        .{ .name = "CG", .elem = 6, .pos = .{ -0.181, -0.430, -1.020 } },
        .{ .name = "CD1", .elem = 6, .pos = .{ 1.031, -0.498, -1.680 } },
        .{ .name = "CD2", .elem = 6, .pos = .{ -1.314, -0.018, -1.698 } },
        .{ .name = "CE1", .elem = 6, .pos = .{ 1.112, -0.150, -3.015 } },
        .{ .name = "CE2", .elem = 6, .pos = .{ -1.231, 0.333, -3.032 } },
        .{ .name = "CZ", .elem = 6, .pos = .{ -0.018, 0.265, -3.691 } },
    };
    for (phe_atoms) |pa| {
        try b.append(allocator, .{
            .x = pa.pos[0],
            .y = pa.pos[1],
            .z = pa.pos[2],
            .vdw_radius = if (pa.elem == 6) 1.70 else 1.55,
            .element = pa.elem,
            .is_polar = (pa.elem != 6),
            .atom_name = pa.name,
            .comp_id = "PHE",
            .label_asym_id = "A",
            .label_seq_id = 1,
            .auth_asym_id = "A",
            .auth_seq_id = 1,
        });
    }

    // Build a dense rigid hydrophobic bowl (residues 2..N) enclosing the cavity around (0, 0, -3.0)
    // at radius ~4.2–5.2 A on the -z / -x / -y / +x / +y walls around z in [-6.5, -1.5],
    // leaving the +z / +x/+y side open so the PHE ring can flip out cleanly without steric clash!
    var seq: i32 = 2;
    const bowl_ring_z = [_]f64{ -6.2, -3.8, -1.8 };
    const n_ang: usize = 8;
    for (bowl_ring_z, 0..) |zc, zi| {
        const rad: f64 = if (zi == 0) 3.0 else 4.6;
        for (0..n_ang) |ai| {
            const theta = 2.0 * std.math.pi * @as(f64, @floatFromInt(ai)) / @as(f64, @floatFromInt(n_ang));
            const cx = rad * @cos(theta);
            const cy = rad * @sin(theta);
            const cur_seq = seq;
            seq += 1;
            try b.append(allocator, .{
                .x = cx,
                .y = cy,
                .z = zc,
                .vdw_radius = 1.70,
                .element = 6,
                .is_polar = false,
                .atom_name = "CA",
                .comp_id = "ALA",
                .label_asym_id = "A",
                .label_seq_id = cur_seq,
                .auth_asym_id = "A",
                .auth_seq_id = cur_seq,
            });
            try b.append(allocator, .{
                .x = cx * 0.85,
                .y = cy * 0.85,
                .z = zc - 0.5,
                .vdw_radius = 1.70,
                .element = 6,
                .is_polar = false,
                .atom_name = "CB",
                .comp_id = "ALA",
                .label_asym_id = "A",
                .label_seq_id = cur_seq,
                .auth_asym_id = "A",
                .auth_seq_id = cur_seq,
            });
        }
    }
    // Bottom cap at (0, 0, -7.2) so the bowl is enclosed underneath.
    const cap_pts = [_][3]f64{ .{ 0.0, 0.0, -7.2 }, .{ 1.6, 0.0, -7.2 }, .{ -1.6, 0.0, -7.2 } };
    for (cap_pts) |cp| {
        const cur_seq = seq;
        seq += 1;
        try b.append(allocator, .{
            .x = cp[0],
            .y = cp[1],
            .z = cp[2],
            .vdw_radius = 1.70,
            .element = 6,
            .is_polar = false,
            .atom_name = "CA",
            .comp_id = "ALA",
            .label_asym_id = "A",
            .label_seq_id = cur_seq,
            .auth_asym_id = "A",
            .auth_seq_id = cur_seq,
        });
    }

    return b.toOwned(allocator);
}

/// Oracle 2 (Two-Domain Clam-Shell Hinge):
/// Two rigid hydrophobic domains separated by a tight closed cleft at z = +-2.0 A,
/// connected by a flexible rear hinge at x = -10.5 A.
fn buildClamShellHingeOracle(allocator: Allocator) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    errdefer b.deinit(allocator);

    var seq: i32 = 1;
    const appendRes = struct {
        fn run(alloc: Allocator, builder: *sv.OwnedAtomsBuilder, s: *i32, cx: f64, cy: f64, cz: f64) !void {
            const cur = s.*;
            s.* += 1;
            const offs = [_][3]f64{ .{ 0, 0, 0 }, .{ 1.25, 0, 0 }, .{ 0, 1.30, 0 } };
            const nms = [_][]const u8{ "CA", "N", "CB" };
            const elems = [_]u8{ 6, 7, 6 };
            const pols = [_]bool{ false, true, false };
            for (0..3) |k| {
                try builder.append(alloc, .{
                    .x = cx + offs[k][0],
                    .y = cy + offs[k][1],
                    .z = cz + offs[k][2],
                    .vdw_radius = if (elems[k] == 6) 1.70 else 1.55,
                    .element = elems[k],
                    .is_polar = pols[k],
                    .atom_name = nms[k],
                    .comp_id = "LEU",
                    .label_asym_id = "A",
                    .label_seq_id = cur,
                    .auth_asym_id = "A",
                    .auth_seq_id = cur,
                });
            }
        }
    }.run;

    const xs = [_]f64{ -7.5, -3.75, 0.0, 3.75, 7.5 };
    const ys = [_]f64{ -5.0, -1.67, 1.67, 5.0 };
    for (xs) |x| {
        for (ys) |y| {
            try appendRes(allocator, &b, &seq, x, y, -2.0);
            try appendRes(allocator, &b, &seq, x, y, -5.8);
            try appendRes(allocator, &b, &seq, x, y, 2.0);
            try appendRes(allocator, &b, &seq, x, y, 5.8);
        }
    }
    // Rear flexible hinge at x = -10.5, z = 0.0 (jaws remain unconnected along the front/sides
    // so the softest normal mode opens the clam-shell hinge cleanly).
    for (ys) |y| {
        try appendRes(allocator, &b, &seq, -10.5, y, 0.0);
    }
    return b.toOwned(allocator);
}

/// Oracle 3 (Rigid Core Negative Control):
/// Uniform tightly packed rigid 3D lattice ball with no hinge, no seam, and no rotamer gates.
fn buildRigidCoreControl(allocator: Allocator) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    errdefer b.deinit(allocator);

    var seq: i32 = 1;
    var ix: i32 = -2;
    while (ix <= 2) : (ix += 1) {
        var iy: i32 = -2;
        while (iy <= 2) : (iy += 1) {
            var iz: i32 = -2;
            while (iz <= 2) : (iz += 1) {
                const fx = @as(f64, @floatFromInt(ix)) * 3.0;
                const fy = @as(f64, @floatFromInt(iy)) * 3.0;
                const fz = @as(f64, @floatFromInt(iz)) * 3.0;
                if (fx * fx + fy * fy + fz * fz > 7.2 * 7.2) continue;
                const cur = seq;
                seq += 1;
                try b.append(allocator, .{
                    .x = fx,
                    .y = fy,
                    .z = fz,
                    .vdw_radius = 1.70,
                    .element = 6,
                    .is_polar = false,
                    .atom_name = "CA",
                    .comp_id = "ALA",
                    .label_asym_id = "A",
                    .label_seq_id = cur,
                    .auth_asym_id = "A",
                    .auth_seq_id = cur,
                });
                try b.append(allocator, .{
                    .x = fx + 1.4,
                    .y = fy,
                    .z = fz,
                    .vdw_radius = 1.70,
                    .element = 6,
                    .is_polar = false,
                    .atom_name = "CB",
                    .comp_id = "ALA",
                    .label_asym_id = "A",
                    .label_seq_id = cur,
                    .auth_asym_id = "A",
                    .auth_seq_id = cur,
                });
            }
        }
    }
    return b.toOwned(allocator);
}

/// Oracle 4 (Floppy Tail Negative Control):
/// Compact rigid core attached to a long exposed floppy 12-residue N-terminal tail extending
/// into bulk solvent (high MSF, low enclosure, zero leverage/DPA).
fn buildFloppyTailControl(allocator: Allocator) !sv.OwnedAtoms {
    var b: sv.OwnedAtomsBuilder = .{};
    errdefer b.deinit(allocator);

    var seq: i32 = 1;
    // Compact rigid core centered at (0, 0, 0).
    var ix: i32 = -2;
    while (ix <= 2) : (ix += 1) {
        var iy: i32 = -2;
        while (iy <= 2) : (iy += 1) {
            var iz: i32 = -2;
            while (iz <= 2) : (iz += 1) {
                const fx = @as(f64, @floatFromInt(ix)) * 3.0;
                const fy = @as(f64, @floatFromInt(iy)) * 3.0;
                const fz = @as(f64, @floatFromInt(iz)) * 3.0;
                if (fx * fx + fy * fy + fz * fz > 6.5 * 6.5) continue;
                const cur = seq;
                seq += 1;
                try b.append(allocator, .{
                    .x = fx,
                    .y = fy,
                    .z = fz,
                    .vdw_radius = 1.70,
                    .element = 6,
                    .is_polar = false,
                    .atom_name = "CA",
                    .comp_id = "ALA",
                    .label_asym_id = "A",
                    .label_seq_id = cur,
                    .auth_asym_id = "A",
                    .auth_seq_id = cur,
                });
            }
        }
    }
    // Exposed floppy tail extending along +x from x = 9.0 to x = 42.0 A.
    for (0..12) |k| {
        const cur = seq;
        seq += 1;
        const tx = 9.0 + @as(f64, @floatFromInt(k)) * 3.0;
        const ty = @sin(@as(f64, @floatFromInt(k)) * 0.7) * 1.2;
        try b.append(allocator, .{
            .x = tx,
            .y = ty,
            .z = 0.0,
            .vdw_radius = 1.70,
            .element = 6,
            .is_polar = false,
            .atom_name = "CA",
            .comp_id = "GLY",
            .label_asym_id = "A",
            .label_seq_id = cur,
            .auth_asym_id = "A",
            .auth_seq_id = cur,
        });
    }
    return b.toOwned(allocator);
}

test "inflate oracle 1: sidechain-gate PHE cryptic pocket unlocks cleanly with < 1e-12 A bond error" {
    const alloc = std.testing.allocator;
    var owned = try buildSidechainGateOracle(alloc);
    defer owned.deinit();
    const view = owned.view();

    var res = try runInflate(alloc, view, .{
        .enm_kind = .pfanm,
        .n_modes = 8,
        .target_dr = 1.5,
        .ablation = .full,
        .device = .cpu,
        .n_threads = 2,
    });
    defer res.deinit();

    try std.testing.expect(res.sites.len >= 1);
    try std.testing.expectEqual(@as(usize, 1), res.n_gatekeepers_indexed);

    // At least one top site must trigger the PHE gatekeeper rotamer escape!
    var found_gate = false;
    for (res.sites) |s| {
        if (s.rotamer_patch.n_moves >= 1) {
            const mv = s.rotamer_patch.moves[0];
            if (mv.res_idx == 0 and mv.dr_rot > 0.2 and mv.dV_rot > 10.0 and mv.dSASA_hydro > 5.0) {
                found_gate = true;
                try std.testing.expect(mv.dE_rot < 5.0);
                try std.testing.expect(s.rotamer_score > 0.15);
            }
        }
    }
    try std.testing.expect(found_gate);

    // Top opened conformation must preserve PHE intra-residue covalent bonds < 1e-12 A.
    const op = res.top_opened.?;
    const bond_err = rotamer_gate.maxIntraResidueDistError(view, &res.res_map, 0, op.x, op.y, op.z);
    try std.testing.expect(bond_err < 1e-12);
    // Gatekeeper residue 0 must be flagged in per-residue profile!
    try std.testing.expect(res.residues[0].is_gatekeeper);
    try std.testing.expect(res.residues[0].inflate_score > 0.0);
}

test "inflate oracle 2: two-domain clam-shell hinge opens via single-shot Directed LRT" {
    const alloc = std.testing.allocator;
    var owned = try buildClamShellHingeOracle(alloc);
    defer owned.deinit();
    const view = owned.view();

    var res = try runInflate(alloc, view, .{
        .enm_kind = .pfanm,
        .n_modes = 10,
        .target_dr = 1.5,
        .ablation = .full,
        .device = .cpu,
        .n_threads = 2,
    });
    defer res.deinit();

    try std.testing.expect(res.sites.len >= 1);
    const top = res.sites[0];
    try std.testing.expect(top.chi_open > 0.0);
    try std.testing.expect(top.coop_ratio > 0.15);
    try std.testing.expect(top.lrt_score > 0.15);
    try std.testing.expect(top.binding_leverage_unit > 0.0);
    try std.testing.expect(top.fast_dpa_entropy > 0.0);
    try std.testing.expect(top.inflate_score > 0.25);
    try std.testing.expect(top.physically_inflated);
    try std.testing.expect(top.dv_total > 10.0);
    try std.testing.expect(top.min_inter_res_dist >= 1.8);
}

test "inflate oracles 3 & 4: true hinge/gate cavities outrank rigid core and floppy tail negative controls" {
    const alloc = std.testing.allocator;

    var hinge_owned = try buildClamShellHingeOracle(alloc);
    defer hinge_owned.deinit();
    var gate_owned = try buildSidechainGateOracle(alloc);
    defer gate_owned.deinit();
    var core_owned = try buildRigidCoreControl(alloc);
    defer core_owned.deinit();
    var tail_owned = try buildFloppyTailControl(alloc);
    defer tail_owned.deinit();

    const p = InflateParams{
        .enm_kind = .pfanm,
        .n_modes = 10,
        .target_dr = 1.5,
        .ablation = .full,
        .device = .cpu,
        .n_threads = 2,
    };

    var r_hinge = try runInflate(alloc, hinge_owned.view(), p);
    defer r_hinge.deinit();
    var r_gate = try runInflate(alloc, gate_owned.view(), p);
    defer r_gate.deinit();
    var r_core = try runInflate(alloc, core_owned.view(), p);
    defer r_core.deinit();
    var r_tail = try runInflate(alloc, tail_owned.view(), p);
    defer r_tail.deinit();

    const top_hinge = if (r_hinge.sites.len > 0) r_hinge.sites[0].inflate_score else 0.0;
    const top_gate = if (r_gate.sites.len > 0) r_gate.sites[0].inflate_score else 0.0;
    const top_core = if (r_core.sites.len > 0) r_core.sites[0].inflate_score else 0.0;
    const top_tail = if (r_tail.sites.len > 0) r_tail.sites[0].inflate_score else 0.0;

    // Both true cryptic cavities (clam-shell hinge & sidechain gate) must strictly outrank
    // BOTH the rigid core negative control and the floppy tail negative control!
    try std.testing.expect(top_hinge > top_core);
    try std.testing.expect(top_hinge > top_tail * 5.0);
    try std.testing.expect(top_gate > top_core * 1.5);
    try std.testing.expect(top_gate > top_tail * 10.0);
    // Hinge must have strictly higher hydrophobic/volume gain and lower absolute elastic energy than rigid core.
    if (r_core.sites.len > 0) {
        try std.testing.expect(r_hinge.sites[0].hydro_gain_score > r_core.sites[0].hydro_gain_score);
        try std.testing.expect(r_hinge.sites[0].min_elastic_energy < r_core.sites[0].min_elastic_energy);
    }

    // Floppy tail residues (last 12 GLY residues) must have strictly lower per-residue
    // score than the top cryptic hinge & gate residues.
    var max_tail_res: f64 = 0.0;
    for (r_tail.residues) |rp| {
        if (std.mem.eql(u8, rp.residue.comp_id.slice(), "GLY")) {
            if (rp.inflate_score > max_tail_res) max_tail_res = rp.inflate_score;
        }
    }
    try std.testing.expect(top_hinge > max_tail_res);
    try std.testing.expect(top_gate > max_tail_res);
}

test {
    _ = seeds;
    _ = rotamer_gate;
    _ = engine;
}
