//! Scale-free, cross-protein comparable TopoField scorer (Stage 4 of `TopoField`).
//!
//! Integrates only the top ligand-sized core `V_cap = 180.0 A^3` (probe-center
//! volume, corresponding to ~450-500 A^3 SES volume of a 500 Da drug) with ZERO
//! per-protein min-max normalization:
//!
//!     S_lig(P_k) = (1 / V_atom_center) * sum_{j=1}^{min(|P_k|, floor(V_cap / h^3))} phi_(j) * h^3
//!
//! Geometry-only ablation (`TF-A0..A2`) replaces physical `a(g)` with
//! `a_geom(g) = E(g) * min(r_clear(g), 5.0) / 5.0`, where
//! `E(g) = clamp((1/R_inaccess(g) - 1/R_max) / (1/r_min - 1/R_max), 0, 1)`.
//!
//! Druggability `S_drug in (0, 1)` is computed separately from scale-free local
//! features `(S_lig, mean_burial, f_hyd, volume_center, |net_charge|)`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const candidate = @import("../model/candidate.zig");
const params_mod = @import("../model/params.zig");

pub const ScoreComponents = struct {
    /// Scale-free ligandability score `S_lig` (effective kcal/mol when physics enabled).
    s_lig: f64,
    /// Separate druggability probability estimate in `(0, 1)`.
    s_drug: f64,
};

/// Compute geometry-only enclosure affinity `a_geom(g) in [0, 1]`.
pub inline fn geomAffinity(r_inaccess: f64, r_clear: f64, r_min: f64, r_max: f64) f64 {
    const inv_span = (1.0 / r_min) - (1.0 / r_max);
    const enc = if (inv_span > 0.0 and std.math.isFinite(r_inaccess) and r_inaccess > 0.0)
        std.math.clamp(((1.0 / r_inaccess) - (1.0 / r_max)) / inv_span, 0.0, 1.0)
    else
        1.0;
    return enc * (@min(@max(0.0, r_clear), 5.0) / 5.0);
}

/// Compute scale-free `S_lig` from per-voxel weighted densities `phi` (sorted descending internally).
/// When `enable_v_cap` is true, integrates only the top `floor(v_cap / h^3)` voxels.
pub fn computeLigandabilityScore(
    allocator: Allocator,
    phi_vals: []const f64,
    voxel_size: f64,
    v_cap: f64,
    v_atom_center: f64,
    enable_v_cap: bool,
) Allocator.Error!f64 {
    if (phi_vals.len == 0 or voxel_size <= 0.0 or v_atom_center <= 0.0) return 0.0;
    const voxel_vol = voxel_size * voxel_size * voxel_size;

    const sorted = try allocator.dupe(f64, phi_vals);
    defer allocator.free(sorted);
    std.sort.block(f64, sorted, {}, struct {
        fn desc(_: void, a: f64, b: f64) bool {
            return a > b;
        }
    }.desc);

    const max_vox: usize = if (enable_v_cap)
        @max(@as(usize, 1), @as(usize, @intFromFloat(@floor(v_cap / voxel_vol))))
    else
        sorted.len;
    const n_take = @min(sorted.len, max_vox);

    var sum_phi: f64 = 0.0;
    for (sorted[0..n_take]) |v| {
        if (v > 0.0 and std.math.isFinite(v)) sum_phi += v;
    }
    return (sum_phi * voxel_vol) / v_atom_center;
}

/// Compute separate scale-free druggability probability in `(0, 1)` from local pocket properties.
pub fn computeDruggabilityScore(
    s_lig: f64,
    mean_burial: f64,
    hyd_fraction: f64,
    center_volume: f64,
    abs_charge: f64,
) f64 {
    // Strictly local logistic model (no cross-pocket min-max normalization).
    const z = -3.8 +
        0.12 * @min(s_lig, 60.0) +
        2.6 * std.math.clamp(mean_burial, 0.0, 1.0) +
        1.4 * std.math.clamp(hyd_fraction, 0.0, 1.0) +
        0.004 * @min(center_volume, 400.0) -
        0.15 * @min(abs_charge, 10.0);
    return 1.0 / (1.0 + @exp(-z));
}

/// Score a single pocket using `TopoFieldParams` (strictly local, zero cross-pocket dependence).
pub fn scorePocket(
    allocator: Allocator,
    p: candidate.PocketCandidate,
    params: params_mod.TopoFieldParams,
) Allocator.Error!ScoreComponents {
    const flags = params.effectiveFlags();
    const d = p.descriptors;

    switch (p.geometry) {
        .voxels => |vg| {
            const n = vg.points.len;
            if (n == 0) return .{ .s_lig = 0.0, .s_drug = 0.0 };

            const s_lig = if (vg.phi) |phi| blk: {
                break :blk try computeLigandabilityScore(
                    allocator,
                    phi,
                    vg.voxel_size,
                    params.v_cap,
                    params.v_atom_center,
                    flags.enable_v_cap,
                );
            } else blk: {
                // Fallback for non-TopoField voxel pockets scored with `--scorer topofield`.
                const enc = if (d) |desc| desc.enclosure else 0.5;
                const vol = @as(f64, @floatFromInt(n)) * vg.voxel_size * vg.voxel_size * vg.voxel_size;
                const capped_vol = if (flags.enable_v_cap) @min(vol, params.v_cap) else vol;
                break :blk (capped_vol / params.v_atom_center) * enc * enc;
            };

            var mean_burial: f64 = if (d) |desc| desc.burial_mean orelse desc.enclosure else 0.5;
            if (vg.burial) |bs| {
                if (bs.len > 0) {
                    var bsum: f64 = 0.0;
                    for (bs) |b| bsum += b;
                    mean_burial = bsum / @as(f64, @floatFromInt(bs.len));
                }
            }

            var hyd_frac: f64 = if (d) |desc| 1.0 - (desc.prop_polar_atoms / 100.0) else 0.5;
            if (vg.probe_types) |pts| {
                if (pts.len > 0) {
                    var n_hyd: usize = 0;
                    for (pts) |pt| {
                        if (pt == 0) n_hyd += 1;
                    }
                    hyd_frac = @as(f64, @floatFromInt(n_hyd)) / @as(f64, @floatFromInt(pts.len));
                }
            }

            const center_vol = @as(f64, @floatFromInt(n)) * vg.voxel_size * vg.voxel_size * vg.voxel_size;
            const abs_chg: f64 = if (d) |desc| @floatFromInt(@abs(desc.charge_score)) else 0.0;
            const s_drug = computeDruggabilityScore(s_lig, mean_burial, hyd_frac, center_vol, abs_chg);
            return .{ .s_lig = s_lig, .s_drug = s_drug };
        },
        else => {
            // Graceful scale-free fallback if `--scorer topofield` is requested on a non-voxel detector.
            const desc = d orelse return .{ .s_lig = 0.0, .s_drug = 0.0 };
            const capped_vol = if (flags.enable_v_cap) @min(desc.volume, params.v_cap) else desc.volume;
            const s_lig = (capped_vol / params.v_atom_center) * desc.enclosure * desc.enclosure;
            const hyd_frac = 1.0 - (desc.prop_polar_atoms / 100.0);
            const abs_chg: f64 = @floatFromInt(@abs(desc.charge_score));
            const s_drug = computeDruggabilityScore(s_lig, desc.enclosure, hyd_frac, desc.volume, abs_chg);
            return .{ .s_lig = s_lig, .s_drug = s_drug };
        },
    }
}

/// Score all pockets in place with `TopoField` (no cross-pocket normalization).
pub fn scorePockets(
    allocator: Allocator,
    pockets: []candidate.PocketCandidate,
    params: params_mod.TopoFieldParams,
) Allocator.Error!void {
    for (pockets) |*p| {
        const sc = try scorePocket(allocator, p.*, params);
        p.score = sc.s_lig;
        p.drug_score = sc.s_drug;
    }
}

// ===== Tests =====

test "score/topofield: V_cap bounds score uniformly regardless of cavity volume" {
    const alloc = std.testing.allocator;
    const h: f64 = 0.75;
    const v_cap: f64 = 180.0;
    const v_atom: f64 = 7.5;
    const phi_val: f64 = 2.0;

    // 2000 uniform voxels (843.75 A^3 >> V_cap = 180 A^3) vs 5000 voxels (2109 A^3).
    const a = try alloc.alloc(f64, 2000);
    defer alloc.free(a);
    @memset(a, phi_val);

    const b = try alloc.alloc(f64, 5000);
    defer alloc.free(b);
    @memset(b, phi_val);

    const s_a = try computeLigandabilityScore(alloc, a, h, v_cap, v_atom, true);
    const s_b = try computeLigandabilityScore(alloc, b, h, v_cap, v_atom, true);
    try std.testing.expectEqual(s_a, s_b);
    try std.testing.expect(s_a <= (v_cap / v_atom) * phi_val + 1e-12);

    // Uncapped grows linearly with volume.
    const s_uncap_a = try computeLigandabilityScore(alloc, a, h, v_cap, v_atom, false);
    const s_uncap_b = try computeLigandabilityScore(alloc, b, h, v_cap, v_atom, false);
    try std.testing.expect(s_uncap_b > 2.0 * s_uncap_a);
}
