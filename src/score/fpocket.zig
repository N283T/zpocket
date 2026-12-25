//! Calibrated classical fpocket scoring & druggability model.
//!
//! Preserves exact fpocket pocketScore & drugScore formulas with
//! `fpocket_sasa_calibration = 0.5` compensating for fpocket's upstream
//! SASA self-burial bug (Discngine/fpocket#193).

const std = @import("std");
const candidate = @import("../model/candidate.zig");
const desc_mod = @import("../model/descriptors.zig");

pub const NormParams = struct {
    nas_norm: f64,
    prop_asapol_norm: f64,
    mean_loc_hyd_dens_norm: f64,
    as_density_norm: f64,
    as_max_dst_norm: f64,
    polarity_score_norm: f64,
};

inline fn minMaxNorm(val: f64, min: f64, max: f64) f64 {
    const range = max - min;
    if (range == 0.0) return 0.0;
    return (val - min) / range;
}

pub const fpocket_sasa_calibration: f64 = 0.5;

pub fn normalizeDescriptors(
    allocator: std.mem.Allocator,
    pockets: []const candidate.PocketCandidate,
) ![]NormParams {
    const n = pockets.len;
    const result = try allocator.alloc(NormParams, n);
    errdefer allocator.free(result);
    if (n == 0) return result;

    const hyd_pop_min: f64 = 8.23;
    const hyd_pop_max: f64 = 24.20;
    if (n == 1) {
        const raw_hyd = if (pockets[0].descriptors) |d| d.mean_local_hyd_density else 0.0;
        result[0] = .{
            .nas_norm = 0.0,
            .prop_asapol_norm = 0.0,
            .mean_loc_hyd_dens_norm = (raw_hyd - hyd_pop_min) / (hyd_pop_max - hyd_pop_min),
            .as_density_norm = 0.0,
            .as_max_dst_norm = 0.0,
            .polarity_score_norm = 0.0,
        };
        return result;
    }

    const nas_vals = try allocator.alloc(f64, n);
    defer allocator.free(nas_vals);
    const prop_vals = try allocator.alloc(f64, n);
    defer allocator.free(prop_vals);
    const hyd_vals = try allocator.alloc(f64, n);
    defer allocator.free(hyd_vals);
    const density_vals = try allocator.alloc(f64, n);
    defer allocator.free(density_vals);
    const max_dst_vals = try allocator.alloc(f64, n);
    defer allocator.free(max_dst_vals);
    const polarity_vals = try allocator.alloc(f64, n);
    defer allocator.free(polarity_vals);

    for (pockets, 0..) |p, i| {
        nas_vals[i] = @as(f64, @floatFromInt(p.geometry.elementCount()));
        if (p.descriptors) |d| {
            prop_vals[i] = d.prop_apolar_alpha;
            hyd_vals[i] = d.mean_local_hyd_density;
            density_vals[i] = d.alpha_density;
            max_dst_vals[i] = d.max_alpha_distance;
            polarity_vals[i] = @as(f64, @floatFromInt(d.polarity_score));
        } else {
            prop_vals[i] = 0.0;
            hyd_vals[i] = 0.0;
            density_vals[i] = 0.0;
            max_dst_vals[i] = 0.0;
            polarity_vals[i] = 0.0;
        }
    }

    var nas_min = nas_vals[0];
    var nas_max = nas_vals[0];
    var prop_min = prop_vals[0];
    var prop_max = prop_vals[0];
    var hyd_min = hyd_vals[0];
    var hyd_max = hyd_vals[0];
    var density_min = density_vals[0];
    var density_max = density_vals[0];
    var max_dst_min = max_dst_vals[0];
    var max_dst_max = max_dst_vals[0];
    var polarity_min = polarity_vals[0];
    var polarity_max = polarity_vals[0];

    for (1..n) |i| {
        nas_min = @min(nas_min, nas_vals[i]);
        nas_max = @max(nas_max, nas_vals[i]);
        prop_min = @min(prop_min, prop_vals[i]);
        prop_max = @max(prop_max, prop_vals[i]);
        hyd_min = @min(hyd_min, hyd_vals[i]);
        hyd_max = @max(hyd_max, hyd_vals[i]);
        density_min = @min(density_min, density_vals[i]);
        density_max = @max(density_max, density_vals[i]);
        max_dst_min = @min(max_dst_min, max_dst_vals[i]);
        max_dst_max = @max(max_dst_max, max_dst_vals[i]);
        polarity_min = @min(polarity_min, polarity_vals[i]);
        polarity_max = @max(polarity_max, polarity_vals[i]);
    }

    for (0..n) |i| {
        result[i] = .{
            .nas_norm = minMaxNorm(nas_vals[i], nas_min, nas_max),
            .prop_asapol_norm = minMaxNorm(prop_vals[i], prop_min, prop_max),
            .mean_loc_hyd_dens_norm = minMaxNorm(hyd_vals[i], hyd_min, hyd_max),
            .as_density_norm = minMaxNorm(density_vals[i], density_min, density_max),
            .as_max_dst_norm = minMaxNorm(max_dst_vals[i], max_dst_min, max_dst_max),
            .polarity_score_norm = minMaxNorm(polarity_vals[i], polarity_min, polarity_max),
        };
    }
    return result;
}

pub fn pocketScore(d: desc_mod.PocketDescriptors, norms: NormParams) f64 {
    const pol14 = fpocket_sasa_calibration * d.surf_pol_vdw14;
    const apol14 = fpocket_sasa_calibration * d.surf_apol_vdw14;
    return -0.03783394 +
        0.48461469 * norms.nas_norm +
        0.09093926 * d.alpha_density +
        0.0004155899 * d.convex_hull_volume -
        0.003995233 * pol14 -
        0.004072336 * apol14;
}

pub fn drugScore(d: desc_mod.PocketDescriptors, norms: NormParams) f64 {
    const pol22 = fpocket_sasa_calibration * d.surf_pol_vdw22;
    const z = -9.5698768 +
        7.479844 * norms.mean_loc_hyd_dens_norm +
        0.3696134 * d.max_alpha_distance -
        0.04671833 * pol22;
    return 1.0 / (1.0 + @exp(-z));
}

pub fn scorePockets(
    allocator: std.mem.Allocator,
    pockets: []candidate.PocketCandidate,
) !void {
    if (pockets.len == 0) return;

    normalizeFlexibility(pockets);

    const norms = try normalizeDescriptors(allocator, pockets);
    defer allocator.free(norms);

    for (pockets, 0..) |*p, i| {
        if (p.descriptors) |d| {
            p.score = pocketScore(d, norms[i]);
            p.drug_score = drugScore(d, norms[i]);
            p.descriptors.?.nas_norm = norms[i].nas_norm;
            p.descriptors.?.prop_asapol_norm = norms[i].prop_asapol_norm;
            p.descriptors.?.mean_loc_hyd_dens_norm = norms[i].mean_loc_hyd_dens_norm;
            p.descriptors.?.as_density_norm = norms[i].as_density_norm;
            p.descriptors.?.as_max_dst_norm = norms[i].as_max_dst_norm;
            p.descriptors.?.polarity_score_norm = norms[i].polarity_score_norm;
        } else {
            p.score = 0.0;
            p.drug_score = 0.0;
        }
    }
}

fn normalizeFlexibility(pockets: []candidate.PocketCandidate) void {
    if (pockets.len == 0) return;
    if (pockets.len == 1) {
        if (pockets[0].descriptors) |*d| d.flexibility = 0.0;
        return;
    }

    var flex_min: f64 = std.math.inf(f64);
    var flex_max: f64 = -std.math.inf(f64);
    for (pockets) |p| {
        if (p.descriptors) |d| {
            flex_min = @min(flex_min, d.flexibility);
            flex_max = @max(flex_max, d.flexibility);
        }
    }
    const range = flex_max - flex_min;
    if (range == 0.0) return;
    for (pockets) |*p| {
        if (p.descriptors) |*d| d.flexibility = (d.flexibility - flex_min) / range;
    }
}

test "fpocket pocketScore & drugScore known values" {
    const norms = NormParams{
        .nas_norm = 0.6,
        .prop_asapol_norm = 0.3,
        .mean_loc_hyd_dens_norm = 0.8,
        .as_density_norm = 0.0,
        .as_max_dst_norm = 0.0,
        .polarity_score_norm = 0.0,
    };
    const d = desc_mod.PocketDescriptors{
        .alpha_density = 1.5,
        .convex_hull_volume = 500.0,
        .surf_pol_vdw14 = 60.0,
        .surf_apol_vdw14 = 40.0,
        .max_alpha_distance = 20.0,
        .surf_pol_vdw22 = 100.0,
    };
    const expected_p = -0.03783394 + 0.48461469 * 0.6 + 0.09093926 * 1.5 + 0.0004155899 * 500.0 - 0.003995233 * 30.0 - 0.004072336 * 20.0;
    try std.testing.expectApproxEqAbs(expected_p, pocketScore(d, norms), 1e-10);
    const z = -9.5698768 + 7.479844 * 0.8 + 0.3696134 * 20.0 - 0.04671833 * 50.0;
    try std.testing.expectApproxEqAbs(1.0 / (1.0 + @exp(-z)), drugScore(d, norms), 1e-12);
}
