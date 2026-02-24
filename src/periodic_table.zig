//! Periodic table data for zpocket: Van der Waals radii and Pauling
//! electronegativities, indexed by atomic number.
//!
//! Coverage: elements 1–17, 26 (Fe), 34 (Se), 35 (Br), 53 (I).
//! Unknown elements return default values: vdw = 1.70 Å, en = 0.0.

const std = @import("std");

// ===== Van der Waals Radii =====

/// Van der Waals radius in Ångströms for the given atomic number.
///
/// Sources: Bondi (1964) and Alvarez (2013) sets, matching fpocket defaults.
/// Returns 1.70 for unrecognised or zero atomic numbers.
pub inline fn vdwRadius(atomic_number: u8) f64 {
    return switch (atomic_number) {
        1 => 1.20, // H
        2 => 1.40, // He
        3 => 1.82, // Li
        4 => 1.53, // Be
        5 => 1.92, // B
        6 => 1.70, // C
        7 => 1.55, // N
        8 => 1.52, // O
        9 => 1.47, // F
        10 => 1.54, // Ne
        11 => 2.27, // Na
        12 => 1.73, // Mg
        13 => 1.84, // Al
        14 => 2.10, // Si
        15 => 1.80, // P
        16 => 1.80, // S
        17 => 1.75, // Cl
        26 => 1.63, // Fe
        34 => 1.90, // Se
        35 => 1.85, // Br
        53 => 1.98, // I
        else => 1.70, // Default: carbon-like radius
    };
}

// ===== Pauling Electronegativities =====

/// Pauling electronegativity for the given atomic number.
///
/// Returns 0.0 for unrecognised or noble-gas elements (conventional
/// choice in fpocket: they are treated as apolar/nonpolar).
pub inline fn electronegativity(atomic_number: u8) f64 {
    return switch (atomic_number) {
        1 => 2.20, // H
        2 => 0.0, // He (no Pauling EN; treat as apolar)
        3 => 0.98, // Li
        4 => 1.57, // Be
        5 => 2.04, // B
        6 => 2.55, // C
        7 => 3.04, // N
        8 => 3.44, // O
        9 => 3.98, // F
        10 => 0.0, // Ne (no Pauling EN)
        11 => 0.93, // Na
        12 => 1.31, // Mg
        13 => 1.61, // Al
        14 => 1.90, // Si
        15 => 2.19, // P
        16 => 2.58, // S
        17 => 3.16, // Cl
        26 => 1.83, // Fe
        34 => 2.55, // Se
        35 => 2.96, // Br
        53 => 2.66, // I
        else => 0.0, // Default: unknown element treated as apolar
    };
}

// ===== Tests =====

test "vdwRadius: hydrogen" {
    try std.testing.expectApproxEqAbs(@as(f64, 1.20), vdwRadius(1), 1e-10);
}

test "vdwRadius: carbon" {
    try std.testing.expectApproxEqAbs(@as(f64, 1.70), vdwRadius(6), 1e-10);
}

test "vdwRadius: nitrogen" {
    try std.testing.expectApproxEqAbs(@as(f64, 1.55), vdwRadius(7), 1e-10);
}

test "vdwRadius: oxygen" {
    try std.testing.expectApproxEqAbs(@as(f64, 1.52), vdwRadius(8), 1e-10);
}

test "vdwRadius: sulfur" {
    try std.testing.expectApproxEqAbs(@as(f64, 1.80), vdwRadius(16), 1e-10);
}

test "vdwRadius: phosphorus" {
    try std.testing.expectApproxEqAbs(@as(f64, 1.80), vdwRadius(15), 1e-10);
}

test "vdwRadius: selenium" {
    try std.testing.expectApproxEqAbs(@as(f64, 1.90), vdwRadius(34), 1e-10);
}

test "vdwRadius: unknown element returns 1.70" {
    try std.testing.expectApproxEqAbs(@as(f64, 1.70), vdwRadius(0), 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 1.70), vdwRadius(100), 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 1.70), vdwRadius(255), 1e-10);
}

test "electronegativity: hydrogen" {
    try std.testing.expectApproxEqAbs(@as(f64, 2.20), electronegativity(1), 1e-10);
}

test "electronegativity: carbon" {
    try std.testing.expectApproxEqAbs(@as(f64, 2.55), electronegativity(6), 1e-10);
}

test "electronegativity: nitrogen" {
    try std.testing.expectApproxEqAbs(@as(f64, 3.04), electronegativity(7), 1e-10);
}

test "electronegativity: oxygen" {
    try std.testing.expectApproxEqAbs(@as(f64, 3.44), electronegativity(8), 1e-10);
}

test "electronegativity: sulfur" {
    try std.testing.expectApproxEqAbs(@as(f64, 2.58), electronegativity(16), 1e-10);
}

test "electronegativity: phosphorus" {
    try std.testing.expectApproxEqAbs(@as(f64, 2.19), electronegativity(15), 1e-10);
}

test "electronegativity: selenium" {
    try std.testing.expectApproxEqAbs(@as(f64, 2.55), electronegativity(34), 1e-10);
}

test "electronegativity: unknown element returns 0.0" {
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), electronegativity(0), 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), electronegativity(100), 1e-10);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), electronegativity(255), 1e-10);
}

test "vdwRadius: chlorine" {
    try std.testing.expectApproxEqAbs(@as(f64, 1.75), vdwRadius(17), 1e-10);
}

test "electronegativity: chlorine" {
    try std.testing.expectApproxEqAbs(@as(f64, 3.16), electronegativity(17), 1e-10);
}

test "vdwRadius: all covered elements are positive" {
    const covered = [_]u8{ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 26, 34, 35, 53 };
    for (covered) |z| {
        try std.testing.expect(vdwRadius(z) > 0.0);
    }
}

test "electronegativity: polar atoms above apolar threshold" {
    // In fpocket, threshold is 2.8. N, O, F, Br should be above it.
    const apolar_threshold: f64 = 2.8;
    try std.testing.expect(electronegativity(7) >= apolar_threshold); // N: 3.04
    try std.testing.expect(electronegativity(8) >= apolar_threshold); // O: 3.44
    try std.testing.expect(electronegativity(9) >= apolar_threshold); // F: 3.98
    try std.testing.expect(electronegativity(17) >= apolar_threshold); // Cl: 3.16
    try std.testing.expect(electronegativity(35) >= apolar_threshold); // Br: 2.96
}

test "electronegativity: apolar atoms below threshold" {
    // C, H, P, S, Se all below 2.8.
    const apolar_threshold: f64 = 2.8;
    try std.testing.expect(electronegativity(1) < apolar_threshold); // H: 2.20
    try std.testing.expect(electronegativity(6) < apolar_threshold); // C: 2.55
    try std.testing.expect(electronegativity(15) < apolar_threshold); // P: 2.19
    try std.testing.expect(electronegativity(16) < apolar_threshold); // S: 2.58
    try std.testing.expect(electronegativity(34) < apolar_threshold); // Se: 2.55
}
