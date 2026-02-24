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

// ===== Element Symbol Lookup =====

/// Map a 1-2 character element symbol to its atomic number.
/// Case-insensitive. Returns 0 for unknown or empty symbols.
pub fn atomicNumberFromSymbol(raw: []const u8) u8 {
    const trimmed = std.mem.trim(u8, raw, " ");
    if (trimmed.len == 0) return 0;
    if (trimmed.len == 1) return singleLetterElement(toUpper(trimmed[0]));
    if (trimmed.len == 2) {
        const first = toUpper(trimmed[0]);
        const second = toLower(trimmed[1]);
        return switch (first) {
            'A' => switch (second) {
                'l' => 13, // Al
                'r' => 18, // Ar
                's' => 33, // As
                'g' => 47, // Ag
                'u' => 79, // Au
                else => 0,
            },
            'B' => switch (second) {
                'e' => 4, // Be
                'r' => 35, // Br
                else => 0,
            },
            'C' => switch (second) {
                'a' => 20, // Ca
                'l' => 17, // Cl
                'o' => 27, // Co
                'r' => 24, // Cr
                'u' => 29, // Cu
                else => 0,
            },
            'F' => switch (second) {
                'e' => 26, // Fe
                else => 0,
            },
            'G' => switch (second) {
                'a' => 31, // Ga
                'e' => 32, // Ge
                else => 0,
            },
            'H' => switch (second) {
                'e' => 2, // He
                'g' => 80, // Hg
                else => 0,
            },
            'K' => switch (second) {
                'r' => 36, // Kr
                else => 0,
            },
            'L' => switch (second) {
                'i' => 3, // Li
                else => 0,
            },
            'M' => switch (second) {
                'g' => 12, // Mg
                'n' => 25, // Mn
                'o' => 42, // Mo
                else => 0,
            },
            'N' => switch (second) {
                'a' => 11, // Na
                'e' => 10, // Ne
                'i' => 28, // Ni
                else => 0,
            },
            'P' => switch (second) {
                'b' => 82, // Pb
                'd' => 46, // Pd
                't' => 78, // Pt
                else => 0,
            },
            'R' => switch (second) {
                'b' => 37, // Rb
                'u' => 44, // Ru
                else => 0,
            },
            'S' => switch (second) {
                'b' => 51, // Sb
                'e' => 34, // Se
                'i' => 14, // Si
                'n' => 50, // Sn
                'r' => 38, // Sr
                else => 0,
            },
            'T' => switch (second) {
                'e' => 52, // Te
                'i' => 22, // Ti
                else => 0,
            },
            'V' => switch (second) {
                'a' => 23, // V (Va is not standard but handle gracefully)
                else => 0,
            },
            'W' => switch (second) {
                ' ' => 74, // W (already trimmed, shouldn't reach here)
                else => 0,
            },
            'X' => switch (second) {
                'e' => 54, // Xe
                else => 0,
            },
            'Z' => switch (second) {
                'n' => 30, // Zn
                'r' => 40, // Zr
                else => 0,
            },
            else => 0,
        };
    }
    return 0;
}

/// Map a single uppercase letter to its atomic number.
fn singleLetterElement(c: u8) u8 {
    return switch (c) {
        'B' => 5,
        'C' => 6,
        'D' => 1, // Deuterium -> hydrogen
        'F' => 9,
        'H' => 1,
        'I' => 53,
        'K' => 19,
        'N' => 7,
        'O' => 8,
        'P' => 15,
        'S' => 16,
        'U' => 92,
        'V' => 23,
        'W' => 74,
        'Y' => 39,
        else => 0,
    };
}

fn toUpper(c: u8) u8 {
    return if (c >= 'a' and c <= 'z') c - 32 else c;
}

fn toLower(c: u8) u8 {
    return if (c >= 'A' and c <= 'Z') c + 32 else c;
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

test "atomicNumberFromSymbol: single-letter elements" {
    try std.testing.expectEqual(@as(u8, 6), atomicNumberFromSymbol("C"));
    try std.testing.expectEqual(@as(u8, 7), atomicNumberFromSymbol("N"));
    try std.testing.expectEqual(@as(u8, 8), atomicNumberFromSymbol("O"));
    try std.testing.expectEqual(@as(u8, 1), atomicNumberFromSymbol("H"));
    try std.testing.expectEqual(@as(u8, 16), atomicNumberFromSymbol("S"));
    try std.testing.expectEqual(@as(u8, 15), atomicNumberFromSymbol("P"));
    try std.testing.expectEqual(@as(u8, 9), atomicNumberFromSymbol("F"));
    try std.testing.expectEqual(@as(u8, 53), atomicNumberFromSymbol("I"));
}

test "atomicNumberFromSymbol: two-letter elements" {
    try std.testing.expectEqual(@as(u8, 26), atomicNumberFromSymbol("Fe"));
    try std.testing.expectEqual(@as(u8, 30), atomicNumberFromSymbol("Zn"));
    try std.testing.expectEqual(@as(u8, 17), atomicNumberFromSymbol("Cl"));
    try std.testing.expectEqual(@as(u8, 20), atomicNumberFromSymbol("Ca"));
    try std.testing.expectEqual(@as(u8, 34), atomicNumberFromSymbol("Se"));
    try std.testing.expectEqual(@as(u8, 35), atomicNumberFromSymbol("Br"));
    try std.testing.expectEqual(@as(u8, 12), atomicNumberFromSymbol("Mg"));
    try std.testing.expectEqual(@as(u8, 25), atomicNumberFromSymbol("Mn"));
    try std.testing.expectEqual(@as(u8, 29), atomicNumberFromSymbol("Cu"));
    try std.testing.expectEqual(@as(u8, 11), atomicNumberFromSymbol("Na"));
}

test "atomicNumberFromSymbol: case insensitivity" {
    try std.testing.expectEqual(@as(u8, 26), atomicNumberFromSymbol("FE"));
    try std.testing.expectEqual(@as(u8, 26), atomicNumberFromSymbol("fe"));
    try std.testing.expectEqual(@as(u8, 26), atomicNumberFromSymbol("Fe"));
    try std.testing.expectEqual(@as(u8, 30), atomicNumberFromSymbol("ZN"));
    try std.testing.expectEqual(@as(u8, 6), atomicNumberFromSymbol("c"));
    try std.testing.expectEqual(@as(u8, 7), atomicNumberFromSymbol("n"));
}

test "atomicNumberFromSymbol: whitespace trimming" {
    try std.testing.expectEqual(@as(u8, 6), atomicNumberFromSymbol(" C"));
    try std.testing.expectEqual(@as(u8, 6), atomicNumberFromSymbol("C "));
    try std.testing.expectEqual(@as(u8, 6), atomicNumberFromSymbol(" C "));
    try std.testing.expectEqual(@as(u8, 26), atomicNumberFromSymbol("Fe "));
}

test "atomicNumberFromSymbol: empty and unknown" {
    try std.testing.expectEqual(@as(u8, 0), atomicNumberFromSymbol(""));
    try std.testing.expectEqual(@as(u8, 0), atomicNumberFromSymbol("   "));
    try std.testing.expectEqual(@as(u8, 0), atomicNumberFromSymbol("Xx"));
    try std.testing.expectEqual(@as(u8, 0), atomicNumberFromSymbol("??"));
}

test "atomicNumberFromSymbol: deuterium maps to hydrogen" {
    try std.testing.expectEqual(@as(u8, 1), atomicNumberFromSymbol("D"));
}
