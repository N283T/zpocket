//! Periodic-table element helpers backed by `zbiokit_commons.core.element`,
//! plus Pauling electronegativities for atom polarity classification.

const commons = @import("zbiokit_commons");
pub const Element = commons.core.Element;

/// Van der Waals radius in Angstroms for atomic number `z`.
/// Delegates to `zbiokit_commons.core.element.Element.vdwRadius()` with a
/// carbon-like 1.70 A fallback for unknown elements (Z = 0).
pub inline fn vdwRadius(atomic_number: u8) f64 {
    if (atomic_number == 0) return 1.70;
    const el = commons.core.element.fromAtomicNumber(atomic_number);
    if (el == .X) return 1.70;
    return el.vdwRadius();
}

/// Pauling electronegativity for atomic number `z`.
/// Returns 0.0 for noble gases and unrecognised elements (treated as apolar).
pub inline fn electronegativity(atomic_number: u8) f64 {
    return switch (atomic_number) {
        1 => 2.20, // H
        3 => 0.98, // Li
        4 => 1.57, // Be
        5 => 2.04, // B
        6 => 2.55, // C
        7 => 3.04, // N
        8 => 3.44, // O
        9 => 3.98, // F
        11 => 0.93, // Na
        12 => 1.31, // Mg
        13 => 1.61, // Al
        14 => 1.90, // Si
        15 => 2.19, // P
        16 => 2.58, // S
        17 => 3.16, // Cl
        25 => 1.55, // Mn
        26 => 1.83, // Fe
        27 => 1.88, // Co
        28 => 1.91, // Ni
        29 => 1.90, // Cu
        30 => 1.65, // Zn
        34 => 2.55, // Se
        35 => 2.96, // Br
        53 => 2.66, // I
        else => 0.0,
    };
}

/// Map a 1-2 character element symbol to its atomic number via `zbiokit_commons`.
/// Returns 0 for unknown or empty symbols.
pub inline fn atomicNumberFromSymbol(raw: []const u8) u8 {
    return commons.core.element.fromSymbol(raw).atomicNumber();
}

/// Return the canonical element symbol for an atomic number.
pub inline fn symbolFromAtomicNumber(atomic_number: u8) []const u8 {
    return commons.core.element.fromAtomicNumber(atomic_number).symbol();
}

const std = @import("std");

test "electronegativity and commons element delegation" {
    try std.testing.expectApproxEqAbs(@as(f64, 1.70), vdwRadius(6), 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 1.55), vdwRadius(7), 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 1.52), vdwRadius(8), 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 1.80), vdwRadius(16), 1e-6);
    try std.testing.expect(electronegativity(6) < 2.8);
    try std.testing.expect(electronegativity(7) >= 2.8);
    try std.testing.expect(electronegativity(8) >= 2.8);
    try std.testing.expectEqual(@as(u8, 6), atomicNumberFromSymbol("C"));
    try std.testing.expectEqual(@as(u8, 17), atomicNumberFromSymbol("Cl"));
}
