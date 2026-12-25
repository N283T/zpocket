//! AMBER ff99SBildn force field atom type parameters.
//!
//! Static lookup table mapping atom type names to van der Waals radius
//! and well depth (epsilon) for Lennard-Jones 12-6 calculations.
//! Used by the electrostatic energy grid feature.

const std = @import("std");

/// Force field parameters for a single atom type.
pub const AtomType = struct {
    name: []const u8,
    /// Van der Waals radius in Angstroms.
    radius: f32,
    /// LJ well depth (epsilon) in kcal/mol.
    well_depth: f32,
};

/// AMBER atom type table (43 types).
/// Combines fpocket's ff99SBildn types with ff14SB additions (2C, 3C, C8, CO, CX, HP, HS, N2).
/// Missing types (P, F, Cl, Br, I, OW, LP) fall through to getAtomTypeIndex fallback.
pub const atom_types = [_]AtomType{
    .{ .name = "C", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "C3", .radius = 1.9080, .well_depth = 0.1094 },
    .{ .name = "C8", .radius = 1.9080, .well_depth = 0.1094 },
    .{ .name = "CA", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CB", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CC", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CD", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CK", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CM", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CN", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CO", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CQ", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CR", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CT", .radius = 1.9080, .well_depth = 0.1094 },
    .{ .name = "CV", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CW", .radius = 1.9080, .well_depth = 0.0860 },
    .{ .name = "CX", .radius = 1.9080, .well_depth = 0.1094 },
    .{ .name = "H", .radius = 0.6000, .well_depth = 0.0157 },
    .{ .name = "H1", .radius = 1.3870, .well_depth = 0.0157 },
    .{ .name = "H2", .radius = 1.2870, .well_depth = 0.0157 },
    .{ .name = "H3", .radius = 1.1870, .well_depth = 0.0157 },
    .{ .name = "H4", .radius = 1.4090, .well_depth = 0.0150 },
    .{ .name = "H5", .radius = 1.3590, .well_depth = 0.0150 },
    .{ .name = "HA", .radius = 1.4590, .well_depth = 0.0150 },
    .{ .name = "HC", .radius = 1.4870, .well_depth = 0.0157 },
    .{ .name = "HN", .radius = 0.6000, .well_depth = 0.0157 },
    .{ .name = "HO", .radius = 0.0000, .well_depth = 0.0000 },
    .{ .name = "HP", .radius = 1.1000, .well_depth = 0.0157 },
    .{ .name = "HS", .radius = 0.6000, .well_depth = 0.0157 },
    .{ .name = "N", .radius = 1.8240, .well_depth = 0.1700 },
    .{ .name = "N2", .radius = 1.8240, .well_depth = 0.1700 },
    .{ .name = "N3", .radius = 1.8240, .well_depth = 0.1700 },
    .{ .name = "NA", .radius = 1.8240, .well_depth = 0.1700 },
    .{ .name = "NB", .radius = 1.8240, .well_depth = 0.1700 },
    .{ .name = "O", .radius = 1.6612, .well_depth = 0.2100 },
    .{ .name = "O2", .radius = 1.6612, .well_depth = 0.2100 },
    .{ .name = "OH", .radius = 1.7210, .well_depth = 0.2104 },
    .{ .name = "OS", .radius = 1.6837, .well_depth = 0.1700 },
    .{ .name = "S", .radius = 2.0000, .well_depth = 0.2500 },
    .{ .name = "SH", .radius = 2.0000, .well_depth = 0.2500 },
    .{ .name = "2C", .radius = 1.9080, .well_depth = 0.1094 },
    .{ .name = "3C", .radius = 1.9080, .well_depth = 0.1094 },
    .{ .name = "C*", .radius = 1.9080, .well_depth = 0.0860 },
};

/// Default carbon type index (C, index 0) used for probe interactions.
pub const default_carbon_index: usize = 0;

/// Wildcard carbon type index (C*, last element) used for unknown carbon types.
pub const wildcard_carbon_index: usize = atom_types.len - 1;

/// N type index used as fallback for unknown nitrogen types.
pub const n_type_index: usize = blk: {
    for (atom_types, 0..) |at, i| {
        if (at.name.len == 1 and at.name[0] == 'N') break :blk i;
    }
    unreachable;
};

/// AMBER charge conversion factor.
/// AMBER topology charges are in units of electron charge * 18.2223.
pub const charge_conversion: f32 = 18.2223;

/// Coulomb constant in kcal * A / (mol * e^2): 18.2223^2 = 332.0522.
pub const coulomb_kcal_angstrom: f32 = charge_conversion * charge_conversion;

/// AutoDock4 empirical free-energy weights used by the AutoSite / SiteMap physical probe field.
pub const ad4_w_vdw: f32 = 0.1662;
pub const ad4_w_hbond: f32 = 0.1209;
pub const ad4_w_elec: f32 = 0.1406;

/// Physical probe types for multi-probe pocket detection (AutoSite, SiteMap, Q-SiteFinder).
pub const ProbeKind = enum(u8) {
    /// Hydrophobic sp3 carbon probe (AutoSite C, default cutoff -0.30 kcal/mol).
    C = 0,
    /// Hydrogen-bond acceptor oxygen probe (AutoSite OA, default cutoff -0.50 kcal/mol).
    OA = 1,
    /// Hydrogen-bond donor hydrogen probe (AutoSite HD, default cutoff -0.66 kcal/mol).
    HD = 2,
    /// United-atom methyl vdW-only probe (Q-SiteFinder CH3).
    CH3 = 3,

    pub fn name(self: ProbeKind) []const u8 {
        return switch (self) {
            .C => "C",
            .OA => "OA",
            .HD => "HD",
            .CH3 => "CH3",
        };
    }

    pub fn isPolar(self: ProbeKind) bool {
        return self == .OA or self == .HD;
    }
};

/// Hydrogen-bonding capability of a receptor atom or physical probe.
pub const HBondRole = enum(u8) {
    none = 0,
    donor = 1,
    acceptor = 2,
    both = 3,

    pub fn isDonor(self: HBondRole) bool {
        return self == .donor or self == .both;
    }

    pub fn isAcceptor(self: HBondRole) bool {
        return self == .acceptor or self == .both;
    }
};

/// Complete physical specification of an interaction probe.
pub const ProbeSpec = struct {
    kind: ProbeKind,
    /// Van der Waals R_min/2 radius in Angstroms (AMBER convention).
    radius: f32,
    /// Lennard-Jones 12-6 well depth (epsilon) in kcal/mol.
    well_depth: f32,
    /// Effective partial charge in electron units (0 for nonpolar / vdW-only probes).
    charge: f32,
    /// Hydrogen-bonding capability.
    hbond_role: HBondRole,
    /// Multiplicative weight on LJ 12-6 term (AD4 free-energy weight vs raw MM).
    vdw_weight: f32,
    /// Multiplicative weight on 12-10 H-bond term.
    hbond_weight: f32,
    /// Multiplicative weight on sigmoidal-dielectric Coulomb term.
    elec_weight: f32,
    /// Default affinity cutoff in kcal/mol.
    default_cutoff: f32,
    /// Minimum clearance outside receptor vdW surface in Angstroms.
    min_vdw_clearance: f32,
};

/// Canonical physical probe definitions for C, OA, HD (AutoSite / SiteMap) and CH3 (Q-SiteFinder).
pub const probe_specs = [4]ProbeSpec{
    // C: hydrophobic sp3 carbon probe (AutoSite cutoff -0.30 kcal/mol)
    .{
        .kind = .C,
        .radius = 1.9080,
        .well_depth = 0.1500,
        .charge = 0.0,
        .hbond_role = .none,
        .vdw_weight = ad4_w_vdw,
        .hbond_weight = 0.0,
        .elec_weight = 0.0,
        .default_cutoff = -0.30,
        .min_vdw_clearance = 0.3,
    },
    // OA: H-bond acceptor oxygen probe (AutoSite cutoff -0.50 kcal/mol)
    .{
        .kind = .OA,
        .radius = 1.6612,
        .well_depth = 0.2100,
        .charge = -0.25,
        .hbond_role = .acceptor,
        .vdw_weight = ad4_w_vdw,
        .hbond_weight = ad4_w_hbond,
        .elec_weight = ad4_w_elec,
        .default_cutoff = -0.50,
        .min_vdw_clearance = 0.2,
    },
    // HD: H-bond donor hydrogen probe (AutoSite cutoff -0.66 kcal/mol)
    .{
        .kind = .HD,
        .radius = 1.0000,
        .well_depth = 0.0200,
        .charge = 0.25,
        .hbond_role = .donor,
        .vdw_weight = ad4_w_vdw,
        .hbond_weight = ad4_w_hbond,
        .elec_weight = ad4_w_elec,
        .default_cutoff = -0.66,
        .min_vdw_clearance = 0.0,
    },
    // CH3: united-atom methyl vdW-only probe (Q-SiteFinder, unweighted MM LJ 12-6)
    .{
        .kind = .CH3,
        .radius = 1.9500,
        .well_depth = 0.1810,
        .charge = 0.0,
        .hbond_role = .none,
        .vdw_weight = 1.0,
        .hbond_weight = 0.0,
        .elec_weight = 0.0,
        .default_cutoff = -1.20,
        .min_vdw_clearance = 0.3,
    },
};

/// Return the physical specification for a `ProbeKind`.
pub inline fn probeSpec(kind: ProbeKind) ProbeSpec {
    return probe_specs[@backingInt(kind)];
}

/// Fallback LJ parameters from atomic number when an atom is not in AMBER ff14SB tables
/// (e.g., HETATM ligands, ions, or synthetic test cavities).
pub fn elementalFallback(atomic_number: u8, vdw_radius_hint: f64) struct { radius: f32, well_depth: f32 } {
    return switch (atomic_number) {
        1 => .{ .radius = 1.2000, .well_depth = 0.0157 }, // H
        6 => .{ .radius = 1.9080, .well_depth = 0.1094 }, // C
        7 => .{ .radius = 1.8240, .well_depth = 0.1700 }, // N
        8 => .{ .radius = 1.6612, .well_depth = 0.2100 }, // O
        9 => .{ .radius = 1.7500, .well_depth = 0.0610 }, // F
        15 => .{ .radius = 2.1000, .well_depth = 0.2000 }, // P
        16 => .{ .radius = 2.0000, .well_depth = 0.2500 }, // S
        17 => .{ .radius = 1.9480, .well_depth = 0.2650 }, // Cl
        else => .{
            .radius = if (vdw_radius_hint > 0.5) @floatCast(vdw_radius_hint) else 1.80,
            .well_depth = 0.1000,
        },
    };
}

/// Look up a force field atom type by name.
/// Returns the index into `atom_types`, or null if not found.
/// Fallback logic (matching fpocket):
///   - If type starts with 'C' and no exact match: use C* (wildcard_carbon_index)
///   - If type starts with 'N' and no exact match: use N (n_type_index)
///   - Otherwise: null (no parameters available)
pub fn getAtomTypeIndex(name: []const u8) ?usize {
    // Exact match first.
    for (atom_types, 0..) |at, i| {
        if (std.mem.eql(u8, at.name, name)) return i;
    }
    // Fallback for unrecognized types.
    if (name.len > 0) {
        if (name[0] == 'C') return wildcard_carbon_index;
        if (name[0] == 'N') return n_type_index; // N type
    }
    return null;
}

// ===== Tests =====

test "getAtomTypeIndex: exact matches" {
    try std.testing.expectEqual(@as(?usize, 0), getAtomTypeIndex("C"));
    try std.testing.expectEqual(@as(?usize, 13), getAtomTypeIndex("CT"));
    try std.testing.expectEqual(@as(?usize, 29), getAtomTypeIndex("N"));
    try std.testing.expectEqual(@as(?usize, 34), getAtomTypeIndex("O"));
    try std.testing.expectEqual(@as(?usize, 38), getAtomTypeIndex("S"));
    try std.testing.expectEqual(@as(?usize, 17), getAtomTypeIndex("H"));
    try std.testing.expectEqual(@as(?usize, 42), getAtomTypeIndex("C*"));
    // ff14SB additions
    try std.testing.expectEqual(@as(?usize, 16), getAtomTypeIndex("CX"));
    try std.testing.expectEqual(@as(?usize, 2), getAtomTypeIndex("C8"));
    try std.testing.expectEqual(@as(?usize, 40), getAtomTypeIndex("2C"));
    try std.testing.expectEqual(@as(?usize, 41), getAtomTypeIndex("3C"));
    try std.testing.expectEqual(@as(?usize, 27), getAtomTypeIndex("HP"));
    try std.testing.expectEqual(@as(?usize, 30), getAtomTypeIndex("N2"));
}

test "getAtomTypeIndex: carbon fallback" {
    // Unknown carbon type falls back to C* (index 42).
    try std.testing.expectEqual(@as(?usize, 42), getAtomTypeIndex("CZ"));
}

test "getAtomTypeIndex: nitrogen fallback" {
    // Unknown nitrogen type falls back to N (index 29).
    try std.testing.expectEqual(@as(?usize, 29), getAtomTypeIndex("NX"));
    try std.testing.expectEqual(@as(?usize, 29), getAtomTypeIndex("NZ"));
}

test "getAtomTypeIndex: unknown type returns null" {
    try std.testing.expectEqual(@as(?usize, null), getAtomTypeIndex("XX"));
    try std.testing.expectEqual(@as(?usize, null), getAtomTypeIndex(""));
    try std.testing.expectEqual(@as(?usize, null), getAtomTypeIndex("Fe"));
}

test "atom_types: table size" {
    try std.testing.expectEqual(@as(usize, 43), atom_types.len);
}

test "atom_types: default carbon params" {
    const c = atom_types[default_carbon_index];
    try std.testing.expectEqualStrings("C", c.name);
    try std.testing.expectApproxEqAbs(@as(f32, 1.908), c.radius, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, 0.086), c.well_depth, 1e-4);
}

test "atom_types: wildcard carbon params" {
    const cs = atom_types[wildcard_carbon_index];
    try std.testing.expectEqualStrings("C*", cs.name);
    try std.testing.expectApproxEqAbs(@as(f32, 1.908), cs.radius, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, 0.086), cs.well_depth, 1e-4);
}

test "n_type_index: resolves to N" {
    const n = atom_types[n_type_index];
    try std.testing.expectEqualStrings("N", n.name);
    try std.testing.expectApproxEqAbs(@as(f32, 1.824), n.radius, 1e-4);
}
