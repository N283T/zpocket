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

/// AMBER ff99SBildn atom type table (35 types).
/// Based on fpocket's mm_atom_type_ST with common AMBER types.
/// Missing types (P, F, Cl, Br, I, OW, LP) fall through to getAtomTypeIndex fallback.
pub const atom_types = [_]AtomType{
    .{ .name = "C", .radius = 1.908, .well_depth = 0.0860 },
    .{ .name = "C3", .radius = 1.9080, .well_depth = 0.1094 },
    .{ .name = "CA", .radius = 1.908, .well_depth = 0.0860 },
    .{ .name = "CB", .radius = 1.908, .well_depth = 0.0860 },
    .{ .name = "CC", .radius = 1.908, .well_depth = 0.0860 },
    .{ .name = "CD", .radius = 1.908, .well_depth = 0.0860 },
    .{ .name = "CK", .radius = 1.908, .well_depth = 0.0860 },
    .{ .name = "CM", .radius = 1.908, .well_depth = 0.0860 },
    .{ .name = "CN", .radius = 1.908, .well_depth = 0.0860 },
    .{ .name = "CQ", .radius = 1.908, .well_depth = 0.0860 },
    .{ .name = "CR", .radius = 1.908, .well_depth = 0.0860 },
    .{ .name = "CT", .radius = 1.9080, .well_depth = 0.1094 },
    .{ .name = "CV", .radius = 1.908, .well_depth = 0.0860 },
    .{ .name = "CW", .radius = 1.908, .well_depth = 0.0860 },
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
    .{ .name = "N", .radius = 1.8240, .well_depth = 0.1700 },
    .{ .name = "N3", .radius = 1.8240, .well_depth = 0.1700 },
    .{ .name = "NA", .radius = 1.8240, .well_depth = 0.1700 },
    .{ .name = "NB", .radius = 1.8240, .well_depth = 0.1700 },
    .{ .name = "O", .radius = 1.6612, .well_depth = 0.2100 },
    .{ .name = "O2", .radius = 1.6612, .well_depth = 0.2100 },
    .{ .name = "OH", .radius = 1.7210, .well_depth = 0.2104 },
    .{ .name = "OS", .radius = 1.6837, .well_depth = 0.1700 },
    .{ .name = "S", .radius = 2.0000, .well_depth = 0.2500 },
    .{ .name = "SH", .radius = 2.0000, .well_depth = 0.2500 },
    .{ .name = "C*", .radius = 1.9080, .well_depth = 0.0860 },
};

/// Default carbon type index (C, index 0) used for probe interactions.
pub const default_carbon_index: usize = 0;

/// Wildcard carbon type index (C*, last element) used for unknown carbon types.
pub const wildcard_carbon_index: usize = atom_types.len - 1;

/// AMBER charge conversion factor.
/// AMBER topology charges are in units of electron charge * 18.2223.
pub const charge_conversion: f32 = 18.2223;

/// Look up a force field atom type by name.
/// Returns the index into `atom_types`, or null if not found.
/// Fallback logic (matching fpocket):
///   - If type starts with 'C' and no exact match: use C* (index 34)
///   - If type starts with 'N' and no exact match: use N (index 24)
///   - Otherwise: null (no parameters available)
pub fn getAtomTypeIndex(name: []const u8) ?usize {
    // Exact match first.
    for (atom_types, 0..) |at, i| {
        if (std.mem.eql(u8, at.name, name)) return i;
    }
    // Fallback for unrecognized types.
    if (name.len > 0) {
        if (name[0] == 'C') return wildcard_carbon_index;
        if (name[0] == 'N') return 24; // N type
    }
    return null;
}

// ===== Tests =====

test "getAtomTypeIndex: exact matches" {
    try std.testing.expectEqual(@as(?usize, 0), getAtomTypeIndex("C"));
    try std.testing.expectEqual(@as(?usize, 11), getAtomTypeIndex("CT"));
    try std.testing.expectEqual(@as(?usize, 24), getAtomTypeIndex("N"));
    try std.testing.expectEqual(@as(?usize, 28), getAtomTypeIndex("O"));
    try std.testing.expectEqual(@as(?usize, 32), getAtomTypeIndex("S"));
    try std.testing.expectEqual(@as(?usize, 14), getAtomTypeIndex("H"));
    try std.testing.expectEqual(@as(?usize, 34), getAtomTypeIndex("C*"));
}

test "getAtomTypeIndex: carbon fallback" {
    // Unknown carbon type falls back to C* (index 34).
    try std.testing.expectEqual(@as(?usize, 34), getAtomTypeIndex("CX"));
    try std.testing.expectEqual(@as(?usize, 34), getAtomTypeIndex("CZ"));
}

test "getAtomTypeIndex: nitrogen fallback" {
    // Unknown nitrogen type falls back to N (index 24).
    try std.testing.expectEqual(@as(?usize, 24), getAtomTypeIndex("NX"));
    try std.testing.expectEqual(@as(?usize, 24), getAtomTypeIndex("NZ"));
}

test "getAtomTypeIndex: unknown type returns null" {
    try std.testing.expectEqual(@as(?usize, null), getAtomTypeIndex("XX"));
    try std.testing.expectEqual(@as(?usize, null), getAtomTypeIndex(""));
    try std.testing.expectEqual(@as(?usize, null), getAtomTypeIndex("Fe"));
}

test "atom_types: table size" {
    try std.testing.expectEqual(@as(usize, 35), atom_types.len);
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
