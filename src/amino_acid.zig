//! Amino acid properties lookup table.
//! Values from fpocket's aa.c (Monera hydrophobicity scale).
const std = @import("std");

pub const AminoAcidProperties = struct {
    name: [3]u8, // "ALA", "ARG", etc.
    code: u8, // 'A', 'R', etc.
    molecular_weight: f64,
    volume_score: f64,
    hydrophobicity: f64, // Monera scale
    charge: i8, // -1, 0, 1
    polarity: u8, // 0=apolar, 1=polar
    func_group: u8, // 1-6 (1=aromatic, 2=aliphatic, 3=amide, 4=hydroxyl, 5=basic/thioether, 6=sulfhydryl)
};

const AMINO_ACIDS: [20]AminoAcidProperties = .{
    .{ .name = "ALA".*, .code = 'A', .molecular_weight = 89.0, .volume_score = 2.0, .hydrophobicity = 41.0, .charge = 0, .polarity = 0, .func_group = 2 },
    .{ .name = "ARG".*, .code = 'R', .molecular_weight = 174.0, .volume_score = 7.0, .hydrophobicity = -14.0, .charge = 1, .polarity = 1, .func_group = 5 },
    .{ .name = "ASN".*, .code = 'N', .molecular_weight = 132.0, .volume_score = 3.0, .hydrophobicity = -28.0, .charge = 0, .polarity = 1, .func_group = 3 },
    .{ .name = "ASP".*, .code = 'D', .molecular_weight = 133.0, .volume_score = 3.0, .hydrophobicity = -55.0, .charge = -1, .polarity = 1, .func_group = 3 },
    .{ .name = "CYS".*, .code = 'C', .molecular_weight = 121.0, .volume_score = 3.0, .hydrophobicity = 49.0, .charge = 0, .polarity = 0, .func_group = 6 },
    .{ .name = "GLN".*, .code = 'Q', .molecular_weight = 146.0, .volume_score = 4.0, .hydrophobicity = -10.0, .charge = 0, .polarity = 1, .func_group = 3 },
    .{ .name = "GLU".*, .code = 'E', .molecular_weight = 147.0, .volume_score = 4.0, .hydrophobicity = -31.0, .charge = -1, .polarity = 1, .func_group = 3 },
    .{ .name = "GLY".*, .code = 'G', .molecular_weight = 75.0, .volume_score = 1.0, .hydrophobicity = 0.0, .charge = 0, .polarity = 0, .func_group = 2 },
    .{ .name = "HIS".*, .code = 'H', .molecular_weight = 155.0, .volume_score = 4.0, .hydrophobicity = 8.0, .charge = 1, .polarity = 1, .func_group = 1 },
    .{ .name = "ILE".*, .code = 'I', .molecular_weight = 131.0, .volume_score = 5.0, .hydrophobicity = 99.0, .charge = 0, .polarity = 0, .func_group = 2 },
    .{ .name = "LEU".*, .code = 'L', .molecular_weight = 131.0, .volume_score = 5.0, .hydrophobicity = 97.0, .charge = 0, .polarity = 0, .func_group = 2 },
    .{ .name = "LYS".*, .code = 'K', .molecular_weight = 146.0, .volume_score = 6.0, .hydrophobicity = -23.0, .charge = 1, .polarity = 1, .func_group = 5 },
    .{ .name = "MET".*, .code = 'M', .molecular_weight = 149.0, .volume_score = 5.0, .hydrophobicity = 74.0, .charge = 0, .polarity = 0, .func_group = 5 },
    .{ .name = "PHE".*, .code = 'F', .molecular_weight = 165.0, .volume_score = 6.0, .hydrophobicity = 100.0, .charge = 0, .polarity = 0, .func_group = 1 },
    .{ .name = "PRO".*, .code = 'P', .molecular_weight = 115.0, .volume_score = 3.0, .hydrophobicity = -46.0, .charge = 0, .polarity = 0, .func_group = 2 },
    .{ .name = "SER".*, .code = 'S', .molecular_weight = 105.0, .volume_score = 2.0, .hydrophobicity = -5.0, .charge = 0, .polarity = 1, .func_group = 4 },
    .{ .name = "THR".*, .code = 'T', .molecular_weight = 119.0, .volume_score = 3.0, .hydrophobicity = 13.0, .charge = 0, .polarity = 1, .func_group = 4 },
    .{ .name = "TRP".*, .code = 'W', .molecular_weight = 204.0, .volume_score = 8.0, .hydrophobicity = 97.0, .charge = 0, .polarity = 1, .func_group = 1 },
    .{ .name = "TYR".*, .code = 'Y', .molecular_weight = 181.0, .volume_score = 7.0, .hydrophobicity = 63.0, .charge = 0, .polarity = 1, .func_group = 1 },
    .{ .name = "VAL".*, .code = 'V', .molecular_weight = 117.0, .volume_score = 4.0, .hydrophobicity = 76.0, .charge = 0, .polarity = 0, .func_group = 2 },
};

/// Look up amino acid by 3-letter name (e.g., "ALA"). Returns null for unknown.
pub fn getByName(name: []const u8) ?*const AminoAcidProperties {
    if (name.len != 3) return null;
    for (&AMINO_ACIDS) |*aa| {
        if (std.mem.eql(u8, &aa.name, name)) return aa;
    }
    return null;
}

/// Look up amino acid by single-letter code (e.g., 'A'). Returns null for unknown.
pub fn getByCode(code: u8) ?*const AminoAcidProperties {
    for (&AMINO_ACIDS) |*aa| {
        if (aa.code == code) return aa;
    }
    return null;
}

/// Get the 0-19 index for aa_composition array. Returns null for unknown.
pub fn getIndex(name: []const u8) ?u5 {
    if (name.len != 3) return null;
    for (&AMINO_ACIDS, 0..) |*aa, i| {
        if (std.mem.eql(u8, &aa.name, name)) return @intCast(i);
    }
    return null;
}

test "getByName ALA" {
    const aa = getByName("ALA").?;
    try std.testing.expectEqual(@as(f64, 41.0), aa.hydrophobicity);
    try std.testing.expectEqual(@as(i8, 0), aa.charge);
    try std.testing.expectEqual(@as(u8, 0), aa.polarity);
}

test "getByName ARG" {
    const aa = getByName("ARG").?;
    try std.testing.expectEqual(@as(f64, -14.0), aa.hydrophobicity);
    try std.testing.expectEqual(@as(i8, 1), aa.charge);
    try std.testing.expectEqual(@as(u8, 1), aa.polarity);
}

test "getByName ASP" {
    const aa = getByName("ASP").?;
    try std.testing.expectEqual(@as(i8, -1), aa.charge);
    try std.testing.expectEqual(@as(u8, 1), aa.polarity);
}

test "getByName PHE" {
    const aa = getByName("PHE").?;
    try std.testing.expectEqual(@as(f64, 100.0), aa.hydrophobicity);
    try std.testing.expectEqual(@as(u8, 1), aa.func_group);
}

test "getByName unknown returns null" {
    try std.testing.expectEqual(@as(?*const AminoAcidProperties, null), getByName("XYZ"));
}

test "getByCode A matches ALA" {
    const by_code = getByCode('A').?;
    const by_name = getByName("ALA").?;
    try std.testing.expectEqual(by_name.hydrophobicity, by_code.hydrophobicity);
    try std.testing.expectEqual(by_name.charge, by_code.charge);
    try std.testing.expectEqual(by_name.polarity, by_code.polarity);
    try std.testing.expectEqualSlices(u8, &by_name.name, &by_code.name);
}

test "getByCode unknown returns null" {
    try std.testing.expectEqual(@as(?*const AminoAcidProperties, null), getByCode('X'));
}

test "getIndex ALA is 0" {
    try std.testing.expectEqual(@as(?u5, 0), getIndex("ALA"));
}

test "getIndex VAL is 19" {
    try std.testing.expectEqual(@as(?u5, 19), getIndex("VAL"));
}

test "getIndex unknown returns null" {
    try std.testing.expectEqual(@as(?u5, null), getIndex("UNKNOWN"));
}

test "all 20 amino acids are present" {
    const names = [_][]const u8{
        "ALA", "ARG", "ASN", "ASP", "CYS",
        "GLN", "GLU", "GLY", "HIS", "ILE",
        "LEU", "LYS", "MET", "PHE", "PRO",
        "SER", "THR", "TRP", "TYR", "VAL",
    };
    for (names) |name| {
        const aa = getByName(name);
        try std.testing.expect(aa != null);
    }
    // Verify count via getIndex coverage: all indices 0-19 are reachable
    for (names, 0..) |name, expected_idx| {
        const idx = getIndex(name).?;
        try std.testing.expectEqual(@as(u5, @intCast(expected_idx)), idx);
    }
}
