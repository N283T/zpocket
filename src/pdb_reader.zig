//! PDB file reader for zpocket atom data.
//!
//! Parses PDB ATOM records into an AtomData value (SoA layout).
//! Adapted from zsasa's pdb_parser.zig for zpocket's data model.
//!
//! Behavior:
//! - ATOM records by default; HETATM included via parsePdbAtomDataEx
//! - First model only (stops at ENDMDL)
//! - Alt loc filter: column 16 must be ' ' or 'A'
//! - Skips hydrogens (element H or deuterium D)
//! - Skips waters (HOH, WAT, TIP)
//! - Skips atoms with invalid coordinates (>= 9990.0)
//!
//! `is_polar` is derived from electronegativity >= 2.8, matching json_reader.

const std = @import("std");
const types = @import("types.zig");
const periodic_table = @import("periodic_table.zig");

pub const ParseError = error{
    NoAtomsFound,
};

/// Parse atom data from PDB-format bytes.
///
/// The caller owns the returned `AtomData` and must call `deinit()` on it.
pub fn parsePdbAtomData(
    allocator: std.mem.Allocator,
    pdb_bytes: []const u8,
) (ParseError || std.mem.Allocator.Error)!types.AtomData {
    return parsePdbAtomDataEx(allocator, pdb_bytes, false);
}

/// Parse atom data from PDB-format bytes, optionally including HETATM records.
///
/// When `include_hetatm` is true, HETATM records are included (except waters:
/// HOH, WAT, TIP). This matches fpocket's `M_KEEP_LIG` mode where HETATM
/// atoms are used as surrounding atoms in SASA burial checks.
///
/// The caller owns the returned `AtomData` and must call `deinit()` on it.
pub fn parsePdbAtomDataEx(
    allocator: std.mem.Allocator,
    pdb_bytes: []const u8,
    include_hetatm: bool,
) (ParseError || std.mem.Allocator.Error)!types.AtomData {
    const estimated_atoms = pdb_bytes.len / 80;

    var x_list: std.ArrayListUnmanaged(f64) = .empty;
    defer x_list.deinit(allocator);
    var y_list: std.ArrayListUnmanaged(f64) = .empty;
    defer y_list.deinit(allocator);
    var z_list: std.ArrayListUnmanaged(f64) = .empty;
    defer z_list.deinit(allocator);
    var vdw_list: std.ArrayListUnmanaged(f64) = .empty;
    defer vdw_list.deinit(allocator);
    var bfac_list: std.ArrayListUnmanaged(f64) = .empty;
    defer bfac_list.deinit(allocator);
    var aname_list: std.ArrayListUnmanaged(types.FixedString4) = .empty;
    defer aname_list.deinit(allocator);
    var rname_list: std.ArrayListUnmanaged(types.FixedString5) = .empty;
    defer rname_list.deinit(allocator);
    var chain_list: std.ArrayListUnmanaged(types.FixedString4) = .empty;
    defer chain_list.deinit(allocator);
    var rnum_list: std.ArrayListUnmanaged(i32) = .empty;
    defer rnum_list.deinit(allocator);
    var elem_list: std.ArrayListUnmanaged(u8) = .empty;
    defer elem_list.deinit(allocator);
    var polar_list: std.ArrayListUnmanaged(bool) = .empty;
    defer polar_list.deinit(allocator);

    try x_list.ensureTotalCapacity(allocator, estimated_atoms);
    try y_list.ensureTotalCapacity(allocator, estimated_atoms);
    try z_list.ensureTotalCapacity(allocator, estimated_atoms);
    try vdw_list.ensureTotalCapacity(allocator, estimated_atoms);
    try bfac_list.ensureTotalCapacity(allocator, estimated_atoms);
    try aname_list.ensureTotalCapacity(allocator, estimated_atoms);
    try rname_list.ensureTotalCapacity(allocator, estimated_atoms);
    try chain_list.ensureTotalCapacity(allocator, estimated_atoms);
    try rnum_list.ensureTotalCapacity(allocator, estimated_atoms);
    try elem_list.ensureTotalCapacity(allocator, estimated_atoms);
    try polar_list.ensureTotalCapacity(allocator, estimated_atoms);

    var lines = std.mem.splitScalar(u8, pdb_bytes, '\n');
    while (lines.next()) |line| {
        // Handle MODEL/ENDMDL: take first model only
        if (std.mem.startsWith(u8, line, "MODEL ")) {
            continue;
        }
        if (std.mem.startsWith(u8, line, "ENDMDL")) {
            // First model done — stop
            break;
        }

        // Process ATOM records; optionally include HETATM.
        const is_atom = std.mem.startsWith(u8, line, "ATOM  ");
        const is_hetatm = include_hetatm and std.mem.startsWith(u8, line, "HETATM");
        if (!is_atom and !is_hetatm) continue;

        // Minimum length for coordinates (column 54, 0-indexed)
        if (line.len < 54) continue;

        // Alt loc filter: column 16 (0-indexed) must be ' ' or 'A'
        if (line.len > 16) {
            const alt_loc = line[16];
            if (alt_loc != ' ' and alt_loc != 'A') continue;
        }

        // Extract residue name (columns 18-20, 0-indexed 17-20) for water check
        const residue_raw = if (line.len >= 20) line[17..20] else "   ";
        const residue = std.mem.trim(u8, residue_raw, " ");

        // Skip waters
        if (isWater(residue)) continue;

        // Parse coordinates
        const x = parseCoordinate(line[30..38]) orelse continue;
        const y = parseCoordinate(line[38..46]) orelse continue;
        const z = parseCoordinate(line[46..54]) orelse continue;

        // Skip invalid coordinates (>= 9990.0)
        if (@abs(x) >= 9990.0 or @abs(y) >= 9990.0 or @abs(z) >= 9990.0) continue;

        // Determine element: try columns 77-78 first, then infer from atom name
        const atom_name_raw = if (line.len >= 16) line[12..16] else "    ";
        const element_symbol = if (line.len >= 78)
            std.mem.trim(u8, line[76..78], " ")
        else
            "";

        const element_str = if (element_symbol.len > 0)
            element_symbol
        else
            inferElementFromAtomName(atom_name_raw);

        const atomic_num = periodic_table.atomicNumberFromSymbol(element_str);

        // Skip unknown elements, hydrogens (H=1), and deuterium (D in element column)
        if (atomic_num == 0) continue;
        if (atomic_num == 1) continue;
        if (element_symbol.len > 0 and std.mem.eql(u8, element_symbol, "D")) continue;

        // Parse B-factor (columns 61-66, 0-indexed 60-66)
        const bfactor = if (line.len >= 66)
            parseCoordinate(line[60..66]) orelse 0.0
        else
            0.0;

        // Extract fields
        const atom_name = std.mem.trim(u8, atom_name_raw, " ");
        const chain_char: u8 = if (line.len > 21) line[21] else ' ';
        const res_num_str = if (line.len >= 26) std.mem.trim(u8, line[22..26], " ") else "";
        const residue_num = std.fmt.parseInt(i32, res_num_str, 10) catch 0;

        // Append to SoA lists
        try x_list.append(allocator, x);
        try y_list.append(allocator, y);
        try z_list.append(allocator, z);
        try vdw_list.append(allocator, periodic_table.vdwRadius(atomic_num));
        try bfac_list.append(allocator, bfactor);
        try aname_list.append(allocator, types.FixedString4.fromSlice(atom_name));
        try rname_list.append(allocator, types.FixedString5.fromSlice(residue));
        const chain_slice: []const u8 = if (chain_char != ' ') line[21..22] else "";
        try chain_list.append(allocator, types.FixedString4.fromSlice(chain_slice));
        try rnum_list.append(allocator, residue_num);
        try elem_list.append(allocator, atomic_num);
        try polar_list.append(allocator, periodic_table.electronegativity(atomic_num) >= 2.8);
    }

    if (x_list.items.len == 0) {
        return ParseError.NoAtomsFound;
    }

    const x = try x_list.toOwnedSlice(allocator);
    errdefer allocator.free(x);
    const y = try y_list.toOwnedSlice(allocator);
    errdefer allocator.free(y);
    const z = try z_list.toOwnedSlice(allocator);
    errdefer allocator.free(z);
    const vdw = try vdw_list.toOwnedSlice(allocator);
    errdefer allocator.free(vdw);
    const bfac = try bfac_list.toOwnedSlice(allocator);
    errdefer allocator.free(bfac);
    const aname = try aname_list.toOwnedSlice(allocator);
    errdefer allocator.free(aname);
    const rname = try rname_list.toOwnedSlice(allocator);
    errdefer allocator.free(rname);
    const chain = try chain_list.toOwnedSlice(allocator);
    errdefer allocator.free(chain);
    const rnum = try rnum_list.toOwnedSlice(allocator);
    errdefer allocator.free(rnum);
    const elem = try elem_list.toOwnedSlice(allocator);
    errdefer allocator.free(elem);
    const polar = try polar_list.toOwnedSlice(allocator);
    errdefer allocator.free(polar);

    return types.AtomData{
        .x = x,
        .y = y,
        .z = z,
        .vdw_radius = vdw,
        .bfactor = bfac,
        .atom_name = aname,
        .residue_name = rname,
        .chain_id = chain,
        .residue_num = rnum,
        .element = elem,
        .is_polar = polar,
        .allocator = allocator,
    };
}

// ===== Private helpers =====

/// Fast fixed-width float parser for PDB coordinate fields.
/// Originally based on zsasa's pdb_parser.zig; adapted for zpocket.
fn parseCoordinate(field: []const u8) ?f64 {
    const len = field.len;
    if (len == 0) return null;

    var start: usize = 0;
    while (start < len and field[start] == ' ') : (start += 1) {}
    if (start == len) return null;

    var negative = false;
    if (field[start] == '-') {
        negative = true;
        start += 1;
    } else if (field[start] == '+') {
        start += 1;
    }

    var int_part: i64 = 0;
    var has_int_digits = false;
    while (start < len and field[start] >= '0' and field[start] <= '9') : (start += 1) {
        has_int_digits = true;
        const mul_result = @mulWithOverflow(int_part, 10);
        if (mul_result[1] != 0) return null;
        const add_result = @addWithOverflow(mul_result[0], @as(i64, field[start] - '0'));
        if (add_result[1] != 0) return null;
        int_part = add_result[0];
    }

    var frac: f64 = 0;
    var has_frac_digits = false;
    if (start < len and field[start] == '.') {
        start += 1;
        var mult: f64 = 0.1;
        while (start < len and field[start] >= '0' and field[start] <= '9') : (start += 1) {
            has_frac_digits = true;
            frac += @as(f64, @floatFromInt(field[start] - '0')) * mult;
            mult *= 0.1;
        }
    }

    if (!has_int_digits and !has_frac_digits) return null;

    const result = @as(f64, @floatFromInt(int_part)) + frac;
    return if (negative) -result else result;
}

/// Infer element symbol from PDB atom name columns (12-16, 0-indexed).
/// Returns a slice suitable for atomicNumberFromSymbol.
fn inferElementFromAtomName(atom_name_raw: []const u8) []const u8 {
    if (atom_name_raw.len < 2) return "";

    const first = atom_name_raw[0];

    // Leading space or digit means single-letter element at position 2
    // " CA " -> C, " N  " -> N, "1HB " -> H
    if (first == ' ' or (first >= '0' and first <= '9')) {
        return atom_name_raw[1..2];
    }

    // For ATOM records, first-char-only is safer (CA = carbon-alpha, not calcium)
    return atom_name_raw[0..1];
}

/// Check if a residue name represents water.
fn isWater(residue: []const u8) bool {
    return std.mem.eql(u8, residue, "HOH") or
        std.mem.eql(u8, residue, "WAT") or
        std.mem.eql(u8, residue, "TIP");
}

// ===== Tests =====

test "parseCoordinate: basic values" {
    try std.testing.expectEqual(@as(?f64, 11.104), parseCoordinate("  11.104"));
    try std.testing.expectEqual(@as(?f64, -6.504), parseCoordinate("  -6.504"));
    try std.testing.expectEqual(@as(?f64, 0.0), parseCoordinate("   0.000"));
    try std.testing.expectEqual(@as(?f64, null), parseCoordinate("        "));
}

test "parseCoordinate: positive sign" {
    try std.testing.expectEqual(@as(?f64, 12.34), parseCoordinate("  +12.34"));
}

test "parseCoordinate: sign-only input is null" {
    try std.testing.expectEqual(@as(?f64, null), parseCoordinate("   -   "));
    try std.testing.expectEqual(@as(?f64, null), parseCoordinate("   +   "));
}

test "parseCoordinate: fractional only" {
    try std.testing.expectEqual(@as(?f64, 0.5), parseCoordinate("     .5"));
}

test "parseCoordinate: large PDB-range values" {
    try std.testing.expect(parseCoordinate(" 9999.99") != null);
    try std.testing.expect(parseCoordinate("-9999.99") != null);
}

test "inferElementFromAtomName: standard atoms" {
    try std.testing.expectEqualStrings("C", inferElementFromAtomName(" CA "));
    try std.testing.expectEqualStrings("N", inferElementFromAtomName(" N  "));
    try std.testing.expectEqualStrings("O", inferElementFromAtomName(" O  "));
    try std.testing.expectEqualStrings("H", inferElementFromAtomName("1HB "));
}

test "inferElementFromAtomName: two-letter prefix" {
    // For ATOM records, we use first char only (safe default)
    try std.testing.expectEqualStrings("F", inferElementFromAtomName("FE  "));
}

test "isWater: standard water names" {
    try std.testing.expect(isWater("HOH"));
    try std.testing.expect(isWater("WAT"));
    try std.testing.expect(isWater("TIP"));
    try std.testing.expect(!isWater("ALA"));
    try std.testing.expect(!isWater("GLY"));
}

test "parsePdbAtomData: basic ATOM records" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00  9.13           C
        \\ATOM      3  C   ALA A   1      10.480   5.927  -4.153  1.00  7.65           C
        \\ATOM      4  O   ALA A   1       9.356   6.428  -4.426  1.00  8.03           O
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    try std.testing.expectEqual(@as(usize, 4), data.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 11.104), data.x[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 6.134), data.y[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, -6.504), data.z[0], 0.001);
}

test "parsePdbAtomData: bfactor extraction" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00  9.13           C
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    try std.testing.expectApproxEqAbs(@as(f64, 11.68), data.bfactor[0], 0.01);
    try std.testing.expectApproxEqAbs(@as(f64, 9.13), data.bfactor[1], 0.01);
}

test "parsePdbAtomData: element from column 77-78" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00  9.13           C
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    try std.testing.expectEqual(@as(u8, 7), data.element[0]); // N
    try std.testing.expectEqual(@as(u8, 6), data.element[1]); // C
}

test "parsePdbAtomData: element inferred from atom name" {
    const allocator = std.testing.allocator;
    // No element column (short lines)
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68
        \\ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00  9.13
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    try std.testing.expectEqual(@as(u8, 7), data.element[0]); // N from " N  "
    try std.testing.expectEqual(@as(u8, 6), data.element[1]); // C from " CA "
}

test "parsePdbAtomData: hydrogen filtering" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00  9.13           C
        \\ATOM      3 1HB  ALA A   1      12.000   7.000  -5.000  1.00 10.00           H
        \\ATOM      4  H   ALA A   1      10.500   6.500  -7.000  1.00 12.00           H
        \\ATOM      5  O   ALA A   1      10.480   5.927  -4.153  1.00  7.65           O
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    // H atoms should be skipped: N, CA, O remain
    try std.testing.expectEqual(@as(usize, 3), data.atomCount());
    try std.testing.expectEqualStrings("N", data.atom_name[0].slice());
    try std.testing.expectEqualStrings("CA", data.atom_name[1].slice());
    try std.testing.expectEqualStrings("O", data.atom_name[2].slice());
}

test "parsePdbAtomData: water filtering" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  O   HOH A 101       5.000   5.000   5.000  1.00 20.00           O
        \\ATOM      3  O   WAT A 102       6.000   6.000   6.000  1.00 20.00           O
        \\ATOM      4  O   TIP A 103       7.000   7.000   7.000  1.00 20.00           O
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    // Water molecules should be skipped
    try std.testing.expectEqual(@as(usize, 1), data.atomCount());
    try std.testing.expectEqualStrings("ALA", data.residue_name[0].slice());
}

test "parsePdbAtomData: HETATM filtering" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\HETATM  100  O   HOH A 101       5.000   5.000   5.000  1.00 20.00           O
        \\HETATM  101  C1  LIG A 201       8.000   8.000   8.000  1.00 15.00           C
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    // HETATM records should be skipped
    try std.testing.expectEqual(@as(usize, 1), data.atomCount());
}

test "parsePdbAtomDataEx: include_hetatm includes non-water HETATM" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\HETATM  100  O   HOH A 101       5.000   5.000   5.000  1.00 20.00           O
        \\HETATM  101  C1  LIG A 201       8.000   8.000   8.000  1.00 15.00           C
        \\END
    ;

    var data = try parsePdbAtomDataEx(allocator, pdb, true);
    defer data.deinit();

    // Should include ATOM(1) + LIG HETATM(1), skip HOH water
    try std.testing.expectEqual(@as(usize, 2), data.atomCount());
    try std.testing.expectEqualStrings("ALA", data.residue_name[0].slice());
    try std.testing.expectEqualStrings("LIG", data.residue_name[1].slice());
}

test "parsePdbAtomData: alt loc filtering" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  CA AALA A   1      11.639   6.071  -5.147  1.00  9.13           C
        \\ATOM      3  CA BALA A   1      11.700   6.100  -5.200  1.00  9.50           C
        \\ATOM      4  C   ALA A   1      10.480   5.927  -4.153  1.00  7.65           C
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    // Alt loc 'B' should be skipped; ' ' and 'A' kept
    try std.testing.expectEqual(@as(usize, 3), data.atomCount());
}

test "parsePdbAtomData: MODEL/ENDMDL first model only" {
    const allocator = std.testing.allocator;
    const pdb =
        \\MODEL        1
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00  9.13           C
        \\ENDMDL
        \\MODEL        2
        \\ATOM      3  N   ALA A   1      20.000  20.000  20.000  1.00 11.68           N
        \\ATOM      4  CA  ALA A   1      21.000  21.000  21.000  1.00  9.13           C
        \\ATOM      5  C   ALA A   1      22.000  22.000  22.000  1.00  7.65           C
        \\ENDMDL
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    // Only model 1 atoms
    try std.testing.expectEqual(@as(usize, 2), data.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 11.104), data.x[0], 0.001);
}

test "parsePdbAtomData: is_polar derived correctly" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00  9.13           C
        \\ATOM      3  O   ALA A   1      10.480   5.927  -4.153  1.00  7.65           O
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    try std.testing.expect(data.is_polar[0]); // N: polar
    try std.testing.expect(!data.is_polar[1]); // C: apolar
    try std.testing.expect(data.is_polar[2]); // O: polar
}

test "parsePdbAtomData: vdw_radius derived correctly" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00  9.13           C
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    try std.testing.expectApproxEqAbs(@as(f64, 1.55), data.vdw_radius[0], 0.01); // N
    try std.testing.expectApproxEqAbs(@as(f64, 1.70), data.vdw_radius[1], 0.01); // C
}

test "parsePdbAtomData: empty input returns NoAtomsFound" {
    const allocator = std.testing.allocator;
    const result = parsePdbAtomData(allocator, "");
    try std.testing.expectError(ParseError.NoAtomsFound, result);
}

test "parsePdbAtomData: no ATOM records returns NoAtomsFound" {
    const allocator = std.testing.allocator;
    const pdb =
        \\HEADER    PROTEIN
        \\REMARK   This has no ATOM records
        \\END
    ;
    const result = parsePdbAtomData(allocator, pdb);
    try std.testing.expectError(ParseError.NoAtomsFound, result);
}

test "parsePdbAtomData: short lines skipped gracefully" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM short line
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    try std.testing.expectEqual(@as(usize, 1), data.atomCount());
}

test "parsePdbAtomData: string fields" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  CA  GLY B   2      11.639   6.071  -5.147  1.00  9.13           C
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    try std.testing.expectEqualStrings("N", data.atom_name[0].slice());
    try std.testing.expectEqualStrings("CA", data.atom_name[1].slice());
    try std.testing.expectEqualStrings("ALA", data.residue_name[0].slice());
    try std.testing.expectEqualStrings("GLY", data.residue_name[1].slice());
    try std.testing.expectEqualStrings("A", data.chain_id[0].slice());
    try std.testing.expectEqualStrings("B", data.chain_id[1].slice());
    try std.testing.expectEqual(@as(i32, 1), data.residue_num[0]);
    try std.testing.expectEqual(@as(i32, 2), data.residue_num[1]);
}

test "parsePdbAtomData: invalid coordinates skipped" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  CA  ALA A   1    9999.000   6.071  -5.147  1.00  9.13           C
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    // Second atom has x >= 9990 and should be skipped
    try std.testing.expectEqual(@as(usize, 1), data.atomCount());
}

test "parsePdbAtomData: deuterium in element column skipped" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  D   ALA A   1      12.000   7.000  -5.000  1.00 10.00           D
        \\ATOM      3  CA  ALA A   1      11.639   6.071  -5.147  1.00  9.13           C
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    try std.testing.expectEqual(@as(usize, 2), data.atomCount());
    try std.testing.expectEqualStrings("N", data.atom_name[0].slice());
    try std.testing.expectEqualStrings("CA", data.atom_name[1].slice());
}

test "parsePdbAtomData: no model markers (single model)" {
    const allocator = std.testing.allocator;
    const pdb =
        \\ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00 11.68           N
        \\ATOM      2  CA  ALA A   1      11.639   6.071  -5.147  1.00  9.13           C
        \\ATOM      3  C   ALA A   1      10.480   5.927  -4.153  1.00  7.65           C
        \\END
    ;

    var data = try parsePdbAtomData(allocator, pdb);
    defer data.deinit();

    try std.testing.expectEqual(@as(usize, 3), data.atomCount());
}
