//! mmCIF reader for zpocket atom data.
//!
//! Parses mmCIF `_atom_site` records into an AtomData SoA value.
//! This is the mmCIF equivalent of pdb_reader.zig.
//!
//! Behavior:
//! - ATOM records only (HETATM skipped when group_PDB column present)
//! - First model only (pdbx_PDB_model_num == 1 when column present)
//! - Alt loc filter: label_alt_id must be '.' / '?' (CIF null) or first
//!   alt loc encountered
//! - Skips hydrogens (element H or deuterium D, atomic_num == 1)
//! - Skips waters (HOH, WAT, TIP residue names)
//! - Skips atoms with invalid coordinates (|x/y/z| >= 9990.0)
//! - Skips atoms with unknown element symbols
//!
//! `is_polar` is derived from electronegativity >= 2.8, matching json_reader
//! and pdb_reader.

const std = @import("std");
const types = @import("types.zig");
const periodic_table = @import("periodic_table.zig");
const cif = @import("cif_tokenizer.zig");

pub const ParseError = error{
    /// No atoms passed all filters.
    NoAtomsFound,
    /// No _atom_site loop was found in the file.
    NoAtomSiteLoop,
    /// Required coordinate field (Cartn_x/y/z) absent from the loop.
    MissingCoordinateField,
};

/// Parse atom data from mmCIF-format bytes (ATOM records only).
///
/// The caller owns the returned `AtomData` and must call `deinit()` on it.
pub fn parseMmcifAtomData(
    allocator: std.mem.Allocator,
    source: []const u8,
) (ParseError || std.mem.Allocator.Error)!types.AtomData {
    return parseMmcifAtomDataEx(allocator, source, false);
}

/// Parse atom data from mmCIF-format bytes, optionally including HETATM
/// records. Waters are dropped either way. The HETATM-inclusive set is the
/// one used for SASA burial, the same policy as `parsePdbAtomDataEx`.
pub fn parseMmcifAtomDataEx(
    allocator: std.mem.Allocator,
    source: []const u8,
    include_hetatm: bool,
) (ParseError || std.mem.Allocator.Error)!types.AtomData {
    var sinks = [_]Sink{.{ .include_hetatm = include_hetatm }};
    defer sinks[0].atoms.deinit(allocator);
    try parseInto(allocator, source, &sinks);
    if (sinks[0].atoms.len() == 0) return ParseError.NoAtomsFound;
    return sinks[0].atoms.toOwned(allocator);
}

/// Parse both atom sets in one pass: `detection` as `parseMmcifAtomData`
/// returns it, `sasa` as `parseMmcifAtomDataEx(.., true)` does. Each set
/// keeps its own first alternate location, exactly as two separate parses
/// would.
///
/// The caller owns the returned `AtomSets` and must call `deinit()` on it.
pub fn parseMmcifAtomSets(
    allocator: std.mem.Allocator,
    source: []const u8,
) (ParseError || std.mem.Allocator.Error)!types.AtomSets {
    var sinks = [_]Sink{ .{ .include_hetatm = false }, .{ .include_hetatm = true } };
    defer for (&sinks) |*sink| sink.atoms.deinit(allocator);
    try parseInto(allocator, source, &sinks);
    if (sinks[0].atoms.len() == 0 or sinks[1].atoms.len() == 0) return ParseError.NoAtomsFound;
    var detection = try sinks[0].atoms.toOwned(allocator);
    errdefer detection.deinit();
    return .{ .detection = detection, .sasa = try sinks[1].atoms.toOwned(allocator) };
}

/// Find the `_atom_site` loop and append each row's atom to every sink that
/// takes it.
fn parseInto(
    allocator: std.mem.Allocator,
    source: []const u8,
    sinks: []Sink,
) (ParseError || std.mem.Allocator.Error)!void {
    var tokenizer = cif.Tokenizer.init(source);

    // Phase 1: find the _atom_site loop and collect column indices.
    const loop_info = try findAtomSiteLoop(&tokenizer);

    if (!loop_info.columns.hasRequiredFields()) {
        return ParseError.MissingCoordinateField;
    }

    // Phase 2: parse row values into the sinks.
    try parseRows(allocator, &tokenizer, loop_info.columns, loop_info.num_cols, sinks);
}

// ===== Private types =====

/// An atom set being collected: ATOM rows, plus HETATM ones if
/// `include_hetatm`, with its own alternate-location state.
const Sink = struct {
    include_hetatm: bool,
    /// First non-null alt loc among the rows this sink takes.
    first_alt_loc: ?u8 = null,
    atoms: types.AtomDataBuilder = .{},
};

/// Column indices for every _atom_site field we care about.
/// All fields are optional; missing columns simply fall back to defaults.
const AtomSiteColumns = struct {
    cartn_x: ?usize = null,
    cartn_y: ?usize = null,
    cartn_z: ?usize = null,
    type_symbol: ?usize = null,
    label_atom_id: ?usize = null,
    auth_atom_id: ?usize = null,
    label_comp_id: ?usize = null,
    auth_comp_id: ?usize = null,
    label_asym_id: ?usize = null,
    auth_asym_id: ?usize = null,
    label_seq_id: ?usize = null,
    auth_seq_id: ?usize = null,
    group_pdb: ?usize = null,
    label_alt_id: ?usize = null,
    pdbx_pdb_model_num: ?usize = null,
    b_iso_or_equiv: ?usize = null,

    fn hasRequiredFields(self: AtomSiteColumns) bool {
        return self.cartn_x != null and self.cartn_y != null and self.cartn_z != null;
    }

    /// Atom name: prefer label_atom_id, fall back to auth_atom_id.
    fn atomNameCol(self: AtomSiteColumns) ?usize {
        return self.label_atom_id orelse self.auth_atom_id;
    }

    /// Residue name: prefer label_comp_id, fall back to auth_comp_id.
    fn resNameCol(self: AtomSiteColumns) ?usize {
        return self.label_comp_id orelse self.auth_comp_id;
    }

    /// Chain ID: prefer auth_asym_id (matches PDB convention), fall back to
    /// label_asym_id.
    fn chainCol(self: AtomSiteColumns) ?usize {
        return self.auth_asym_id orelse self.label_asym_id;
    }

    /// Residue number: prefer auth_seq_id, fall back to label_seq_id.
    fn resSeqCol(self: AtomSiteColumns) ?usize {
        return self.auth_seq_id orelse self.label_seq_id;
    }
};

/// Result returned by findAtomSiteLoop.
const LoopInfo = struct {
    columns: AtomSiteColumns,
    num_cols: usize,
};

// ===== Private functions =====

/// Scan the tokenizer until the _atom_site loop header is consumed.
///
/// Returns LoopInfo with column indices and total column count.
/// The tokenizer is left positioned at the first value token of the loop.
fn findAtomSiteLoop(tokenizer: *cif.Tokenizer) ParseError!LoopInfo {
    var columns = AtomSiteColumns{};
    var in_atom_site_loop = false;
    var col_index: usize = 0;

    while (true) {
        const saved_pos = tokenizer.pos;
        const saved_line = tokenizer.line;
        const saved_col = tokenizer.col;

        const token = tokenizer.next();

        switch (token) {
            .eof => {
                // Reached end of file without finding a valid atom_site loop.
                return ParseError.NoAtomSiteLoop;
            },
            .loop => {
                // A new loop_ always resets state.
                in_atom_site_loop = false;
                col_index = 0;
                columns = AtomSiteColumns{};
            },
            .tag => |tag| {
                if (startsWithIgnoreCase(tag, "_atom_site.")) {
                    in_atom_site_loop = true;
                    const field = tag["_atom_site.".len..];
                    mapColumn(field, col_index, &columns);
                    col_index += 1;
                } else if (in_atom_site_loop) {
                    // A tag from a different category signals the end of the
                    // atom_site header.  Restore position so the caller can
                    // handle this token if needed.
                    tokenizer.pos = saved_pos;
                    tokenizer.line = saved_line;
                    tokenizer.col = saved_col;
                    return LoopInfo{ .columns = columns, .num_cols = col_index };
                }
            },
            .value => {
                if (in_atom_site_loop) {
                    // First value: column header is complete.
                    // Restore so parseAtomData reads from here.
                    tokenizer.pos = saved_pos;
                    tokenizer.line = saved_line;
                    tokenizer.col = saved_col;
                    return LoopInfo{ .columns = columns, .num_cols = col_index };
                }
            },
            .data_block => {
                if (in_atom_site_loop) {
                    tokenizer.pos = saved_pos;
                    tokenizer.line = saved_line;
                    tokenizer.col = saved_col;
                    return LoopInfo{ .columns = columns, .num_cols = col_index };
                }
            },
            .err => return ParseError.NoAtomSiteLoop,
            .save_begin, .save_end => {},
        }
    }
}

/// Map a field name (the part after "_atom_site.") to a column slot.
/// Comparison is case-insensitive.
fn mapColumn(field: []const u8, col_index: usize, cols: *AtomSiteColumns) void {
    if (eqlIgnoreCase(field, "Cartn_x")) {
        cols.cartn_x = col_index;
    } else if (eqlIgnoreCase(field, "Cartn_y")) {
        cols.cartn_y = col_index;
    } else if (eqlIgnoreCase(field, "Cartn_z")) {
        cols.cartn_z = col_index;
    } else if (eqlIgnoreCase(field, "type_symbol")) {
        cols.type_symbol = col_index;
    } else if (eqlIgnoreCase(field, "label_atom_id")) {
        cols.label_atom_id = col_index;
    } else if (eqlIgnoreCase(field, "auth_atom_id")) {
        cols.auth_atom_id = col_index;
    } else if (eqlIgnoreCase(field, "label_comp_id")) {
        cols.label_comp_id = col_index;
    } else if (eqlIgnoreCase(field, "auth_comp_id")) {
        cols.auth_comp_id = col_index;
    } else if (eqlIgnoreCase(field, "label_asym_id")) {
        cols.label_asym_id = col_index;
    } else if (eqlIgnoreCase(field, "auth_asym_id")) {
        cols.auth_asym_id = col_index;
    } else if (eqlIgnoreCase(field, "label_seq_id")) {
        cols.label_seq_id = col_index;
    } else if (eqlIgnoreCase(field, "auth_seq_id")) {
        cols.auth_seq_id = col_index;
    } else if (eqlIgnoreCase(field, "group_PDB")) {
        cols.group_pdb = col_index;
    } else if (eqlIgnoreCase(field, "label_alt_id")) {
        cols.label_alt_id = col_index;
    } else if (eqlIgnoreCase(field, "pdbx_PDB_model_num")) {
        cols.pdbx_pdb_model_num = col_index;
    } else if (eqlIgnoreCase(field, "B_iso_or_equiv")) {
        cols.b_iso_or_equiv = col_index;
    }
}

/// Read loop values and append rows to the sinks.
fn parseRows(
    allocator: std.mem.Allocator,
    tokenizer: *cif.Tokenizer,
    columns: AtomSiteColumns,
    num_cols: usize,
    sinks: []Sink,
) std.mem.Allocator.Error!void {
    // Temporary row buffer: holds column values for the current row.
    var row_values = try allocator.alloc([]const u8, num_cols);
    defer allocator.free(row_values);

    var col: usize = 0;

    while (true) {
        const token = tokenizer.next();

        switch (token) {
            .value => |value| {
                row_values[col] = value;
                col += 1;

                if (col >= num_cols) {
                    // Full row assembled — apply filters and optionally append.
                    try processRow(allocator, row_values, columns, sinks);
                    col = 0;
                }
            },
            // Any of these tokens end the loop body.
            .eof, .loop, .data_block, .tag => break,
            .err => break,
            .save_begin, .save_end => {},
        }
    }
}

/// Bit set of the sinks (at most two) that take the current row.
const SinkMask = u2;

/// Apply all filters for one row and append it to each sink that takes it.
fn processRow(
    allocator: std.mem.Allocator,
    row: []const []const u8,
    cols: AtomSiteColumns,
    sinks: []Sink,
) !void {
    std.debug.assert(sinks.len <= @bitSizeOf(SinkMask));

    // --- Filter 1: ATOM only, or ATOM and HETATM (per sink) ---
    var takers: SinkMask = 0;
    for (sinks, 0..) |sink, i| {
        const keep = if (cols.group_pdb) |gc|
            std.mem.eql(u8, row[gc], "ATOM") or
                (sink.include_hetatm and std.mem.eql(u8, row[gc], "HETATM"))
        else
            true;
        if (keep) takers |= @as(SinkMask, 1) << @intCast(i);
    }
    if (takers == 0) return;

    // --- Filter 2: element / hydrogen / deuterium ---
    var atomic_num: u8 = 0;
    if (cols.type_symbol) |tc| {
        const sym = row[tc];
        if (!cif.isNull(sym)) {
            // Deuterium: skip before atomicNumberFromSymbol maps D -> 1.
            if (std.mem.eql(u8, sym, "D") or std.mem.eql(u8, sym, "d")) return;
            atomic_num = periodic_table.atomicNumberFromSymbol(sym);
        }
    }
    // Skip unknown elements and hydrogens.
    if (atomic_num == 0) return;
    if (atomic_num == 1) return; // hydrogen

    // --- Filter 3: alt loc (per sink, against its own first alt loc) ---
    if (cols.label_alt_id) |ac| {
        const alt = row[ac];
        if (!cif.isNull(alt) and alt.len > 0) {
            const alt_char = alt[0];
            for (sinks, 0..) |*sink, i| {
                const bit = @as(SinkMask, 1) << @intCast(i);
                if (takers & bit == 0) continue;
                if (sink.first_alt_loc) |first| {
                    if (alt_char != first) takers &= ~bit;
                } else {
                    sink.first_alt_loc = alt_char;
                }
            }
            if (takers == 0) return;
        }
    }

    // --- Filter 4: first model only ---
    if (cols.pdbx_pdb_model_num) |mc| {
        const model_str = row[mc];
        if (!cif.isNull(model_str)) {
            const model = std.fmt.parseInt(u32, model_str, 10) catch return;
            if (model != 1) return;
        }
    }

    // --- Parse coordinates ---
    const x = parseCifFloat(row[cols.cartn_x.?]) orelse return;
    const y = parseCifFloat(row[cols.cartn_y.?]) orelse return;
    const z = parseCifFloat(row[cols.cartn_z.?]) orelse return;

    // --- Filter 5: invalid coordinates ---
    if (@abs(x) >= 9990.0 or @abs(y) >= 9990.0 or @abs(z) >= 9990.0) return;

    // --- Filter 6: water residues ---
    const residue_name = blk: {
        if (cols.resNameCol()) |rc| {
            const rn = row[rc];
            break :blk if (cif.isNull(rn)) "" else rn;
        }
        break :blk "";
    };
    if (isWater(residue_name)) return;

    // --- Passed all filters: derive remaining fields and append ---
    const bfactor = blk: {
        if (cols.b_iso_or_equiv) |bc| {
            break :blk parseCifFloat(row[bc]) orelse 0.0;
        }
        break :blk 0.0;
    };

    const atom_name = blk: {
        if (cols.atomNameCol()) |nc| {
            const an = row[nc];
            break :blk if (cif.isNull(an)) "" else an;
        }
        break :blk "";
    };

    const chain_id = blk: {
        if (cols.chainCol()) |cc| {
            const ch = row[cc];
            break :blk if (cif.isNull(ch)) "" else ch;
        }
        break :blk "";
    };

    const residue_num: i32 = blk: {
        if (cols.resSeqCol()) |sc| {
            const rs = row[sc];
            if (!cif.isNull(rs)) {
                break :blk std.fmt.parseInt(i32, rs, 10) catch 0;
            }
        }
        break :blk 0;
    };

    const atom: types.AtomDataBuilder.Atom = .{
        .x = x,
        .y = y,
        .z = z,
        .vdw_radius = periodic_table.vdwRadius(atomic_num),
        .bfactor = bfactor,
        .atom_name = types.FixedString4.fromSlice(atom_name),
        .residue_name = types.FixedString5.fromSlice(residue_name),
        .chain_id = types.FixedString4.fromSlice(chain_id),
        .residue_num = residue_num,
        .element = atomic_num,
        .is_polar = periodic_table.electronegativity(atomic_num) >= 2.8,
    };
    for (sinks, 0..) |*sink, i| {
        if (takers & (@as(SinkMask, 1) << @intCast(i)) != 0) try sink.atoms.append(allocator, atom);
    }
}

// ===== Utility helpers =====

/// Parse a CIF float token, stripping parenthetical uncertainty notation.
/// Returns null on parse failure or CIF null tokens.
fn parseCifFloat(s: []const u8) ?f64 {
    if (cif.isNull(s)) return null;

    // Strip trailing uncertainty, e.g. "1.234(5)" -> "1.234".
    var end = s.len;
    for (s, 0..) |c, i| {
        if (c == '(') {
            end = i;
            break;
        }
    }

    return std.fmt.parseFloat(f64, s[0..end]) catch null;
}

/// Returns true when the residue name represents water.
fn isWater(residue: []const u8) bool {
    return std.mem.eql(u8, residue, "HOH") or
        std.mem.eql(u8, residue, "WAT") or
        std.mem.eql(u8, residue, "TIP");
}

/// Case-insensitive equality check.
fn eqlIgnoreCase(a: []const u8, b: []const u8) bool {
    if (a.len != b.len) return false;
    for (a, b) |ca, cb| {
        if (std.ascii.toLower(ca) != std.ascii.toLower(cb)) return false;
    }
    return true;
}

/// Case-insensitive prefix check.
fn startsWithIgnoreCase(haystack: []const u8, prefix: []const u8) bool {
    if (haystack.len < prefix.len) return false;
    for (haystack[0..prefix.len], prefix) |h, p| {
        if (std.ascii.toLower(h) != std.ascii.toLower(p)) return false;
    }
    return true;
}

// ===== Tests =====

test "parseMmcifAtomData: basic atom_site loop" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\#
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.B_iso_or_equiv
        \\_atom_site.auth_asym_id
        \\_atom_site.auth_seq_id
        \\_atom_site.pdbx_PDB_model_num
        \\ATOM   1 N  N   ALA A 1  11.104  6.134  -6.504  11.68 A 1 1
        \\ATOM   2 C  CA  ALA A 1  11.639  6.071  -5.147   9.13 A 1 1
        \\ATOM   3 C  C   ALA A 1  10.480  5.927  -4.153   7.65 A 1 1
        \\ATOM   4 O  O   ALA A 1   9.356  6.428  -4.426   8.03 A 1 1
        \\#
    ;

    var data = try parseMmcifAtomData(allocator, source);
    defer data.deinit();

    try std.testing.expectEqual(@as(usize, 4), data.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 11.104), data.x[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 6.134), data.y[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, -6.504), data.z[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 11.68), data.bfactor[0], 0.01);
    try std.testing.expectEqualStrings("N", data.atom_name[0].slice());
    try std.testing.expectEqualStrings("ALA", data.residue_name[0].slice());
    try std.testing.expectEqualStrings("A", data.chain_id[0].slice());
    try std.testing.expectEqual(@as(i32, 1), data.residue_num[0]);
    try std.testing.expectEqual(@as(u8, 7), data.element[0]); // N
    try std.testing.expect(data.is_polar[0]); // N is polar
    try std.testing.expect(!data.is_polar[1]); // C is not polar
}

test "parseMmcifAtomData: HETATM filtering" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\ATOM   N  N   ALA 11.104 6.134 -6.504
        \\HETATM C  C1  LIG  8.000 8.000  8.000
        \\ATOM   C  CA  ALA 11.639 6.071 -5.147
        \\#
    ;

    var data = try parseMmcifAtomData(allocator, source);
    defer data.deinit();

    // HETATM should be skipped: 2 ATOM records remain.
    try std.testing.expectEqual(@as(usize, 2), data.atomCount());
    try std.testing.expectEqualStrings("N", data.atom_name[0].slice());
    try std.testing.expectEqualStrings("CA", data.atom_name[1].slice());
}

test "parseMmcifAtomDataEx: HETATM kept on request, waters still dropped" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\ATOM   N  N   ALA 11.104 6.134 -6.504
        \\HETATM C  C1  LIG  8.000 8.000  8.000
        \\HETATM O  O   HOH  1.000 1.000  1.000
        \\ATOM   C  CA  ALA 11.639 6.071 -5.147
        \\#
    ;

    var data = try parseMmcifAtomDataEx(allocator, source, true);
    defer data.deinit();

    try std.testing.expectEqual(@as(usize, 3), data.atomCount());
    try std.testing.expectEqualStrings("N", data.atom_name[0].slice());
    try std.testing.expectEqualStrings("C1", data.atom_name[1].slice());
    try std.testing.expectEqualStrings("CA", data.atom_name[2].slice());
}

test "parseMmcifAtomData: hydrogen and deuterium filtering" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\N  N   ALA 11.104 6.134 -6.504
        \\H  H   ALA 12.000 7.000 -5.000
        \\D  D   ALA 13.000 7.500 -4.500
        \\C  CA  ALA 11.639 6.071 -5.147
        \\#
    ;

    var data = try parseMmcifAtomData(allocator, source);
    defer data.deinit();

    // H and D should both be skipped; N and CA remain.
    try std.testing.expectEqual(@as(usize, 2), data.atomCount());
    try std.testing.expectEqualStrings("N", data.atom_name[0].slice());
    try std.testing.expectEqualStrings("CA", data.atom_name[1].slice());
}

test "parseMmcifAtomData: alt loc filtering" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_alt_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\N  N   ALA . 11.104 6.134 -6.504
        \\C  CA  ALA A 11.639 6.071 -5.147
        \\C  CA  ALA B 11.700 6.100 -5.200
        \\C  C   ALA . 10.480 5.927 -4.153
        \\#
    ;

    var data = try parseMmcifAtomData(allocator, source);
    defer data.deinit();

    // Alt B should be skipped; '.' (null) and first alt 'A' are kept.
    try std.testing.expectEqual(@as(usize, 3), data.atomCount());
    try std.testing.expectEqualStrings("N", data.atom_name[0].slice());
    try std.testing.expectEqualStrings("CA", data.atom_name[1].slice());
    try std.testing.expectEqualStrings("C", data.atom_name[2].slice());
}

test "parseMmcifAtomData: model filtering (first model only)" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.pdbx_PDB_model_num
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\N N ALA 1 11.104 6.134 -6.504
        \\C CA ALA 1 11.639 6.071 -5.147
        \\N N ALA 2 20.000 20.000 20.000
        \\C CA ALA 2 21.000 21.000 21.000
        \\#
    ;

    var data = try parseMmcifAtomData(allocator, source);
    defer data.deinit();

    // Only model 1 atoms should be included.
    try std.testing.expectEqual(@as(usize, 2), data.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 11.104), data.x[0], 0.001);
}

test "parseMmcifAtomData: water filtering" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\N N  ALA 11.104 6.134 -6.504
        \\O OW HOH  5.000  5.000  5.000
        \\O OW WAT  6.000  6.000  6.000
        \\O OW TIP  7.000  7.000  7.000
        \\#
    ;

    var data = try parseMmcifAtomData(allocator, source);
    defer data.deinit();

    // HOH, WAT, TIP should all be skipped.
    try std.testing.expectEqual(@as(usize, 1), data.atomCount());
    try std.testing.expectEqualStrings("ALA", data.residue_name[0].slice());
}

test "parseMmcifAtomData: invalid coordinate filtering" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\N  N  ALA 11.104  6.134  -6.504
        \\C  CA ALA 9999.0  6.071  -5.147
        \\#
    ;

    var data = try parseMmcifAtomData(allocator, source);
    defer data.deinit();

    // Second atom has |x| >= 9990; only N remains.
    try std.testing.expectEqual(@as(usize, 1), data.atomCount());
    try std.testing.expectEqualStrings("N", data.atom_name[0].slice());
}

test "parseMmcifAtomData: no atom_site loop returns error" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_cell.length_a
        \\_cell.length_b
        \\10.0 20.0
        \\#
    ;

    const result = parseMmcifAtomData(allocator, source);
    try std.testing.expectError(ParseError.NoAtomSiteLoop, result);
}

test "parseMmcifAtomData: missing coordinate field returns error" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.type_symbol
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\N 11.104 6.134
        \\#
    ;

    const result = parseMmcifAtomData(allocator, source);
    try std.testing.expectError(ParseError.MissingCoordinateField, result);
}

test "parseMmcifAtomData: all atoms filtered returns NoAtomsFound" {
    const allocator = std.testing.allocator;
    // Only HETATM records — all skipped by group_PDB filter.
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\HETATM C C1 LIG 8.0 8.0 8.0
        \\#
    ;

    const result = parseMmcifAtomData(allocator, source);
    try std.testing.expectError(ParseError.NoAtomsFound, result);
}

test "parseMmcifAtomData: parenthetical uncertainty in coordinates" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\N N ALA 10.123(45) 20.456(67) 30.789(89)
        \\#
    ;

    var data = try parseMmcifAtomData(allocator, source);
    defer data.deinit();

    try std.testing.expectEqual(@as(usize, 1), data.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.123), data.x[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 20.456), data.y[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 30.789), data.z[0], 0.001);
}

test "parseMmcifAtomData: vdw_radius and is_polar derived" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\N N ALA 11.104 6.134 -6.504
        \\C CA ALA 11.639 6.071 -5.147
        \\O O  ALA 10.480 5.927 -4.153
        \\#
    ;

    var data = try parseMmcifAtomData(allocator, source);
    defer data.deinit();

    // vdw_radius
    try std.testing.expectApproxEqAbs(@as(f64, 1.55), data.vdw_radius[0], 0.01); // N
    try std.testing.expectApproxEqAbs(@as(f64, 1.70), data.vdw_radius[1], 0.01); // C
    try std.testing.expectApproxEqAbs(@as(f64, 1.52), data.vdw_radius[2], 0.01); // O

    // is_polar
    try std.testing.expect(data.is_polar[0]); // N: polar
    try std.testing.expect(!data.is_polar[1]); // C: apolar
    try std.testing.expect(data.is_polar[2]); // O: polar
}

test "parseCifFloat: strips parenthetical uncertainty" {
    try std.testing.expectApproxEqAbs(@as(f64, 1.234), parseCifFloat("1.234(5)").?, 0.0001);
    try std.testing.expectApproxEqAbs(@as(f64, 10.123), parseCifFloat("10.123(45)").?, 0.0001);
}

test "parseCifFloat: standard floats" {
    try std.testing.expectApproxEqAbs(@as(f64, 11.104), parseCifFloat("11.104").?, 0.0001);
    try std.testing.expectApproxEqAbs(@as(f64, -6.504), parseCifFloat("-6.504").?, 0.0001);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), parseCifFloat("0.0").?, 0.0001);
}

test "parseCifFloat: CIF null returns null" {
    try std.testing.expectEqual(@as(?f64, null), parseCifFloat("."));
    try std.testing.expectEqual(@as(?f64, null), parseCifFloat("?"));
}

test "isWater: standard water residue names" {
    try std.testing.expect(isWater("HOH"));
    try std.testing.expect(isWater("WAT"));
    try std.testing.expect(isWater("TIP"));
    try std.testing.expect(!isWater("ALA"));
    try std.testing.expect(!isWater("GLY"));
    try std.testing.expect(!isWater(""));
}

test "eqlIgnoreCase: basic" {
    try std.testing.expect(eqlIgnoreCase("Cartn_x", "CARTN_X"));
    try std.testing.expect(eqlIgnoreCase("cartn_x", "Cartn_x"));
    try std.testing.expect(!eqlIgnoreCase("Cartn_x", "Cartn_y"));
    try std.testing.expect(!eqlIgnoreCase("short", "longer"));
}

test "startsWithIgnoreCase: basic" {
    try std.testing.expect(startsWithIgnoreCase("_atom_site.Cartn_x", "_atom_site."));
    try std.testing.expect(startsWithIgnoreCase("_ATOM_SITE.Cartn_x", "_atom_site."));
    try std.testing.expect(!startsWithIgnoreCase("_cell.length_a", "_atom_site."));
    try std.testing.expect(!startsWithIgnoreCase("_atom", "_atom_site."));
}

test "parseMmcifAtomSets: each set keeps its own first alt loc" {
    const allocator = std.testing.allocator;
    // The first alt-loc row is a HETATM with alt B: the HETATM-inclusive set
    // then keeps alt B, the ATOM-only set (which never sees that row) alt A,
    // exactly as two separate parses do.
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_alt_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\HETATM C C1  LIG B 8.000 8.000 8.000
        \\ATOM   N N   ALA . 11.104 6.134 -6.504
        \\ATOM   C CA  ALA A 11.639 6.071 -5.147
        \\ATOM   C CA  ALA B 11.700 6.100 -5.200
        \\HETATM O O   HOH . 5.000 5.000 5.000
        \\HETATM C C2  LIG . 9.000 8.000 8.000
        \\#
    ;

    var sets = try parseMmcifAtomSets(allocator, source);
    defer sets.deinit();
    var detection = try parseMmcifAtomData(allocator, source);
    defer detection.deinit();
    var sasa = try parseMmcifAtomDataEx(allocator, source, true);
    defer sasa.deinit();

    try types.expectEqualAtomData(detection, sets.detection);
    try types.expectEqualAtomData(sasa, sets.sasa);
    // ATOM-only: N, CA(A). Inclusive: C1(B), N, CA(B), C2.
    try std.testing.expectEqual(@as(usize, 2), sets.detection.atomCount());
    try std.testing.expectEqual(@as(f64, 11.639), sets.detection.x[1]);
    try std.testing.expectEqual(@as(usize, 4), sets.sasa.atomCount());
    try std.testing.expectEqual(@as(f64, 11.700), sets.sasa.x[2]);
}

test "parseMmcifAtomSets: no group_PDB column puts every row in both sets" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\N N  ALA 11.104 6.134 -6.504
        \\C C1 LIG 8.000 8.000 8.000
        \\#
    ;

    var sets = try parseMmcifAtomSets(allocator, source);
    defer sets.deinit();
    try std.testing.expectEqual(@as(usize, 2), sets.detection.atomCount());
    try types.expectEqualAtomData(sets.detection, sets.sasa);
}
