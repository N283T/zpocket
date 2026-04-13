//! AMBER prmtop (parm7) topology file parser.
//!
//! Parses force field parameters from AMBER topology files:
//!   - Partial charges (CHARGE section)
//!   - Atom type names (AMBER_ATOM_TYPE section)
//!   - VdW radii (RADII section)
//!
//! These parameters are used by the energy grid calculation to compute
//! van der Waals and electrostatic interaction energies.

const std = @import("std");
const ff_params = @import("ff_params.zig");

/// Force field parameters for a single atom, extracted from topology.
pub const AtomFF = struct {
    /// Partial charge in electron units (converted from AMBER units).
    charge: f32 = 0.0,
    /// Van der Waals radius in Angstroms.
    radius: f32 = 0.0,
    /// LJ well depth (epsilon) in kcal/mol, from ff_params lookup.
    well_depth: f32 = 0.0,
    /// Whether well depth was successfully assigned from the type table.
    has_well_depth: bool = false,
};

/// Result of parsing an AMBER topology file.
pub const TopologyData = struct {
    /// Per-atom force field parameters, indexed by topology atom order.
    atoms: []AtomFF,
    allocator: std.mem.Allocator,

    pub fn deinit(self: *TopologyData) void {
        self.allocator.free(self.atoms);
        self.* = undefined;
    }

    pub fn atomCount(self: TopologyData) usize {
        return self.atoms.len;
    }
};

/// Parse error types for topology files.
pub const ParseError = error{
    MissingPointers,
    MissingCharge,
    MissingAtomType,
    MissingRadii,
    InvalidFormat,
    AtomCountMismatch,
};

/// Parse an AMBER prmtop (parm7) topology file.
///
/// Extracts POINTERS (atom count), CHARGE, AMBER_ATOM_TYPE, and RADII sections.
/// Charges are converted from AMBER units (÷ 18.2223) to electron units.
/// Atom types are looked up in the ff99SBildn table for well depth assignment.
pub fn parseTopology(
    allocator: std.mem.Allocator,
    data: []const u8,
) (ParseError || std.mem.Allocator.Error)!TopologyData {
    // Step 1: Find POINTERS section and extract NATOM.
    const natom = findNatom(data) orelse return ParseError.MissingPointers;
    if (natom == 0) return ParseError.InvalidFormat;

    // Step 2: Allocate atom array.
    const atoms = try allocator.alloc(AtomFF, natom);
    errdefer allocator.free(atoms);
    @memset(atoms, AtomFF{});

    // Step 3: Parse CHARGE section.
    const charge_data = findSectionData(data, "CHARGE") orelse
        return ParseError.MissingCharge;
    try parseFloatSection(charge_data, atoms, .charge, natom);

    // Convert charges from AMBER units.
    for (atoms) |*a| {
        a.charge /= ff_params.charge_conversion;
    }

    // Step 4: Parse AMBER_ATOM_TYPE section and look up well depths.
    const type_data = findSectionData(data, "AMBER_ATOM_TYPE") orelse
        return ParseError.MissingAtomType;
    try parseAtomTypes(type_data, atoms, natom);

    // Step 5: Parse RADII section.
    const radii_data = findSectionData(data, "RADII") orelse
        return ParseError.MissingRadii;
    try parseFloatSection(radii_data, atoms, .radius, natom);

    return TopologyData{
        .atoms = atoms,
        .allocator = allocator,
    };
}

// ===== Section Parsing =====

/// Find the NATOM value from the POINTERS section (first integer).
fn findNatom(data: []const u8) ?usize {
    const section = findSectionData(data, "POINTERS") orelse return null;
    // POINTERS format is 10I8: 10 integers per line, 8 chars each.
    // First value is NATOM.
    var it = std.mem.tokenizeAny(u8, section, " \t\n\r");
    const first = it.next() orelse return null;
    return std.fmt.parseInt(usize, first, 10) catch return null;
}

/// Find the data block for a named %FLAG section.
/// Returns the text between the %FORMAT line and the next %FLAG (or end of file).
fn findSectionData(data: []const u8, flag_name: []const u8) ?[]const u8 {
    // Search for "%FLAG <flag_name>"
    var pos: usize = 0;
    while (pos < data.len) {
        const line_end = std.mem.indexOfScalarPos(u8, data, pos, '\n') orelse data.len;
        const line = std.mem.trim(u8, data[pos..line_end], " \t\r");

        if (std.mem.startsWith(u8, line, "%FLAG")) {
            const rest = std.mem.trim(u8, line[5..], " \t");
            if (std.mem.eql(u8, rest, flag_name)) {
                // Found the flag. Skip the %FORMAT line.
                const after_flag = line_end + 1;
                if (after_flag >= data.len) return null;

                // Find the %FORMAT line.
                const fmt_end = std.mem.indexOfScalarPos(u8, data, after_flag, '\n') orelse data.len;
                const fmt_line = std.mem.trim(u8, data[after_flag..fmt_end], " \t\r");
                if (!std.mem.startsWith(u8, fmt_line, "%FORMAT")) return null;

                // Data starts after the %FORMAT line.
                const data_start = fmt_end + 1;
                if (data_start >= data.len) return null;

                // Data ends at the next %FLAG or end of file.
                const data_end = findNextFlag(data, data_start) orelse data.len;
                return data[data_start..data_end];
            }
        }
        pos = line_end + 1;
    }
    return null;
}

/// Find the byte position of the next "%FLAG" line starting from `start`.
fn findNextFlag(data: []const u8, start: usize) ?usize {
    var pos = start;
    while (pos < data.len) {
        const line_end = std.mem.indexOfScalarPos(u8, data, pos, '\n') orelse data.len;
        const line = std.mem.trim(u8, data[pos..line_end], " \t\r");
        if (std.mem.startsWith(u8, line, "%FLAG")) return pos;
        pos = line_end + 1;
    }
    return null;
}

/// Field selector for parseFloatSection.
const FloatField = enum { charge, radius };

/// Parse a section of floating-point values (CHARGE or RADII format: 5E16.8).
fn parseFloatSection(
    section: []const u8,
    atoms: []AtomFF,
    field: FloatField,
    expected_count: usize,
) ParseError!void {
    var idx: usize = 0;
    var it = std.mem.tokenizeAny(u8, section, " \t\n\r");
    while (it.next()) |token| {
        if (idx >= expected_count) break;
        const val: f32 = @floatCast(std.fmt.parseFloat(f64, token) catch
            return ParseError.InvalidFormat);
        switch (field) {
            .charge => atoms[idx].charge = val,
            .radius => atoms[idx].radius = val,
        }
        idx += 1;
    }
    if (idx != expected_count) return ParseError.AtomCountMismatch;
}

/// Parse the AMBER_ATOM_TYPE section (20a4 format: 20 names per line, 4 chars each).
/// Looks up each type in the ff99SBildn table to assign well depth.
fn parseAtomTypes(
    section: []const u8,
    atoms: []AtomFF,
    expected_count: usize,
) ParseError!void {
    var idx: usize = 0;
    var line_it = std.mem.splitScalar(u8, section, '\n');
    while (line_it.next()) |line| {
        // Each line has up to 20 names, each occupying 4 characters.
        var col: usize = 0;
        while (col < line.len and idx < expected_count) : (col += 4) {
            const end = @min(col + 4, line.len);
            const raw = line[col..end];
            const name = std.mem.trim(u8, raw, " ");
            if (name.len == 0) break;

            if (ff_params.getAtomTypeIndex(name)) |type_idx| {
                atoms[idx].well_depth = ff_params.atom_types[type_idx].well_depth;
                atoms[idx].has_well_depth = true;
                // If radius is still zero, use the table value as fallback.
                if (atoms[idx].radius == 0.0) {
                    atoms[idx].radius = ff_params.atom_types[type_idx].radius;
                }
            }
            idx += 1;
        }
    }
    if (idx != expected_count) return ParseError.AtomCountMismatch;
}

// ===== Tests =====

const test_prmtop =
    \\%VERSION  VERSION_STAMP = V0001.000  DATE = 01/01/00  00:00:00
    \\%FLAG TITLE
    \\%FORMAT(20a4)
    \\test topology
    \\%FLAG POINTERS
    \\%FORMAT(10I8)
    \\       4       3       2       1       0       0       0       0       0       0
    \\       0       0       0       0       0       0       0       0       0       0
    \\       0       0       0       0       0       0       0       0       0       0
    \\       0       0
    \\%FLAG ATOM_NAME
    \\%FORMAT(20a4)
    \\ N   CA  C   O
    \\%FLAG CHARGE
    \\%FORMAT(5E16.8)
    \\  -6.04078060E+00   3.74073930E+00  -1.82223000E+01   0.00000000E+00
    \\%FLAG AMBER_ATOM_TYPE
    \\%FORMAT(20a4)
    \\N   CT  C   O
    \\%FLAG RADII
    \\%FORMAT(5E16.8)
    \\   1.82400000E+00   1.90800000E+00   1.90800000E+00   1.66120000E+00
    \\
;

test "parseTopology: basic 4-atom topology" {
    const allocator = std.testing.allocator;
    var topo = try parseTopology(allocator, test_prmtop);
    defer topo.deinit();

    try std.testing.expectEqual(@as(usize, 4), topo.atomCount());

    // Atom 0: N type, charge = -6.04078060 / 18.2223
    const a0 = topo.atoms[0];
    try std.testing.expectApproxEqAbs(@as(f32, -6.04078060 / 18.2223), a0.charge, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, 1.824), a0.radius, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, 0.170), a0.well_depth, 1e-4);
    try std.testing.expect(a0.has_well_depth);

    // Atom 1: CT type
    const a1 = topo.atoms[1];
    try std.testing.expectApproxEqAbs(@as(f32, 3.74073930 / 18.2223), a1.charge, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, 1.908), a1.radius, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, 0.1094), a1.well_depth, 1e-4);
    try std.testing.expect(a1.has_well_depth);

    // Atom 2: C type, charge = -18.2223 / 18.2223 = -1.0
    const a2 = topo.atoms[2];
    try std.testing.expectApproxEqAbs(@as(f32, -1.0), a2.charge, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, 1.908), a2.radius, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, 0.086), a2.well_depth, 1e-4);

    // Atom 3: O type, charge = 0
    const a3 = topo.atoms[3];
    try std.testing.expectApproxEqAbs(@as(f32, 0.0), a3.charge, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, 1.6612), a3.radius, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, 0.210), a3.well_depth, 1e-4);
}

test "parseTopology: missing CHARGE section" {
    const bad =
        \\%FLAG POINTERS
        \\%FORMAT(10I8)
        \\       2
        \\%FLAG AMBER_ATOM_TYPE
        \\%FORMAT(20a4)
        \\ N  CT
        \\%FLAG RADII
        \\%FORMAT(5E16.8)
        \\   1.82400000E+00   1.90800000E+00
        \\
    ;
    const allocator = std.testing.allocator;
    const result = parseTopology(allocator, bad);
    try std.testing.expectError(ParseError.MissingCharge, result);
}

test "parseTopology: missing POINTERS section" {
    const bad =
        \\%FLAG CHARGE
        \\%FORMAT(5E16.8)
        \\   0.00000000E+00
        \\
    ;
    const allocator = std.testing.allocator;
    const result = parseTopology(allocator, bad);
    try std.testing.expectError(ParseError.MissingPointers, result);
}

test "findSectionData: extracts correct range" {
    const data =
        \\%FLAG FIRST
        \\%FORMAT(20a4)
        \\first data
        \\%FLAG SECOND
        \\%FORMAT(5E16.8)
        \\second data
        \\
    ;
    const first = findSectionData(data, "FIRST");
    try std.testing.expect(first != null);
    try std.testing.expect(std.mem.indexOf(u8, first.?, "first data") != null);

    const second = findSectionData(data, "SECOND");
    try std.testing.expect(second != null);
    try std.testing.expect(std.mem.indexOf(u8, second.?, "second data") != null);

    const missing = findSectionData(data, "MISSING");
    try std.testing.expectEqual(@as(?[]const u8, null), missing);
}
