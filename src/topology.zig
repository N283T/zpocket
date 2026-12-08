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
const residue_charges = @import("residue_charges.zig");
const types = @import("types.zig");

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
        const line_end = std.mem.findScalarPos(u8, data, pos, '\n') orelse data.len;
        const line = std.mem.trim(u8, data[pos..line_end], " \t\r");

        if (std.mem.startsWith(u8, line, "%FLAG")) {
            const rest = std.mem.trim(u8, line[5..], " \t");
            if (std.mem.eql(u8, rest, flag_name)) {
                // Found the flag. Skip the %FORMAT line.
                const after_flag = line_end + 1;
                if (after_flag >= data.len) return null;

                // Find the %FORMAT line.
                const fmt_end = std.mem.findScalarPos(u8, data, after_flag, '\n') orelse data.len;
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
        const line_end = std.mem.findScalarPos(u8, data, pos, '\n') orelse data.len;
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

/// Assign force field parameters from the built-in AMBER ff14SB charge table.
///
/// This is the topology-free alternative to `parseTopology()`. Instead of
/// reading an AMBER prmtop file, it looks up partial charges and atom types
/// from the embedded amino12.lib data based on PDB residue/atom names.
///
/// Terminal residues (first/last in each chain) use N-terminal/C-terminal
/// charge variants. Non-standard residues are silently skipped (has_well_depth = false).
pub fn assignFromBuiltinTable(
    allocator: std.mem.Allocator,
    atoms: types.AtomData,
) std.mem.Allocator.Error!TopologyData {
    const n = atoms.atomCount();
    const ff_atoms = try allocator.alloc(AtomFF, n);
    errdefer allocator.free(ff_atoms);
    @memset(ff_atoms, AtomFF{});

    // Build chain boundary info: for each chain, find min and max residue_num.
    // We detect terminal residues by comparing each atom's (chain_id, residue_num)
    // against the first and last residue_num seen for that chain.
    //
    // Pass 1: find min/max residue_num per chain (identified by chain_id).
    const max_chains = 256;
    const ChainBounds = struct {
        chain_id: types.FixedString4,
        min_resnum: i32,
        max_resnum: i32,
    };
    var chains: [max_chains]ChainBounds = undefined;
    var n_chains: usize = 0;

    for (0..n) |i| {
        const cid = atoms.chain_id[i];
        const rn = atoms.residue_num[i];

        var found = false;
        for (0..n_chains) |ci| {
            if (chains[ci].chain_id.eql(&cid)) {
                if (rn < chains[ci].min_resnum) chains[ci].min_resnum = rn;
                if (rn > chains[ci].max_resnum) chains[ci].max_resnum = rn;
                found = true;
                break;
            }
        }
        if (!found) {
            if (n_chains >= max_chains) {
                // Too many chains; fall back to standard charges for all atoms.
                // This is extremely rare (>256 chains) and standard charges
                // differ from terminal only at chain boundaries.
                break;
            }
            chains[n_chains] = .{
                .chain_id = cid,
                .min_resnum = rn,
                .max_resnum = rn,
            };
            n_chains += 1;
        }
    }

    // Pass 2: assign charges.
    for (0..n) |i| {
        const res_name = atoms.residue_name[i].slice();
        const atom_name = atoms.atom_name[i].slice();
        const cid = atoms.chain_id[i];
        const rn = atoms.residue_num[i];

        // Determine residue position within chain.
        var position: residue_charges.ResiduePosition = .standard;
        for (0..n_chains) |ci| {
            if (chains[ci].chain_id.eql(&cid)) {
                if (rn == chains[ci].min_resnum and rn == chains[ci].max_resnum) {
                    // Single-residue chain: use N-terminal charges (more common
                    // to have NH3+ than COO- as the dominant charged terminus).
                    position = .nterminal;
                } else if (rn == chains[ci].min_resnum) {
                    position = .nterminal;
                } else if (rn == chains[ci].max_resnum) {
                    position = .cterminal;
                }
                break;
            }
        }

        const entry = residue_charges.getCharge(res_name, atom_name, position) orelse continue;

        ff_atoms[i].charge = entry.charge;

        // Look up VdW parameters from atom type.
        const type_name = entry.atomTypeSlice();
        if (ff_params.getAtomTypeIndex(type_name)) |type_idx| {
            ff_atoms[i].radius = ff_params.atom_types[type_idx].radius;
            ff_atoms[i].well_depth = ff_params.atom_types[type_idx].well_depth;
            ff_atoms[i].has_well_depth = true;
        }
    }

    return TopologyData{
        .atoms = ff_atoms,
        .allocator = allocator,
    };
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
    try std.testing.expect(std.mem.find(u8, first.?, "first data") != null);

    const second = findSectionData(data, "SECOND");
    try std.testing.expect(second != null);
    try std.testing.expect(std.mem.find(u8, second.?, "second data") != null);

    const missing = findSectionData(data, "MISSING");
    try std.testing.expectEqual(@as(?[]const u8, null), missing);
}

test "assignFromBuiltinTable: ALA tripeptide" {
    const allocator = std.testing.allocator;

    // Simulate a 3-residue single-chain: ALA(1) - ALA(2) - ALA(3)
    // Each residue has backbone atoms: N, CA, C, O
    const n_atoms = 12;
    var x: [n_atoms]f64 = @splat(0.0);
    var y: [n_atoms]f64 = @splat(0.0);
    var z: [n_atoms]f64 = @splat(0.0);
    var vdw: [n_atoms]f64 = @splat(0.0);
    var bf: [n_atoms]f64 = @splat(0.0);
    var atom_names: [n_atoms]types.FixedString4 = undefined;
    var res_names: [n_atoms]types.FixedString5 = undefined;
    var chain_ids: [n_atoms]types.FixedString4 = undefined;
    var res_nums: [n_atoms]i32 = undefined;
    var elements: [n_atoms]u8 = undefined;
    var polars: [n_atoms]bool = undefined;

    const backbone = [_][]const u8{ "N", "CA", "C", "O" };
    const elem_ids = [_]u8{ 7, 6, 6, 8 };
    const is_pol = [_]bool{ true, false, false, true };

    for (0..3) |ri| {
        for (0..4) |ai| {
            const idx = ri * 4 + ai;
            atom_names[idx] = types.FixedString4.fromSlice(backbone[ai]);
            res_names[idx] = types.FixedString5.fromSlice("ALA");
            chain_ids[idx] = types.FixedString4.fromSlice("A");
            res_nums[idx] = @intCast(ri + 1);
            elements[idx] = elem_ids[ai];
            polars[idx] = is_pol[ai];
        }
    }

    const atoms = types.AtomData{
        .x = &x,
        .y = &y,
        .z = &z,
        .vdw_radius = &vdw,
        .bfactor = &bf,
        .atom_name = &atom_names,
        .residue_name = &res_names,
        .chain_id = &chain_ids,
        .residue_num = &res_nums,
        .element = &elements,
        .is_polar = &polars,
        .allocator = allocator,
    };

    var topo = try assignFromBuiltinTable(allocator, atoms);
    defer topo.deinit();

    try std.testing.expectEqual(@as(usize, n_atoms), topo.atomCount());

    // Residue 1 (N-terminal): N should have N3 type charge.
    // NALA: N has charge 0.1414 and type N3.
    const n_nt = topo.atoms[0];
    try std.testing.expectApproxEqAbs(@as(f32, 0.1414), n_nt.charge, 1e-4);
    try std.testing.expect(n_nt.has_well_depth);

    // Residue 2 (standard): N should have standard ALA charge.
    // ALA: N has charge -0.4157.
    const n_std = topo.atoms[4];
    try std.testing.expectApproxEqAbs(@as(f32, -0.4157), n_std.charge, 1e-4);
    try std.testing.expect(n_std.has_well_depth);

    // Residue 3 (C-terminal): O should have O2 type.
    // CALA: O has charge -0.8055 and type O2.
    const o_ct = topo.atoms[11];
    try std.testing.expectApproxEqAbs(@as(f32, -0.8055), o_ct.charge, 1e-3);
    try std.testing.expect(o_ct.has_well_depth);

    // Non-standard residue: should have has_well_depth = false.
    // (We tested this indirectly — all 12 atoms are standard ALA.)
}

test "assignFromBuiltinTable: unknown residue skipped" {
    const allocator = std.testing.allocator;

    var x = [_]f64{0.0};
    var y = [_]f64{0.0};
    var z = [_]f64{0.0};
    var vdw = [_]f64{0.0};
    var bf = [_]f64{0.0};
    var atom_names = [_]types.FixedString4{types.FixedString4.fromSlice("CA")};
    var res_names = [_]types.FixedString5{types.FixedString5.fromSlice("UNK")};
    var chain_ids = [_]types.FixedString4{types.FixedString4.fromSlice("A")};
    var res_nums = [_]i32{1};
    var elements = [_]u8{6};
    var polars = [_]bool{false};

    const atoms = types.AtomData{
        .x = &x,
        .y = &y,
        .z = &z,
        .vdw_radius = &vdw,
        .bfactor = &bf,
        .atom_name = &atom_names,
        .residue_name = &res_names,
        .chain_id = &chain_ids,
        .residue_num = &res_nums,
        .element = &elements,
        .is_polar = &polars,
        .allocator = allocator,
    };

    var topo = try assignFromBuiltinTable(allocator, atoms);
    defer topo.deinit();

    // Unknown residue: no charge, no well depth.
    try std.testing.expectApproxEqAbs(@as(f32, 0.0), topo.atoms[0].charge, 1e-6);
    try std.testing.expect(!topo.atoms[0].has_well_depth);
}
