//! Force-field parameter assignment from AMBER prmtop or built-in ff14SB tables.
//!
//! Operates directly on `StructureView`. Supports arbitrarily many chains
//! (no fixed chain stack cap).

const std = @import("std");
const ff_params = @import("ff_params.zig");
const residue_charges = @import("residue_charges.zig");
const sv = @import("../model/structure_view.zig");

/// Force field parameters for a single atom.
pub const AtomFF = struct {
    /// Partial charge in electron units (converted from AMBER units).
    charge: f32 = 0.0,
    /// Van der Waals radius in Angstroms.
    radius: f32 = 0.0,
    /// LJ well depth (epsilon) in kcal/mol.
    well_depth: f32 = 0.0,
    /// Whether well depth was successfully assigned.
    has_well_depth: bool = false,
};

pub const TopologyData = struct {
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

pub const ParseError = error{
    MissingPointers,
    MissingCharge,
    MissingAtomType,
    MissingRadii,
    InvalidFormat,
    AtomCountMismatch,
};

/// Parse an AMBER prmtop (parm7) file for CHARGE, AMBER_ATOM_TYPE, and RADII.
pub fn parseTopology(
    allocator: std.mem.Allocator,
    data: []const u8,
) (ParseError || std.mem.Allocator.Error)!TopologyData {
    const natom = findNatom(data) orelse return ParseError.MissingPointers;
    if (natom == 0) return ParseError.InvalidFormat;

    const atoms = try allocator.alloc(AtomFF, natom);
    errdefer allocator.free(atoms);
    @memset(atoms, AtomFF{});

    const charge_data = findSectionData(data, "CHARGE") orelse return ParseError.MissingCharge;
    try parseFloatSection(charge_data, atoms, .charge, natom);
    for (atoms) |*a| a.charge /= ff_params.charge_conversion;

    const type_data = findSectionData(data, "AMBER_ATOM_TYPE") orelse return ParseError.MissingAtomType;
    try parseAtomTypes(type_data, atoms, natom);

    const radii_data = findSectionData(data, "RADII") orelse return ParseError.MissingRadii;
    try parseFloatSection(radii_data, atoms, .radius, natom);

    return .{ .atoms = atoms, .allocator = allocator };
}

fn findNatom(data: []const u8) ?usize {
    const section = findSectionData(data, "POINTERS") orelse return null;
    var it = std.mem.tokenizeAny(u8, section, " \t\n\r");
    const first = it.next() orelse return null;
    return std.fmt.parseInt(usize, first, 10) catch return null;
}

fn findSectionData(data: []const u8, flag_name: []const u8) ?[]const u8 {
    var pos: usize = 0;
    while (pos < data.len) {
        const line_end = std.mem.findScalarPos(u8, data, pos, '\n') orelse data.len;
        const line = std.mem.trim(u8, data[pos..line_end], " \t\r");

        if (std.mem.startsWith(u8, line, "%FLAG")) {
            const rest = std.mem.trim(u8, line[5..], " \t");
            if (std.mem.eql(u8, rest, flag_name)) {
                const after_flag = line_end + 1;
                if (after_flag >= data.len) return null;

                const fmt_end = std.mem.findScalarPos(u8, data, after_flag, '\n') orelse data.len;
                const fmt_line = std.mem.trim(u8, data[after_flag..fmt_end], " \t\r");
                if (!std.mem.startsWith(u8, fmt_line, "%FORMAT")) return null;

                const data_start = fmt_end + 1;
                if (data_start >= data.len) return null;
                const data_end = findNextFlag(data, data_start) orelse data.len;
                return data[data_start..data_end];
            }
        }
        pos = line_end + 1;
    }
    return null;
}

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

const FloatField = enum { charge, radius };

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
        const val: f32 = @floatCast(std.fmt.parseFloat(f64, token) catch return ParseError.InvalidFormat);
        switch (field) {
            .charge => atoms[idx].charge = val,
            .radius => atoms[idx].radius = val,
        }
        idx += 1;
    }
    if (idx != expected_count) return ParseError.AtomCountMismatch;
}

fn parseAtomTypes(
    section: []const u8,
    atoms: []AtomFF,
    expected_count: usize,
) ParseError!void {
    var idx: usize = 0;
    var line_it = std.mem.splitScalar(u8, section, '\n');
    while (line_it.next()) |line| {
        var col: usize = 0;
        while (col < line.len and idx < expected_count) : (col += 4) {
            const end = @min(col + 4, line.len);
            const name = std.mem.trim(u8, line[col..end], " \r");
            if (name.len == 0) break;

            if (ff_params.getAtomTypeIndex(name)) |type_idx| {
                atoms[idx].well_depth = ff_params.atom_types[type_idx].well_depth;
                atoms[idx].has_well_depth = true;
                if (atoms[idx].radius == 0.0) {
                    atoms[idx].radius = ff_params.atom_types[type_idx].radius;
                }
            }
            idx += 1;
        }
    }
    if (idx != expected_count) return ParseError.AtomCountMismatch;
}

/// Assign force field parameters from the built-in AMBER ff14SB table.
pub fn assignFromBuiltinTable(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
) std.mem.Allocator.Error!TopologyData {
    return assignFromBuiltinTableImpl(allocator, atoms, false);
}

/// Assign AMBER ff14SB parameters for physical multi-probe field evaluation:
/// automatically uses charge-conserving united-atom charges when the input
/// structure lacks explicit hydrogens (X-ray / AlphaFold models), and full
/// all-atom ff14SB charges when explicit hydrogens are present.
pub fn assignFromBuiltinTableForField(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
) std.mem.Allocator.Error!TopologyData {
    var has_explicit_h = false;
    for (atoms.element) |el| {
        if (el == 1) {
            has_explicit_h = true;
            break;
        }
    }
    return assignFromBuiltinTableImpl(allocator, atoms, !has_explicit_h);
}

fn assignFromBuiltinTableImpl(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
    united_atom_charges: bool,
) std.mem.Allocator.Error!TopologyData {
    const n = atoms.atomCount();
    const ff_atoms = try allocator.alloc(AtomFF, n);
    errdefer allocator.free(ff_atoms);
    @memset(ff_atoms, AtomFF{});

    const Bounds = struct { min_res: i32, max_res: i32 };
    var chains: std.StringHashMapUnmanaged(Bounds) = .empty;
    defer chains.deinit(allocator);

    for (0..n) |i| {
        const cid = atoms.auth_asym_id[i];
        const rn = atoms.auth_seq_id[i];
        const gop = try chains.getOrPut(allocator, cid);
        if (!gop.found_existing) {
            gop.value_ptr.* = .{ .min_res = rn, .max_res = rn };
        } else {
            if (rn < gop.value_ptr.min_res) gop.value_ptr.min_res = rn;
            if (rn > gop.value_ptr.max_res) gop.value_ptr.max_res = rn;
        }
    }

    for (0..n) |i| {
        const res_name = atoms.comp_id[i];
        const atom_name = atoms.atom_name[i];
        const cid = atoms.auth_asym_id[i];
        const rn = atoms.auth_seq_id[i];

        var position: residue_charges.ResiduePosition = .standard;
        if (chains.get(cid)) |b| {
            if (rn == b.min_res) {
                position = .nterminal;
            } else if (rn == b.max_res) {
                position = .cterminal;
            }
        }

        const entry = (if (united_atom_charges)
            residue_charges.getUnitedAtomCharge(res_name, atom_name, position)
        else
            residue_charges.getCharge(res_name, atom_name, position)) orelse continue;
        ff_atoms[i].charge = entry.charge;
        const type_name = entry.atomTypeSlice();
        if (ff_params.getAtomTypeIndex(type_name)) |type_idx| {
            ff_atoms[i].radius = ff_params.atom_types[type_idx].radius;
            ff_atoms[i].well_depth = ff_params.atom_types[type_idx].well_depth;
            ff_atoms[i].has_well_depth = true;
        }
    }

    return .{ .atoms = ff_atoms, .allocator = allocator };
}

test "assignFromBuiltinTable: ALA tripeptide" {
    const allocator = std.testing.allocator;
    var b: sv.OwnedAtomsBuilder = .{};
    defer b.deinit(allocator);
    const backbone = [_][]const u8{ "N", "CA", "C", "O" };
    const elems = [_]u8{ 7, 6, 6, 8 };
    const pols = [_]bool{ true, false, false, true };
    for (0..3) |ri| {
        for (0..4) |ai| {
            try b.append(allocator, .{
                .x = 0,
                .y = 0,
                .z = 0,
                .vdw_radius = 1.7,
                .element = elems[ai],
                .is_polar = pols[ai],
                .atom_name = backbone[ai],
                .comp_id = "ALA",
                .label_asym_id = "A",
                .label_seq_id = @intCast(ri + 1),
                .auth_asym_id = "A",
                .auth_seq_id = @intCast(ri + 1),
            });
        }
    }
    var owned = try b.toOwned(allocator);
    defer owned.deinit();

    var topo = try assignFromBuiltinTable(allocator, owned.view());
    defer topo.deinit();
    try std.testing.expectEqual(@as(usize, 12), topo.atomCount());
    try std.testing.expectApproxEqAbs(@as(f32, 0.1414), topo.atoms[0].charge, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, -0.4157), topo.atoms[4].charge, 1e-4);
    try std.testing.expectApproxEqAbs(@as(f32, -0.8055), topo.atoms[11].charge, 1e-3);
}
