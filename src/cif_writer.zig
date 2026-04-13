//! mmCIF writer for zpocket pocket detection results.
//!
//! Produces fpocket-compatible `*_out.cif` files containing protein ATOM
//! records followed by alpha sphere HETATM records, one line per atom/sphere.

const std = @import("std");
const types = @import("types.zig");
const energy_mod = @import("energy.zig");

// ===== Element symbol lookup =====

/// Return the element symbol string for a given atomic number.
/// Returns "X" for unrecognised or zero atomic numbers.
fn elementSymbol(atomic_number: u8) []const u8 {
    return switch (atomic_number) {
        1 => "H",
        2 => "He",
        3 => "Li",
        4 => "Be",
        5 => "B",
        6 => "C",
        7 => "N",
        8 => "O",
        9 => "F",
        10 => "Ne",
        11 => "Na",
        12 => "Mg",
        13 => "Al",
        14 => "Si",
        15 => "P",
        16 => "S",
        17 => "Cl",
        18 => "Ar",
        20 => "Ca",
        24 => "Cr",
        25 => "Mn",
        26 => "Fe",
        27 => "Co",
        28 => "Ni",
        29 => "Cu",
        30 => "Zn",
        33 => "As",
        34 => "Se",
        35 => "Br",
        47 => "Ag",
        53 => "I",
        78 => "Pt",
        79 => "Au",
        80 => "Hg",
        82 => "Pb",
        else => "X",
    };
}

// ===== Internal record writers =====

/// Write a protein ATOM record as a single mmCIF atom_site line.
fn writeAtomLine(
    w: *std.io.Writer,
    id: usize,
    element: u8,
    atom_name: []const u8,
    res_name: []const u8,
    chain_id: []const u8,
    res_seq: i32,
    x: f64,
    y: f64,
    z: f64,
) !void {
    const chain: []const u8 = if (chain_id.len > 0) chain_id else "A";
    try w.print(
        "ATOM {d} {s} {s} ? {s} {s} {d} ? {d:.3} {d:.3} {d:.3} 0.00 0 {d} {s}\n",
        .{
            id,
            elementSymbol(element),
            atom_name,
            res_name,
            chain,
            res_seq,
            x, y, z,
            res_seq,
            chain,
        },
    );
}

/// Write an alpha sphere HETATM record as a single mmCIF atom_site line.
fn writeSphereLine(
    w: *std.io.Writer,
    id: usize,
    sphere: types.AlphaSphere,
    default_comp_id: []const u8,
    pocket_rank: usize,
    has_energy: bool,
) !void {
    var atom_id: []const u8 = undefined;
    var comp_id: []const u8 = undefined;

    if (has_energy) {
        const class = energy_mod.classifySphere(sphere.electrostatic_energy);
        switch (class) {
            .acc => {
                atom_id = "POL";
                comp_id = "ACC";
            },
            .don => {
                atom_id = "POL";
                comp_id = "DON";
            },
            .neutral => {
                atom_id = if (sphere.is_apolar) "APOL" else "POL";
                comp_id = default_comp_id;
            },
        }
    } else {
        atom_id = if (sphere.is_apolar) "APOL" else "POL";
        comp_id = default_comp_id;
    }
    try w.print(
        "HETATM {d} V {s} . {s} C {d} . {d:.3} {d:.3} {d:.3} 0.00 0 {d} C\n",
        .{
            id,
            atom_id,
            comp_id,
            pocket_rank,
            sphere.center[0], sphere.center[1], sphere.center[2],
            pocket_rank,
        },
    );
}

// ===== Public API =====

/// Write mmCIF output with protein atoms and alpha sphere HETATM records.
///
/// The output follows fpocket's `*_out.cif` format:
///   - Header: `data_<pdb_code>_out`
///   - `loop_` block with all `_atom_site.*` field declarations
///   - Protein atoms as ATOM records (one per atom in `atoms`)
///   - Alpha spheres as HETATM records, grouped by pocket rank (1-indexed)
///   - Trailing `# ` separator
///
/// `use_stp`: when true uses "STP" as the residue name for alpha spheres
/// (fpocket compatibility mode). When false uses "01".
pub fn writeMmcif(
    writer: *std.io.Writer,
    pdb_code: []const u8,
    atoms: types.AtomData,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
    use_stp: bool,
    has_energy: bool,
) !void {
    const comp_id: []const u8 = if (use_stp) "STP" else "01";

    // Header
    try writer.print("data_{s}_out\n", .{pdb_code});
    try writer.writeAll("# \n");

    // Loop block header
    try writer.writeAll(
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.pdbx_PDB_ins_code
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.pdbx_formal_charge
        \\_atom_site.auth_seq_id
        \\_atom_site.auth_asym_id
        \\
    );

    // --- Protein ATOM records ---
    const n_atoms = atoms.atomCount();
    for (0..n_atoms) |i| {
        try writeAtomLine(
            writer,
            i + 1,
            atoms.element[i],
            atoms.atom_name[i].slice(),
            atoms.residue_name[i].slice(),
            atoms.chain_id[i].slice(),
            atoms.residue_num[i],
            atoms.x[i],
            atoms.y[i],
            atoms.z[i],
        );
    }

    // --- Alpha sphere HETATM records ---
    var serial: usize = n_atoms;
    for (pockets, 0..) |pocket, pi| {
        const pocket_rank: usize = pi + 1;
        for (pocket.sphere_indices) |si| {
            if (si >= spheres.len) continue;
            const sphere = spheres[si];
            serial += 1;
            try writeSphereLine(
                writer,
                serial,
                sphere,
                comp_id,
                pocket_rank,
                has_energy,
            );
        }
    }

    try writer.writeAll("# \n");
}

// ===== Tests =====

test "writeMmcif: empty atoms and pockets produces valid header and footer" {
    const allocator = std.testing.allocator;

    var out: std.io.Writer.Allocating = .init(allocator);
    defer out.deinit();

    const empty_atoms = types.AtomData{
        .x = &.{},
        .y = &.{},
        .z = &.{},
        .vdw_radius = &.{},
        .bfactor = &.{},
        .atom_name = &.{},
        .residue_name = &.{},
        .chain_id = &.{},
        .residue_num = &.{},
        .element = &.{},
        .is_polar = &.{},
        .allocator = allocator,
    };

    try writeMmcif(&out.writer, "test", empty_atoms, &.{}, &.{}, false, false);

    const result = out.written();

    // Must start with the data_ header.
    try std.testing.expect(std.mem.startsWith(u8, result, "data_test_out\n"));
    // Must contain the loop_ block.
    try std.testing.expect(std.mem.indexOf(u8, result, "loop_") != null);
    // Must contain the required field declarations.
    try std.testing.expect(std.mem.indexOf(u8, result, "_atom_site.group_PDB") != null);
    try std.testing.expect(std.mem.indexOf(u8, result, "_atom_site.Cartn_x") != null);
    try std.testing.expect(std.mem.indexOf(u8, result, "_atom_site.auth_asym_id") != null);
    // Must end with the trailing separator.
    try std.testing.expect(std.mem.endsWith(u8, result, "# \n"));
    // No ATOM or HETATM lines expected.
    try std.testing.expect(std.mem.indexOf(u8, result, "\nATOM ") == null);
    try std.testing.expect(std.mem.indexOf(u8, result, "\nHETATM ") == null);
}

test "writeMmcif: protein atoms produce ATOM lines with correct fields" {
    const allocator = std.testing.allocator;

    var out: std.io.Writer.Allocating = .init(allocator);
    defer out.deinit();

    // Build a minimal two-atom AtomData on the stack (no heap allocation needed
    // for the test — we just set the slices to stack arrays).
    var xs = [_]f64{ 11.321, 11.106 };
    var ys = [_]f64{ 9.805, 8.991 };
    var zs = [_]f64{ -3.340, -2.118 };
    var vdws = [_]f64{ 1.55, 1.70 };
    var bfs = [_]f64{ 0.0, 0.0 };
    var names = [_]types.FixedString4{
        types.FixedString4.fromSlice("N"),
        types.FixedString4.fromSlice("CA"),
    };
    var res_names = [_]types.FixedString5{
        types.FixedString5.fromSlice("MET"),
        types.FixedString5.fromSlice("MET"),
    };
    var chains = [_]types.FixedString4{
        types.FixedString4.fromSlice("A"),
        types.FixedString4.fromSlice("A"),
    };
    var res_nums = [_]i32{ 1, 1 };
    var elements = [_]u8{ 7, 6 }; // N=7, C=6
    var polars = [_]bool{ true, false };

    const atom_data = types.AtomData{
        .x = &xs,
        .y = &ys,
        .z = &zs,
        .vdw_radius = &vdws,
        .bfactor = &bfs,
        .atom_name = &names,
        .residue_name = &res_names,
        .chain_id = &chains,
        .residue_num = &res_nums,
        .element = &elements,
        .is_polar = &polars,
        .allocator = allocator,
    };

    try writeMmcif(&out.writer, "tiny", atom_data, &.{}, &.{}, false, false);

    const result = out.written();

    // Both ATOM lines must be present.
    try std.testing.expect(std.mem.indexOf(u8, result, "ATOM 1 N") != null);
    try std.testing.expect(std.mem.indexOf(u8, result, "ATOM 2 C") != null);
    // Coordinates must appear formatted to 3 decimal places.
    try std.testing.expect(std.mem.indexOf(u8, result, "11.321") != null);
    try std.testing.expect(std.mem.indexOf(u8, result, "-3.340") != null);
    // No HETATM lines (no pockets given).
    try std.testing.expect(std.mem.indexOf(u8, result, "HETATM") == null);
}

test "writeMmcif: alpha spheres produce HETATM lines grouped by pocket rank" {
    const allocator = std.testing.allocator;

    var out: std.io.Writer.Allocating = .init(allocator);
    defer out.deinit();

    const empty_atoms = types.AtomData{
        .x = &.{},
        .y = &.{},
        .z = &.{},
        .vdw_radius = &.{},
        .bfactor = &.{},
        .atom_name = &.{},
        .residue_name = &.{},
        .chain_id = &.{},
        .residue_num = &.{},
        .element = &.{},
        .is_polar = &.{},
        .allocator = allocator,
    };

    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ -5.155, 0.472, 2.236 }, .radius = 3.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = true },
        .{ .center = .{ 1.0, 2.0, 3.0 }, .radius = 2.5, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
    };
    var idx0 = [_]u32{0};
    var idx1 = [_]u32{1};
    const pockets = [_]types.Pocket{
        .{ .sphere_indices = &idx0, .score = 0.9, .drug_score = 0.8, .center = .{ 0, 0, 0 }, .n_alpha_apol = 1, .n_alpha_pol = 0, .descriptors = null },
        .{ .sphere_indices = &idx1, .score = 0.7, .drug_score = 0.6, .center = .{ 1, 1, 1 }, .n_alpha_apol = 0, .n_alpha_pol = 1, .descriptors = null },
    };

    try writeMmcif(&out.writer, "mini", empty_atoms, &pockets, &spheres, false, false);

    const result = out.written();

    // HETATM lines must be present.
    try std.testing.expect(std.mem.indexOf(u8, result, "HETATM") != null);
    // Apolar sphere → "APOL".
    try std.testing.expect(std.mem.indexOf(u8, result, "APOL") != null);
    // Polar sphere → "POL".
    try std.testing.expect(std.mem.indexOf(u8, result, "POL") != null);
    // Coordinate from first sphere must appear.
    try std.testing.expect(std.mem.indexOf(u8, result, "-5.155") != null);
    // comp_id "01" (use_stp=false).
    try std.testing.expect(std.mem.indexOf(u8, result, " 01 ") != null);
    // use_stp=true should produce "STP" instead.
    var out2: std.io.Writer.Allocating = .init(allocator);
    defer out2.deinit();
    try writeMmcif(&out2.writer, "mini", empty_atoms, &pockets, &spheres, true, false);
    const result2 = out2.written();
    try std.testing.expect(std.mem.indexOf(u8, result2, " STP ") != null);
}
