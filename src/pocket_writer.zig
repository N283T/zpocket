const std = @import("std");
const pdb_fields = @import("pdb_fields.zig");
const types = @import("types.zig");

// PDB 2.3 column positions (1-indexed in spec, 0-indexed here):
//   1-6   record name
//   7-11  serial
//   13-16 atom name
//   17    altLoc
//   18-20 resName
//   22    chainID
//   23-26 resSeq
//   27    iCode
//   31-38 x
//   39-46 y
//   47-54 z
//   55-60 occupancy
//   61-66 bfactor
//   77-78 element
//   79-80 charge / ABPA flag

/// Format an atom name into the 4-character PDB name field.
/// PDB convention: 1- or 2-char element names are left-padded with a space
/// (e.g. " CA ", " N  "); 4-char names fill the field directly.
fn fmtAtomName(buf: *[4]u8, name: []const u8) void {
    @memset(buf, ' ');
    const n = @min(name.len, 4);
    if (n < 4) {
        @memcpy(buf[1 .. 1 + n], name[0..n]);
    } else {
        @memcpy(buf[0..4], name[0..4]);
    }
}

/// Write a single ATOM record to `w`.
fn writeAtomRecord(
    w: *std.Io.Writer,
    serial: u32,
    atom_name: []const u8,
    res_name: []const u8,
    chain_id: u8,
    res_seq: i32,
    x: f64,
    y: f64,
    z: f64,
    occ: f32,
    bfactor: f32,
) !void {
    // Serial: if >= 100000 use hex (fpocket behavior)
    var serial_buf: [5]u8 = undefined;
    const serial_str = pdb_fields.decimalOrHex(5, &serial_buf, serial);

    // Atom name: 4-char PDB field
    var name_buf: [4]u8 = undefined;
    fmtAtomName(&name_buf, atom_name);

    // ResName: left-justified in 3 chars
    var rn_buf: [3]u8 = @splat(' ');
    const rn_n = @min(res_name.len, 3);
    @memcpy(rn_buf[0..rn_n], res_name[0..rn_n]);

    // ResSeq: %4d; if >= 10000 use hex
    var rseq_buf: [4]u8 = undefined;
    const rseq_str = pdb_fields.decimalOrHex(4, &rseq_buf, res_seq);

    try w.print(
        "ATOM  {s} {s} {s} {c}{s}     {d:8.3}{d:8.3}{d:8.3}{d:6.2}{d:6.2}           {c} 0\n",
        .{
            serial_str,
            name_buf,
            rn_buf,
            chain_id,
            rseq_str,
            x,
            y,
            z,
            @as(f64, occ),
            @as(f64, bfactor),
            atom_name[0],
        },
    );
}

/// Format a signed integer as exactly 5 characters, right-justified, no forced sign.
/// Matches C's `%5d` printf behavior (e.g. 3 → "    3", -1 → "   -1").
fn fmtInt5(buf: *[6]u8, value: i32) []const u8 {
    return pdb_fields.int(5, buf[0..5], value);
}

/// Write the HEADER block that describes a pocket, matching fpocket's
/// `write_pocket_pdb` format (including intentional "writen"/"programm" typos).
fn writeHeader(
    w: *std.Io.Writer,
    pocket_rank: u32,
    pocket: types.Pocket,
) !void {
    const n_spheres: u32 = @intCast(pocket.sphere_indices.len);

    try w.writeAll("HEADER\n");
    try w.writeAll("HEADER This is a pdb format file writen by the programm fpocket.                 \n");
    try w.writeAll("HEADER It represents the atoms contacted by the voronoi vertices of the pocket.  \n");
    try w.writeAll("HEADER                                                                           \n");
    try w.print("HEADER Information about the pocket {d:5}:\n", .{pocket_rank});

    const desc = pocket.descriptors orelse {
        // When descriptors are absent, emit lines with 0/placeholder values.
        var zero_pol_buf: [6]u8 = undefined;
        var zero_chg_buf: [6]u8 = undefined;
        const zero_pol_str = fmtInt5(&zero_pol_buf, 0);
        const zero_chg_str = fmtInt5(&zero_chg_buf, 0);
        try w.print("HEADER 0  - Pocket Score                      : {d:.4}\n", .{pocket.score});
        try w.print("HEADER 1  - Drug Score                        : {d:.4}\n", .{pocket.drug_score});
        try w.print("HEADER 2  - Number of alpha spheres           : {d:5}\n", .{n_spheres});
        try w.print("HEADER 3  - Mean alpha-sphere radius          : {d:.4}\n", .{@as(f64, 0.0)});
        try w.print("HEADER 4  - Mean alpha-sphere Solvent Acc.    : {d:.4}\n", .{@as(f64, 0.0)});
        try w.print("HEADER 5  - Mean B-factor of pocket residues  : {d:.4}\n", .{@as(f64, 0.0)});
        try w.print("HEADER 6  - Hydrophobicity Score              : {d:.4}\n", .{@as(f64, 0.0)});
        try w.print("HEADER 7  - Polarity Score                    : {s}\n", .{zero_pol_str});
        try w.print("HEADER 8  - Amino Acid based volume Score     : {d:.4}\n", .{@as(f64, 0.0)});
        try w.print("HEADER 9  - Pocket volume (Monte Carlo)       : {d:.4}\n", .{@as(f64, 0.0)});
        try w.print("HEADER 10 - Pocket volume (convex hull)       : {d:.4}\n", .{@as(f64, 0.0)});
        try w.print("HEADER 11 - Charge Score                      : {s}\n", .{zero_chg_str});
        try w.print("HEADER 12 - Local hydrophobic density Score   : {d:.4}\n", .{@as(f64, 0.0)});
        try w.print("HEADER 13 - Number of apolar alpha sphere     : {d:5}\n", .{pocket.n_alpha_apol});
        try w.print("HEADER 14 - Proportion of apolar alpha sphere : {d:.4}\n", .{@as(f64, 0.0)});
        return;
    };

    // Format signed integers as %5d (right-justified, no forced + sign).
    var pol_buf: [6]u8 = undefined;
    var chg_buf: [6]u8 = undefined;
    const pol_str = fmtInt5(&pol_buf, desc.polarity_score);
    const chg_str = fmtInt5(&chg_buf, desc.charge_score);

    try w.print("HEADER 0  - Pocket Score                      : {d:.4}\n", .{pocket.score});
    try w.print("HEADER 1  - Drug Score                        : {d:.4}\n", .{pocket.drug_score});
    try w.print("HEADER 2  - Number of alpha spheres           : {d:5}\n", .{n_spheres});
    try w.print("HEADER 3  - Mean alpha-sphere radius          : {d:.4}\n", .{desc.mean_alpha_radius});
    try w.print("HEADER 4  - Mean alpha-sphere Solvent Acc.    : {d:.4}\n", .{desc.mean_asph_solv_access});
    try w.print("HEADER 5  - Mean B-factor of pocket residues  : {d:.4}\n", .{desc.flexibility});
    try w.print("HEADER 6  - Hydrophobicity Score              : {d:.4}\n", .{desc.hydrophobicity_score});
    try w.print("HEADER 7  - Polarity Score                    : {s}\n", .{pol_str});
    try w.print("HEADER 8  - Amino Acid based volume Score     : {d:.4}\n", .{desc.volume_score});
    const vol_label = switch (desc.volume_method) {
        .exact => "Pocket volume (exact)      ",
        .monte_carlo => "Pocket volume (Monte Carlo)",
    };
    try w.print("HEADER 9  - {s}       : {d:.4}\n", .{ vol_label, desc.volume });
    try w.print("HEADER 10 - Pocket volume (convex hull)       : {d:.4}\n", .{desc.convex_hull_volume});
    try w.print("HEADER 11 - Charge Score                      : {s}\n", .{chg_str});
    try w.print("HEADER 12 - Local hydrophobic density Score   : {d:.4}\n", .{desc.mean_local_hyd_density});
    try w.print("HEADER 13 - Number of apolar alpha sphere     : {d:5}\n", .{pocket.n_alpha_apol});
    try w.print("HEADER 14 - Proportion of apolar alpha sphere : {d:.4}\n", .{desc.prop_apolar_alpha});
}

/// Write a single pocket's contacted atoms with a HEADER block.
///
/// "Contacted atoms" are the unique neighbor_atoms indices collected from
/// all alpha spheres in the pocket, deduplicated and sorted by index.
///
/// `allocator` is used only for temporary deduplication storage.
pub fn writePocketAtoms(
    writer: *std.Io.Writer,
    allocator: std.mem.Allocator,
    pocket_rank: u32,
    pocket_data: types.Pocket,
    spheres: []const types.AlphaSphere,
    atoms: types.AtomData,
    atom_sasa: []const types.AtomSasa,
) !void {
    // atom_sasa must be empty (tests) or match atom count (production).
    std.debug.assert(atom_sasa.len == 0 or atom_sasa.len == atoms.atomCount());

    // --- HEADER block ---
    try writeHeader(writer, pocket_rank, pocket_data);

    // --- Collect unique contacted atom indices ---
    var index_list = std.ArrayList(u32).empty;
    defer index_list.deinit(allocator);

    for (pocket_data.sphere_indices) |si| {
        if (si >= spheres.len) continue;
        const sphere = spheres[si];
        for (sphere.neighbor_atoms) |ai| {
            if (ai < atoms.atomCount()) {
                try index_list.append(allocator, ai);
            }
        }
    }

    // Sort then deduplicate in place
    std.mem.sort(u32, index_list.items, {}, std.sort.asc(u32));

    // Write ATOM records for each unique contacted atom
    var prev: ?u32 = null;
    for (index_list.items) |ai| {
        if (prev != null and prev.? == ai) continue; // skip duplicate
        prev = ai;

        const chain_id: u8 = if (atoms.chain_id[ai].len > 0)
            atoms.chain_id[ai].slice()[0]
        else
            ' ';
        const sasa_data = if (ai < atom_sasa.len) atom_sasa[ai] else types.AtomSasa{};
        const occ: f32 = if (sasa_data.abpa) sasa_data.abpa_prob else 0.0;
        const bf: f32 = if (sasa_data.abpa) sasa_data.a0 else 0.0;

        try writeAtomRecord(
            writer,
            ai + 1, // 1-indexed serial
            atoms.atom_name[ai].slice(),
            atoms.residue_name[ai].slice(),
            chain_id,
            atoms.residue_num[ai],
            atoms.x[ai],
            atoms.y[ai],
            atoms.z[ai],
            occ,
            bf,
        );
    }

    try writer.writeAll("TER\nEND\n");
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

fn makeAtoms(allocator: std.mem.Allocator) !types.AtomData {
    _ = allocator;
    // Use empty slices for convenience; we'll build test atoms by hand below.
    return types.AtomData{
        .x = @constCast(@as([]const f64, &.{})),
        .y = @constCast(@as([]const f64, &.{})),
        .z = @constCast(@as([]const f64, &.{})),
        .vdw_radius = @constCast(@as([]const f64, &.{})),
        .bfactor = @constCast(@as([]const f64, &.{})),
        .atom_name = @constCast(@as([]const types.FixedString4, &.{})),
        .residue_name = @constCast(@as([]const types.FixedString5, &.{})),
        .chain_id = @constCast(@as([]const types.FixedString4, &.{})),
        .residue_num = @constCast(@as([]const i32, &.{})),
        .element = @constCast(@as([]const u8, &.{})),
        .is_polar = @constCast(@as([]const bool, &.{})),
        .allocator = std.testing.allocator,
    };
}

test "header-only pocket: no spheres produces HEADER + TER + END" {
    const allocator = std.testing.allocator;
    var aw = std.Io.Writer.Allocating.init(allocator);
    defer aw.deinit();

    const atoms = try makeAtoms(allocator);

    const pocket = types.Pocket{
        .sphere_indices = @constCast(@as([]const u32, &.{})),
        .score = 0.3562,
        .drug_score = 0.0569,
        .center = .{ 0.0, 0.0, 0.0 },
        .n_alpha_apol = 0,
        .n_alpha_pol = 0,
        .descriptors = null,
    };

    try writePocketAtoms(&aw.writer, allocator, 1, pocket, &.{}, atoms, &.{});
    const out = aw.written();

    // HEADER block present
    try std.testing.expect(std.mem.startsWith(u8, out, "HEADER\n"));
    // Pocket rank in header
    try std.testing.expect(std.mem.find(u8, out, "Information about the pocket     1:") != null);
    // Score appears
    try std.testing.expect(std.mem.find(u8, out, "0.3562") != null);
    // Drug score appears
    try std.testing.expect(std.mem.find(u8, out, "0.0569") != null);
    // No ATOM lines
    try std.testing.expect(std.mem.find(u8, out, "ATOM  ") == null);
    // TER and END present
    try std.testing.expect(std.mem.find(u8, out, "TER\n") != null);
    try std.testing.expect(std.mem.find(u8, out, "END\n") != null);
}

test "contacted atoms are deduplicated and sorted" {
    const allocator = std.testing.allocator;
    var aw = std.Io.Writer.Allocating.init(allocator);
    defer aw.deinit();

    // Build 4-atom AtomData
    var xs = [_]f64{ 1.0, 2.0, 3.0, 4.0 };
    var ys = [_]f64{ 0.0, 0.0, 0.0, 0.0 };
    var zs = [_]f64{ 0.0, 0.0, 0.0, 0.0 };
    var vdw = [_]f64{ 1.7, 1.7, 1.7, 1.7 };
    var bf = [_]f64{ 0.0, 0.0, 0.0, 0.0 };
    var anames = [_]types.FixedString4{
        types.FixedString4.fromSlice("N"),
        types.FixedString4.fromSlice("CA"),
        types.FixedString4.fromSlice("C"),
        types.FixedString4.fromSlice("O"),
    };
    var rnames = [_]types.FixedString5{
        types.FixedString5.fromSlice("ALA"),
        types.FixedString5.fromSlice("ALA"),
        types.FixedString5.fromSlice("ALA"),
        types.FixedString5.fromSlice("ALA"),
    };
    var chains = [_]types.FixedString4{
        types.FixedString4.fromSlice("A"),
        types.FixedString4.fromSlice("A"),
        types.FixedString4.fromSlice("A"),
        types.FixedString4.fromSlice("A"),
    };
    var rnums = [_]i32{ 1, 1, 1, 1 };
    var elems = [_]u8{ 'N', 'C', 'C', 'O' };
    var polars = [_]bool{ true, false, false, true };

    const atoms = types.AtomData{
        .x = &xs,
        .y = &ys,
        .z = &zs,
        .vdw_radius = &vdw,
        .bfactor = &bf,
        .atom_name = &anames,
        .residue_name = &rnames,
        .chain_id = &chains,
        .residue_num = &rnums,
        .element = &elems,
        .is_polar = &polars,
        .allocator = allocator,
    };

    // Two spheres: sphere 0 contacts atoms {3,2,1,0}, sphere 1 also contacts {0,1,2,3}
    // After dedup+sort we should get atoms 0,1,2,3 exactly once each.
    const spheres = [_]types.AlphaSphere{
        .{
            .center = .{ 2.0, 0.0, 0.0 },
            .radius = 3.0,
            .neighbor_atoms = .{ 3, 2, 1, 0 },
            .is_apolar = true,
        },
        .{
            .center = .{ 2.5, 0.0, 0.0 },
            .radius = 2.8,
            .neighbor_atoms = .{ 0, 1, 2, 3 },
            .is_apolar = false,
        },
    };

    var sphere_idx = [_]u32{ 0, 1 };
    const pocket = types.Pocket{
        .sphere_indices = &sphere_idx,
        .score = 0.5,
        .drug_score = 0.2,
        .center = .{ 0.0, 0.0, 0.0 },
        .n_alpha_apol = 1,
        .n_alpha_pol = 1,
        .descriptors = null,
    };

    try writePocketAtoms(&aw.writer, allocator, 2, pocket, &spheres, atoms, &.{});
    const out = aw.written();

    // Exactly 4 ATOM lines (no duplicates)
    var count: usize = 0;
    var it = std.mem.splitSequence(u8, out, "ATOM  ");
    _ = it.next(); // skip part before first ATOM
    while (it.next()) |_| count += 1;
    try std.testing.expectEqual(@as(usize, 4), count);

    // Atoms appear in sorted order: serial 1 (N) before serial 4 (O)
    const pos_n = std.mem.find(u8, out, "    1") orelse unreachable;
    const pos_o = std.mem.find(u8, out, "    4") orelse unreachable;
    try std.testing.expect(pos_n < pos_o);
}

test "header with descriptors formats all 15 lines correctly" {
    const allocator = std.testing.allocator;
    var aw = std.Io.Writer.Allocating.init(allocator);
    defer aw.deinit();

    const atoms = try makeAtoms(allocator);

    const desc = types.Descriptors{
        .volume = 214.9724,
        .mean_alpha_radius = 4.0123,
        .alpha_density = 1.939,
        .max_alpha_distance = 4.650,
        .mean_local_hyd_density = 9.0000,
        .hydrophobicity_score = -15.3333,
        .volume_score = 3.3333,
        .polarity_score = 3,
        .charge_score = -1,
        .prop_polar_atoms = 40.0,
        .prop_apolar_alpha = 0.4762,
        .flexibility = 0.6518,
        .surf_pol_vdw22 = 0.0,
        .surf_apol_vdw22 = 0.0,
        .surf_vdw22 = 0.0,
        .surf_pol_vdw14 = 0.0,
        .surf_apol_vdw14 = 0.0,
        .surf_vdw14 = 0.0,
        .aa_composition = @splat(0),
        .convex_hull_volume = 2.2923,
        .mean_asph_solv_access = 0.7310,
    };

    var sphere_idx = [_]u32{};
    const pocket = types.Pocket{
        .sphere_indices = &sphere_idx,
        .score = 0.3562,
        .drug_score = 0.0569,
        .center = .{ 0.0, 0.0, 0.0 },
        .n_alpha_apol = 10,
        .n_alpha_pol = 11,
        .descriptors = desc,
    };

    try writePocketAtoms(&aw.writer, allocator, 1, pocket, &.{}, atoms, &.{});
    const out = aw.written();

    // Verify specific HEADER lines
    try std.testing.expect(std.mem.find(u8, out, "HEADER 0  - Pocket Score                      : 0.3562") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 1  - Drug Score                        : 0.0569") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 2  - Number of alpha spheres           :     0") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 3  - Mean alpha-sphere radius          : 4.0123") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 4  - Mean alpha-sphere Solvent Acc.    : 0.7310") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 5  - Mean B-factor of pocket residues  : 0.6518") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 6  - Hydrophobicity Score              : -15.3333") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 7  - Polarity Score                    :     3") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 8  - Amino Acid based volume Score     : 3.3333") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 9  - Pocket volume (exact)             : 214.9724") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 10 - Pocket volume (convex hull)       : 2.2923") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 11 - Charge Score                      :    -1") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 12 - Local hydrophobic density Score   : 9.0000") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 13 - Number of apolar alpha sphere     :    10") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 14 - Proportion of apolar alpha sphere : 0.4762") != null);
}

test "ABPA atom fields are written for contacted atoms" {
    const allocator = std.testing.allocator;
    var aw = std.Io.Writer.Allocating.init(allocator);
    defer aw.deinit();

    var xs = [_]f64{1.0};
    var ys = [_]f64{2.0};
    var zs = [_]f64{3.0};
    var vdw = [_]f64{1.52};
    var bf = [_]f64{0.0};
    var anames = [_]types.FixedString4{types.FixedString4.fromSlice("OG")};
    var rnames = [_]types.FixedString5{types.FixedString5.fromSlice("SER")};
    var chains = [_]types.FixedString4{types.FixedString4.fromSlice("A")};
    var rnums = [_]i32{10};
    var elems = [_]u8{8};
    var polars = [_]bool{true};

    const atoms = types.AtomData{
        .x = &xs,
        .y = &ys,
        .z = &zs,
        .vdw_radius = &vdw,
        .bfactor = &bf,
        .atom_name = &anames,
        .residue_name = &rnames,
        .chain_id = &chains,
        .residue_num = &rnums,
        .element = &elems,
        .is_polar = &polars,
        .allocator = allocator,
    };

    const spheres = [_]types.AlphaSphere{.{
        .center = .{ 0.0, 0.0, 0.0 },
        .radius = 4.0,
        .neighbor_atoms = .{ 0, 0, 0, 0 },
        .is_apolar = false,
    }};
    var sphere_idx = [_]u32{0};
    const pocket = types.Pocket{
        .sphere_indices = &sphere_idx,
        .score = 0.0,
        .drug_score = 0.0,
        .center = .{ 0.0, 0.0, 0.0 },
        .n_alpha_apol = 0,
        .n_alpha_pol = 1,
        .descriptors = null,
    };
    const atom_sasa = [_]types.AtomSasa{.{ .a0 = 4.29, .abpa_prob = 0.52, .abpa = true }};
    try writePocketAtoms(&aw.writer, allocator, 1, pocket, &spheres, atoms, &atom_sasa);
    const out = aw.written();

    try std.testing.expect(std.mem.find(u8, out, "  0.52  4.29") != null);
}

test "ATOM record: residue numbers of any size keep the 4-column field" {
    var buf: [512]u8 = undefined;
    const cases = [_]struct { res: i32, field: []const u8 }{
        .{ .res = 53, .field = "A  53" },
        .{ .res = 1000, .field = "A1000" },
        .{ .res = 2339, .field = "A2339" },
        .{ .res = -5, .field = "A  -5" },
        .{ .res = 10000, .field = "A2710" },
    };
    for (cases) |c| {
        var w: std.Io.Writer = .fixed(&buf);
        try writeAtomRecord(&w, 424, "O", "THR", 'A', c.res, 1.0, 2.0, 3.0, 0.0, 0.0);
        const line = w.buffered();
        // Columns 22-26 (1-based): chain id and residue number.
        try std.testing.expectEqualStrings(c.field, line[21..26]);
        try std.testing.expect(std.mem.indexOfScalar(u8, line, '+') == null);
    }
}
