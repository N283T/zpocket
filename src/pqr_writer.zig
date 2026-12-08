//! PQR writer for zpocket alpha sphere output.
//!
//! Writes fpocket-compatible PQR format files for alpha spheres.
//! PQR is a variant of PDB where the occupancy and B-factor columns are
//! replaced by charge and radius, respectively.
//!
//! Two entry points are provided:
//!   - `writeAllPocketsPqr`   — all pockets' spheres in one file (*_pockets.pqr)
//!   - `writeSinglePocketPqr` — one pocket with a descriptor HEADER block (pocket*_vert.pqr)

const std = @import("std");
const pdb_fields = @import("pdb_fields.zig");
const types = @import("types.zig");
const energy_mod = @import("energy.zig");

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

/// Write the two-line boilerplate HEADER that starts every PQR file.
fn writeFileHeader(writer: *std.Io.Writer) !void {
    try writer.print(
        \\HEADER
        \\HEADER This is a pqr format file writen by the programm fpocket.
        \\
    , .{});
}

/// Write a single PQR ATOM line.
///
/// PQR ATOM format (fpocket convention):
/// ```
/// ATOM  <serial> <name> <resName> <resSeq>    <x>     <y>     <z>  <charge> <radius>
/// ```
/// - atom name: "   O" for polar, "   C" for apolar (4 chars, right-justified)
/// - resName: "STP" (use_stp=true) or "01 " (use_stp=false), 3 chars
/// - resSeq: pocket rank, 4 chars right-justified
fn writeAtomLine(
    writer: *std.Io.Writer,
    serial: u32,
    sphere: types.AlphaSphere,
    pocket_rank: u32,
    use_stp: bool,
    has_energy: bool,
) !void {
    var atom_name: []const u8 = undefined;
    var res_name: []const u8 = undefined;
    const default_rn: []const u8 = if (use_stp) "STP" else "01 ";

    if (has_energy) {
        const class = energy_mod.classifySphere(sphere.electrostatic_energy);
        switch (class) {
            .acc => {
                atom_name = "   O";
                res_name = "ACC";
            },
            .don => {
                atom_name = "   N";
                res_name = "DON";
            },
            .neutral => {
                atom_name = if (sphere.is_apolar) "   C" else "   O";
                res_name = default_rn;
            },
        }
    } else {
        atom_name = if (sphere.is_apolar) "   C" else "   O";
        res_name = default_rn;
    }

    // Format: "ATOM  %5d %4s %c%-3s %c%4d%c   %8.3f%8.3f%8.3f%6.2f   %6.2f\n"
    // fpocket writes:
    //   record(6) serial(5) space name(4) altLoc(1) resName(3) space chain(1)
    //   resSeq(4) iCode(1) 3spaces x(8.3) y(8.3) z(8.3) charge(6.2) 3spaces radius(6.2)
    try writer.print("ATOM  {d:>5}  {s} {s}  {d:>4}       {d:>8.3}{d:>8.3}{d:>8.3}  {d:>6.2}   {d:>6.2}\n", .{
        serial,
        atom_name,
        res_name,
        pocket_rank,
        sphere.center[0],
        sphere.center[1],
        sphere.center[2],
        @as(f64, 0.0),
        sphere.radius,
    });
}

// ---------------------------------------------------------------------------
// Public API
// ---------------------------------------------------------------------------

/// Write all pockets' alpha spheres to a single PQR file.
///
/// This produces the `*_pockets.pqr` file that fpocket writes, containing
/// every alpha sphere from every pocket in rank order.
///
/// `writer`    — output destination.
/// `pockets`   — slice of pockets in rank order (index 0 = rank 1).
/// `spheres`   — global alpha-sphere array; pocket.sphere_indices index into it.
/// `use_stp`   — use residue name "STP" instead of "01 " (matches fpocket default).
pub fn writeAllPocketsPqr(
    writer: *std.Io.Writer,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
    use_stp: bool,
    has_energy: bool,
) !void {
    try writeFileHeader(writer);
    try writer.print(
        "HEADER It contains all the pocket vertices found by fpocket.                    \n",
        .{},
    );

    var serial: u32 = 0;
    for (pockets, 0..) |pocket, pocket_idx| {
        const rank: u32 = @intCast(pocket_idx + 1);
        for (pocket.sphere_indices) |si| {
            if (si >= spheres.len) continue;
            serial += 1;
            try writeAtomLine(writer, serial, spheres[si], rank, use_stp, has_energy);
        }
    }

    try writer.print("TER\nEND\n", .{});
}

/// Write a single pocket's alpha spheres with a descriptor HEADER block.
///
/// This produces the per-pocket `pocket<N>_vert.pqr` file that fpocket
/// writes for each detected pocket.
///
/// `writer`      — output destination.
/// `pocket_rank` — 1-indexed pocket rank (used in header and resSeq field).
/// `pocket`      — the pocket to write.
/// `spheres`     — global alpha-sphere array; pocket.sphere_indices index into it.
/// `use_stp`     — use residue name "STP" instead of "01 ".
pub fn writeSinglePocketPqr(
    writer: *std.Io.Writer,
    pocket_rank: u32,
    pocket: types.Pocket,
    spheres: []const types.AlphaSphere,
    use_stp: bool,
    has_energy: bool,
) !void {
    const n_spheres: u32 = @intCast(pocket.sphere_indices.len);

    try writeFileHeader(writer);
    try writer.print(
        "HEADER It represent the voronoi vertices of a single pocket found by the         \n" ++
            "HEADER algorithm.                                                                \n" ++
            "HEADER                                                                           \n",
        .{},
    );
    try writer.print("HEADER Information about the pocket{d:>6}:\n", .{pocket_rank});

    // Descriptor values — use Descriptors if present, else zero-fill.
    const desc = pocket.descriptors orelse std.mem.zeroes(types.Descriptors);

    try writer.print("HEADER 0  - Pocket Score                      : {d:.4}\n", .{pocket.score});
    try writer.print("HEADER 1  - Drug Score                        : {d:.4}\n", .{pocket.drug_score});
    try writer.print("HEADER 2  - Number of V. Vertices             : {d:>4}\n", .{n_spheres});
    try writer.print("HEADER 3  - Mean alpha-sphere radius          : {d:.4}\n", .{desc.mean_alpha_radius});
    try writer.print("HEADER 4  - Mean alpha-sphere SA              : {d:.4}\n", .{desc.mean_asph_solv_access});
    try writer.print("HEADER 5  - Mean B-factor                     : {d:.4}\n", .{desc.flexibility});
    try writer.print("HEADER 6  - Hydrophobicity Score              : {d:.4}\n", .{desc.hydrophobicity_score});
    var pol_buf: [4]u8 = undefined;
    try writer.print("HEADER 7  - Polarity Score                    : {s}\n", .{pdb_fields.int(4, &pol_buf, desc.polarity_score)});
    try writer.print("HEADER 8  - Volume Score                      : {d:.4}\n", .{desc.volume_score});
    try writer.print("HEADER 9  - Real volume (approximation)       : {d:.4}\n", .{desc.volume});
    var chg_buf: [4]u8 = undefined;
    try writer.print("HEADER 10 - Charge Score                      : {s}\n", .{pdb_fields.int(4, &chg_buf, desc.charge_score)});
    try writer.print("HEADER 11 - Local hydrophobic density Score   : {d:.4}\n", .{desc.mean_local_hyd_density});
    try writer.print("HEADER 12 - Number of apolar alpha sphere     : {d:>4}\n", .{pocket.n_alpha_apol});
    try writer.print("HEADER 13 - Proportion of apolar alpha sphere : {d:.4}\n", .{desc.prop_apolar_alpha});

    var serial: u32 = 0;
    for (pocket.sphere_indices) |si| {
        if (si >= spheres.len) continue;
        serial += 1;
        try writeAtomLine(writer, serial, spheres[si], pocket_rank, use_stp, has_energy);
    }

    try writer.print("TER\nEND\n", .{});
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

test "writeAllPocketsPqr: empty pocket list produces header and terminator" {
    var aw = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();

    try writeAllPocketsPqr(&aw.writer, &.{}, &.{}, true, false);

    const out = aw.written();
    try std.testing.expect(std.mem.find(u8, out, "HEADER This is a pqr format file") != null);
    try std.testing.expect(std.mem.find(u8, out, "TER") != null);
    try std.testing.expect(std.mem.find(u8, out, "END") != null);
    // No ATOM lines expected.
    try std.testing.expect(std.mem.find(u8, out, "ATOM") == null);
}

test "writeAllPocketsPqr: two pockets write correct serial numbers and residue names" {
    const spheres = [_]types.AlphaSphere{
        .{ .center = .{ 1.0, 2.0, 3.0 }, .radius = 4.0, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
        .{ .center = .{ 5.0, 6.0, 7.0 }, .radius = 2.5, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = true },
        .{ .center = .{ 9.0, 8.0, 7.0 }, .radius = 3.1, .neighbor_atoms = .{ 0, 1, 2, 3 }, .is_apolar = false },
    };

    var indices_p1 = [_]u32{0};
    var indices_p2 = [_]u32{ 1, 2 };
    const pockets = [_]types.Pocket{
        .{ .sphere_indices = &indices_p1, .score = 0.5, .drug_score = 0.3, .center = .{ 0, 0, 0 }, .n_alpha_apol = 0, .n_alpha_pol = 1, .descriptors = null },
        .{ .sphere_indices = &indices_p2, .score = 0.2, .drug_score = 0.1, .center = .{ 0, 0, 0 }, .n_alpha_apol = 1, .n_alpha_pol = 1, .descriptors = null },
    };

    var aw = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();

    try writeAllPocketsPqr(&aw.writer, &pockets, &spheres, true, false);

    const out = aw.written();

    // Three ATOM lines expected.
    var count: usize = 0;
    var iter = std.mem.splitScalar(u8, out, '\n');
    while (iter.next()) |line| {
        if (std.mem.startsWith(u8, line, "ATOM")) count += 1;
    }
    try std.testing.expectEqual(@as(usize, 3), count);

    // Residue name "STP" should appear (use_stp=true).
    try std.testing.expect(std.mem.find(u8, out, "STP") != null);

    // Polar sphere → "O", apolar sphere → "C".
    try std.testing.expect(std.mem.find(u8, out, "   O") != null);
    try std.testing.expect(std.mem.find(u8, out, "   C") != null);

    // Second pocket's spheres get resSeq 2.
    try std.testing.expect(std.mem.find(u8, out, "   2") != null);
}

test "writeSinglePocketPqr: header block contains descriptor values" {
    const sphere = types.AlphaSphere{
        .center = .{ -9.04, 0.823, 3.902 },
        .radius = 4.38,
        .neighbor_atoms = .{ 0, 1, 2, 3 },
        .is_apolar = false,
    };
    var indices = [_]u32{0};

    const desc = types.Descriptors{
        .volume = 214.9724,
        .mean_alpha_radius = 4.0123,
        .alpha_density = 5.0,
        .max_alpha_distance = 8.0,
        .mean_local_hyd_density = 9.0,
        .hydrophobicity_score = -15.3333,
        .volume_score = 3.3333,
        .polarity_score = 3,
        .charge_score = -1,
        .prop_polar_atoms = 0.6,
        .prop_apolar_alpha = 0.4762,
        .flexibility = 0.6518,
        .surf_pol_vdw22 = 0.0,
        .surf_apol_vdw22 = 0.0,
        .surf_vdw22 = 0.0,
        .surf_pol_vdw14 = 0.0,
        .surf_apol_vdw14 = 0.0,
        .surf_vdw14 = 0.0,
        .aa_composition = @splat(0),
        .mean_asph_solv_access = 0.7310,
    };

    const pocket = types.Pocket{
        .sphere_indices = &indices,
        .score = 0.3562,
        .drug_score = 0.0569,
        .center = .{ 0, 0, 0 },
        .n_alpha_apol = 10,
        .n_alpha_pol = 11,
        .descriptors = desc,
    };

    var aw = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();

    try writeSinglePocketPqr(&aw.writer, 1, pocket, &.{sphere}, false, false);

    const out = aw.written();

    // Check presence of key header lines.
    try std.testing.expect(std.mem.find(u8, out, "HEADER 0  - Pocket Score") != null);
    try std.testing.expect(std.mem.find(u8, out, "0.3562") != null);
    try std.testing.expect(std.mem.find(u8, out, "0.0569") != null);
    try std.testing.expect(std.mem.find(u8, out, "214.9724") != null);
    try std.testing.expect(std.mem.find(u8, out, "-15.3333") != null);
    try std.testing.expect(std.mem.find(u8, out, "HEADER 12 - Number of apolar alpha sphere") != null);

    // use_stp=false → resName "01 " not "STP".
    try std.testing.expect(std.mem.find(u8, out, "STP") == null);
    try std.testing.expect(std.mem.find(u8, out, "01 ") != null);

    // Exactly one ATOM line.
    var atom_count: usize = 0;
    var iter = std.mem.splitScalar(u8, out, '\n');
    while (iter.next()) |line| {
        if (std.mem.startsWith(u8, line, "ATOM")) atom_count += 1;
    }
    try std.testing.expectEqual(@as(usize, 1), atom_count);

    try std.testing.expect(std.mem.find(u8, out, "TER") != null);
    try std.testing.expect(std.mem.find(u8, out, "END") != null);
}
