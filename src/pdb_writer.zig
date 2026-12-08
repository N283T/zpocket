const std = @import("std");
const types = @import("types.zig");
const energy = @import("energy.zig");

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
/// Matches fpocket's C `%4s` format: right-justified in 4 characters.
/// "N" → "   N", "CA" → "  CA", "OXT" → " OXT", "APOL" → "APOL".
fn fmtAtomName(buf: *[4]u8, name: []const u8) void {
    @memset(buf, ' ');
    const n = @min(name.len, 4);
    const start = 4 - n;
    @memcpy(buf[start .. start + n], name[0..n]);
}

/// Write a single ATOM record (protein atom) to `w`.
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
    var serial_buf: [6]u8 = undefined;
    const serial_str: []const u8 = if (serial < 100000)
        std.fmt.bufPrint(&serial_buf, "{d:>5}", .{serial}) catch unreachable
    else
        std.fmt.bufPrint(&serial_buf, "{x:>05}", .{serial}) catch unreachable;

    // Atom name: 4-char PDB field
    var name_buf: [4]u8 = undefined;
    fmtAtomName(&name_buf, atom_name);

    // ResName: left-justified in 4 chars (fpocket uses %-4s).
    var rn_buf: [4]u8 = @splat(' ');
    const rn_n = @min(res_name.len, 4);
    @memcpy(rn_buf[0..rn_n], res_name[0..rn_n]);

    // ResSeq: %4d; if >= 10000 use hex.
    // bufPrint with i32 can produce a '+' sign; format manually.
    var rseq_buf: [5]u8 = undefined;
    const rseq_str: []const u8 = blk: {
        if (res_seq >= 0 and res_seq < 10000) {
            // Right-justify in 4 characters (no sign for positive values).
            var tmp: [5]u8 = undefined;
            const digits = std.fmt.bufPrint(&tmp, "{d}", .{res_seq}) catch unreachable;
            var out: [4]u8 = @splat(' ');
            const start = 4 - digits.len;
            @memcpy(out[start..4], digits);
            @memcpy(rseq_buf[0..4], &out);
            break :blk rseq_buf[0..4];
        } else if (res_seq < 0) {
            // Negative: include minus sign, right-justify in 4.
            var tmp: [6]u8 = undefined;
            const digits = std.fmt.bufPrint(&tmp, "{d}", .{res_seq}) catch unreachable;
            if (digits.len <= 4) {
                var out: [4]u8 = @splat(' ');
                const start = 4 - digits.len;
                @memcpy(out[start..4], digits);
                @memcpy(rseq_buf[0..4], &out);
                break :blk rseq_buf[0..4];
            } else {
                @memcpy(rseq_buf[0..4], digits[0..4]);
                break :blk rseq_buf[0..4];
            }
        } else {
            // >= 10000: hex
            const as_u32: u32 = @intCast(res_seq);
            const hex = std.fmt.bufPrint(&rseq_buf, "{x:0>4}", .{as_u32}) catch unreachable;
            break :blk hex[0..4];
        }
    };

    // Element symbol: right-justified in 2 chars. Use first non-digit char
    // from atom_name as a quick proxy (same as fpocket's element field).
    var elem_buf: [2]u8 = @splat(' ');
    if (atom_name.len > 0) {
        elem_buf[1] = atom_name[0];
    }

    // Match fpocket C format: %-6s%5s %4s%c%-4s%s%4s%c   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s%2s
    // chain is 1 char (%s with single-char string), but we use a char directly.
    // fpocket writes abpa_prob as occupancy, a0 as bfactor (both %6.2f).
    try w.print(
        "ATOM  {s} {s} {s}{c}{s}    {d:8.3}{d:8.3}{d:8.3}{d:6.2}{d:6.2}          {s} 0\n",
        .{
            serial_str,
            &name_buf,
            &rn_buf,
            chain_id,
            rseq_str,
            x,
            y,
            z,
            @as(f64, occ),
            @as(f64, bfactor),
            &elem_buf,
        },
    );
}

/// Write a single HETATM record (alpha sphere) to `w`.
///
/// When `has_energy` is true, the residue name and atom name are determined
/// by the ACC/DON classification of the alpha sphere's electrostatic energy.
fn writeHetatmRecord(
    w: *std.Io.Writer,
    serial: u32,
    sphere: types.AlphaSphere,
    default_res_name: *const [3]u8,
    res_seq: u32,
    has_energy: bool,
) !void {
    var serial_buf: [6]u8 = undefined;
    const serial_str: []const u8 = if (serial < 100000)
        std.fmt.bufPrint(&serial_buf, "{d:>5}", .{serial}) catch unreachable
    else
        std.fmt.bufPrint(&serial_buf, "{x:>05}", .{serial}) catch unreachable;

    // Determine atom name and residue name based on energy classification.
    var atom_name: *const [4]u8 = undefined;
    var rn3: *const [3]u8 = undefined;

    if (has_energy) {
        const class = energy.classifySphere(sphere.electrostatic_energy);
        switch (class) {
            .acc => {
                atom_name = " POL";
                rn3 = "ACC";
            },
            .don => {
                atom_name = " POL";
                rn3 = "DON";
            },
            .neutral => {
                atom_name = if (sphere.is_apolar) "APOL" else " POL";
                rn3 = default_res_name;
            },
        }
    } else {
        atom_name = if (sphere.is_apolar) "APOL" else " POL";
        rn3 = default_res_name;
    }

    var rseq_buf: [4]u8 = undefined;
    const rseq_str: []const u8 = if (res_seq < 10000)
        std.fmt.bufPrint(&rseq_buf, "{d:>4}", .{res_seq}) catch unreachable
    else
        std.fmt.bufPrint(&rseq_buf, "{x:>04}", .{res_seq}) catch unreachable;

    // Match fpocket C format: %-6s%5s %4s%c%-4s%s%4s%c   %8.3f%8.3f%8.3f%6.2f%6.2f          %2s%2s
    var rn4_buf: [4]u8 = @splat(' ');
    @memcpy(rn4_buf[0..3], rn3);

    try w.print(
        "HETATM{s} {s} {s}C{s}    {d:8.3}{d:8.3}{d:8.3}  0.00  0.00          Ve  \n",
        .{
            serial_str,
            atom_name,
            &rn4_buf,
            rseq_str,
            sphere.center[0],
            sphere.center[1],
            sphere.center[2],
        },
    );
}

/// Write fpocket-compatible PDB output to `writer`.
///
/// Section 1: protein ATOM records (one per atom in `atoms`).
/// Section 2: alpha sphere HETATM records, grouped by pocket rank (1-indexed).
///
/// `use_stp`: when true, uses "STP" as the residue name for alpha spheres
/// (fpocket compatibility mode). When false, uses "01 " (wwPDB reserved).
pub fn writePdb(
    writer: *std.Io.Writer,
    atoms: types.AtomData,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
    atom_sasa: []const types.AtomSasa,
    use_stp: bool,
    has_energy: bool,
) !void {
    const res_name: *const [3]u8 = if (use_stp) "STP" else "01 ";

    // --- Section 1: protein ATOM records ---
    const n_atoms = atoms.atomCount();
    // atom_sasa must be empty (tests) or match atom count (production).
    std.debug.assert(atom_sasa.len == 0 or atom_sasa.len == n_atoms);
    for (0..n_atoms) |i| {
        const serial: u32 = @intCast(i + 1);
        const chain_id: u8 = if (atoms.chain_id[i].len > 0)
            atoms.chain_id[i].slice()[0]
        else
            ' ';

        // fpocket writes abpa_prob as occupancy, a0 (1.4Å SASA) as bfactor.
        // Only ABPA atoms get non-zero values; others stay 0.00.
        const sasa_data = if (i < atom_sasa.len) atom_sasa[i] else types.AtomSasa{};
        const occ: f32 = if (sasa_data.abpa) sasa_data.abpa_prob else 0.0;
        const bf: f32 = if (sasa_data.abpa) sasa_data.a0 else 0.0;
        try writeAtomRecord(
            writer,
            serial,
            atoms.atom_name[i].slice(),
            atoms.residue_name[i].slice(),
            chain_id,
            atoms.residue_num[i],
            atoms.x[i],
            atoms.y[i],
            atoms.z[i],
            occ,
            bf,
        );
    }

    // --- Section 2: alpha sphere HETATM records ---
    var hetatm_serial: u32 = 0;
    for (pockets, 0..) |pocket, pi| {
        const pocket_rank: u32 = @intCast(pi + 1);
        for (pocket.sphere_indices) |si| {
            if (si >= spheres.len) continue;
            const sphere = spheres[si];
            hetatm_serial += 1;
            try writeHetatmRecord(
                writer,
                hetatm_serial,
                sphere,
                res_name,
                pocket_rank,
                has_energy,
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

test "empty atoms and pockets produces no output" {
    const allocator = std.testing.allocator;
    var aw = std.Io.Writer.Allocating.init(allocator);
    defer aw.deinit();

    // Build a zero-atom AtomData using empty non-owning slices.
    // @constCast is safe here because writePdb never writes through these slices.
    const ef64 = @constCast(@as([]const f64, &.{}));
    const efs4 = @constCast(@as([]const types.FixedString4, &.{}));
    const efs5 = @constCast(@as([]const types.FixedString5, &.{}));
    const ei32 = @constCast(@as([]const i32, &.{}));
    const eu8 = @constCast(@as([]const u8, &.{}));
    const ebool = @constCast(@as([]const bool, &.{}));

    const atoms = types.AtomData{
        .x = ef64,
        .y = ef64,
        .z = ef64,
        .vdw_radius = ef64,
        .bfactor = ef64,
        .atom_name = efs4,
        .residue_name = efs5,
        .chain_id = efs4,
        .residue_num = ei32,
        .element = eu8,
        .is_polar = ebool,
        .allocator = allocator,
    };

    try writePdb(&aw.writer, atoms, &.{}, &.{}, &.{}, false, false);
    const out = aw.written();
    try std.testing.expectEqual(@as(usize, 0), out.len);
}

test "protein atoms only — ATOM records written, no HETATM" {
    const allocator = std.testing.allocator;
    var aw = std.Io.Writer.Allocating.init(allocator);
    defer aw.deinit();

    // Single atom: CA of MET A 1
    var atom_name = [_]types.FixedString4{types.FixedString4.fromSlice("CA")};
    var res_name_arr = [_]types.FixedString5{types.FixedString5.fromSlice("MET")};
    var chain = [_]types.FixedString4{types.FixedString4.fromSlice("A")};
    var xs = [_]f64{11.321};
    var ys = [_]f64{9.805};
    var zs = [_]f64{-3.340};
    var vdw = [_]f64{1.7};
    var bf = [_]f64{0.0};
    var res_nums = [_]i32{1};
    var elements = [_]u8{'C'};
    var polars = [_]bool{false};

    const atoms = types.AtomData{
        .x = &xs,
        .y = &ys,
        .z = &zs,
        .vdw_radius = &vdw,
        .bfactor = &bf,
        .atom_name = &atom_name,
        .residue_name = &res_name_arr,
        .chain_id = &chain,
        .residue_num = &res_nums,
        .element = &elements,
        .is_polar = &polars,
        .allocator = allocator,
    };

    try writePdb(&aw.writer, atoms, &.{}, &.{}, &.{}, false, false);
    const out = aw.written();

    try std.testing.expect(std.mem.startsWith(u8, out, "ATOM  "));
    try std.testing.expect(std.mem.find(u8, out, "HETATM") == null);
    // Check serial "    1" appears
    try std.testing.expect(std.mem.find(u8, out, "    1") != null);
    // Check coordinates
    try std.testing.expect(std.mem.find(u8, out, "11.321") != null);
}

test "protein atoms + alpha spheres — HETATM records with STP and 01 res names" {
    const allocator = std.testing.allocator;

    // Alpha spheres: one apolar, one polar
    const spheres = [_]types.AlphaSphere{
        .{
            .center = .{ -9.040, 0.823, 3.902 },
            .radius = 2.5,
            .neighbor_atoms = .{ 0, 1, 2, 3 },
            .is_apolar = true,
        },
        .{
            .center = .{ -5.155, 0.472, 2.236 },
            .radius = 2.1,
            .neighbor_atoms = .{ 0, 1, 2, 3 },
            .is_apolar = false,
        },
    };

    // One pocket referencing both spheres
    const sphere_indices = [_]u32{ 0, 1 };
    const pockets = [_]types.Pocket{
        .{
            .sphere_indices = @constCast(&sphere_indices),
            .score = 1.0,
            .drug_score = 0.5,
            .center = .{ 0.0, 0.0, 0.0 },
            .n_alpha_apol = 1,
            .n_alpha_pol = 1,
            .descriptors = null,
        },
    };

    // Empty atoms for this test.
    // @constCast is safe: writePdb never writes through empty slices.
    const ef64_2 = @constCast(@as([]const f64, &.{}));
    const efs4_2 = @constCast(@as([]const types.FixedString4, &.{}));
    const efs5_2 = @constCast(@as([]const types.FixedString5, &.{}));
    const ei32_2 = @constCast(@as([]const i32, &.{}));
    const eu8_2 = @constCast(@as([]const u8, &.{}));
    const ebool_2 = @constCast(@as([]const bool, &.{}));
    const atoms = types.AtomData{
        .x = ef64_2,
        .y = ef64_2,
        .z = ef64_2,
        .vdw_radius = ef64_2,
        .bfactor = ef64_2,
        .atom_name = efs4_2,
        .residue_name = efs5_2,
        .chain_id = efs4_2,
        .residue_num = ei32_2,
        .element = eu8_2,
        .is_polar = ebool_2,
        .allocator = allocator,
    };

    // Test STP mode
    {
        var aw = std.Io.Writer.Allocating.init(allocator);
        defer aw.deinit();
        try writePdb(&aw.writer, atoms, &pockets, &spheres, &.{}, true, false);
        const out = aw.written();
        try std.testing.expect(std.mem.find(u8, out, "HETATM") != null);
        try std.testing.expect(std.mem.find(u8, out, "STP") != null);
        try std.testing.expect(std.mem.find(u8, out, "APOL") != null);
        try std.testing.expect(std.mem.find(u8, out, " POL") != null);
        try std.testing.expect(std.mem.find(u8, out, "-9.040") != null);
        try std.testing.expect(std.mem.find(u8, out, "Ve") != null);
        // Pocket rank 1 appears in resSeq column
        try std.testing.expect(std.mem.find(u8, out, "   1") != null);
    }

    // Test default (01 ) mode
    {
        var aw = std.Io.Writer.Allocating.init(allocator);
        defer aw.deinit();
        try writePdb(&aw.writer, atoms, &pockets, &spheres, &.{}, false, false);
        const out = aw.written();
        try std.testing.expect(std.mem.find(u8, out, "01 ") != null);
        try std.testing.expect(std.mem.find(u8, out, "STP") == null);
    }
}
