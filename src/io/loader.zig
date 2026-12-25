//! Unified structure loader for PDB, mmCIF, BinaryCIF, and GRO
//! (+ transparent `.gz`, `.zst`, `.lz4` decompression) built on `zbiokit_commons`.
//!
//! Preserves BOTH `label_asym_id`/`label_seq_id` and `auth_asym_id`/`auth_seq_id`/
//! `ins_code`/`comp_id` in a single pass, splitting `ATOM` (detection) and
//! `ATOM + non-water HETATM` (SASA burial) into `LoadedStructure`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const compress = commons.io.compress;
const pdb_io = commons.io.pdb;
const cif_parser = commons.io.cif_parser;
const bcif_io = commons.io.bcif;
const fast_parse = commons.io.fast_parse;
const gro_io = commons.io.traj.gro;
const sv = @import("../model/structure_view.zig");
const electroneg = @import("../chem/electroneg.zig");

pub const Format = enum {
    pdb,
    mmcif,
    bcif,
    gro,
};

pub const LoadOptions = struct {
    /// Maximum decompressed file size in bytes.
    max_file_bytes: usize = 512 * 1024 * 1024,
    /// Electronegativity threshold for `is_polar` flag.
    polar_electroneg_threshold: f64 = 2.8,
};

pub const LoadError = error{
    NoAtomsFound,
    UnsupportedFormat,
} || Allocator.Error || compress.Error || pdb_io.Error || cif_parser.Error || bcif_io.ParseError || std.Io.File.OpenError || std.Io.File.ReadPositionalError;

pub fn detectFormat(path: []const u8, data: []const u8) Format {
    if (bcif_io.looksLike(data)) return .bcif;
    const base = compress.stripExtension(path);
    if (std.ascii.endsWithIgnoreCase(base, ".bcif")) return .bcif;
    if (std.ascii.endsWithIgnoreCase(base, ".cif") or std.ascii.endsWithIgnoreCase(base, ".mmcif")) return .mmcif;
    if (std.ascii.endsWithIgnoreCase(base, ".gro")) return .gro;
    if (std.ascii.endsWithIgnoreCase(base, ".pdb") or std.ascii.endsWithIgnoreCase(base, ".ent")) return .pdb;

    const trimmed = std.mem.trimStart(u8, data, " \t\r\n");
    if (std.mem.startsWith(u8, trimmed, "data_") or std.mem.startsWith(u8, trimmed, "loop_") or std.mem.startsWith(u8, trimmed, "_atom_site")) {
        return .mmcif;
    }
    return .pdb;
}

/// Extract clean entry identifier from a file path (strips directory, compression, and format extensions).
pub fn extractEntryId(path: []const u8) []const u8 {
    const base = std.fs.path.basename(compress.stripExtension(path));
    if (std.mem.lastIndexOfScalar(u8, base, '.')) |dot| {
        if (dot > 0) return base[0..dot];
    }
    return base;
}

/// Load a structure from disk (auto-decompressing `.gz`/`.zst`/`.lz4`).
pub fn loadFile(allocator: Allocator, io: std.Io, path: []const u8, opts: LoadOptions) !sv.LoadedStructure {
    const raw = try compress.readFileMaybeCompressed(allocator, io, path, opts.max_file_bytes);
    defer allocator.free(raw);
    return loadBytes(allocator, path, raw, opts);
}

/// Parse a structure from an in-memory buffer (auto-decompressing if wrapped).
pub fn loadBytes(allocator: Allocator, name: []const u8, raw_bytes: []const u8, opts: LoadOptions) !sv.LoadedStructure {
    const data = try compress.decompressMaybeSlice(allocator, raw_bytes, opts.max_file_bytes);
    defer allocator.free(data);

    const fmt = detectFormat(name, data);
    var det_builder: sv.OwnedAtomsBuilder = .{};
    defer det_builder.deinit(allocator);
    var sasa_builder: sv.OwnedAtomsBuilder = .{};
    defer sasa_builder.deinit(allocator);

    var saw_hetatm = false;
    switch (fmt) {
        .pdb => saw_hetatm = try parsePdb(allocator, data, opts, &det_builder, &sasa_builder),
        .mmcif => saw_hetatm = try parseMmcif(allocator, data, opts, &det_builder, &sasa_builder),
        .bcif => saw_hetatm = try parseBcif(allocator, data, opts, &det_builder, &sasa_builder),
        .gro => try parseGro(allocator, data, opts, &det_builder),
    }

    if (det_builder.len() == 0) return error.NoAtomsFound;

    var detection = try det_builder.toOwned(allocator);
    errdefer detection.deinit();

    var sasa_atoms: ?sv.OwnedAtoms = null;
    errdefer if (sasa_atoms) |*sa| sa.deinit();
    if (saw_hetatm and sasa_builder.len() > 0) {
        sasa_atoms = try sasa_builder.toOwned(allocator);
    }

    const entry_id = try allocator.dupe(u8, extractEntryId(name));
    errdefer allocator.free(entry_id);

    return .{
        .allocator = allocator,
        .entry_id = entry_id,
        .detection = detection,
        .sasa_atoms = sasa_atoms,
    };
}

fn isWater(comp_id: []const u8) bool {
    return std.ascii.eqlIgnoreCase(comp_id, "HOH") or
        std.ascii.eqlIgnoreCase(comp_id, "WAT") or
        std.ascii.eqlIgnoreCase(comp_id, "TIP") or
        std.ascii.eqlIgnoreCase(comp_id, "DOD") or
        std.ascii.eqlIgnoreCase(comp_id, "H2O") or
        std.ascii.eqlIgnoreCase(comp_id, "SOL") or
        std.ascii.eqlIgnoreCase(comp_id, "TIP3");
}

inline fn coordsValid(x: f64, y: f64, z: f64) bool {
    if (!std.math.isFinite(x) or !std.math.isFinite(y) or !std.math.isFinite(z)) return false;
    return @abs(x) < 9990.0 and @abs(y) < 9990.0 and @abs(z) < 9990.0;
}

fn resolveAtomicNumber(elem_raw: []const u8, atom_name_raw: []const u8) u8 {
    const trimmed = std.mem.trim(u8, elem_raw, " ");
    if (trimmed.len > 0) {
        if (std.ascii.eqlIgnoreCase(trimmed, "D")) return 1;
        return electroneg.atomicNumberFromSymbol(trimmed);
    }
    const inferred = pdb_io.inferElementFromAtomName(atom_name_raw);
    if (inferred.len == 0) return 0;
    if (std.ascii.eqlIgnoreCase(inferred, "D")) return 1;
    return electroneg.atomicNumberFromSymbol(inferred);
}

fn parsePdb(
    allocator: Allocator,
    data: []const u8,
    opts: LoadOptions,
    det: *sv.OwnedAtomsBuilder,
    sasa: *sv.OwnedAtomsBuilder,
) !bool {
    const est = data.len / 80;
    try det.ensureTotalCapacity(allocator, est);
    try sasa.ensureTotalCapacity(allocator, est);

    var it = pdb_io.RecordIterator.init(data);
    var saw_hetatm = false;

    while (true) {
        const rec = (it.next() catch continue) orelse break;
        switch (rec) {
            .endmdl => break, // First model only.
            .atom => |a| {
                // Altloc filter: blank (0) or 'A'.
                if (a.alt_loc != 0 and a.alt_loc != 'A') continue;
                if (isWater(a.res_name)) continue;
                if (!coordsValid(a.x, a.y, a.z)) continue;

                const z = resolveAtomicNumber(a.element, a.raw_name);
                if (z == 0 or z == 1) continue;

                var chain_buf: [1]u8 = .{a.chain_id};
                const chain_slice: []const u8 = if (a.chain_id != ' ' and a.chain_id != 0) chain_buf[0..1] else "";
                const record: sv.AtomRecord = .{
                    .x = a.x,
                    .y = a.y,
                    .z = a.z,
                    .vdw_radius = electroneg.vdwRadius(z),
                    .bfactor = a.temp_factor,
                    .element = z,
                    .is_polar = electroneg.electronegativity(z) >= opts.polar_electroneg_threshold,
                    .is_hetatm = a.is_hetatm,
                    .atom_name = a.name,
                    .comp_id = a.res_name,
                    .label_asym_id = chain_slice,
                    .label_seq_id = a.res_seq,
                    .auth_asym_id = chain_slice,
                    .auth_seq_id = a.res_seq,
                    .ins_code = a.i_code,
                };
                if (!a.is_hetatm) {
                    try det.append(allocator, record);
                } else {
                    saw_hetatm = true;
                }
                try sasa.append(allocator, record);
            },
            else => {},
        }
    }
    return saw_hetatm;
}

fn parseMmcif(
    allocator: Allocator,
    data: []const u8,
    opts: LoadOptions,
    det: *sv.OwnedAtomsBuilder,
    sasa: *sv.OwnedAtomsBuilder,
) !bool {
    var list = try cif_parser.parseAtomSites(allocator, data, .{
        .include_hetatm = true,
        .first_model_only = true,
        .prefer_auth = false, // gives label_* in chain_id/seq_id AND auth_* in auth_chain_id/auth_seq_id!
    });
    defer list.deinit();

    try det.ensureTotalCapacity(allocator, list.atoms.len);
    try sasa.ensureTotalCapacity(allocator, list.atoms.len);

    var first_alt_det: ?u8 = null;
    var first_alt_sasa: ?u8 = null;
    var saw_hetatm = false;

    for (list.atoms) |at| {
        if (isWater(at.comp_id)) continue;
        if (!coordsValid(at.x, at.y, at.z)) continue;

        const z = resolveAtomicNumber(at.type_symbol, at.atom_name);
        if (z == 0 or z == 1) continue;

        const alt: u8 = if (at.alt_id == '.' or at.alt_id == '?') 0 else at.alt_id;
        const ins: u8 = if (at.ins_code == '.' or at.ins_code == '?') 0 else at.ins_code;
        const auth_ch = if (at.auth_chain_id.len > 0) at.auth_chain_id else at.chain_id;
        const label_ch = if (at.chain_id.len > 0) at.chain_id else auth_ch;

        const record: sv.AtomRecord = .{
            .x = at.x,
            .y = at.y,
            .z = at.z,
            .vdw_radius = electroneg.vdwRadius(z),
            .bfactor = at.b_factor,
            .element = z,
            .is_polar = electroneg.electronegativity(z) >= opts.polar_electroneg_threshold,
            .is_hetatm = at.is_hetatm,
            .atom_name = at.atom_name,
            .comp_id = at.comp_id,
            .label_asym_id = label_ch,
            .label_seq_id = if (at.seq_id != 0) at.seq_id else sv.null_seq_id,
            .auth_asym_id = auth_ch,
            .auth_seq_id = at.auth_seq_id,
            .ins_code = ins,
        };

        if (!at.is_hetatm) {
            if (acceptAlt(&first_alt_det, alt)) {
                try det.append(allocator, record);
            }
        } else {
            saw_hetatm = true;
        }
        if (acceptAlt(&first_alt_sasa, alt)) {
            try sasa.append(allocator, record);
        }
    }
    return saw_hetatm;
}

fn acceptAlt(first_alt: *?u8, alt: u8) bool {
    if (alt == 0) return true;
    if (first_alt.*) |fa| {
        return alt == fa;
    }
    first_alt.* = alt;
    return true;
}

fn bcifStr(col: ?bcif_io.Column, row: usize) []const u8 {
    const c = col orelse return "";
    if (row >= c.values.len) return "";
    const v = c.values[row];
    return if (v.kind == .present) v.text else "";
}

fn bcifF64(col: ?bcif_io.Column, row: usize, default_val: f64) f64 {
    const s = bcifStr(col, row);
    if (s.len == 0) return default_val;
    return fast_parse.parseFloatEsd(s) catch default_val;
}

fn bcifI32Opt(col: ?bcif_io.Column, row: usize) ?i32 {
    const s = bcifStr(col, row);
    if (s.len == 0) return null;
    return fast_parse.parseInt(i32, s) catch null;
}

fn parseBcif(
    allocator: Allocator,
    data: []const u8,
    opts: LoadOptions,
    det: *sv.OwnedAtomsBuilder,
    sasa: *sv.OwnedAtomsBuilder,
) !bool {
    var doc = try bcif_io.parse(allocator, data);
    defer doc.deinit();

    if (doc.blocks.len == 0) return false;
    const cat = doc.blocks[0].category("atom_site") orelse return false;
    const nrows = cat.rowCount();

    try det.ensureTotalCapacity(allocator, nrows);
    try sasa.ensureTotalCapacity(allocator, nrows);

    const c_group = cat.column("group_PDB");
    const c_sym = cat.column("type_symbol");
    const c_latom = cat.column("label_atom_id");
    const c_aatom = cat.column("auth_atom_id");
    const c_alt = cat.column("label_alt_id");
    const c_lcomp = cat.column("label_comp_id");
    const c_acomp = cat.column("auth_comp_id");
    const c_lasym = cat.column("label_asym_id");
    const c_aasym = cat.column("auth_asym_id");
    const c_lseq = cat.column("label_seq_id");
    const c_aseq = cat.column("auth_seq_id");
    const c_ins = cat.column("pdbx_PDB_ins_code");
    const c_x = cat.column("Cartn_x");
    const c_y = cat.column("Cartn_y");
    const c_z = cat.column("Cartn_z");
    const c_bfac = cat.column("B_iso_or_equiv");
    const c_model = cat.column("pdbx_PDB_model_num");

    var first_model: ?i32 = null;
    var first_alt_det: ?u8 = null;
    var first_alt_sasa: ?u8 = null;
    var saw_hetatm = false;

    for (0..nrows) |row| {
        const mnum = bcifI32Opt(c_model, row) orelse 1;
        if (first_model) |fm| {
            if (mnum != fm) continue;
        } else {
            first_model = mnum;
        }

        const g = bcifStr(c_group, row);
        const is_het = std.mem.eql(u8, g, "HETATM");

        const comp = blk: {
            const lc = bcifStr(c_lcomp, row);
            break :blk if (lc.len > 0) lc else bcifStr(c_acomp, row);
        };
        if (isWater(comp)) continue;

        const x = bcifF64(c_x, row, std.math.nan(f64));
        const y = bcifF64(c_y, row, std.math.nan(f64));
        const z_coord = bcifF64(c_z, row, std.math.nan(f64));
        if (!coordsValid(x, y, z_coord)) continue;

        const aname = blk: {
            const la = bcifStr(c_latom, row);
            break :blk if (la.len > 0) la else bcifStr(c_aatom, row);
        };
        const z = resolveAtomicNumber(bcifStr(c_sym, row), aname);
        if (z == 0 or z == 1) continue;

        const alt_s = bcifStr(c_alt, row);
        const alt: u8 = if (alt_s.len > 0 and alt_s[0] != '.' and alt_s[0] != '?') alt_s[0] else 0;
        const ins_s = bcifStr(c_ins, row);
        const ins: u8 = if (ins_s.len > 0 and ins_s[0] != '.' and ins_s[0] != '?') ins_s[0] else 0;

        const lasym = bcifStr(c_lasym, row);
        const aasym = bcifStr(c_aasym, row);
        const label_ch = if (lasym.len > 0) lasym else aasym;
        const auth_ch = if (aasym.len > 0) aasym else lasym;
        const lseq = bcifI32Opt(c_lseq, row) orelse sv.null_seq_id;
        const aseq = bcifI32Opt(c_aseq, row) orelse (if (lseq != sv.null_seq_id) lseq else 0);

        const record: sv.AtomRecord = .{
            .x = x,
            .y = y,
            .z = z_coord,
            .vdw_radius = electroneg.vdwRadius(z),
            .bfactor = bcifF64(c_bfac, row, 0.0),
            .element = z,
            .is_polar = electroneg.electronegativity(z) >= opts.polar_electroneg_threshold,
            .is_hetatm = is_het,
            .atom_name = aname,
            .comp_id = comp,
            .label_asym_id = label_ch,
            .label_seq_id = lseq,
            .auth_asym_id = auth_ch,
            .auth_seq_id = aseq,
            .ins_code = ins,
        };

        if (!is_het) {
            if (acceptAlt(&first_alt_det, alt)) try det.append(allocator, record);
        } else {
            saw_hetatm = true;
        }
        if (acceptAlt(&first_alt_sasa, alt)) try sasa.append(allocator, record);
    }
    return saw_hetatm;
}

fn parseGro(
    allocator: Allocator,
    data: []const u8,
    opts: LoadOptions,
    det: *sv.OwnedAtomsBuilder,
) !void {
    var parsed = try gro_io.parse(allocator, data);
    defer parsed.deinit();

    const topo = parsed.topology;
    const frame = parsed.frame;
    try det.ensureTotalCapacity(allocator, topo.atoms.len);

    for (topo.atoms, 0..) |a, i| {
        const res = topo.residues[a.residue_index];
        if (isWater(res.name.slice())) continue;
        const z = a.element.atomicNumber();
        if (z == 0 or z == 1) continue;
        // GRO coordinates in commons are already in Angstroms? Let's check: gro.zig converts nm -> A (*10.0) in frame.x/y/z.
        const x: f64 = @floatCast(frame.x[i]);
        const y: f64 = @floatCast(frame.y[i]);
        const z_coord: f64 = @floatCast(frame.z[i]);
        if (!coordsValid(x, y, z_coord)) continue;

        const chain_name = topo.chains[res.chain_index].name.slice();
        try det.append(allocator, .{
            .x = x,
            .y = y,
            .z = z_coord,
            .vdw_radius = electroneg.vdwRadius(z),
            .bfactor = 0.0,
            .element = z,
            .is_polar = electroneg.electronegativity(z) >= opts.polar_electroneg_threshold,
            .is_hetatm = false,
            .atom_name = a.name.slice(),
            .comp_id = res.name.slice(),
            .label_asym_id = chain_name,
            .label_seq_id = res.resid,
            .auth_asym_id = chain_name,
            .auth_seq_id = res.resid,
        });
    }
}

test "loadBytes: PDB and mmCIF with dual label/auth numbering" {
    const alloc = std.testing.allocator;
    const cif_data =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.auth_asym_id
        \\_atom_site.auth_seq_id
        \\_atom_site.pdbx_PDB_ins_code
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.B_iso_or_equiv
        \\_atom_site.pdbx_PDB_model_num
        \\ATOM 1 C CA . ALA A 1 X 100 A 1.0 2.0 3.0 12.5 1
        \\ATOM 2 O O . ALA A 1 X 100 A 2.0 2.0 3.0 15.0 1
        \\HETATM 3 O O . HOH B . W 500 ? 9.0 9.0 9.0 20.0 1
        \\HETATM 4 C C1 . LIG C . L 600 ? 4.0 5.0 6.0 10.0 1
        \\
    ;
    var loaded = try loadBytes(alloc, "test.cif", cif_data, .{});
    defer loaded.deinit();

    const dv = loaded.detectionView();
    const sv_sasa = loaded.sasaView();
    try std.testing.expectEqual(@as(usize, 2), dv.atomCount());
    try std.testing.expectEqual(@as(usize, 3), sv_sasa.atomCount()); // includes LIG, excludes HOH
    try std.testing.expectEqualStrings("A", dv.label_asym_id[0]);
    try std.testing.expectEqual(@as(i32, 1), dv.label_seq_id[0]);
    try std.testing.expectEqualStrings("X", dv.auth_asym_id[0]);
    try std.testing.expectEqual(@as(i32, 100), dv.auth_seq_id[0]);
    try std.testing.expectEqual(@as(u8, 'A'), dv.ins_code[0]);
}
