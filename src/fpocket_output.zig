//! fpocket-compatible output directory writer.
//!
//! Creates the `<pdb_code>_out/` directory structure and calls all individual
//! writers to produce the full set of fpocket output files:
//!
//!   <pdb_code>_out/
//!   ├── <pdb_code>_out.pdb
//!   ├── <pdb_code>_out.cif
//!   ├── <pdb_code>_info.txt
//!   ├── <pdb_code>_pockets.pqr
//!   ├── <pdb_code>_pockets.json
//!   ├── <pdb_code>.pml
//!   ├── <pdb_code>_PYMOL.sh
//!   ├── <pdb_code>.tcl
//!   ├── <pdb_code>_VMD.sh
//!   └── pockets/
//!       ├── pocket1_atm.pdb
//!       ├── pocket1_vert.pqr
//!       └── ...

const std = @import("std");
const types = @import("types.zig");
const pdb_writer = @import("pdb_writer.zig");
const pqr_writer = @import("pqr_writer.zig");
const info_writer = @import("info_writer.zig");
const cif_writer = @import("cif_writer.zig");
const pocket_writer = @import("pocket_writer.zig");
const visu_writer = @import("visu_writer.zig");
const json_writer = @import("json_writer.zig");
const dx_writer = @import("dx_writer.zig");
const energy = @import("energy.zig");

/// Configuration for fpocket-compatible output.
pub const OutputConfig = struct {
    /// Use "STP" residue name for fpocket compatibility (default: false = "01").
    use_stp: bool = false,
    /// Whether energy grids were computed (enables ACC/DON classification).
    has_energy: bool = false,
};

/// Write the complete fpocket-compatible output directory.
///
/// Creates `<out_dir>/` and `<out_dir>/pockets/`, then writes all files.
/// `out_dir` is the full path to the output directory (e.g., "/path/to/tiny_out").
/// `pdb_code` is the base name (e.g., "tiny").
pub fn writeAll(
    allocator: std.mem.Allocator,
    io: std.Io,
    out_dir: []const u8,
    pdb_code: []const u8,
    atoms: types.AtomData,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
    atom_sasa: []const types.AtomSasa,
    energy_grids: ?[]const energy.PocketEnergyGrids,
    config: OutputConfig,
) !void {
    const cwd = std.Io.Dir.cwd();

    // Create output directory and pockets subdirectory.
    cwd.createDirPath(io, out_dir) catch |err| {
        return logAndFail("cannot create output directory", out_dir, err);
    };

    // Build pockets subdir path.
    var pockets_dir_buf: [1024]u8 = undefined;
    const pockets_dir = std.fmt.bufPrint(&pockets_dir_buf, "{s}/pockets", .{out_dir}) catch
        return error.PathTooLong;
    cwd.createDirPath(io, pockets_dir) catch |err| {
        return logAndFail("cannot create pockets directory", pockets_dir, err);
    };

    // Write each file. Errors in individual files are logged but don't stop other files.
    var failed: u32 = 0;
    writeFile(cwd, io, out_dir, pdb_code, "_out.pdb", atoms, pockets, spheres, atom_sasa, config, writePdbFile) catch {
        failed += 1;
    };
    writeFile(cwd, io, out_dir, pdb_code, "_out.cif", atoms, pockets, spheres, atom_sasa, config, writeCifFile) catch {
        failed += 1;
    };
    writeFile(cwd, io, out_dir, pdb_code, "_info.txt", atoms, pockets, spheres, atom_sasa, config, writeInfoFile) catch {
        failed += 1;
    };
    writeFile(cwd, io, out_dir, pdb_code, "_pockets.pqr", atoms, pockets, spheres, atom_sasa, config, writePqrFile) catch {
        failed += 1;
    };
    writeFile(cwd, io, out_dir, pdb_code, "_pockets.json", atoms, pockets, spheres, atom_sasa, config, writeJsonFile) catch {
        failed += 1;
    };
    writeFile(cwd, io, out_dir, pdb_code, ".pml", atoms, pockets, spheres, atom_sasa, config, writePmlFile) catch {
        failed += 1;
    };
    writeFile(cwd, io, out_dir, pdb_code, "_PYMOL.sh", atoms, pockets, spheres, atom_sasa, config, writePymolShFile) catch {
        failed += 1;
    };
    writeFile(cwd, io, out_dir, pdb_code, ".tcl", atoms, pockets, spheres, atom_sasa, config, writeTclFile) catch {
        failed += 1;
    };
    writeFile(cwd, io, out_dir, pdb_code, "_VMD.sh", atoms, pockets, spheres, atom_sasa, config, writeVmdShFile) catch {
        failed += 1;
    };

    // Write per-pocket files.
    for (pockets, 0..) |pocket, i| {
        const rank: u32 = @intCast(i + 1);
        writePocketFiles(allocator, io, cwd, pockets_dir, rank, pocket, spheres, atoms, atom_sasa, config) catch {
            failed += 1;
        };
    }

    // Write per-pocket energy grid DX files (if energy grids were computed).
    if (energy_grids) |grids| {
        for (grids, 0..) |grid, i| {
            const rank: u32 = @intCast(i + 1);
            writeDxFile(cwd, io, pockets_dir, rank, grid.vdw, "vdw") catch {
                failed += 1;
            };
            writeDxFile(cwd, io, pockets_dir, rank, grid.elec, "elec") catch {
                failed += 1;
            };
        }
    }

    if (failed > 0) {
        std.log.err("{d} output file(s) failed to write", .{failed});
        return error.PartialWriteFailure;
    }
}

// ===== File Path Helpers =====

const OutputError = error{ PathTooLong, PartialWriteFailure, OutputDirCreationFailed };

fn logAndFail(msg: []const u8, path: []const u8, err: anytype) OutputError {
    std.log.err("{s}: {s}: {s}", .{ msg, path, @errorName(err) });
    return error.OutputDirCreationFailed;
}

/// Callback type for writing a single output file.
const WriteFn = *const fn (
    writer: *std.Io.Writer,
    pdb_code: []const u8,
    atoms: types.AtomData,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
    atom_sasa: []const types.AtomSasa,
    config: OutputConfig,
) anyerror!void;

fn writeFile(
    cwd: std.Io.Dir,
    io: std.Io,
    out_dir: []const u8,
    pdb_code: []const u8,
    suffix: []const u8,
    atoms: types.AtomData,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
    atom_sasa: []const types.AtomSasa,
    config: OutputConfig,
    write_fn: WriteFn,
) !void {
    var path_buf: [1024]u8 = undefined;
    const path = std.fmt.bufPrint(&path_buf, "{s}/{s}{s}", .{ out_dir, pdb_code, suffix }) catch
        return error.PathTooLong;

    const file = cwd.createFile(io, path, .{}) catch |err| {
        std.log.err("cannot create '{s}': {s}", .{ path, @errorName(err) });
        return err;
    };
    defer file.close(io);

    var buf: [65536]u8 = undefined;
    var file_writer = file.writer(io, &buf);
    write_fn(&file_writer.interface, pdb_code, atoms, pockets, spheres, atom_sasa, config) catch |err| {
        std.log.err("error writing '{s}': {s}", .{ path, @errorName(err) });
        return err;
    };
    file_writer.interface.flush() catch |err| {
        std.log.err("error flushing '{s}': {s}", .{ path, @errorName(err) });
        return err;
    };
}

fn writePocketFiles(
    allocator: std.mem.Allocator,
    io: std.Io,
    cwd: std.Io.Dir,
    pockets_dir: []const u8,
    rank: u32,
    pocket_data: types.Pocket,
    spheres: []const types.AlphaSphere,
    atoms: types.AtomData,
    atom_sasa: []const types.AtomSasa,
    config: OutputConfig,
) !void {
    // pocket<N>_atm.pdb
    {
        var path_buf: [1024]u8 = undefined;
        const path = std.fmt.bufPrint(&path_buf, "{s}/pocket{d}_atm.pdb", .{ pockets_dir, rank }) catch
            return error.PathTooLong;

        const file = cwd.createFile(io, path, .{}) catch |err| {
            std.log.err("cannot create '{s}': {s}", .{ path, @errorName(err) });
            return err;
        };
        defer file.close(io);

        var buf: [65536]u8 = undefined;
        var fw = file.writer(io, &buf);
        pocket_writer.writePocketAtoms(&fw.interface, allocator, rank, pocket_data, spheres, atoms, atom_sasa) catch |err| {
            std.log.err("error writing '{s}': {s}", .{ path, @errorName(err) });
            return err;
        };
        fw.interface.flush() catch |err| {
            std.log.err("error flushing '{s}': {s}", .{ path, @errorName(err) });
            return err;
        };
    }

    // pocket<N>_vert.pqr
    {
        var path_buf: [1024]u8 = undefined;
        const path = std.fmt.bufPrint(&path_buf, "{s}/pocket{d}_vert.pqr", .{ pockets_dir, rank }) catch
            return error.PathTooLong;

        const file = cwd.createFile(io, path, .{}) catch |err| {
            std.log.err("cannot create '{s}': {s}", .{ path, @errorName(err) });
            return err;
        };
        defer file.close(io);

        var buf: [65536]u8 = undefined;
        var fw = file.writer(io, &buf);
        pqr_writer.writeSinglePocketPqr(&fw.interface, rank, pocket_data, spheres, config.use_stp, config.has_energy) catch |err| {
            std.log.err("error writing '{s}': {s}", .{ path, @errorName(err) });
            return err;
        };
        fw.interface.flush() catch |err| {
            std.log.err("error flushing '{s}': {s}", .{ path, @errorName(err) });
            return err;
        };
    }
}

/// Write a single DX grid file (VdW or electrostatic) for a pocket.
fn writeDxFile(
    cwd: std.Io.Dir,
    io: std.Io,
    pockets_dir: []const u8,
    rank: u32,
    grid: energy.EnergyGrid,
    kind: []const u8,
) !void {
    var path_buf: [1024]u8 = undefined;
    const path = std.fmt.bufPrint(&path_buf, "{s}/pocket{d}_{s}.dx", .{ pockets_dir, rank, kind }) catch
        return error.PathTooLong;

    const file = cwd.createFile(io, path, .{}) catch |err| {
        std.log.err("cannot create '{s}': {s}", .{ path, @errorName(err) });
        return err;
    };
    defer file.close(io);

    var buf: [65536]u8 = undefined;
    var fw = file.writer(io, &buf);
    dx_writer.writeDx(&fw.interface, grid) catch |err| {
        std.log.err("error writing '{s}': {s}", .{ path, @errorName(err) });
        return err;
    };
    fw.interface.flush() catch |err| {
        std.log.err("error flushing '{s}': {s}", .{ path, @errorName(err) });
        return err;
    };
}

// ===== Individual File Writers =====

fn writePdbFile(
    writer: *std.Io.Writer,
    _: []const u8,
    atoms: types.AtomData,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
    atom_sasa: []const types.AtomSasa,
    config: OutputConfig,
) anyerror!void {
    try pdb_writer.writePdb(writer, atoms, pockets, spheres, atom_sasa, config.use_stp, config.has_energy);
}

fn writeCifFile(
    writer: *std.Io.Writer,
    pdb_code: []const u8,
    atoms: types.AtomData,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
    _: []const types.AtomSasa,
    config: OutputConfig,
) anyerror!void {
    try cif_writer.writeMmcif(writer, pdb_code, atoms, pockets, spheres, config.use_stp, config.has_energy);
}

fn writeInfoFile(
    writer: *std.Io.Writer,
    _: []const u8,
    _: types.AtomData,
    pockets: []const types.Pocket,
    _: []const types.AlphaSphere,
    _: []const types.AtomSasa,
    _: OutputConfig,
) anyerror!void {
    try info_writer.writeInfo(writer, pockets);
}

fn writePqrFile(
    writer: *std.Io.Writer,
    _: []const u8,
    _: types.AtomData,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
    _: []const types.AtomSasa,
    config: OutputConfig,
) anyerror!void {
    try pqr_writer.writeAllPocketsPqr(writer, pockets, spheres, config.use_stp, config.has_energy);
}

fn writeJsonFile(
    writer: *std.Io.Writer,
    _: []const u8,
    _: types.AtomData,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
    _: []const types.AtomSasa,
    _: OutputConfig,
) anyerror!void {
    try json_writer.writePockets(writer, pockets, spheres);
}

fn writePmlFile(
    writer: *std.Io.Writer,
    pdb_code: []const u8,
    _: types.AtomData,
    _: []const types.Pocket,
    _: []const types.AlphaSphere,
    _: []const types.AtomSasa,
    config: OutputConfig,
) anyerror!void {
    var name_buf: [256]u8 = undefined;
    const pdb_out_name = std.fmt.bufPrint(&name_buf, "{s}_out.pdb", .{pdb_code}) catch return error.PathTooLong;
    try visu_writer.writePymol(writer, pdb_out_name, config.use_stp);
}

fn writePymolShFile(
    writer: *std.Io.Writer,
    pdb_code: []const u8,
    _: types.AtomData,
    _: []const types.Pocket,
    _: []const types.AlphaSphere,
    _: []const types.AtomSasa,
    _: OutputConfig,
) anyerror!void {
    var name_buf: [256]u8 = undefined;
    const pml_name = std.fmt.bufPrint(&name_buf, "{s}.pml", .{pdb_code}) catch return error.PathTooLong;
    try visu_writer.writePymolSh(writer, pml_name);
}

fn writeTclFile(
    writer: *std.Io.Writer,
    pdb_code: []const u8,
    _: types.AtomData,
    _: []const types.Pocket,
    _: []const types.AlphaSphere,
    _: []const types.AtomSasa,
    config: OutputConfig,
) anyerror!void {
    var name_buf1: [256]u8 = undefined;
    var name_buf2: [256]u8 = undefined;
    const pdb_out_name = std.fmt.bufPrint(&name_buf1, "{s}_out.pdb", .{pdb_code}) catch return error.PathTooLong;
    const pqr_name = std.fmt.bufPrint(&name_buf2, "{s}_pockets.pqr", .{pdb_code}) catch return error.PathTooLong;
    try visu_writer.writeVmd(writer, pdb_out_name, pqr_name, config.use_stp);
}

fn writeVmdShFile(
    writer: *std.Io.Writer,
    pdb_code: []const u8,
    _: types.AtomData,
    _: []const types.Pocket,
    _: []const types.AlphaSphere,
    _: []const types.AtomSasa,
    _: OutputConfig,
) anyerror!void {
    var name_buf1: [256]u8 = undefined;
    var name_buf2: [256]u8 = undefined;
    const pdb_out_name = std.fmt.bufPrint(&name_buf1, "{s}_out.pdb", .{pdb_code}) catch return error.PathTooLong;
    const tcl_name = std.fmt.bufPrint(&name_buf2, "{s}.tcl", .{pdb_code}) catch return error.PathTooLong;
    try visu_writer.writeVmdSh(writer, pdb_out_name, tcl_name);
}

// ===== Utility =====

/// Extract the PDB code (basename without extension) from a file path.
pub fn extractPdbCode(path: []const u8) []const u8 {
    // Find last path separator.
    var start: usize = 0;
    for (path, 0..) |c, i| {
        if (c == '/' or c == '\\') start = i + 1;
    }
    const basename = path[start..];

    // Remove extension.
    var end: usize = basename.len;
    var i: usize = basename.len;
    while (i > 0) {
        i -= 1;
        if (basename[i] == '.') {
            end = i;
            break;
        }
    }
    return basename[0..end];
}

/// Build the default output directory path: `<dir>/<pdb_code>_out`.
/// If the input path has no directory component, returns `<pdb_code>_out`.
pub fn buildOutDir(buf: []u8, input_path: []const u8, pdb_code: []const u8) ![]const u8 {
    // Find directory part of input_path.
    var last_sep: ?usize = null;
    for (input_path, 0..) |c, i| {
        if (c == '/' or c == '\\') last_sep = i;
    }

    if (last_sep) |sep| {
        return std.fmt.bufPrint(buf, "{s}/{s}_out", .{ input_path[0..sep], pdb_code });
    } else {
        return std.fmt.bufPrint(buf, "{s}_out", .{pdb_code});
    }
}

// ===== Tests =====

test "extractPdbCode: simple filename" {
    try std.testing.expectEqualStrings("tiny", extractPdbCode("tiny.pdb"));
}

test "extractPdbCode: with directory" {
    try std.testing.expectEqualStrings("protein", extractPdbCode("/path/to/protein.cif"));
}

test "extractPdbCode: no extension" {
    try std.testing.expectEqualStrings("data", extractPdbCode("data"));
}

test "extractPdbCode: multiple dots" {
    try std.testing.expectEqualStrings("my.protein", extractPdbCode("my.protein.pdb"));
}

test "buildOutDir: with directory" {
    var buf: [256]u8 = undefined;
    const result = try buildOutDir(&buf, "/data/structures/tiny.pdb", "tiny");
    try std.testing.expectEqualStrings("/data/structures/tiny_out", result);
}

test "buildOutDir: no directory" {
    var buf: [256]u8 = undefined;
    const result = try buildOutDir(&buf, "tiny.pdb", "tiny");
    try std.testing.expectEqualStrings("tiny_out", result);
}
