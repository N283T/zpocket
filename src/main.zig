//! zpocket CLI entry point.
//!
//! Usage:
//!   zpocket [options] <input.pdb|input.cif|input.json>
//!   zpocket batch [options] <file1.pdb> [file2.pdb ...]
//!   zpocket md [options] -t <trajectory> <topology.pdb>
//!   zpocket md [options] --list <pdb_list.txt>
//!
//! Reads atom data from a PDB, mmCIF, or JSON file, runs the pocket-detection
//! pipeline, and writes detected pockets as JSON to stdout (or a file via -o).
//! The `batch` subcommand processes multiple files as JSON Lines.
//! The `md` subcommand processes MD trajectory frames.

const std = @import("std");
const zpocket = @import("zpocket");
const types = zpocket.types;
const cli = zpocket.cli;

const version = "0.0.1";

const usage_text =
    \\Usage: zpocket [options] <input.pdb|input.cif|input.json>
    \\       zpocket batch [options] <files...>
    \\       zpocket md [options] -t <trajectory> <topology.pdb>
    \\       zpocket md [options] --list <pdb_list.txt>
    \\
    \\  Detect protein pockets from atom coordinate data.
    \\  Input format is auto-detected from file extension (.pdb, .cif, .mmcif, or .json).
    \\
    \\  By default, writes fpocket-compatible output to <pdb_code>_out/ directory.
    \\
    \\Subcommands:
    \\  batch                   Process multiple files (JSON Lines output)
    \\  md                      MD trajectory pocket detection
    \\
    \\Options:
    \\  -o, --output <path>     Output directory path (default: <pdb_code>_out)
    \\  --json                  JSON-only output to stdout (no directory)
    \\  --stp                   Use STP residue name (fpocket compatibility)
    \\  -e, --energy            Enable energy grid calculation (built-in ff14SB charges)
    \\  -y, --topology <path>   AMBER prmtop topology for energy grids (implies --energy)
    \\  -m, --min-radius <f64>  Min alpha sphere radius (default: 3.4)
    \\  -M, --max-radius <f64>  Max alpha sphere radius (default: 6.2)
    \\  -d, --distance <f64>    Clustering distance (default: 2.4)
    \\  -n, --min-spheres <u32> Min spheres per pocket (default: 15)
    \\  --volume exact|mc      Pocket volume: exact union of spheres (default) or Monte Carlo
    \\  --threads <N>           Threads for per-pocket descriptors (default: CPU count)
    \\  --timing                Print per-stage wall time to stderr
    \\  -h, --help              Show this help message
    \\  -v, --version           Show version
    \\
;

pub fn main(init: std.process.Init) !void {
    const gpa = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(init.arena.allocator());

    // Subcommand dispatch: check if first arg (after argv[0]) is a subcommand.
    if (args.len > 1 and cli.eql(args[1], "batch")) {
        try zpocket.batch.runBatch(gpa, io, args[2..]);
        return;
    }
    if (args.len > 1 and cli.eql(args[1], "md")) {
        try zpocket.mdpocket.runMd(gpa, io, args[2..]);
        return;
    }

    // Single-file mode (default).
    var input_path: ?[]const u8 = null;
    var output_path: ?[]const u8 = null;
    var topology_path: ?[]const u8 = null;
    var json_only = false;
    var use_stp = false;
    var enable_energy = false;
    var show_timing = false;
    var n_threads: u32 = 0; // 0 = auto-detect CPU count
    var params = zpocket.types.PipelineParams{};

    var i: usize = 1; // skip argv[0]
    while (i < args.len) : (i += 1) {
        const arg = args[i];

        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            try printUsage(io);
            return;
        } else if (cli.eql(arg, "-v") or cli.eql(arg, "--version")) {
            try printVersion(io);
            return;
        } else if (cli.eql(arg, "--json")) {
            json_only = true;
        } else if (cli.eql(arg, "--timing")) {
            show_timing = true;
        } else if (cli.eql(arg, "--stp")) {
            use_stp = true;
        } else if (cli.eql(arg, "-e") or cli.eql(arg, "--energy")) {
            enable_energy = true;
        } else if (cli.eql(arg, "-y") or cli.eql(arg, "--topology")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -y/--topology");
            topology_path = args[i];
        } else if (cli.eql(arg, "-o") or cli.eql(arg, "--output")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -o/--output");
            output_path = args[i];
        } else if (cli.eql(arg, "-m") or cli.eql(arg, "--min-radius")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -m/--min-radius");
            params.min_alpha_radius = cli.parseF64(args[i], "-m/--min-radius");
        } else if (cli.eql(arg, "-M") or cli.eql(arg, "--max-radius")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -M/--max-radius");
            params.max_alpha_radius = cli.parseF64(args[i], "-M/--max-radius");
        } else if (cli.eql(arg, "-d") or cli.eql(arg, "--distance")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -d/--distance");
            params.clustering_distance = cli.parseF64(args[i], "-d/--distance");
        } else if (cli.eql(arg, "-n") or cli.eql(arg, "--min-spheres")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -n/--min-spheres");
            params.min_spheres_per_pocket = cli.parseU32(args[i], "-n/--min-spheres");
        } else if (cli.eql(arg, "--volume")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --volume");
            if (cli.eql(args[i], "exact")) {
                params.volume_method = .exact;
            } else if (cli.eql(args[i], "mc")) {
                params.volume_method = .monte_carlo;
            } else cli.fatal("--volume must be 'exact' or 'mc'");
        } else if (cli.eql(arg, "--threads")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --threads");
            n_threads = cli.parseU32(args[i], "--threads");
            if (n_threads == 0) cli.fatal("--threads must be >= 1");
        } else if (arg.len > 0 and arg[0] == '-') {
            var msg_buf: [256]u8 = undefined;
            const msg = std.fmt.bufPrint(&msg_buf, "unknown option: {s}", .{arg}) catch "unknown option";
            cli.fatal(msg);
        } else {
            if (input_path != null) {
                var msg_buf: [256]u8 = undefined;
                const msg = std.fmt.bufPrint(&msg_buf, "unexpected argument: {s}", .{arg}) catch "unexpected argument";
                cli.fatal(msg);
            }
            input_path = arg;
        }
    }

    const in_path = input_path orelse {
        cli.fatal("missing input file");
    };

    // -y/--topology implies --energy.
    if (topology_path != null) enable_energy = true;

    params.n_threads = if (n_threads == 0) @intCast(std.Thread.getCpuCount() catch 1) else n_threads;

    // Validate parameters early so the user gets a clear error message.
    params.validate() catch |err| {
        var buf: [256]u8 = undefined;
        const msg = std.fmt.bufPrint(&buf, "invalid parameters: {s} (check min-radius <= max-radius, positive counts)", .{@errorName(err)}) catch "invalid parameters";
        cli.fatal(msg);
    };

    var timing_storage = zpocket.timing.Timing.init(io);
    const timing: ?*zpocket.timing.Timing = if (show_timing) &timing_storage else null;
    var lap = zpocket.timing.Lap.start(timing);

    // Read the input file.
    const file_bytes = std.Io.Dir.cwd().readFileAlloc(io, in_path, gpa, .limited(256 * 1024 * 1024)) catch |err| {
        cli.stderrPrint("error: cannot read '{s}': {s}\n", .{ in_path, @errorName(err) });
        std.process.exit(1);
    };
    defer gpa.free(file_bytes);
    lap.mark(.read);

    // Parse atom data: auto-detect format from file extension.
    const format = cli.detectFormat(in_path);
    var atoms = switch (format) {
        .pdb => zpocket.pdb_reader.parsePdbAtomData(gpa, file_bytes) catch |err| {
            cli.stderrPrint("error: failed to parse PDB '{s}': {s}\n", .{ in_path, @errorName(err) });
            std.process.exit(1);
        },
        .mmcif => zpocket.mmcif_reader.parseMmcifAtomData(gpa, file_bytes) catch |err| {
            cli.stderrPrint("error: failed to parse mmCIF '{s}': {s}\n", .{ in_path, @errorName(err) });
            std.process.exit(1);
        },
        .json => zpocket.json_reader.parseAtomData(gpa, file_bytes) catch |err| {
            cli.stderrPrint("error: failed to parse JSON '{s}': {s}\n", .{ in_path, @errorName(err) });
            std.process.exit(1);
        },
    };
    defer atoms.deinit();
    lap.mark(.parse);

    // Parse HETATM-inclusive atom data for SASA burial check (fpocket pdb_w_lig).
    // For PDB files, HETATM atoms (non-water) are used as surrounding atoms
    // in SASA computation. For other formats, fall back to the same atom set.
    var sasa_atoms_owned: ?types.AtomData = if (format == .pdb) blk: {
        break :blk zpocket.pdb_reader.parsePdbAtomDataEx(gpa, file_bytes, true) catch |err| {
            cli.stderrPrint("error: failed to parse HETATM atoms: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };
    } else null;
    defer if (sasa_atoms_owned) |*sa| sa.deinit();
    const sasa_atoms = if (sasa_atoms_owned) |sa| sa else atoms;
    lap.mark(.parse_sasa_atoms);

    // Run the pocket-detection pipeline.
    var result = zpocket.pipeline.detectPocketsTimed(gpa, atoms, sasa_atoms, params, timing) catch |err| {
        cli.stderrPrint("error: pipeline failed: {s}\n", .{@errorName(err)});
        std.process.exit(1);
    };
    defer result.deinit();

    // Compute energy grids: opt-in via --energy or -y/--topology.
    // -y/--topology: use explicit AMBER prmtop file.
    // --energy alone: use built-in ff14SB charge table.
    var energy_grids_owned: ?[]zpocket.energy.PocketEnergyGrids = null;
    defer if (energy_grids_owned) |grids| {
        for (@constCast(grids)) |*g| g.deinit();
        gpa.free(grids);
    };

    if (enable_energy) {
        // Step 1: Obtain force field parameters.
        var topo: zpocket.topology.TopologyData = if (topology_path) |topo_path| blk: {
            const topo_bytes = std.Io.Dir.cwd().readFileAlloc(io, topo_path, gpa, .limited(256 * 1024 * 1024)) catch |err| {
                cli.stderrPrint("error: cannot read topology '{s}': {s}\n", .{ topo_path, @errorName(err) });
                std.process.exit(1);
            };
            defer gpa.free(topo_bytes);

            const t = zpocket.topology.parseTopology(gpa, topo_bytes) catch |err| {
                cli.stderrPrint("error: failed to parse topology '{s}': {s}\n", .{ topo_path, @errorName(err) });
                std.process.exit(1);
            };

            if (t.atomCount() != atoms.atomCount()) {
                cli.stderrPrint("error: topology has {d} atoms but PDB has {d} atoms\n", .{ t.atomCount(), atoms.atomCount() });
                std.process.exit(1);
            }
            break :blk t;
        } else blk: {
            // Built-in charge assignment from ff14SB tables.
            break :blk zpocket.topology.assignFromBuiltinTable(gpa, atoms) catch |err| {
                cli.stderrPrint("error: built-in charge assignment failed: {s}\n", .{@errorName(err)});
                std.process.exit(1);
            };
        };
        defer topo.deinit();

        // Step 2: Build spatial grid and compute energy grids.
        var atom_grid = zpocket.coord_grid.buildCoordGrid(
            gpa,
            atoms.x,
            atoms.y,
            atoms.z,
            topo.atoms,
            zpocket.coord_grid.default_resolution,
        ) catch |err| {
            cli.stderrPrint("error: failed to build coordinate grid: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };
        defer atom_grid.deinit();

        energy_grids_owned = zpocket.energy.calculatePocketEnergyGrids(
            gpa,
            result.pockets,
            result.spheres,
            atom_grid,
            topo.atoms,
            atoms.x,
            atoms.y,
            atoms.z,
        ) catch |err| {
            cli.stderrPrint("error: energy grid calculation failed: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };

        if (topology_path != null) {
            cli.stderrPrint("Energy grids computed for {d} pockets (topology: explicit prmtop)\n", .{result.pockets.len});
        } else {
            cli.stderrPrint("Energy grids computed for {d} pockets (charges: built-in ff14SB)\n", .{result.pockets.len});
        }
    }

    const has_energy = energy_grids_owned != null;
    lap = zpocket.timing.Lap.start(timing);

    // Write output.
    if (json_only) {
        // JSON-only mode: write to stdout or file (backwards-compatible).
        if (output_path) |path| {
            const file = std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
                cli.stderrPrint("error: cannot create '{s}': {s}\n", .{ path, @errorName(err) });
                std.process.exit(1);
            };
            defer file.close(io);

            var out_buf: [65536]u8 = undefined;
            var file_writer = file.writer(io, &out_buf);
            zpocket.json_writer.writePockets(&file_writer.interface, result.pockets, result.spheres) catch |err| {
                cli.stderrPrint("error: failed to write JSON: {s}\n", .{@errorName(err)});
                std.process.exit(1);
            };
            file_writer.interface.flush() catch |err| {
                cli.stderrPrint("error: failed to flush output: {s}\n", .{@errorName(err)});
                std.process.exit(1);
            };
        } else {
            var out_buf: [65536]u8 = undefined;
            var stdout_writer = std.Io.File.stdout().writerStreaming(io, &out_buf);
            zpocket.json_writer.writePockets(&stdout_writer.interface, result.pockets, result.spheres) catch |err| {
                cli.stderrPrint("error: failed to write JSON: {s}\n", .{@errorName(err)});
                std.process.exit(1);
            };
            stdout_writer.interface.flush() catch |err| {
                cli.stderrPrint("error: failed to flush output: {s}\n", .{@errorName(err)});
                std.process.exit(1);
            };
        }
    } else {
        // Default: fpocket-compatible directory output.
        const pdb_code = zpocket.fpocket_output.extractPdbCode(in_path);

        var out_dir_buf: [1024]u8 = undefined;
        const out_dir = if (output_path) |path|
            path
        else
            zpocket.fpocket_output.buildOutDir(&out_dir_buf, in_path, pdb_code) catch {
                cli.fatal("output path too long");
            };

        zpocket.fpocket_output.writeAll(gpa, io, out_dir, pdb_code, atoms, result.pockets, result.spheres, result.atom_sasa, energy_grids_owned, .{
            .use_stp = use_stp,
            .has_energy = has_energy,
        }) catch |err| {
            cli.stderrPrint("error: output failed: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };

        cli.stderrPrint("Output written to {s}/\n", .{out_dir});
    }
    lap.mark(.output);

    if (timing) |t| {
        var buf: [4096]u8 = undefined;
        var w = std.Io.File.stderr().writerStreaming(io, &buf);
        t.write(&w.interface, 1) catch {};
        w.interface.flush() catch {};
    }
}

/// Print usage text to stdout.
fn printUsage(io: std.Io) !void {
    var buf: [2048]u8 = undefined;
    var w = std.Io.File.stdout().writerStreaming(io, &buf);
    try w.interface.writeAll(usage_text);
    try w.interface.flush();
}

/// Print version to stdout.
fn printVersion(io: std.Io) !void {
    var buf: [64]u8 = undefined;
    var w = std.Io.File.stdout().writerStreaming(io, &buf);
    try w.interface.print("zpocket {s}\n", .{version});
    try w.interface.flush();
}
