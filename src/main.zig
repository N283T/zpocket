//! zpocket CLI entry point (`zpocket [detect] | batch | md`).
//!
//! Modern default output: clean JSON to stdout (or `-o <path>` auto-dispatched
//! by extension: `.json`, `.csv`, `.parquet`, `.cif`/`.mmcif`, `.bcif`).
//! Supports downstream adapters (`--export-vina`, `--export-boltz`, `--export-mvsj`)
//! and MRC2014 / OpenDX volumetric energy grid exports (`--energy-dir`).

const std = @import("std");
const zpocket = @import("zpocket");
const cli = zpocket.cli;
const params_mod = zpocket.model.params;

const version = "0.2.0";

const usage_text =
    \\Usage: zpocket [detect] [options] <input.pdb|.cif|.mmcif|.bcif[.gz|.zst|.lz4]>
    \\       zpocket sasrank [options] <input.pdb|.cif|.mmcif|.bcif[.gz|.zst|.lz4]>
    \\       zpocket dyn [options] <input.pdb|.cif|.mmcif|.bcif[.gz|.zst|.lz4]>
    \\       zpocket inflate [options] <input.pdb|.cif|.mmcif|.bcif[.gz|.zst|.lz4]>
    \\       zpocket batch [options] <files... | --list <f> | --dir <d>>
    \\       zpocket md [options] -t <traj.xtc|.trr|.dcd|.nc> <topology>
    \\       zpocket md [options] --list <frames.txt>
    \\
    \\Subcommands:
    \\  detect                  Single-structure pocket detection (default)
    \\  sasrank                 P2Rank-inspired pure-Zig SAS-point + GBDT (+ physics) engine
    \\  dyn                     NMA-driven dynamic, cryptic & allosteric pocket engine
    \\  inflate                 Single-shot Directed-LRT + Rotamer ProbeInflate cryptic engine
    \\  batch                   Parallel LPT batch detection (JSONL / CSV / Parquet)
    \\  md                      MD trajectory pocket detection (XTC/TRR/DCD/NC)
    \\
    \\Detect Options:
    \\  -o, --output <path>     Output file (.json, .csv, .parquet, .cif, .bcif; default: stdout JSON)
    \\  --json                  Force JSON output (default when -o is omitted)
    \\  --method <name>         Detector engine: alpha_sphere (default), castp, ligsite,
    \\                          pocketpicker, ghecom, kvfinder, autosite, sitemap,
    \\                          qsitefinder, topofield, sasrank, consensus
    \\  --scorer <name>         Scorer: auto (default: calibrated/zscore; geometric for kvfinder,
    \\                          sitemap for sitemap, sasrank for sasrank), calibrated (zscore),
    \\                          fpocket (legacy parity), sitemap, autosite, topofield, sasrank,
    \\                          geometric, druggability, energy
    \\  --tunnels               Compute Voronoi dual-graph exit tunnels (CAVER/MOLE) in castp
    \\  --topofield-ablation <m> TopoField ablation: full (default), flow_only, geom_only,
    \\                          geom_split, uncapped, no_metals
    \\  -e, --energy            Compute per-pocket VdW & electrostatic energy grids (built-in ff14SB)
    \\  -y, --topology <path>   AMBER prmtop topology for energy grids (implies --energy)
    \\  --energy-dir <dir>      Write per-pocket energy maps (.mrc + .dx) to directory
    \\  --export-vina <path>    Write AutoDock Vina/GNINA box config for top pocket (+4 A padding)
    \\  --export-boltz <path>   Write Boltz-2 pocket constraints YAML for top pocket
    \\  --export-mvsj <path>    Write MolViewSpec JSON (.mvsj) for Mol* visualization
    \\  --top <N>               Max pockets in --export-mvsj (default: 5)
    \\  -m, --min-radius <f64>  Min alpha sphere radius (default: 3.4)
    \\  -M, --max-radius <f64>  Max alpha sphere radius (default: 6.2)
    \\  -d, --distance <f64>    Clustering distance (default: 2.4)
    \\  -n, --min-spheres <u32> Min spheres per pocket (default: 15)
    \\  --volume exact|mc       Pocket volume: exact union of spheres (default) or Monte Carlo
    \\  --grid-spacing <f64>    Grid spacing in A for voxel detectors (ligsite/pocketpicker/ghecom/kvfinder)
    \\  --psp-threshold <u32>   LIGSITE PSP threshold 1..7 (default: 6)
    \\  --min-buriedness <u32>  PocketPicker min buriedness 0..30 (default: 20)
    \\  --max-buriedness <u32>  PocketPicker max buriedness 0..30 (default: 26)
    \\  --probe-in <f64>        Small probe radius in A for ghecom/kvfinder (default: 1.4)
    \\  --probe-out <f64>       Large probe radius in A for kvfinder (default: 4.0)
    \\  --removal-distance <f64> Bulk-frontier erosion distance in A for kvfinder (default: 2.4)
    \\  --min-volume <f64>      Min pocket volume in A^3 for voxel detectors
    \\  --threads <N>           Threads for descriptors & energy grids (default: CPU count)
    \\  --timing                Print per-stage wall time to stderr
    \\  -h, --help              Show this help message
    \\  -v, --version           Show version
    \\
;

pub fn main(init: std.process.Init) !void {
    const gpa = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(init.arena.allocator());

    if (args.len > 1 and cli.eql(args[1], "sasrank")) {
        try zpocket.apps.sasrank.runSasRankCli(gpa, io, args[2..]);
        return;
    }
    if (args.len > 1 and cli.eql(args[1], "dyn")) {
        try zpocket.apps.dyn.runDynCli(gpa, io, args[2..]);
        return;
    }
    if (args.len > 1 and cli.eql(args[1], "inflate")) {
        try zpocket.apps.inflate.runInflateCli(gpa, io, args[2..]);
        return;
    }
    if (args.len > 1 and cli.eql(args[1], "batch")) {
        try zpocket.apps.batch.runBatch(gpa, io, args[2..]);
        return;
    }
    if (args.len > 1 and cli.eql(args[1], "md")) {
        try zpocket.apps.md.runMd(gpa, io, args[2..]);
        return;
    }

    const start_idx: usize = if (args.len > 1 and cli.eql(args[1], "detect")) 2 else 1;
    try runDetect(gpa, io, args[start_idx..]);
}

fn runDetect(gpa: std.mem.Allocator, io: std.Io, args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var output_path: ?[]const u8 = null;
    var topology_path: ?[]const u8 = null;
    var energy_dir: ?[]const u8 = null;
    var vina_path: ?[]const u8 = null;
    var boltz_path: ?[]const u8 = null;
    var mvsj_path: ?[]const u8 = null;
    var top_k: usize = 5;
    var force_json = false;
    var show_timing = false;
    var scorer_explicit = false;
    var n_threads: u32 = 0;
    var params = params_mod.PipelineParams{};

    var i: usize = 0;
    while (i < args.len) : (i += 1) {
        const arg = args[i];
        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            try printUsage(io);
            return;
        } else if (cli.eql(arg, "-v") or cli.eql(arg, "--version")) {
            try printVersion(io);
            return;
        } else if (cli.eql(arg, "--json")) {
            force_json = true;
        } else if (cli.eql(arg, "--timing")) {
            show_timing = true;
        } else if (cli.eql(arg, "-e") or cli.eql(arg, "--energy")) {
            params.enable_energy = true;
        } else if (cli.eql(arg, "-y") or cli.eql(arg, "--topology")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -y/--topology");
            topology_path = args[i];
            params.enable_energy = true;
        } else if (cli.eql(arg, "--energy-dir")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --energy-dir");
            energy_dir = args[i];
            params.enable_energy = true;
        } else if (cli.eql(arg, "-o") or cli.eql(arg, "--output")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -o/--output");
            output_path = args[i];
        } else if (cli.eql(arg, "--method")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --method");
            params.detector = cli.parseDetector(args[i]);
            if (!scorer_explicit) params.scorer = cli.defaultScorerForDetector(params.detector);
        } else if (cli.eql(arg, "--scorer")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --scorer");
            if (cli.isAutoScorer(args[i])) {
                scorer_explicit = false;
                params.scorer = cli.defaultScorerForDetector(params.detector);
            } else {
                params.scorer = cli.parseScorer(args[i]);
                scorer_explicit = true;
            }
        } else if (cli.eql(arg, "--export-vina")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --export-vina");
            vina_path = args[i];
        } else if (cli.eql(arg, "--export-boltz")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --export-boltz");
            boltz_path = args[i];
        } else if (cli.eql(arg, "--export-mvsj")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --export-mvsj");
            mvsj_path = args[i];
        } else if (cli.eql(arg, "--top")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --top");
            top_k = cli.parseU32(args[i], "--top");
        } else if (cli.eql(arg, "-m") or cli.eql(arg, "--min-radius")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -m/--min-radius");
            params.alpha_sphere.min_alpha_radius = cli.parseF64(args[i], "-m/--min-radius");
        } else if (cli.eql(arg, "-M") or cli.eql(arg, "--max-radius")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -M/--max-radius");
            params.alpha_sphere.max_alpha_radius = cli.parseF64(args[i], "-M/--max-radius");
        } else if (cli.eql(arg, "-d") or cli.eql(arg, "--distance")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -d/--distance");
            params.alpha_sphere.clustering_distance = cli.parseF64(args[i], "-d/--distance");
        } else if (cli.eql(arg, "-n") or cli.eql(arg, "--min-spheres")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for -n/--min-spheres");
            params.alpha_sphere.min_spheres_per_pocket = cli.parseU32(args[i], "-n/--min-spheres");
        } else if (cli.eql(arg, "--volume")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --volume");
            if (cli.eql(args[i], "exact")) {
                params.alpha_sphere.volume_method = .exact;
            } else if (cli.eql(args[i], "mc")) {
                params.alpha_sphere.volume_method = .monte_carlo;
            } else cli.fatal("--volume must be 'exact' or 'mc'");
        } else if (cli.eql(arg, "--tunnels")) {
            params.castp.compute_tunnels = true;
        } else if (cli.eql(arg, "--topofield-ablation")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --topofield-ablation");
            params.topofield.ablation = params_mod.TopoFieldAblation.fromString(args[i]) orelse
                cli.fatal("unknown --topofield-ablation (expected full, flow_only, geom_only, geom_split, uncapped, no_metals)");
        } else if (cli.eql(arg, "--grid-spacing")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --grid-spacing");
            const h = cli.parseF64(args[i], "--grid-spacing");
            params.ligsite.grid_spacing = h;
            params.pocketpicker.grid_spacing = h;
            params.ghecom.grid_spacing = h;
            params.kvfinder.grid_spacing = h;
            params.energy_probe.grid_spacing = h;
            params.topofield.grid_spacing = h;
        } else if (cli.eql(arg, "--psp-threshold")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --psp-threshold");
            const v = cli.parseU32(args[i], "--psp-threshold");
            if (v > 7) cli.fatal("--psp-threshold must be in 1..7");
            params.ligsite.psp_threshold = @intCast(v);
        } else if (cli.eql(arg, "--min-buriedness")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --min-buriedness");
            const v = cli.parseU32(args[i], "--min-buriedness");
            if (v > 30) cli.fatal("--min-buriedness must be in 0..30");
            params.pocketpicker.min_buriedness = @intCast(v);
        } else if (cli.eql(arg, "--max-buriedness")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --max-buriedness");
            const v = cli.parseU32(args[i], "--max-buriedness");
            if (v > 30) cli.fatal("--max-buriedness must be in 0..30");
            params.pocketpicker.max_buriedness = @intCast(v);
        } else if (cli.eql(arg, "--probe-in")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --probe-in");
            const r = cli.parseF64(args[i], "--probe-in");
            params.castp.probe_radius = r;
            params.ghecom.r_min = r;
            params.kvfinder.probe_in = r;
            params.topofield.probe_radius = r;
        } else if (cli.eql(arg, "--probe-out")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --probe-out");
            params.kvfinder.probe_out = cli.parseF64(args[i], "--probe-out");
        } else if (cli.eql(arg, "--removal-distance")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --removal-distance");
            params.kvfinder.removal_distance = cli.parseF64(args[i], "--removal-distance");
        } else if (cli.eql(arg, "--min-volume")) {
            i += 1;
            if (i >= args.len) cli.fatal("missing argument for --min-volume");
            const mv = cli.parseF64(args[i], "--min-volume");
            params.castp.min_volume = mv;
            params.ligsite.min_volume = mv;
            params.pocketpicker.min_volume = mv;
            params.ghecom.min_volume = mv;
            params.kvfinder.min_volume = mv;
            params.topofield.v_min_pocket = mv;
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
            if (input_path != null) cli.fatal("unexpected positional argument");
            input_path = arg;
        }
    }

    const in_path = input_path orelse cli.fatal("missing input file");
    if (!scorer_explicit) {
        params.scorer = cli.defaultScorerForDetector(params.detector);
    }
    params.n_threads = if (n_threads == 0) @intCast(std.Thread.getCpuCount() catch 1) else n_threads;
    params.validate() catch cli.fatal("invalid parameters");

    var timing_storage = zpocket.timing.Timing.init(io);
    const timing: ?*zpocket.timing.Timing = if (show_timing) &timing_storage else null;
    var lap = zpocket.timing.Lap.start(timing);

    var loaded = zpocket.io.loader.loadFile(gpa, io, in_path, .{}) catch |err| {
        cli.stderrPrint("error: failed to load '{s}': {s}\n", .{ in_path, @errorName(err) });
        std.process.exit(1);
    };
    defer loaded.deinit();
    lap.mark(.parse);

    var result = zpocket.detectPocketsTimed(gpa, loaded.detectionView(), loaded.sasaView(), params, timing) catch |err| {
        cli.stderrPrint("error: pipeline failed: {s}\n", .{@errorName(err)});
        std.process.exit(1);
    };
    defer result.deinit();

    // Optional energy grid computation (with fixed 8.5 A AutoGrid cutoff).
    var energy_grids_owned: ?[]zpocket.chem.energy_grid.PocketEnergyGrids = null;
    defer if (energy_grids_owned) |grids| {
        for (grids) |*g| g.deinit();
        gpa.free(grids);
    };

    if (params.enable_energy and result.pockets.len > 0) {
        var topo = if (topology_path) |tp| blk: {
            const bytes = try std.Io.Dir.cwd().readFileAlloc(io, tp, gpa, .limited(256 * 1024 * 1024));
            defer gpa.free(bytes);
            const t = try zpocket.chem.topology.parseTopology(gpa, bytes);
            if (t.atomCount() != loaded.detectionView().atomCount()) {
                cli.stderrPrint("error: topology has {d} atoms but structure has {d}\n", .{ t.atomCount(), loaded.detectionView().atomCount() });
                std.process.exit(1);
            }
            break :blk t;
        } else try zpocket.chem.topology.assignFromBuiltinTable(gpa, loaded.detectionView());
        defer topo.deinit();

        energy_grids_owned = try zpocket.chem.energy_grid.calculatePocketEnergyGrids(
            gpa,
            result.pockets,
            result.spheres,
            loaded.detectionView(),
            topo.atoms,
            params.n_threads,
        );

        if (energy_dir) |ed| {
            try std.Io.Dir.cwd().createDirPath(io, ed);
            for (energy_grids_owned.?, 0..) |grid, idx| {
                const rank = idx + 1;
                try writeEnergyPair(gpa, io, ed, rank, grid);
            }
        }
    }

    // Write primary output.
    lap = zpocket.timing.Lap.start(timing);
    if (output_path) |op| {
        if (force_json or std.ascii.endsWithIgnoreCase(op, ".json")) {
            const f = try std.Io.Dir.cwd().createFile(io, op, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try zpocket.io.json.writeDetectionResult(&fw.interface, &result);
            try fw.interface.flush();
        } else if (std.ascii.endsWithIgnoreCase(op, ".csv")) {
            const f = try std.Io.Dir.cwd().createFile(io, op, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try zpocket.io.table.writeCsvHeader(&fw.interface);
            for (result.pockets) |p| {
                try zpocket.io.table.writeCsvRow(&fw.interface, zpocket.io.table.rowFromPocket(loaded.entry_id, 0, p, result.scorer.name()));
            }
            try fw.interface.flush();
        } else if (std.ascii.endsWithIgnoreCase(op, ".parquet")) {
            const rows = try gpa.alloc(zpocket.io.table.PocketRow, result.pockets.len);
            defer gpa.free(rows);
            for (result.pockets, rows) |p, *dst| {
                dst.* = zpocket.io.table.rowFromPocket(loaded.entry_id, 0, p, result.scorer.name());
            }
            const f = try std.Io.Dir.cwd().createFile(io, op, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try zpocket.io.table.writeParquet(gpa, &fw.interface, rows);
            try fw.interface.flush();
        } else if (std.ascii.endsWithIgnoreCase(op, ".cif") or std.ascii.endsWithIgnoreCase(op, ".mmcif")) {
            const f = try std.Io.Dir.cwd().createFile(io, op, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try zpocket.io.struct_out.writeMmcif(&fw.interface, loaded.entry_id, &result);
            try fw.interface.flush();
        } else if (std.ascii.endsWithIgnoreCase(op, ".bcif")) {
            const bcif_bytes = try zpocket.io.struct_out.encodeBcif(gpa, loaded.entry_id, &result);
            defer gpa.free(bcif_bytes);
            const f = try std.Io.Dir.cwd().createFile(io, op, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try fw.interface.writeAll(bcif_bytes);
            try fw.interface.flush();
        } else {
            const f = try std.Io.Dir.cwd().createFile(io, op, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try zpocket.io.json.writeDetectionResult(&fw.interface, &result);
            try fw.interface.flush();
        }
    } else {
        var out_buf: [65536]u8 = undefined;
        var stdout_writer = std.Io.File.stdout().writerStreaming(io, &out_buf);
        try zpocket.io.json.writeDetectionResult(&stdout_writer.interface, &result);
        try stdout_writer.interface.flush();
    }

    // Optional downstream adapter exports.
    if (vina_path) |vp| {
        if (result.pockets.len > 0) {
            const f = try std.Io.Dir.cwd().createFile(io, vp, .{});
            defer f.close(io);
            var buf: [4096]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try zpocket.io.adapters.writeVinaBox(&fw.interface, result.pockets[0], 4.0);
            try fw.interface.flush();
        }
    }
    if (boltz_path) |bp| {
        if (result.pockets.len > 0) {
            const f = try std.Io.Dir.cwd().createFile(io, bp, .{});
            defer f.close(io);
            var buf: [16384]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try zpocket.io.adapters.writeBoltzPocketYaml(&fw.interface, result.pockets[0], "L");
            try fw.interface.flush();
        }
    }
    if (mvsj_path) |mp| {
        const f = try std.Io.Dir.cwd().createFile(io, mp, .{});
        defer f.close(io);
        var buf: [65536]u8 = undefined;
        var fw = f.writerStreaming(io, &buf);
        const fmt_str = if (std.ascii.endsWithIgnoreCase(in_path, ".bcif"))
            "bcif"
        else if (std.ascii.endsWithIgnoreCase(in_path, ".cif") or std.ascii.endsWithIgnoreCase(in_path, ".mmcif"))
            "mmcif"
        else
            "pdb";
        try zpocket.io.adapters.writeMolViewSpec(&fw.interface, in_path, fmt_str, result.pockets, top_k);
        try fw.interface.flush();
    }

    lap.mark(.output);

    if (timing) |t| {
        var buf: [4096]u8 = undefined;
        var w = std.Io.File.stderr().writerStreaming(io, &buf);
        t.write(&w.interface, 1) catch {};
        w.interface.flush() catch {};
    }
}

fn writeEnergyPair(
    allocator: std.mem.Allocator,
    io: std.Io,
    dir: []const u8,
    rank: usize,
    grid: zpocket.chem.energy_grid.PocketEnergyGrids,
) !void {
    var path_buf: [1024]u8 = undefined;
    var wbuf: [65536]u8 = undefined;

    const specs = [_]struct { kind: []const u8, g: zpocket.chem.energy_grid.EnergyGrid }{
        .{ .kind = "vdw", .g = grid.vdw },
        .{ .kind = "elec", .g = grid.elec },
    };
    for (specs) |s| {
        const mrc_path = try std.fmt.bufPrint(&path_buf, "{s}/pocket{d}_{s}.mrc", .{ dir, rank, s.kind });
        {
            const f = try std.Io.Dir.cwd().createFile(io, mrc_path, .{});
            defer f.close(io);
            var fw = f.writerStreaming(io, &wbuf);
            try zpocket.io.volume_out.writeMrc(allocator, &fw.interface, s.g);
            try fw.interface.flush();
        }
        const dx_path = try std.fmt.bufPrint(&path_buf, "{s}/pocket{d}_{s}.dx", .{ dir, rank, s.kind });
        {
            const f = try std.Io.Dir.cwd().createFile(io, dx_path, .{});
            defer f.close(io);
            var fw = f.writerStreaming(io, &wbuf);
            try zpocket.io.volume_out.writeDx(allocator, &fw.interface, s.g);
            try fw.interface.flush();
        }
    }
}

fn printUsage(io: std.Io) !void {
    var buf: [4096]u8 = undefined;
    var w = std.Io.File.stdout().writerStreaming(io, &buf);
    try w.interface.writeAll(usage_text);
    try w.interface.flush();
}

fn printVersion(io: std.Io) !void {
    var buf: [64]u8 = undefined;
    var w = std.Io.File.stdout().writerStreaming(io, &buf);
    try w.interface.print("zpocket {s}\n", .{version});
    try w.interface.flush();
}
