//! CLI driver and exporters for `zpocket dyn` (`DynPocket`).
//!
//! Subcommand:
//!   `zpocket dyn [options] <input.pdb|.cif|.mmcif|.bcif[.gz|.zst|.lz4]>`
//!
//! Exports:
//!   - JSON (default stdout or `-o <path>`)
//!   - JSONL (`--jsonl`: one line per dynamic pocket track)
//!   - Snappy Apache Parquet (`--parquet <path>`)
//!   - 3D openness frequency & cryptic opening gain maps (`--mrc-freq`, `--mrc-cryptic`, `.mrc` or `.dx`)
//!   - Exact NMA-opened all-atom receptor mmCIF (`--export-opened-cif <path>`)
//!   - AutoDock Vina/GNINA search box (`--export-vina <path>`)
//!   - Boltz-2 pocket constraint YAML (`--export-boltz <path>`)

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const JsonWriter = commons.io.jsonl.JsonWriter;
const CifWriter = commons.io.cif_parser.Writer;
const pq_writer = commons.io.parquet.writer;
const cli = @import("../cli.zig");
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const electroneg = @import("../chem/electroneg.zig");
const loader = @import("../io/loader.zig");
const volume_out = @import("../io/volume_out.zig");
const adapters = @import("../io/adapters.zig");
const dyn = @import("../dyn/root.zig");

const dyn_usage_text =
    \\Usage: zpocket dyn [options] <input.pdb|.cif|.mmcif|.bcif[.gz|.zst|.lz4]>
    \\
    \\  Physics-based NMA-Driven Dynamic, Cryptic & Allosteric Pocket Engine.
    \\
    \\Options:
    \\  --enm <kind>              Elastic network model: auto (default: pfanm <= 600 res,
    \\                            rtb > 600 res), pfanm, anm, rtb
    \\  --rtb-threshold <N>       Residue count threshold for --enm auto -> rtb (default: 600)
    \\  --modes <K>               Lowest non-trivial NMA modes to sample (default: 8)
    \\  --rmsd <A>                Target C-alpha excursion RMSD in A (default: 2.0)
    \\  --samples <N>             Total ensemble frames incl. apo frame 0 (default: 1 + 2*K)
    \\  --rank <mode>             Track ranking: hybrid (default: apo + cryptic), max,
    \\                            cryptic, allosteric (0.8*max + 0.2*norm_prs_eff)
    \\  --allosteric-min-dist <A> Min centroid distance for distal PRS couplings (default: 8.0)
    \\  --method <name>           Pocket detector: alpha_sphere (default), topofield, castp,
    \\                            ghecom, kvfinder, ligsite, pocketpicker, sitemap, autosite
    \\  --scorer <name>           Scorer: auto (default: calibrated/zscore), calibrated, fpocket,
    \\                            sitemap, autosite, topofield, geometric, druggability
    \\  --device <dev>            NMA compute device: auto (default), metal, cuda, cpu
    \\  --threads <N>             Worker threads for ensemble pocket tracking (default: auto)
    \\  --grid-spacing <A>        Voxel spacing for --mrc-freq/--mrc-cryptic (default: 1.0)
    \\  --track <id>              1-based track ID for --export-* (default: 1, top cryptic)
    \\  -o, --output <path>       Write primary JSON/JSONL output to file (default: stdout)
    \\  --json                    Emit full JSON report (default)
    \\  --jsonl                   Emit newline-delimited JSON (one record per dynamic track)
    \\  --parquet <path>          Write Snappy Parquet table of dynamic pocket tracks
    \\  --mrc-freq <path>         Write 3D openness frequency map (.mrc or .dx)
    \\  --mrc-cryptic <path>      Write 3D cryptic opening gain map (.mrc or .dx)
    \\  --export-opened-cif <p>   Export exact NMA-opened all-atom mmCIF for top/selected track
    \\  --export-vina <path>      Write AutoDock Vina/GNINA box config for opened pocket (+4 A)
    \\  --export-boltz <path>     Write Boltz-2 pocket constraint YAML for opened pocket
    \\  --timing                  Print per-stage wall times to stderr
    \\  -h, --help                Show this help message
    \\
;

pub fn runDynCli(allocator: Allocator, io: std.Io, raw_args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var output_path: ?[]const u8 = null;
    var parquet_path: ?[]const u8 = null;
    var mrc_freq_path: ?[]const u8 = null;
    var mrc_cryptic_path: ?[]const u8 = null;
    var opened_cif_path: ?[]const u8 = null;
    var vina_path: ?[]const u8 = null;
    var boltz_path: ?[]const u8 = null;
    var emit_jsonl = false;
    var show_timing = false;
    var scorer_explicit = false;
    var samples_explicit = false;
    var selected_track_id: u32 = 1;
    var n_threads: u32 = 0;

    var dp: dyn.DynParams = .{};

    var i: usize = 0;
    while (i < raw_args.len) : (i += 1) {
        const arg = raw_args[i];
        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            var buf: [4096]u8 = undefined;
            var w = std.Io.File.stdout().writerStreaming(io, &buf);
            try w.interface.writeAll(dyn_usage_text);
            try w.interface.flush();
            return;
        } else if (cli.eql(arg, "--enm")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --enm");
            dp.ensemble.enm_kind = dyn.EnmKind.fromString(raw_args[i]) orelse
                cli.fatal("unknown --enm (expected auto, pfanm, anm, or rtb)");
        } else if (cli.eql(arg, "--rtb-threshold")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --rtb-threshold");
            dp.ensemble.rtb_threshold = cli.parseU32(raw_args[i], "--rtb-threshold");
            if (dp.ensemble.rtb_threshold == 0) cli.fatal("--rtb-threshold must be >= 1");
        } else if (cli.eql(arg, "--rank")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --rank");
            dp.score.rank_mode = dyn.TrackRankMode.fromString(raw_args[i]) orelse
                cli.fatal("unknown --rank (expected hybrid, max, cryptic, or allosteric)");
        } else if (cli.eql(arg, "--allosteric-min-dist")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --allosteric-min-dist");
            dp.score.allosteric_min_dist = cli.parseF64(raw_args[i], "--allosteric-min-dist");
        } else if (cli.eql(arg, "--modes")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --modes");
            dp.ensemble.n_modes = cli.parseU32(raw_args[i], "--modes");
            if (dp.ensemble.n_modes == 0) cli.fatal("--modes must be >= 1");
        } else if (cli.eql(arg, "--rmsd")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --rmsd");
            dp.ensemble.rmsd = cli.parseF64(raw_args[i], "--rmsd");
        } else if (cli.eql(arg, "--samples")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --samples");
            dp.ensemble.n_samples = cli.parseU32(raw_args[i], "--samples");
            if (dp.ensemble.n_samples == 0) cli.fatal("--samples must be >= 1");
            samples_explicit = true;
        } else if (cli.eql(arg, "--method")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --method");
            dp.pipeline.detector = cli.parseDetector(raw_args[i]);
            if (!scorer_explicit) dp.pipeline.scorer = cli.defaultScorerForDetector(dp.pipeline.detector);
        } else if (cli.eql(arg, "--scorer")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --scorer");
            if (cli.isAutoScorer(raw_args[i])) {
                scorer_explicit = false;
                dp.pipeline.scorer = cli.defaultScorerForDetector(dp.pipeline.detector);
            } else {
                dp.pipeline.scorer = cli.parseScorer(raw_args[i]);
                scorer_explicit = true;
            }
        } else if (cli.eql(arg, "--device")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --device");
            dp.ensemble.device = dyn.DeviceKind.parse(raw_args[i]) orelse
                cli.fatal("unknown --device (expected auto, metal, cuda, cpu)");
        } else if (cli.eql(arg, "--threads")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --threads");
            n_threads = cli.parseU32(raw_args[i], "--threads");
            if (n_threads == 0) cli.fatal("--threads must be >= 1");
        } else if (cli.eql(arg, "--grid-spacing")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --grid-spacing");
            dp.track.volume_grid_spacing = cli.parseF64(raw_args[i], "--grid-spacing");
        } else if (cli.eql(arg, "--track")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --track");
            selected_track_id = cli.parseU32(raw_args[i], "--track");
            if (selected_track_id == 0) cli.fatal("--track must be >= 1");
        } else if (cli.eql(arg, "-o") or cli.eql(arg, "--output")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -o/--output");
            output_path = raw_args[i];
        } else if (cli.eql(arg, "--json")) {
            emit_jsonl = false;
        } else if (cli.eql(arg, "--jsonl")) {
            emit_jsonl = true;
        } else if (cli.eql(arg, "--parquet")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --parquet");
            parquet_path = raw_args[i];
        } else if (cli.eql(arg, "--mrc-freq")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --mrc-freq");
            mrc_freq_path = raw_args[i];
        } else if (cli.eql(arg, "--mrc-cryptic")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --mrc-cryptic");
            mrc_cryptic_path = raw_args[i];
        } else if (cli.eql(arg, "--export-opened-cif")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --export-opened-cif");
            opened_cif_path = raw_args[i];
        } else if (cli.eql(arg, "--export-vina")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --export-vina");
            vina_path = raw_args[i];
        } else if (cli.eql(arg, "--export-boltz")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --export-boltz");
            boltz_path = raw_args[i];
        } else if (cli.eql(arg, "--timing")) {
            show_timing = true;
        } else if (arg.len > 0 and arg[0] == '-') {
            var msg_buf: [256]u8 = undefined;
            const msg = std.fmt.bufPrint(&msg_buf, "unknown option in dyn subcommand: {s}", .{arg}) catch "unknown option";
            cli.fatal(msg);
        } else {
            if (input_path != null) cli.fatal("unexpected positional argument in dyn subcommand");
            input_path = arg;
        }
    }

    const in_path = input_path orelse cli.fatal("missing input file for dyn subcommand");
    if (!scorer_explicit) {
        dp.pipeline.scorer = cli.defaultScorerForDetector(dp.pipeline.detector);
    }
    if (!samples_explicit) {
        dp.ensemble.n_samples = 1 + 2 * dp.ensemble.n_modes;
    }
    dp.track.n_threads = if (n_threads == 0) @intCast(std.Thread.getCpuCount() catch 1) else n_threads;
    dp.track.compute_volume_maps = (mrc_freq_path != null or mrc_cryptic_path != null);
    dp.validate() catch cli.fatal("invalid dyn parameters");

    const t_total = cli.Timer.start(io);
    var t_stage = cli.Timer.start(io);

    var loaded = loader.loadFile(allocator, io, in_path, .{}) catch |err| {
        cli.stderrPrint("error: failed to load '{s}': {s}\n", .{ in_path, @errorName(err) });
        std.process.exit(1);
    };
    defer loaded.deinit();
    const ms_load = t_stage.elapsedMs();

    var ms_nma: f64 = 0.0;
    var ms_track: f64 = 0.0;
    var ms_score: f64 = 0.0;

    var result = blk: {
        t_stage = cli.Timer.start(io);
        var ens = dyn.ensemble.generateEnsemble(allocator, loaded.detectionView(), dp.ensemble) catch |err| {
            cli.stderrPrint("error: NMA ensemble generation failed: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };
        errdefer ens.deinit();
        ms_nma = t_stage.elapsedMs();

        t_stage = cli.Timer.start(io);
        var trk = dyn.tracker.trackEnsemble(allocator, loaded.detectionView(), &ens, dp.pipeline, dp.track) catch |err| {
            cli.stderrPrint("error: ensemble pocket tracking failed: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };
        errdefer trk.deinit();
        ms_track = t_stage.elapsedMs();

        t_stage = cli.Timer.start(io);
        var sc = dyn.cryptic.scoreDynamicTracks(allocator, &ens, &trk, dp.score, dp.track.n_threads) catch |err| {
            cli.stderrPrint("error: cryptic/PRS scoring failed: {s}\n", .{@errorName(err)});
            std.process.exit(1);
        };
        errdefer sc.deinit();
        ms_score = t_stage.elapsedMs();

        break :blk dyn.DynResult{
            .allocator = allocator,
            .ensemble = ens,
            .tracking = trk,
            .scored = sc,
        };
    };
    defer result.deinit();

    t_stage = cli.Timer.start(io);

    // 1. Primary JSON or JSONL output.
    {
        var out_file: ?std.Io.File = null;
        defer if (out_file) |f| f.close(io);
        if (output_path) |op| out_file = try std.Io.Dir.cwd().createFile(io, op, .{});
        var out_buf: [65536]u8 = undefined;
        var fw = if (out_file) |f| f.writerStreaming(io, &out_buf) else undefined;
        var sw = if (out_file == null) std.Io.File.stdout().writerStreaming(io, &out_buf) else undefined;
        const w: *std.Io.Writer = if (out_file != null) &fw.interface else &sw.interface;

        if (emit_jsonl) {
            try writeDynJsonl(w, loaded.entry_id, &result);
        } else {
            try writeDynJson(w, loaded.entry_id, &result, dp);
        }
        try w.flush();
    }

    // 2. Optional Parquet table.
    if (parquet_path) |pp| {
        const f = try std.Io.Dir.cwd().createFile(io, pp, .{});
        defer f.close(io);
        var buf: [65536]u8 = undefined;
        var fw = f.writerStreaming(io, &buf);
        try writeDynParquet(allocator, &fw.interface, loaded.entry_id, result.tracks());
        try fw.interface.flush();
    }

    // 3. Optional 3D openness frequency & cryptic gain volumetric maps (.mrc / .dx).
    if (result.tracking.volume_maps) |vm| {
        if (mrc_freq_path) |fp| {
            try writeVolumetricMapFile(allocator, io, fp, vm.grid, vm.openness_freq);
        }
        if (mrc_cryptic_path) |cp| {
            try writeVolumetricMapFile(allocator, io, cp, vm.grid, vm.cryptic_gain);
        }
    }

    // 4. Optional opened-conformation mmCIF, Vina box, and Boltz-2 YAML exports.
    const want_track_export = opened_cif_path != null or vina_path != null or boltz_path != null;
    if (want_track_export and result.tracks().len > 0) {
        const track_idx: usize = @min(@as(usize, selected_track_id - 1), result.tracks().len - 1);
        const sel_track = result.tracks()[track_idx];
        const sel_pocket = result.bestPocketCandidate(track_idx);
        const sel_frame = result.bestOpenedFrame(track_idx);

        if (opened_cif_path) |ocp| {
            const f = try std.Io.Dir.cwd().createFile(io, ocp, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try writeOpenedMmcif(&fw.interface, loaded.entry_id, loaded.detectionView(), sel_frame, sel_track);
            try fw.interface.flush();
        }
        if (vina_path) |vp| {
            const f = try std.Io.Dir.cwd().createFile(io, vp, .{});
            defer f.close(io);
            var buf: [4096]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            var pk_copy = sel_pocket;
            pk_copy.id = sel_track.id;
            try adapters.writeVinaBox(&fw.interface, pk_copy, 4.0);
            try fw.interface.flush();
        }
        if (boltz_path) |bp| {
            const f = try std.Io.Dir.cwd().createFile(io, bp, .{});
            defer f.close(io);
            var buf: [16384]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            var pk_copy = sel_pocket;
            pk_copy.id = sel_track.id;
            pk_copy.score = sel_track.score_max;
            try adapters.writeBoltzPocketYaml(&fw.interface, pk_copy, "L");
            try fw.interface.flush();
        }
    }

    const ms_out = t_stage.elapsedMs();
    if (show_timing) {
        cli.stderrPrint(
            "zpocket dyn timing: load={d:.1}ms nma={d:.1}ms track={d:.1}ms score={d:.1}ms out={d:.1}ms total={d:.1}ms (frames={d}, tracks={d}, device={s})\n",
            .{
                ms_load,
                ms_nma,
                ms_track,
                ms_score,
                ms_out,
                t_total.elapsedMs(),
                result.ensemble.frames.len,
                result.tracks().len,
                result.ensemble.device_used.name(),
            },
        );
    }
}

fn writeVolumetricMapFile(
    allocator: Allocator,
    io: std.Io,
    path: []const u8,
    grid: @import("../geom/voxel_grid.zig").VoxelGrid,
    values: []const f32,
) !void {
    const f = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer f.close(io);
    var buf: [65536]u8 = undefined;
    var fw = f.writerStreaming(io, &buf);
    if (std.ascii.endsWithIgnoreCase(path, ".dx")) {
        try volume_out.writeScalarGridDx(allocator, &fw.interface, grid.nx, grid.ny, grid.nz, grid.origin, grid.spacing, values);
    } else {
        try volume_out.writeScalarGridMrc(
            allocator,
            &fw.interface,
            grid.nx,
            grid.ny,
            grid.nz,
            .{ @floatCast(grid.origin[0]), @floatCast(grid.origin[1]), @floatCast(grid.origin[2]) },
            @floatCast(grid.spacing),
            values,
        );
    }
    try fw.interface.flush();
}

/// Write full structured `zpocket dyn` JSON report.
pub fn writeDynJson(
    writer: *std.Io.Writer,
    entry_id: []const u8,
    result: *const dyn.DynResult,
    params: dyn.DynParams,
) std.Io.Writer.Error!void {
    var jw = JsonWriter.init(writer);
    try jw.beginObject();
    try jw.fieldString("entry_id", entry_id);
    try jw.fieldString("enm", result.ensemble.enm_kind.name());
    try jw.fieldString("rank_mode", result.scored.rank_mode.name());
    try jw.fieldString("device", result.ensemble.device_used.name());
    try jw.fieldString("detector", params.pipeline.detector.name());
    try jw.fieldString("scorer", params.pipeline.scorer.name());
    try jw.fieldInt("n_residues", result.ensemble.res_map.residueCount());
    try jw.fieldInt("n_frames", result.ensemble.frames.len);
    try jw.fieldInt("n_modes", result.ensemble.n_modes_active);
    try jw.fieldFloat("beta", result.ensemble.beta);
    try jw.fieldFloat("partition_z", result.ensemble.partition_z);

    // Modes summary
    try jw.fieldKey("modes");
    try jw.beginArray();
    for (0..result.ensemble.n_modes_active) |m| {
        try jw.beginObject();
        try jw.fieldInt("mode", m);
        try jw.fieldFloat("eigenvalue", result.ensemble.nma.eigenvalues[m]);
        try jw.fieldFloat("collectivity", result.ensemble.collectivities[m]);
        try jw.endObject();
    }
    try jw.endArray();

    // Frames summary
    try jw.fieldKey("frames");
    try jw.beginArray();
    for (result.ensemble.frames, 0..) |fr, fi| {
        try jw.beginObject();
        try jw.fieldInt("frame_idx", fr.frame_idx);
        try jw.fieldString("kind", fr.kind.name());
        if (fr.primary_mode) |pm| {
            try jw.fieldInt("primary_mode", pm);
        } else {
            try jw.fieldNull("primary_mode");
        }
        try jw.fieldInt("sign", fr.sign);
        try jw.fieldFloat("energy", fr.energy);
        try jw.fieldFloat("boltzmann_weight", fr.boltzmann_weight);
        try jw.fieldFloat("damping_factor", fr.damping_factor);
        try jw.fieldFloat("realized_ca_rmsd", fr.realized_ca_rmsd);
        try jw.fieldInt("n_pockets", result.tracking.frame_results[fi].pockets.len);
        try jw.endObject();
    }
    try jw.endArray();

    // Dynamic pocket tracks
    try jw.fieldKey("tracks");
    try jw.beginArray();
    for (result.tracks()) |t| {
        try writeTrackObject(&jw, null, t);
    }
    try jw.endArray();

    // Per-residue dynamic profiles (CryptoBench / PocketMiner ready)
    try jw.fieldKey("residues");
    try jw.beginArray();
    for (result.residues()) |r| {
        try jw.beginObject();
        try jw.fieldString("label_asym_id", r.residue.label_asym_id.slice());
        if (r.residue.hasLabelSeq()) {
            try jw.fieldInt("label_seq_id", r.residue.label_seq_id);
        } else {
            try jw.fieldNull("label_seq_id");
        }
        try jw.fieldString("auth_asym_id", r.residue.auth_asym_id.slice());
        try jw.fieldInt("auth_seq_id", r.residue.auth_seq_id);
        if (r.residue.ins_code != 0) {
            const ic = [1]u8{r.residue.ins_code};
            try jw.fieldString("ins_code", &ic);
        } else {
            try jw.fieldNull("ins_code");
        }
        try jw.fieldString("comp_id", r.residue.comp_id.slice());
        try jw.fieldFloat("apo_pocket_score", r.apo_pocket_score);
        try jw.fieldFloat("dyn_max_score", r.dyn_max_score);
        try jw.fieldFloat("p_open", r.p_open);
        try jw.fieldFloat("cryptic_score", r.cryptic_score);
        try jw.fieldFloat("nma_msf", r.nma_msf);
        try jw.fieldFloat("prs_effectiveness", r.prs_effectiveness);
        try jw.fieldFloat("prs_sensitivity", r.prs_sensitivity);
        try jw.endObject();
    }
    try jw.endArray();

    try jw.endObject();
    try jw.endLine();
}

/// Write JSONL (one flat record per dynamic pocket track).
pub fn writeDynJsonl(
    writer: *std.Io.Writer,
    entry_id: []const u8,
    result: *const dyn.DynResult,
) std.Io.Writer.Error!void {
    for (result.tracks()) |t| {
        var jw = JsonWriter.init(writer);
        try writeTrackObject(&jw, entry_id, t);
        try jw.endLine();
    }
}

fn writeTrackObject(
    jw: *JsonWriter,
    maybe_entry_id: ?[]const u8,
    t: dyn.DynamicPocketTrack,
) std.Io.Writer.Error!void {
    try jw.beginObject();
    if (maybe_entry_id) |eid| try jw.fieldString("entry_id", eid);
    try jw.fieldInt("track_id", t.id);
    try jw.fieldFloat("p_open", t.p_open);
    try jw.fieldFloat("boltzmann_p_open", t.boltzmann_p_open);
    try jw.fieldInt("n_open_frames", t.n_open_frames);
    try jw.fieldBool("present_in_apo", t.present_in_apo);
    try jw.fieldFloat("vol_apo", t.vol_apo);
    try jw.fieldFloat("vol_max", t.vol_max);
    try jw.fieldFloat("vol_mean", t.vol_mean);
    try jw.fieldFloat("vol_delta", t.vol_delta);
    try jw.fieldFloat("vol_cv", t.vol_cv);
    try jw.fieldFloat("score_apo", t.score_apo);
    try jw.fieldFloat("score_max", t.score_max);
    try jw.fieldFloat("score_gain", t.score_gain);
    try jw.fieldFloat("drug_apo", t.drug_apo);
    try jw.fieldFloat("drug_max", t.drug_max);
    try jw.fieldFloat("drug_gain", t.drug_gain);
    try jw.fieldFloat("cryptic_score", t.cryptic_score);
    try jw.fieldFloat("hybrid_score", t.hybrid_score);
    try jw.fieldFloat("allosteric_score", t.allosteric_score);
    try jw.fieldInt("best_frame_idx", t.best_frame_idx);
    if (t.dominant_mode) |dm| {
        try jw.fieldInt("dominant_mode", dm);
    } else {
        try jw.fieldNull("dominant_mode");
    }
    try jw.fieldFloat("dominant_mode_collectivity", t.dominant_mode_collectivity);
    try jw.fieldFloat("allosteric_effectiveness", t.allosteric_effectiveness);
    try jw.fieldFloat("allosteric_sensitivity", t.allosteric_sensitivity);
    try jw.fieldFloat("mechanical_compliance", t.mechanical_compliance);

    try jw.fieldKey("center");
    try jw.beginArray();
    try jw.writeFloat(t.centroid[0]);
    try jw.writeFloat(t.centroid[1]);
    try jw.writeFloat(t.centroid[2]);
    try jw.endArray();

    try jw.fieldKey("allosteric_couplings");
    try jw.beginArray();
    for (t.allosteric_couplings) |ac| {
        try jw.beginObject();
        try jw.fieldInt("partner_track_id", ac.partner_track_id);
        try jw.fieldFloat("distance", ac.distance);
        try jw.fieldFloat("coupling_mean", ac.coupling_mean);
        try jw.fieldFloat("coupling_max", ac.coupling_max);
        try jw.fieldFloat("normalized_coupling", ac.normalized_coupling);
        try jw.endObject();
    }
    try jw.endArray();

    try jw.fieldKey("lining_residues");
    try jw.beginArray();
    for (t.lining_residues) |lr| {
        try jw.beginObject();
        try jw.fieldString("label_asym_id", lr.label_asym_id.slice());
        if (lr.hasLabelSeq()) {
            try jw.fieldInt("label_seq_id", lr.label_seq_id);
        } else {
            try jw.fieldNull("label_seq_id");
        }
        try jw.fieldString("auth_asym_id", lr.auth_asym_id.slice());
        try jw.fieldInt("auth_seq_id", lr.auth_seq_id);
        try jw.fieldString("comp_id", lr.comp_id.slice());
        try jw.endObject();
    }
    try jw.endArray();
    try jw.endObject();
}

/// Write dynamic pocket tracks to a Snappy-compressed Apache Parquet table.
pub fn writeDynParquet(
    allocator: Allocator,
    writer: *std.Io.Writer,
    entry_id: []const u8,
    tracks: []const dyn.DynamicPocketTrack,
) !void {
    const n = tracks.len;
    const entry_ids = try allocator.alloc([]const u8, n);
    defer allocator.free(entry_ids);
    const track_ids = try allocator.alloc(i32, n);
    defer allocator.free(track_ids);
    const p_opens = try allocator.alloc(f64, n);
    defer allocator.free(p_opens);
    const boltz_p_opens = try allocator.alloc(f64, n);
    defer allocator.free(boltz_p_opens);
    const n_open_frames = try allocator.alloc(i32, n);
    defer allocator.free(n_open_frames);
    const in_apo = try allocator.alloc(bool, n);
    defer allocator.free(in_apo);
    const vol_apos = try allocator.alloc(f64, n);
    defer allocator.free(vol_apos);
    const vol_maxs = try allocator.alloc(f64, n);
    defer allocator.free(vol_maxs);
    const vol_deltas = try allocator.alloc(f64, n);
    defer allocator.free(vol_deltas);
    const vol_cvs = try allocator.alloc(f64, n);
    defer allocator.free(vol_cvs);
    const score_apos = try allocator.alloc(f64, n);
    defer allocator.free(score_apos);
    const score_maxs = try allocator.alloc(f64, n);
    defer allocator.free(score_maxs);
    const score_gains = try allocator.alloc(f64, n);
    defer allocator.free(score_gains);
    const drug_apos = try allocator.alloc(f64, n);
    defer allocator.free(drug_apos);
    const drug_maxs = try allocator.alloc(f64, n);
    defer allocator.free(drug_maxs);
    const drug_gains = try allocator.alloc(f64, n);
    defer allocator.free(drug_gains);
    const cryptic_scores = try allocator.alloc(f64, n);
    defer allocator.free(cryptic_scores);
    const hybrid_scores = try allocator.alloc(f64, n);
    defer allocator.free(hybrid_scores);
    const allosteric_scores = try allocator.alloc(f64, n);
    defer allocator.free(allosteric_scores);
    const best_frames = try allocator.alloc(i32, n);
    defer allocator.free(best_frames);
    const dom_modes = try allocator.alloc(i32, n);
    defer allocator.free(dom_modes);
    const dom_kappas = try allocator.alloc(f64, n);
    defer allocator.free(dom_kappas);
    const effs = try allocator.alloc(f64, n);
    defer allocator.free(effs);
    const senss = try allocator.alloc(f64, n);
    defer allocator.free(senss);
    const comps = try allocator.alloc(f64, n);
    defer allocator.free(comps);
    const cxs = try allocator.alloc(f64, n);
    defer allocator.free(cxs);
    const cys = try allocator.alloc(f64, n);
    defer allocator.free(cys);
    const czs = try allocator.alloc(f64, n);
    defer allocator.free(czs);
    const n_lres = try allocator.alloc(i32, n);
    defer allocator.free(n_lres);

    for (tracks, 0..) |t, i| {
        entry_ids[i] = entry_id;
        track_ids[i] = @intCast(t.id);
        p_opens[i] = t.p_open;
        boltz_p_opens[i] = t.boltzmann_p_open;
        n_open_frames[i] = @intCast(t.n_open_frames);
        in_apo[i] = t.present_in_apo;
        vol_apos[i] = t.vol_apo;
        vol_maxs[i] = t.vol_max;
        vol_deltas[i] = t.vol_delta;
        vol_cvs[i] = t.vol_cv;
        score_apos[i] = t.score_apo;
        score_maxs[i] = t.score_max;
        score_gains[i] = t.score_gain;
        drug_apos[i] = t.drug_apo;
        drug_maxs[i] = t.drug_max;
        drug_gains[i] = t.drug_gain;
        cryptic_scores[i] = t.cryptic_score;
        hybrid_scores[i] = t.hybrid_score;
        allosteric_scores[i] = t.allosteric_score;
        best_frames[i] = @intCast(t.best_frame_idx);
        dom_modes[i] = if (t.dominant_mode) |dm| @intCast(dm) else -1;
        dom_kappas[i] = t.dominant_mode_collectivity;
        effs[i] = t.allosteric_effectiveness;
        senss[i] = t.allosteric_sensitivity;
        comps[i] = t.mechanical_compliance;
        cxs[i] = t.centroid[0];
        cys[i] = t.centroid[1];
        czs[i] = t.centroid[2];
        n_lres[i] = @intCast(t.lining_residues.len);
    }

    const cols = [_]pq_writer.ColumnSpec{
        .{ .name = "entry_id", .values = .{ .string = entry_ids } },
        .{ .name = "track_id", .values = .{ .int32 = track_ids } },
        .{ .name = "p_open", .values = .{ .double = p_opens } },
        .{ .name = "boltzmann_p_open", .values = .{ .double = boltz_p_opens } },
        .{ .name = "n_open_frames", .values = .{ .int32 = n_open_frames } },
        .{ .name = "present_in_apo", .values = .{ .boolean = in_apo } },
        .{ .name = "vol_apo", .values = .{ .double = vol_apos } },
        .{ .name = "vol_max", .values = .{ .double = vol_maxs } },
        .{ .name = "vol_delta", .values = .{ .double = vol_deltas } },
        .{ .name = "vol_cv", .values = .{ .double = vol_cvs } },
        .{ .name = "score_apo", .values = .{ .double = score_apos } },
        .{ .name = "score_max", .values = .{ .double = score_maxs } },
        .{ .name = "score_gain", .values = .{ .double = score_gains } },
        .{ .name = "drug_apo", .values = .{ .double = drug_apos } },
        .{ .name = "drug_max", .values = .{ .double = drug_maxs } },
        .{ .name = "drug_gain", .values = .{ .double = drug_gains } },
        .{ .name = "cryptic_score", .values = .{ .double = cryptic_scores } },
        .{ .name = "hybrid_score", .values = .{ .double = hybrid_scores } },
        .{ .name = "allosteric_score", .values = .{ .double = allosteric_scores } },
        .{ .name = "best_frame_idx", .values = .{ .int32 = best_frames } },
        .{ .name = "dominant_mode", .values = .{ .int32 = dom_modes } },
        .{ .name = "dominant_mode_collectivity", .values = .{ .double = dom_kappas } },
        .{ .name = "allosteric_effectiveness", .values = .{ .double = effs } },
        .{ .name = "allosteric_sensitivity", .values = .{ .double = senss } },
        .{ .name = "mechanical_compliance", .values = .{ .double = comps } },
        .{ .name = "center_x", .values = .{ .double = cxs } },
        .{ .name = "center_y", .values = .{ .double = cys } },
        .{ .name = "center_z", .values = .{ .double = czs } },
        .{ .name = "n_lining_residues", .values = .{ .int32 = n_lres } },
    };

    try pq_writer.writeTable(allocator, writer, &cols, .{
        .codec = .snappy,
        .created_by = "zpocket dyn 0.2.0",
    });
}

/// Export the exact NMA-opened all-atom receptor conformation of `frame` as a
/// valid standard mmCIF structure (`_atom_site` + `_zpocket_dyn_meta`).
pub fn writeOpenedMmcif(
    writer: *std.Io.Writer,
    entry_id: []const u8,
    base_view: sv.StructureView,
    frame: *const dyn.EnsembleFrame,
    track: dyn.DynamicPocketTrack,
) std.Io.Writer.Error!void {
    var cw = CifWriter.init(writer);
    const block_id = if (entry_id.len > 0) entry_id else "ZPO_DYN";
    try cw.writeDataBlock(block_id);
    try cw.writePair("_entry.id", block_id);

    var bufs: [12][32]u8 = undefined;
    try cw.writePair("_zpocket_dyn_meta.track_id", fmtInt(&bufs[0], track.id));
    try cw.writePair("_zpocket_dyn_meta.frame_idx", fmtInt(&bufs[1], frame.frame_idx));
    try cw.writePair("_zpocket_dyn_meta.cryptic_score", fmtF64(&bufs[2], track.cryptic_score, 4));
    try cw.writePair("_zpocket_dyn_meta.boltzmann_weight", fmtF64(&bufs[3], frame.boltzmann_weight, 4));
    try cw.writePair("_zpocket_dyn_meta.realized_ca_rmsd", fmtF64(&bufs[4], frame.realized_ca_rmsd, 3));
    try cw.endCategory();

    try cw.beginLoop(&.{
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_entity_id",
        "_atom_site.label_seq_id",
        "_atom_site.pdbx_PDB_ins_code",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_comp_id",
        "_atom_site.auth_asym_id",
        "_atom_site.auth_atom_id",
        "_atom_site.pdbx_PDB_model_num",
    });

    const n = base_view.atomCount();
    for (0..n) |i| {
        const sym_raw = electroneg.symbolFromAtomicNumber(base_view.element[i]);
        const sym = if (sym_raw.len == 0 or std.mem.eql(u8, sym_raw, "X")) "C" else sym_raw;
        const aname = if (base_view.atom_name[i].len > 0) base_view.atom_name[i] else "C";
        const comp = if (base_view.comp_id[i].len > 0) base_view.comp_id[i] else "UNK";
        const lasym = if (base_view.label_asym_id[i].len > 0) base_view.label_asym_id[i] else "A";
        const aasym = if (base_view.auth_asym_id[i].len > 0) base_view.auth_asym_id[i] else lasym;
        const ic_buf = [1]u8{base_view.ins_code[i]};
        const has_lseq = base_view.label_seq_id[i] != sv.null_seq_id;

        try cw.writeLoopRow(&.{
            if (base_view.is_hetatm[i]) "HETATM" else "ATOM",
            fmtInt(&bufs[0], i + 1),
            sym,
            aname,
            ".",
            comp,
            lasym,
            "1",
            if (has_lseq) fmtSigned(&bufs[1], base_view.label_seq_id[i]) else ".",
            if (base_view.ins_code[i] != 0) &ic_buf else "?",
            fmtF64(&bufs[2], frame.x[i], 3),
            fmtF64(&bufs[3], frame.y[i], 3),
            fmtF64(&bufs[4], frame.z[i], 3),
            "1.00",
            fmtF64(&bufs[5], base_view.bfactor[i], 2),
            fmtSigned(&bufs[6], base_view.auth_seq_id[i]),
            comp,
            aasym,
            aname,
            "1",
        });
    }
    try cw.endCategory();
}

fn fmtInt(buf: *[32]u8, v: anytype) []const u8 {
    return std.fmt.bufPrint(buf, "{d}", .{v}) catch "0";
}

fn fmtSigned(buf: *[32]u8, v: i32) []const u8 {
    return std.fmt.bufPrint(buf, "{d}", .{v}) catch "0";
}

fn fmtF64(buf: *[32]u8, v: f64, comptime prec: u8) []const u8 {
    const val = if (std.math.isFinite(v)) v else 0.0;
    return switch (prec) {
        2 => std.fmt.bufPrint(buf, "{d:.2}", .{val}) catch "0.00",
        3 => std.fmt.bufPrint(buf, "{d:.3}", .{val}) catch "0.000",
        else => std.fmt.bufPrint(buf, "{d:.4}", .{val}) catch "0.0000",
    };
}

// ===== Tests =====

test "dyn app: bit-identical JSON across threads 1 vs 8 and valid Parquet/MRC/opened-mmCIF round-trips" {
    const alloc = std.testing.allocator;
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    const p1: dyn.DynParams = .{
        .ensemble = .{
            .enm_kind = .pfanm,
            .n_modes = 4,
            .rmsd = 1.5,
            .n_samples = 9,
            .device = .cpu,
        },
        .pipeline = .{
            .detector = .alpha_sphere,
            .scorer = .calibrated,
        },
        .track = .{
            .compute_volume_maps = true,
            .volume_grid_spacing = 1.5,
            .n_threads = 1,
        },
    };
    var p8 = p1;
    p8.track.n_threads = 8;

    var r1 = try dyn.runDyn(alloc, loaded.detectionView(), p1);
    defer r1.deinit();
    var r8 = try dyn.runDyn(alloc, loaded.detectionView(), p8);
    defer r8.deinit();

    // 1. Bit-identical JSON across threads 1 vs 8.
    var aw1: std.Io.Writer.Allocating = .init(alloc);
    defer aw1.deinit();
    try writeDynJson(&aw1.writer, loaded.entry_id, &r1, p1);

    var aw8: std.Io.Writer.Allocating = .init(alloc);
    defer aw8.deinit();
    try writeDynJson(&aw8.writer, loaded.entry_id, &r8, p8);

    try std.testing.expectEqualStrings(aw1.written(), aw8.written());

    // Valid JSON parse.
    var parsed_json = try std.json.parseFromSlice(std.json.Value, alloc, aw1.written(), .{});
    defer parsed_json.deinit();
    try std.testing.expect(parsed_json.value.object.get("tracks") != null);
    try std.testing.expect(parsed_json.value.object.get("residues") != null);

    // 2. Valid Parquet round-trip.
    var pq_aw: std.Io.Writer.Allocating = .init(alloc);
    defer pq_aw.deinit();
    try writeDynParquet(alloc, &pq_aw.writer, loaded.entry_id, r1.tracks());
    var pf = try commons.io.parquet.ParquetFile.openSlice(alloc, pq_aw.written());
    defer pf.deinit();
    try std.testing.expectEqual(r1.tracks().len, pf.numRows());

    // 3. Valid MRC2014 round-trip.
    const vm = r1.tracking.volume_maps.?;
    var mrc_aw: std.Io.Writer.Allocating = .init(alloc);
    defer mrc_aw.deinit();
    try volume_out.writeScalarGridMrc(
        alloc,
        &mrc_aw.writer,
        vm.grid.nx,
        vm.grid.ny,
        vm.grid.nz,
        .{ @floatCast(vm.grid.origin[0]), @floatCast(vm.grid.origin[1]), @floatCast(vm.grid.origin[2]) },
        @floatCast(vm.grid.spacing),
        vm.openness_freq,
    );
    var parsed_mrc = try commons.io.grid.mrc.parseAsF32(alloc, mrc_aw.written());
    defer parsed_mrc.deinit();
    try std.testing.expectEqual(vm.grid.nx, parsed_mrc.header.nx);

    // 4. Valid opened-mmCIF round-trip through loader.loadBytes.
    if (r1.tracks().len > 0) {
        var cif_aw: std.Io.Writer.Allocating = .init(alloc);
        defer cif_aw.deinit();
        try writeOpenedMmcif(&cif_aw.writer, loaded.entry_id, loaded.detectionView(), r1.bestOpenedFrame(0), r1.tracks()[0]);
        var reloaded = try loader.loadBytes(alloc, "opened.cif", cif_aw.written(), .{});
        defer reloaded.deinit();
        try std.testing.expectEqual(loaded.detectionView().atomCount(), reloaded.detectionView().atomCount());
    }
}
