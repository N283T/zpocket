//! CLI driver and modern exporters for `zpocket sasrank`.
//!
//! Subcommand:
//!   `zpocket sasrank [options] <input.pdb|.cif|.mmcif|.bcif[.gz|.zst|.lz4]>`
//!
//! Exports:
//!   - Structured JSON report (default stdout or `-o <path>`, includes `pockets`,
//!     unified `descriptors`, NRDLD `zdrug`, and per-residue `residues` profile)
//!   - JSONL (`--jsonl`: one line per ranked pocket)
//!   - Snappy Apache Parquet (`--parquet <path>` or `-o <path.parquet>`)
//!   - Clean mmCIF / BinaryCIF site annotations (`--cif <path>`, `--bcif <path>`)
//!   - AutoDock Vina/GNINA box (`--export-vina <path>`), Boltz-2 YAML (`--export-boltz <path>`),
//!     and MolViewSpec JSON (`--export-mvsj <path>`)
//!   - Compact `ZSRK` v1 binary or `.jsonl` 40-feature dump (`--dump-features <path>`,
//!     optional `--dump-only` for ultra-fast dataset extraction)

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const JsonWriter = commons.io.jsonl.JsonWriter;
const pq_writer = commons.io.parquet.writer;
const znma = @import("znma");
const cli = @import("../cli.zig");
const candidate = @import("../model/candidate.zig");
const desc_mod = @import("../model/descriptors.zig");
const loader = @import("../io/loader.zig");
const table = @import("../io/table.zig");
const struct_out = @import("../io/struct_out.zig");
const adapters = @import("../io/adapters.zig");
const ensemble_mod = @import("../dyn/ensemble.zig");
const sasrank = @import("../sasrank/root.zig");

const sasrank_usage_text =
    \\Usage: zpocket sasrank [options] <input.pdb|.cif|.mmcif|.bcif[.gz|.zst|.lz4]>
    \\
    \\  SASRank: Pure-Zig P2Rank-Inspired Segmentation-Free SAS-Point + Flat-Array
    \\  GBDT (+ Optional Verified Physics) Pocket & Cryptic-Site Engine.
    \\
    \\Options:
    \\  --profile <name>          Built-in model profile: ligand (default), cryptic,
    \\                            cryptic-static, cryptic-physics
    \\  --physics                 Enable 6 verified ENM/PRS/rotamer physics channels
    \\  --model <path.json>       Load runtime GBDT model JSON (zpocket_gbdt_v1 or LightGBM dump)
    \\  --dump-features <path>    Export exact 40-feature SAS-point table (.bin ZSRK v1 or .jsonl)
    \\  --dump-only               Exit immediately after --dump-features (skip GBDT & descriptors)
    \\  --point-threshold <f64>   Min SAS-point probability for clustering (default: model / 0.35)
    \\  --cluster-dist <A>        Single-linkage clustering distance in A (default: 3.0)
    \\  --min-points <N>          Min positive SAS points per pocket cluster (default: 3)
    \\  --points-per-atom <N>     Fibonacci sphere samples per heavy atom (default: 24)
    \\  --lining-dist <A>         Lining heavy-atom cutoff from cluster points in A (default: 4.0)
    \\  --no-descriptors          Skip unified pocket descriptors & zdrug (faster batch scoring)
    \\  --enm <kind>              ENM for --physics: auto (default), pfanm, anm, rtb
    \\  --device <dev>            NMA device for --physics: auto (default), metal, cuda, cpu
    \\  --threads <N>             Worker threads (default: auto)
    \\  -o, --output <path>       Primary output (.json, .jsonl, .csv, .parquet, .cif, .bcif)
    \\  --json                    Emit full JSON report (default)
    \\  --jsonl                   Emit newline-delimited JSON (one line per pocket)
    \\  --parquet <path>          Write Snappy Parquet pocket table
    \\  --cif <path>              Write clean mmCIF pocket annotations
    \\  --bcif <path>             Write BinaryCIF pocket annotations
    \\  --export-vina <path>      Write AutoDock Vina/GNINA box config for top pocket (+4 A)
    \\  --export-boltz <path>     Write Boltz-2 pocket constraints YAML for top pocket
    \\  --export-mvsj <path>      Write MolViewSpec JSON (.mvsj) for Mol* visualization
    \\  --top <N>                 Max pockets in --export-mvsj (default: 5)
    \\  --timing                  Print per-stage wall times to stderr
    \\  -h, --help                Show this help message
    \\
;

pub fn runSasRankCli(allocator: Allocator, io: std.Io, raw_args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var output_path: ?[]const u8 = null;
    var model_path: ?[]const u8 = null;
    var dump_features_path: ?[]const u8 = null;
    var parquet_path: ?[]const u8 = null;
    var cif_path: ?[]const u8 = null;
    var bcif_path: ?[]const u8 = null;
    var vina_path: ?[]const u8 = null;
    var boltz_path: ?[]const u8 = null;
    var mvsj_path: ?[]const u8 = null;
    var top_k: usize = 5;
    var emit_jsonl = false;
    var force_json = false;
    var dump_only = false;
    var show_timing = false;
    var physics_explicit = false;
    var n_threads: u32 = 0;

    var rp: sasrank.RunParams = .{};

    var i: usize = 0;
    while (i < raw_args.len) : (i += 1) {
        const arg = raw_args[i];
        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            var buf: [4096]u8 = undefined;
            var w = std.Io.File.stdout().writerStreaming(io, &buf);
            try w.interface.writeAll(sasrank_usage_text);
            try w.interface.flush();
            return;
        } else if (cli.eql(arg, "--profile")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --profile");
            const p_arg = raw_args[i];
            if (std.ascii.eqlIgnoreCase(p_arg, "cryptic-static") or std.ascii.eqlIgnoreCase(p_arg, "cryptic_static")) {
                rp.profile = .cryptic;
                if (!physics_explicit) rp.enable_physics = false;
            } else if (std.ascii.eqlIgnoreCase(p_arg, "cryptic-physics") or std.ascii.eqlIgnoreCase(p_arg, "cryptic_physics")) {
                rp.profile = .cryptic;
                rp.enable_physics = true;
                physics_explicit = true;
            } else {
                rp.profile = sasrank.Profile.fromString(p_arg) orelse
                    cli.fatal("unknown --profile (expected ligand, cryptic, cryptic-static, or cryptic-physics)");
            }
        } else if (cli.eql(arg, "--physics")) {
            rp.enable_physics = true;
            physics_explicit = true;
        } else if (cli.eql(arg, "--no-physics")) {
            rp.enable_physics = false;
            physics_explicit = true;
        } else if (cli.eql(arg, "--model")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --model");
            model_path = raw_args[i];
        } else if (cli.eql(arg, "--dump-features")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --dump-features");
            dump_features_path = raw_args[i];
        } else if (cli.eql(arg, "--dump-only")) {
            dump_only = true;
        } else if (cli.eql(arg, "--point-threshold")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --point-threshold");
            rp.point_threshold = cli.parseF64(raw_args[i], "--point-threshold");
        } else if (cli.eql(arg, "--cluster-dist")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --cluster-dist");
            rp.cluster_distance = cli.parseF64(raw_args[i], "--cluster-dist");
        } else if (cli.eql(arg, "--min-points")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --min-points");
            rp.min_cluster_points = cli.parseU32(raw_args[i], "--min-points");
            if (rp.min_cluster_points == 0) cli.fatal("--min-points must be >= 1");
        } else if (cli.eql(arg, "--points-per-atom")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --points-per-atom");
            rp.points_per_atom = cli.parseU32(raw_args[i], "--points-per-atom");
            if (rp.points_per_atom == 0) cli.fatal("--points-per-atom must be >= 1");
        } else if (cli.eql(arg, "--lining-dist")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --lining-dist");
            rp.lining_distance = cli.parseF64(raw_args[i], "--lining-dist");
        } else if (cli.eql(arg, "--no-descriptors")) {
            rp.compute_descriptors = false;
        } else if (cli.eql(arg, "--enm")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --enm");
            rp.enm_kind = ensemble_mod.EnmKind.fromString(raw_args[i]) orelse
                cli.fatal("unknown --enm (expected auto, pfanm, anm, or rtb)");
        } else if (cli.eql(arg, "--device")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --device");
            rp.device = znma.enm.DeviceKind.parse(raw_args[i]) orelse
                cli.fatal("unknown --device (expected auto, metal, cuda, or cpu)");
        } else if (cli.eql(arg, "--threads")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --threads");
            n_threads = cli.parseU32(raw_args[i], "--threads");
            if (n_threads == 0) cli.fatal("--threads must be >= 1");
        } else if (cli.eql(arg, "-o") or cli.eql(arg, "--output")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -o/--output");
            output_path = raw_args[i];
        } else if (cli.eql(arg, "--json")) {
            force_json = true;
            emit_jsonl = false;
        } else if (cli.eql(arg, "--jsonl")) {
            emit_jsonl = true;
        } else if (cli.eql(arg, "--parquet")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --parquet");
            parquet_path = raw_args[i];
        } else if (cli.eql(arg, "--cif")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --cif");
            cif_path = raw_args[i];
        } else if (cli.eql(arg, "--bcif")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --bcif");
            bcif_path = raw_args[i];
        } else if (cli.eql(arg, "--export-vina")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --export-vina");
            vina_path = raw_args[i];
        } else if (cli.eql(arg, "--export-boltz")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --export-boltz");
            boltz_path = raw_args[i];
        } else if (cli.eql(arg, "--export-mvsj")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --export-mvsj");
            mvsj_path = raw_args[i];
        } else if (cli.eql(arg, "--top")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --top");
            top_k = cli.parseU32(raw_args[i], "--top");
        } else if (cli.eql(arg, "--timing")) {
            show_timing = true;
        } else if (arg.len > 0 and arg[0] == '-') {
            var msg_buf: [256]u8 = undefined;
            const msg = std.fmt.bufPrint(&msg_buf, "unknown option in sasrank subcommand: {s}", .{arg}) catch "unknown option";
            cli.fatal(msg);
        } else {
            if (input_path != null) cli.fatal("unexpected positional argument in sasrank subcommand");
            input_path = arg;
        }
    }

    const in_path = input_path orelse cli.fatal("missing input file for sasrank subcommand");
    rp.n_threads = if (n_threads == 0) @intCast(std.Thread.getCpuCount() catch 1) else n_threads;
    rp.keep_features = (dump_features_path != null);

    var owned_model: ?sasrank.gbdt.OwnedModel = null;
    defer if (owned_model) |*om| om.deinit();
    if (model_path) |mp| {
        owned_model = sasrank.gbdt.loadJsonFile(allocator, io, mp) catch |err| {
            cli.stderrPrint("error: failed to load GBDT model '{s}': {s}\n", .{ mp, @errorName(err) });
            std.process.exit(1);
        };
        rp.external_model = owned_model.?.view();
        if (!physics_explicit and owned_model.?.use_physics) {
            rp.enable_physics = true;
        }
    }

    rp.validate() catch cli.fatal("invalid sasrank parameters");

    const t_total = cli.Timer.start(io);
    var t_stage = cli.Timer.start(io);

    var loaded = loader.loadFile(allocator, io, in_path, .{}) catch |err| {
        cli.stderrPrint("error: failed to load '{s}': {s}\n", .{ in_path, @errorName(err) });
        std.process.exit(1);
    };
    defer loaded.deinit();
    const ms_load = t_stage.elapsedMs();

    // Fast path: `--dump-only --dump-features <path>` skips GBDT inference & clustering completely.
    if (dump_only) {
        const dp = dump_features_path orelse cli.fatal("--dump-only requires --dump-features <path>");
        t_stage = cli.Timer.start(io);
        var rmap = try ensemble_mod.extractResidueMap(allocator, loaded.detectionView());
        defer rmap.deinit();
        var surf = try sasrank.surface.generateSurface(allocator, loaded.detectionView(), &rmap, .{
            .probe_radius = rp.probe_radius,
            .points_per_atom = rp.points_per_atom,
            .n_threads = rp.n_threads,
        });
        defer surf.deinit();
        var feats = try sasrank.features.extractFeatures(allocator, loaded.detectionView(), &rmap, &surf, .{
            .enable_physics = rp.enable_physics,
            .enm_kind = rp.enm_kind,
            .device = rp.device,
            .n_threads = rp.n_threads,
        });
        defer feats.deinit();
        const ms_extract = t_stage.elapsedMs();

        t_stage = cli.Timer.start(io);
        try writeFeatureDumpFile(io, dp, &surf, &feats, &rmap);
        const ms_dump = t_stage.elapsedMs();

        if (show_timing) {
            cli.stderrPrint("sasrank dump-only: load={d:.2} ms  extract={d:.2} ms  dump={d:.2} ms  total={d:.2} ms  points={d}  physics={s}\n", .{
                ms_load,
                ms_extract,
                ms_dump,
                t_total.elapsedMs(),
                surf.points.len,
                if (feats.physics_enabled) "true" else "false",
            });
        }
        return;
    }

    t_stage = cli.Timer.start(io);
    var result = sasrank.runSasRank(allocator, loaded.detectionView(), loaded.sasaView(), rp) catch |err| {
        cli.stderrPrint("error: sasrank failed: {s}\n", .{@errorName(err)});
        std.process.exit(1);
    };
    defer result.deinit();
    const ms_sasrank = t_stage.elapsedMs();

    t_stage = cli.Timer.start(io);

    // 1. Optional `--dump-features` export.
    if (dump_features_path) |dp| {
        try writeFeatureDumpFile(
            io,
            dp,
            &result.retained_surface.?,
            &result.retained_features.?,
            &result.retained_res_map.?,
        );
    }

    const det_view = result.asDetectionResult();

    // 2. Primary output (auto-dispatched by `-o` extension or JSON/JSONL to stdout).
    if (output_path) |op| {
        if (emit_jsonl or (!force_json and std.ascii.endsWithIgnoreCase(op, ".jsonl"))) {
            const f = try std.Io.Dir.cwd().createFile(io, op, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try writeSasRankJsonl(&fw.interface, loaded.entry_id, &result);
            try fw.interface.flush();
        } else if (!force_json and std.ascii.endsWithIgnoreCase(op, ".csv")) {
            const f = try std.Io.Dir.cwd().createFile(io, op, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try table.writeCsvHeader(&fw.interface);
            for (result.pockets) |p| {
                try table.writeCsvRow(&fw.interface, table.rowFromPocket(loaded.entry_id, 0, p, "sasrank"));
            }
            try fw.interface.flush();
        } else if (!force_json and std.ascii.endsWithIgnoreCase(op, ".parquet")) {
            const f = try std.Io.Dir.cwd().createFile(io, op, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try writeSasRankParquet(allocator, &fw.interface, loaded.entry_id, &result);
            try fw.interface.flush();
        } else if (!force_json and (std.ascii.endsWithIgnoreCase(op, ".cif") or std.ascii.endsWithIgnoreCase(op, ".mmcif"))) {
            const f = try std.Io.Dir.cwd().createFile(io, op, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try struct_out.writeMmcif(&fw.interface, loaded.entry_id, &det_view);
            try fw.interface.flush();
        } else if (!force_json and std.ascii.endsWithIgnoreCase(op, ".bcif")) {
            const bcif_bytes = try struct_out.encodeBcif(allocator, loaded.entry_id, &det_view);
            defer allocator.free(bcif_bytes);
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
            try writeSasRankJson(&fw.interface, loaded.entry_id, &result);
            try fw.interface.flush();
        }
    } else {
        var out_buf: [65536]u8 = undefined;
        var stdout_writer = std.Io.File.stdout().writerStreaming(io, &out_buf);
        if (emit_jsonl) {
            try writeSasRankJsonl(&stdout_writer.interface, loaded.entry_id, &result);
        } else {
            try writeSasRankJson(&stdout_writer.interface, loaded.entry_id, &result);
        }
        try stdout_writer.interface.flush();
    }

    // 3. Explicit secondary exports (`--parquet`, `--cif`, `--bcif`, `--export-vina`, `--export-boltz`, `--export-mvsj`).
    if (parquet_path) |pp| {
        const f = try std.Io.Dir.cwd().createFile(io, pp, .{});
        defer f.close(io);
        var buf: [65536]u8 = undefined;
        var fw = f.writerStreaming(io, &buf);
        try writeSasRankParquet(allocator, &fw.interface, loaded.entry_id, &result);
        try fw.interface.flush();
    }
    if (cif_path) |cp| {
        const f = try std.Io.Dir.cwd().createFile(io, cp, .{});
        defer f.close(io);
        var buf: [65536]u8 = undefined;
        var fw = f.writerStreaming(io, &buf);
        try struct_out.writeMmcif(&fw.interface, loaded.entry_id, &det_view);
        try fw.interface.flush();
    }
    if (bcif_path) |bp| {
        const bcif_bytes = try struct_out.encodeBcif(allocator, loaded.entry_id, &det_view);
        defer allocator.free(bcif_bytes);
        const f = try std.Io.Dir.cwd().createFile(io, bp, .{});
        defer f.close(io);
        var buf: [65536]u8 = undefined;
        var fw = f.writerStreaming(io, &buf);
        try fw.interface.writeAll(bcif_bytes);
        try fw.interface.flush();
    }
    if (vina_path) |vp| {
        if (result.pockets.len > 0) {
            const f = try std.Io.Dir.cwd().createFile(io, vp, .{});
            defer f.close(io);
            var buf: [4096]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try adapters.writeVinaBox(&fw.interface, result.pockets[0], 4.0);
            try fw.interface.flush();
        }
    }
    if (boltz_path) |bp| {
        if (result.pockets.len > 0) {
            const f = try std.Io.Dir.cwd().createFile(io, bp, .{});
            defer f.close(io);
            var buf: [16384]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try adapters.writeBoltzPocketYaml(&fw.interface, result.pockets[0], "L");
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
        try adapters.writeMolViewSpec(&fw.interface, in_path, fmt_str, result.pockets, top_k);
        try fw.interface.flush();
    }

    const ms_out = t_stage.elapsedMs();
    if (show_timing) {
        cli.stderrPrint("sasrank: load={d:.2} ms  sasrank={d:.2} ms  output={d:.2} ms  total={d:.2} ms  sas_pts={d}  pos_pts={d}  pockets={d}  physics={s}\n", .{
            ms_load,
            ms_sasrank,
            ms_out,
            t_total.elapsedMs(),
            result.n_sas_points,
            result.n_positive_points,
            result.pockets.len,
            if (result.physics_enabled) "true" else "false",
        });
    }
}

fn writeFeatureDumpFile(
    io: std.Io,
    path: []const u8,
    surf: *const sasrank.SasSurface,
    feats: *const sasrank.FeatureMatrix,
    res_map: *const ensemble_mod.ResidueMap,
) !void {
    const f = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer f.close(io);
    var buf: [65536]u8 = undefined;
    var fw = f.writerStreaming(io, &buf);
    if (std.ascii.endsWithIgnoreCase(path, ".jsonl")) {
        try sasrank.features.writeJsonlFeatures(&fw.interface, surf, feats, res_map);
    } else {
        try sasrank.features.writeBinaryFeatures(&fw.interface, surf, feats, res_map);
    }
    try fw.interface.flush();
}

// ===== JSON / JSONL / Parquet Writers =====

pub fn writeSasRankJson(
    writer: *std.Io.Writer,
    entry_id: []const u8,
    result: *const sasrank.SasRankResult,
) std.Io.Writer.Error!void {
    var jw = JsonWriter.init(writer);
    try jw.beginObject();
    try jw.fieldString("entry_id", entry_id);
    try jw.fieldString("detector", "sasrank");
    try jw.fieldString("scorer", "sasrank");
    try jw.fieldString("profile", result.profile.name());
    try jw.fieldString("model", result.model_name);
    try jw.fieldBool("physics", result.physics_enabled);
    try jw.fieldFloat("point_threshold", result.point_threshold);
    try jw.fieldInt("n_sas_points", result.n_sas_points);
    try jw.fieldInt("n_positive_points", result.n_positive_points);
    try jw.fieldInt("n_pockets", result.pockets.len);

    try jw.fieldKey("pockets");
    try jw.beginArray();
    for (result.pockets, result.cluster_stats) |p, st| {
        try writePocketObject(&jw, p, st);
    }
    try jw.endArray();

    try jw.fieldKey("residues");
    try jw.beginArray();
    for (result.residues) |rp| {
        try jw.beginObject();
        try writeResidueFields(&jw, rp.residue);
        try jw.fieldFloat("max_prob", rp.max_prob);
        try jw.fieldFloat("top3_mean_prob", rp.top3_mean_prob);
        try jw.fieldFloat("sum_p2", rp.sum_p2);
        try jw.fieldInt("n_sas_points", rp.n_sas_points);
        try jw.endObject();
    }
    try jw.endArray();

    try jw.endObject();
    try jw.endLine();
}

pub fn writeSasRankJsonl(
    writer: *std.Io.Writer,
    entry_id: []const u8,
    result: *const sasrank.SasRankResult,
) std.Io.Writer.Error!void {
    var jw = JsonWriter.init(writer);
    for (result.pockets, result.cluster_stats) |p, st| {
        try jw.beginObject();
        try jw.fieldString("entry_id", entry_id);
        try jw.fieldString("detector", "sasrank");
        try jw.fieldString("profile", result.profile.name());
        try jw.fieldString("model", result.model_name);
        try jw.fieldBool("physics", result.physics_enabled);
        try jw.fieldInt("id", p.id);
        try jw.fieldFloat("score", p.score);
        try jw.fieldFloat("sum_p2", st.sum_p2);
        try jw.fieldFloat("mean_prob", st.mean_prob);
        try jw.fieldFloat("max_prob", st.max_prob);
        try jw.fieldInt("n_points", st.n_points);
        try jw.fieldFloat("drug_score", p.drug_score);
        try jw.fieldKey("centroid");
        try writeVec3(&jw, p.centroid);
        try jw.fieldKey("aabb_min");
        try writeVec3(&jw, p.aabb_min);
        try jw.fieldKey("aabb_max");
        try writeVec3(&jw, p.aabb_max);
        try jw.fieldFloat("bounding_radius", p.bounding_radius);
        try jw.fieldKey("lining_residues");
        try writeLiningResidues(&jw, p.lining_residues);
        if (p.descriptors) |d| {
            try jw.fieldFloat("volume", d.volume);
            try jw.fieldFloat("surface_area", d.surface_area);
            try jw.fieldFloat("enclosure", d.enclosure);
        }
        try jw.endObject();
        try jw.endLine();
    }
}

pub fn writeSasRankParquet(
    allocator: Allocator,
    writer: *std.Io.Writer,
    entry_id: []const u8,
    result: *const sasrank.SasRankResult,
) !void {
    const n = result.pockets.len;
    const entry_ids = try allocator.alloc([]const u8, n);
    defer allocator.free(entry_ids);
    const ranks = try allocator.alloc(i32, n);
    defer allocator.free(ranks);
    const scores = try allocator.alloc(f64, n);
    defer allocator.free(scores);
    const mean_probs = try allocator.alloc(f64, n);
    defer allocator.free(mean_probs);
    const max_probs = try allocator.alloc(f64, n);
    defer allocator.free(max_probs);
    const n_pts = try allocator.alloc(i32, n);
    defer allocator.free(n_pts);
    const drug_scores = try allocator.alloc(f64, n);
    defer allocator.free(drug_scores);
    const volumes = try allocator.alloc(f64, n);
    defer allocator.free(volumes);
    const enclosures = try allocator.alloc(f64, n);
    defer allocator.free(enclosures);
    const n_res = try allocator.alloc(i32, n);
    defer allocator.free(n_res);
    const cxs = try allocator.alloc(f64, n);
    defer allocator.free(cxs);
    const cys = try allocator.alloc(f64, n);
    defer allocator.free(cys);
    const czs = try allocator.alloc(f64, n);
    defer allocator.free(czs);

    for (result.pockets, result.cluster_stats, 0..) |p, st, i| {
        const d = p.descriptors orelse desc_mod.PocketDescriptors{};
        entry_ids[i] = entry_id;
        ranks[i] = @intCast(p.id);
        scores[i] = p.score;
        mean_probs[i] = st.mean_prob;
        max_probs[i] = st.max_prob;
        n_pts[i] = @intCast(st.n_points);
        drug_scores[i] = p.drug_score;
        volumes[i] = d.volume;
        enclosures[i] = d.enclosure;
        n_res[i] = @intCast(p.lining_residues.len);
        cxs[i] = p.centroid[0];
        cys[i] = p.centroid[1];
        czs[i] = p.centroid[2];
    }

    const cols = [_]pq_writer.ColumnSpec{
        .{ .name = "entry_id", .values = .{ .string = entry_ids } },
        .{ .name = "rank", .values = .{ .int32 = ranks } },
        .{ .name = "score", .values = .{ .double = scores } },
        .{ .name = "mean_prob", .values = .{ .double = mean_probs } },
        .{ .name = "max_prob", .values = .{ .double = max_probs } },
        .{ .name = "n_points", .values = .{ .int32 = n_pts } },
        .{ .name = "drug_score", .values = .{ .double = drug_scores } },
        .{ .name = "volume", .values = .{ .double = volumes } },
        .{ .name = "enclosure", .values = .{ .double = enclosures } },
        .{ .name = "n_lining_residues", .values = .{ .int32 = n_res } },
        .{ .name = "center_x", .values = .{ .double = cxs } },
        .{ .name = "center_y", .values = .{ .double = cys } },
        .{ .name = "center_z", .values = .{ .double = czs } },
    };

    try pq_writer.writeTable(allocator, writer, &cols, .{
        .codec = .snappy,
        .created_by = "zpocket sasrank 0.2.0",
    });
}

fn writePocketObject(
    jw: *JsonWriter,
    p: candidate.PocketCandidate,
    st: sasrank.ClusterStats,
) std.Io.Writer.Error!void {
    try jw.beginObject();
    try jw.fieldInt("id", p.id);
    try jw.fieldString("detector", "sasrank");
    try jw.fieldFloat("score", p.score);
    try jw.fieldFloat("sum_p2", st.sum_p2);
    try jw.fieldFloat("mean_prob", st.mean_prob);
    try jw.fieldFloat("max_prob", st.max_prob);
    try jw.fieldInt("n_points", st.n_points);
    try jw.fieldFloat("drug_score", p.drug_score);
    try jw.fieldKey("centroid");
    try writeVec3(jw, p.centroid);
    try jw.fieldKey("aabb_min");
    try writeVec3(jw, p.aabb_min);
    try jw.fieldKey("aabb_max");
    try writeVec3(jw, p.aabb_max);
    try jw.fieldFloat("bounding_radius", p.bounding_radius);
    try jw.fieldKey("lining_residues");
    try writeLiningResidues(jw, p.lining_residues);
    if (p.descriptors) |d| {
        try jw.fieldKey("descriptors");
        try jw.beginObject();
        try jw.fieldFloat("volume", d.volume);
        try jw.fieldString("volume_method", d.volume_method.name());
        try jw.fieldFloat("surface_area", d.surface_area);
        try jw.fieldFloat("convex_hull_volume", d.convex_hull_volume);
        try jw.fieldFloat("enclosure", d.enclosure);
        try jw.fieldFloat("buriedness", d.buriedness);
        try jw.fieldFloat("depth_max", d.depth_max);
        try jw.fieldFloat("depth_mean", d.depth_mean);
        try jw.fieldFloat("radius_gyration", d.radius_gyration);
        try jw.fieldFloat("hydrophobicity_score", d.hydrophobicity_score);
        try jw.fieldFloat("prop_polar_atoms", d.prop_polar_atoms);
        try jw.fieldInt("charge_score", d.charge_score);
        try jw.fieldInt("n_hbd", d.n_hbd);
        try jw.fieldInt("n_hba", d.n_hba);
        try jw.fieldFloat("surf_apol_vdw14", d.surf_apol_vdw14);
        try jw.fieldFloat("surf_pol_vdw14", d.surf_pol_vdw14);
        try jw.fieldFloat("surf_vdw14", d.surf_vdw14);
        try jw.endObject();
    }
    try jw.endObject();
}

fn writeLiningResidues(jw: *JsonWriter, residues: []const candidate.ResidueRef) std.Io.Writer.Error!void {
    try jw.beginArray();
    for (residues) |r| {
        try jw.beginObject();
        try writeResidueFields(jw, r);
        try jw.endObject();
    }
    try jw.endArray();
}

fn writeResidueFields(jw: *JsonWriter, r: candidate.ResidueRef) std.Io.Writer.Error!void {
    try jw.fieldString("label_asym_id", r.label_asym_id.slice());
    if (r.hasLabelSeq()) {
        try jw.fieldInt("label_seq_id", r.label_seq_id);
    } else {
        try jw.fieldNull("label_seq_id");
    }
    try jw.fieldString("auth_asym_id", r.auth_asym_id.slice());
    try jw.fieldInt("auth_seq_id", r.auth_seq_id);
    if (r.ins_code != 0) {
        const ic = [1]u8{r.ins_code};
        try jw.fieldString("ins_code", &ic);
    } else {
        try jw.fieldNull("ins_code");
    }
    try jw.fieldString("comp_id", r.comp_id.slice());
}

fn writeVec3(jw: *JsonWriter, v: [3]f64) std.Io.Writer.Error!void {
    try jw.beginArray();
    try jw.writeFloat(v[0]);
    try jw.writeFloat(v[1]);
    try jw.writeFloat(v[2]);
    try jw.endArray();
}

// ===== Tests =====

test "sasrank app: bit-identical JSON across threads 1 vs 8 and valid Parquet/mmCIF/BCIF/Vina/Boltz/MVSJ" {
    const alloc = std.testing.allocator;
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    var r1 = try sasrank.runSasRank(alloc, loaded.detectionView(), loaded.sasaView(), .{
        .profile = .ligand,
        .enable_physics = false,
        .n_threads = 1,
    });
    defer r1.deinit();

    var r8 = try sasrank.runSasRank(alloc, loaded.detectionView(), loaded.sasaView(), .{
        .profile = .ligand,
        .enable_physics = false,
        .n_threads = 8,
    });
    defer r8.deinit();

    var aw1: std.Io.Writer.Allocating = .init(alloc);
    defer aw1.deinit();
    try writeSasRankJson(&aw1.writer, loaded.entry_id, &r1);

    var aw8: std.Io.Writer.Allocating = .init(alloc);
    defer aw8.deinit();
    try writeSasRankJson(&aw8.writer, loaded.entry_id, &r8);

    try std.testing.expectEqualStrings(aw1.written(), aw8.written());

    var parsed = try std.json.parseFromSlice(std.json.Value, alloc, aw1.written(), .{});
    defer parsed.deinit();
    try std.testing.expectEqualStrings("sasrank", parsed.value.object.get("detector").?.string);
    try std.testing.expect(parsed.value.object.get("pockets") != null);
    try std.testing.expect(parsed.value.object.get("residues") != null);

    // Parquet round-trip
    var pq_aw: std.Io.Writer.Allocating = .init(alloc);
    defer pq_aw.deinit();
    try writeSasRankParquet(alloc, &pq_aw.writer, loaded.entry_id, &r1);
    var pf = try commons.io.parquet.ParquetFile.openSlice(alloc, pq_aw.written());
    defer pf.deinit();
    try std.testing.expectEqual(r1.pockets.len, pf.numRows());

    // mmCIF & BCIF round-trip
    const det = r1.asDetectionResult();
    var cif_aw: std.Io.Writer.Allocating = .init(alloc);
    defer cif_aw.deinit();
    try struct_out.writeMmcif(&cif_aw.writer, loaded.entry_id, &det);
    try std.testing.expect(std.mem.indexOf(u8, cif_aw.written(), "_zpocket_meta.detector") != null);

    const bcif_bytes = try struct_out.encodeBcif(alloc, loaded.entry_id, &det);
    defer alloc.free(bcif_bytes);
    try std.testing.expect(commons.io.bcif.looksLike(bcif_bytes));

    // Vina, Boltz, MVSJ adapters
    if (r1.pockets.len > 0) {
        var vina_aw: std.Io.Writer.Allocating = .init(alloc);
        defer vina_aw.deinit();
        try adapters.writeVinaBox(&vina_aw.writer, r1.pockets[0], 4.0);
        try std.testing.expect(std.mem.indexOf(u8, vina_aw.written(), "center_x") != null);

        var boltz_aw: std.Io.Writer.Allocating = .init(alloc);
        defer boltz_aw.deinit();
        try adapters.writeBoltzPocketYaml(&boltz_aw.writer, r1.pockets[0], "L");
        try std.testing.expect(std.mem.indexOf(u8, boltz_aw.written(), "constraints:") != null);

        var mvsj_aw: std.Io.Writer.Allocating = .init(alloc);
        defer mvsj_aw.deinit();
        try adapters.writeMolViewSpec(&mvsj_aw.writer, "small.pdb", "pdb", r1.pockets, 5);
        try std.testing.expect(std.mem.indexOf(u8, mvsj_aw.written(), "MolViewSpec") != null or std.mem.indexOf(u8, mvsj_aw.written(), "metadata") != null);
    }
}
