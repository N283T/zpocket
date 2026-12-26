//! CLI driver and exporters for `zpocket inflate` (`ProbeInflate`).
//!
//! Subcommand:
//!   `zpocket inflate [options] <input.pdb|.cif|.mmcif|.bcif[.gz|.zst|.lz4]>`
//!
//! Exports:
//!   - Full structured JSON (default stdout or `-o <path>`)
//!   - JSONL (`--jsonl`: one line per ranked inflatable site)
//!   - Snappy Apache Parquet (`--parquet <path>`)
//!   - 3D volumetric `inflate_score` density map (`--mrc-inflate <path>`, `.mrc` or `.dx`)
//!   - Exact single-shot Directed-LRT + Top8000 Rotamer opened all-atom receptor mmCIF
//!     (`--export-opened-cif <path>`)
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
const electroneg = @import("../chem/electroneg.zig");
const loader = @import("../io/loader.zig");
const volume_out = @import("../io/volume_out.zig");
const adapters = @import("../io/adapters.zig");
const inflate = @import("../inflate/root.zig");

const inflate_usage_text =
    \\Usage: zpocket inflate [options] <input.pdb|.cif|.mmcif|.bcif[.gz|.zst|.lz4]>
    \\
    \\  ProbeInflate: Single-Shot Directed-LRT + Mechanics + Zero-MD Top8000
    \\  Side-Chain Rotamer Gate Cryptic Pocket Engine.
    \\
    \\Options:
    \\  --enm <kind>              Elastic network model: auto (default: pfanm <= 600 res,
    \\                            rtb > 600 res), pfanm, anm, rtb
    \\  --rtb-threshold <N>       Residue threshold for --enm auto -> rtb (default: 600)
    \\  --modes <K>               Lowest non-trivial modes for Leverage/DPA (default: 10)
    \\  --target-dr <A>           Target Directed-LRT radial opening in A (default: 1.5)
    \\  --ablation <mode>         Ablation mode: full (default), seeds, lrt, mechanics, rotamer
    \\  --leverage-weight <w>     Binding leverage mode weighting: thermal (default) or unit
    \\  --max-inflate-loci <N>    Top pre-ranked loci for single-shot physical inflation (default: 32)
    \\  --device <dev>            NMA compute device: auto (default), metal, cuda, cpu
    \\  --threads <N>             Worker threads for parallel locus inflation (default: auto)
    \\  --grid-spacing <A>        Voxel spacing for --mrc-inflate (default: 1.0)
    \\  --site <id>               1-based site ID for --export-vina/--export-boltz (default: 1)
    \\  -o, --output <path>       Write primary JSON/JSONL output to file (default: stdout)
    \\  --json                    Emit full JSON report (default)
    \\  --jsonl                   Emit newline-delimited JSON (one record per site)
    \\  --parquet <path>          Write Snappy Parquet table of ranked sites
    \\  --mrc-inflate <path>      Write 3D volumetric inflate_score density map (.mrc or .dx)
    \\  --export-opened-cif <p>   Export exact single-shot LRT+Rotamer opened mmCIF (top site)
    \\  --export-vina <path>      Write AutoDock Vina/GNINA box config (+4 A padding)
    \\  --export-boltz <path>     Write Boltz-2 pocket constraint YAML
    \\  --timing                  Print wall times to stderr
    \\  -h, --help                Show this help message
    \\
;

pub fn runInflateCli(allocator: Allocator, io: std.Io, raw_args: []const []const u8) !void {
    var input_path: ?[]const u8 = null;
    var output_path: ?[]const u8 = null;
    var parquet_path: ?[]const u8 = null;
    var mrc_inflate_path: ?[]const u8 = null;
    var opened_cif_path: ?[]const u8 = null;
    var vina_path: ?[]const u8 = null;
    var boltz_path: ?[]const u8 = null;
    var emit_jsonl = false;
    var show_timing = false;
    var selected_site_id: u32 = 1;
    var n_threads: u32 = 0;

    var ip: inflate.InflateParams = .{};

    var i: usize = 0;
    while (i < raw_args.len) : (i += 1) {
        const arg = raw_args[i];
        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            var buf: [4096]u8 = undefined;
            var w = std.Io.File.stdout().writerStreaming(io, &buf);
            try w.interface.writeAll(inflate_usage_text);
            try w.interface.flush();
            return;
        } else if (cli.eql(arg, "--enm")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --enm");
            ip.enm_kind = inflate.EnmKind.fromString(raw_args[i]) orelse
                cli.fatal("unknown --enm (expected auto, pfanm, anm, or rtb)");
        } else if (cli.eql(arg, "--rtb-threshold")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --rtb-threshold");
            ip.rtb_threshold = cli.parseU32(raw_args[i], "--rtb-threshold");
            if (ip.rtb_threshold == 0) cli.fatal("--rtb-threshold must be >= 1");
        } else if (cli.eql(arg, "--modes")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --modes");
            ip.n_modes = cli.parseU32(raw_args[i], "--modes");
            if (ip.n_modes == 0) cli.fatal("--modes must be >= 1");
        } else if (cli.eql(arg, "--target-dr")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --target-dr");
            ip.target_dr = cli.parseF64(raw_args[i], "--target-dr");
        } else if (cli.eql(arg, "--ablation")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --ablation");
            ip.ablation = inflate.AblationMode.fromString(raw_args[i]) orelse
                cli.fatal("unknown --ablation (expected full, seeds, lrt, mechanics, or rotamer)");
        } else if (cli.eql(arg, "--leverage-weight")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --leverage-weight");
            ip.leverage_weight = inflate.LeverageWeighting.parse(raw_args[i]) orelse
                cli.fatal("unknown --leverage-weight (expected thermal or unit)");
        } else if (cli.eql(arg, "--max-inflate-loci")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --max-inflate-loci");
            ip.top_inflate_loci = cli.parseU32(raw_args[i], "--max-inflate-loci");
        } else if (cli.eql(arg, "--device")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --device");
            ip.device = inflate.DeviceKind.parse(raw_args[i]) orelse
                cli.fatal("unknown --device (expected auto, metal, cuda, or cpu)");
        } else if (cli.eql(arg, "--threads")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --threads");
            n_threads = cli.parseU32(raw_args[i], "--threads");
            if (n_threads == 0) cli.fatal("--threads must be >= 1");
        } else if (cli.eql(arg, "--grid-spacing")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --grid-spacing");
            ip.volume_grid_spacing = cli.parseF64(raw_args[i], "--grid-spacing");
        } else if (cli.eql(arg, "--site")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --site");
            selected_site_id = cli.parseU32(raw_args[i], "--site");
            if (selected_site_id == 0) cli.fatal("--site must be >= 1");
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
        } else if (cli.eql(arg, "--mrc-inflate")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --mrc-inflate");
            mrc_inflate_path = raw_args[i];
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
            const msg = std.fmt.bufPrint(&msg_buf, "unknown option in inflate subcommand: {s}", .{arg}) catch "unknown option";
            cli.fatal(msg);
        } else {
            if (input_path != null) cli.fatal("unexpected positional argument in inflate subcommand");
            input_path = arg;
        }
    }

    const in_path = input_path orelse cli.fatal("missing input file for inflate subcommand");
    ip.n_threads = if (n_threads == 0) @intCast(std.Thread.getCpuCount() catch 1) else n_threads;
    ip.compute_volume_map = (mrc_inflate_path != null);
    ip.compute_opened_conformation = (opened_cif_path != null);
    ip.validate() catch cli.fatal("invalid inflate parameters");

    const t_total = cli.Timer.start(io);
    var t_stage = cli.Timer.start(io);

    var loaded = loader.loadFile(allocator, io, in_path, .{}) catch |err| {
        cli.stderrPrint("error: failed to load '{s}': {s}\n", .{ in_path, @errorName(err) });
        std.process.exit(1);
    };
    defer loaded.deinit();
    const ms_load = t_stage.elapsedMs();

    t_stage = cli.Timer.start(io);
    var result = inflate.runInflate(allocator, loaded.detectionView(), ip) catch |err| {
        cli.stderrPrint("error: ProbeInflate failed: {s}\n", .{@errorName(err)});
        std.process.exit(1);
    };
    defer result.deinit();
    const ms_inflate = t_stage.elapsedMs();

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
            try writeInflateJsonl(w, loaded.entry_id, &result);
        } else {
            try writeInflateJson(w, loaded.entry_id, &result, ip);
        }
        try w.flush();
    }

    // 2. Optional Snappy Parquet table.
    if (parquet_path) |pp| {
        const f = try std.Io.Dir.cwd().createFile(io, pp, .{});
        defer f.close(io);
        var buf: [65536]u8 = undefined;
        var fw = f.writerStreaming(io, &buf);
        try writeInflateParquet(allocator, &fw.interface, loaded.entry_id, result.sites);
        try fw.interface.flush();
    }

    // 3. Optional 3D volumetric `--mrc-inflate` density map (.mrc or .dx).
    if (result.volume_map) |vm| {
        if (mrc_inflate_path) |mp| {
            const f = try std.Io.Dir.cwd().createFile(io, mp, .{});
            defer f.close(io);
            var buf: [65536]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            if (std.ascii.endsWithIgnoreCase(mp, ".dx")) {
                try volume_out.writeScalarGridDx(allocator, &fw.interface, vm.grid.nx, vm.grid.ny, vm.grid.nz, vm.grid.origin, vm.grid.spacing, vm.inflate_density);
            } else {
                try volume_out.writeScalarGridMrc(
                    allocator,
                    &fw.interface,
                    vm.grid.nx,
                    vm.grid.ny,
                    vm.grid.nz,
                    .{ @floatCast(vm.grid.origin[0]), @floatCast(vm.grid.origin[1]), @floatCast(vm.grid.origin[2]) },
                    @floatCast(vm.grid.spacing),
                    vm.inflate_density,
                );
            }
            try fw.interface.flush();
        }
    }

    // 4. Optional opened-conformation mmCIF, Vina box, and Boltz-2 YAML exports.
    if (result.sites.len > 0) {
        if (opened_cif_path) |ocp| {
            if (result.top_opened) |*op| {
                const f = try std.Io.Dir.cwd().createFile(io, ocp, .{});
                defer f.close(io);
                var buf: [65536]u8 = undefined;
                var fw = f.writerStreaming(io, &buf);
                try writeOpenedInflateMmcif(&fw.interface, loaded.entry_id, loaded.detectionView(), op, result.sites[0]);
                try fw.interface.flush();
            }
        }
        const site_idx: usize = @min(@as(usize, selected_site_id - 1), result.sites.len - 1);
        const sel_site = &result.sites[site_idx];
        const pk = sel_site.toPocketCandidate();
        if (vina_path) |vp| {
            const f = try std.Io.Dir.cwd().createFile(io, vp, .{});
            defer f.close(io);
            var buf: [4096]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try adapters.writeVinaBox(&fw.interface, pk, 4.0);
            try fw.interface.flush();
        }
        if (boltz_path) |bp| {
            const f = try std.Io.Dir.cwd().createFile(io, bp, .{});
            defer f.close(io);
            var buf: [16384]u8 = undefined;
            var fw = f.writerStreaming(io, &buf);
            try adapters.writeBoltzPocketYaml(&fw.interface, pk, "L");
            try fw.interface.flush();
        }
    }

    const ms_out = t_stage.elapsedMs();
    if (show_timing) {
        cli.stderrPrint(
            "zpocket inflate timing: load={d:.1}ms inflate={d:.1}ms out={d:.1}ms total={d:.1}ms (sites={d}, res={d}, ablation={s}, device={s})\n",
            .{
                ms_load,
                ms_inflate,
                ms_out,
                t_total.elapsedMs(),
                result.sites.len,
                result.n_residues,
                result.ablation.name(),
                result.device_used.name(),
            },
        );
    }
}

/// Write full structured `zpocket inflate` JSON report.
pub fn writeInflateJson(
    writer: *std.Io.Writer,
    entry_id: []const u8,
    result: *const inflate.InflateResult,
    params: inflate.InflateParams,
) std.Io.Writer.Error!void {
    var jw = JsonWriter.init(writer);
    try jw.beginObject();
    try jw.fieldString("entry_id", entry_id);
    try jw.fieldString("enm", result.enm_kind.name());
    try jw.fieldString("device", result.device_used.name());
    try jw.fieldString("ablation", result.ablation.name());
    try jw.fieldString("leverage_weight", result.leverage_weight.name());
    try jw.fieldInt("n_residues", result.n_residues);
    try jw.fieldInt("n_modes_req", params.n_modes);
    try jw.fieldInt("n_modes_solved", result.n_modes_solved);
    try jw.fieldFloat("target_dr", params.target_dr);
    try jw.fieldInt("n_tetrahedra", result.n_tetrahedra);
    try jw.fieldInt("n_raw_spheres", result.n_raw_spheres);
    try jw.fieldInt("n_gatekeepers_indexed", result.n_gatekeepers_indexed);
    try jw.fieldInt("n_sites", result.sites.len);

    // Ranked inflatable sites.
    try jw.fieldKey("sites");
    try jw.beginArray();
    for (result.sites) |s| {
        try writeSiteObject(&jw, null, s);
    }
    try jw.endArray();

    // Per-residue profiles (direct CryptoBench / PocketMiner evaluation).
    try jw.fieldKey("residues");
    try jw.beginArray();
    for (result.residues) |r| {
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
        try jw.fieldFloat("inflate_score", r.inflate_score);
        try jw.fieldFloat("seed_score", r.seed_score);
        try jw.fieldFloat("lrt_score", r.lrt_score);
        try jw.fieldFloat("leverage_score", r.leverage_score);
        try jw.fieldFloat("dpa_score", r.dpa_score);
        try jw.fieldFloat("rotamer_score", r.rotamer_score);
        try jw.fieldFloat("hydro_gain_score", r.hydro_gain_score);
        try jw.fieldFloat("force_constant", r.force_constant);
        try jw.fieldFloat("nma_msf", r.nma_msf);
        try jw.fieldFloat("prs_effectiveness", r.prs_effectiveness);
        try jw.fieldFloat("prs_sensitivity", r.prs_sensitivity);
        try jw.fieldBool("is_gatekeeper", r.is_gatekeeper);
        try jw.endObject();
    }
    try jw.endArray();

    try jw.endObject();
    try jw.endLine();
}

/// Write JSONL (one flat record per ranked site).
pub fn writeInflateJsonl(
    writer: *std.Io.Writer,
    entry_id: []const u8,
    result: *const inflate.InflateResult,
) std.Io.Writer.Error!void {
    for (result.sites) |s| {
        var jw = JsonWriter.init(writer);
        try writeSiteObject(&jw, entry_id, s);
        try jw.endLine();
    }
}

fn writeSiteObject(
    jw: *JsonWriter,
    maybe_entry_id: ?[]const u8,
    s: inflate.InflateSite,
) std.Io.Writer.Error!void {
    try jw.beginObject();
    if (maybe_entry_id) |eid| try jw.fieldString("entry_id", eid);
    try jw.fieldInt("site_id", s.id);
    try jw.fieldInt("seed_id", s.seed_id);

    try jw.fieldKey("center");
    try jw.beginArray();
    try jw.writeFloat(s.center[0]);
    try jw.writeFloat(s.center[1]);
    try jw.writeFloat(s.center[2]);
    try jw.endArray();

    // Seed geometry
    try jw.fieldFloat("r0", s.r0);
    try jw.fieldFloat("r0_clear", s.r0_clear);
    try jw.fieldFloat("v0", s.v0);
    try jw.fieldInt("n_spheres", s.n_spheres);
    try jw.fieldFloat("enclosure", s.enclosure);
    try jw.fieldFloat("packing_defect", s.packing_defect);
    try jw.fieldInt("n_hydrophobic_atoms", s.n_hydrophobic_atoms);
    try jw.fieldFloat("apolar_fraction", s.apolar_fraction);

    // ENM mechanics
    try jw.fieldFloat("chi_open", s.chi_open);
    try jw.fieldFloat("min_elastic_energy", s.min_elastic_energy);
    try jw.fieldFloat("elastic_energy_dimless", s.elastic_energy_dimless);
    try jw.fieldFloat("coop_ratio", s.coop_ratio);
    try jw.fieldFloat("local_strain_ratio", s.local_strain_ratio);
    try jw.fieldInt("dominant_mode", s.dominant_mode);
    try jw.fieldFloat("dominant_mode_fraction", s.dominant_mode_fraction);
    try jw.fieldFloat("binding_leverage_unit", s.binding_leverage_unit);
    try jw.fieldFloat("binding_leverage_thermal", s.binding_leverage_thermal);
    try jw.fieldInt("n_occluded_pairs", s.n_occluded_pairs);
    try jw.fieldFloat("fast_dpa_entropy", s.fast_dpa_entropy);
    try jw.fieldInt("dpa_n_springs", s.dpa_n_springs);
    try jw.fieldFloat("wall_rigidity_mean", s.wall_rigidity_mean);
    try jw.fieldFloat("wall_rigidity_cv", s.wall_rigidity_cv);
    try jw.fieldFloat("prs_effectiveness", s.prs_effectiveness);
    try jw.fieldFloat("prs_sensitivity", s.prs_sensitivity);

    // Rotamer gate patch
    try jw.fieldInt("n_rotamer_gates", s.rotamer_patch.n_moves);
    try jw.fieldFloat("dE_rot", s.rotamer_patch.total_dE_rot);
    try jw.fieldFloat("dE_steric", s.rotamer_patch.total_dE_steric);
    try jw.fieldFloat("dr_rot", s.rotamer_patch.total_dr_rot);
    try jw.fieldFloat("dV_rot", s.rotamer_patch.total_dV_rot);
    try jw.fieldFloat("dSASA_hydro", s.rotamer_patch.total_dSASA_hydro);

    try jw.fieldKey("rotamer_gates");
    try jw.beginArray();
    for (s.rotamer_patch.slice()) |mv| {
        try jw.beginObject();
        try jw.fieldString("auth_asym_id", mv.residue.auth_asym_id.slice());
        try jw.fieldInt("auth_seq_id", mv.residue.auth_seq_id);
        try jw.fieldString("comp_id", mv.residue.comp_id.slice());
        try jw.fieldString("apo_rotamer", mv.apo_rotamer);
        try jw.fieldString("open_rotamer", mv.open_rotamer);
        try jw.fieldFloat("dE_rot", mv.dE_rot);
        try jw.fieldFloat("dE_steric", mv.dE_steric);
        try jw.fieldFloat("dr_rot", mv.dr_rot);
        try jw.fieldFloat("dV_rot", mv.dV_rot);
        try jw.fieldFloat("dSASA_hydro", mv.dSASA_hydro);
        try jw.endObject();
    }
    try jw.endArray();

    // Post-inflation physical probe evaluation
    try jw.fieldBool("physically_inflated", s.physically_inflated);
    try jw.fieldFloat("lrt_damping", s.lrt_damping);
    try jw.fieldFloat("v_apo_local", s.v_apo_local);
    try jw.fieldFloat("v_inflated", s.v_inflated);
    try jw.fieldFloat("dv_total", s.dv_total);
    try jw.fieldFloat("hydro_affinity_apo", s.hydro_affinity_apo);
    try jw.fieldFloat("hydro_affinity_inf", s.hydro_affinity_inf);
    try jw.fieldFloat("hydro_affinity_gain", s.hydro_affinity_gain);
    try jw.fieldFloat("helmholtz_affinity_inf", s.helmholtz_affinity_inf);
    try jw.fieldFloat("apolar_exposure_gain", s.apolar_exposure_gain);

    // Sub-scores & final score
    try jw.fieldFloat("seed_score", s.seed_score);
    try jw.fieldFloat("lrt_score", s.lrt_score);
    try jw.fieldFloat("leverage_score", s.leverage_score);
    try jw.fieldFloat("dpa_score", s.dpa_score);
    try jw.fieldFloat("rigidity_contrast_score", s.rigidity_contrast_score);
    try jw.fieldFloat("prs_score", s.prs_score);
    try jw.fieldFloat("rotamer_score", s.rotamer_score);
    try jw.fieldFloat("hydro_gain_score", s.hydro_gain_score);
    try jw.fieldFloat("inflate_score", s.inflate_score);

    try jw.fieldKey("lining_residues");
    try jw.beginArray();
    for (s.lining_residues) |lr| {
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

/// Write ranked `ProbeInflate` sites to a Snappy-compressed Apache Parquet table.
pub fn writeInflateParquet(
    allocator: Allocator,
    writer: *std.Io.Writer,
    entry_id: []const u8,
    sites: []const inflate.InflateSite,
) !void {
    const n = sites.len;
    const entry_ids = try allocator.alloc([]const u8, n);
    defer allocator.free(entry_ids);
    const site_ids = try allocator.alloc(i32, n);
    defer allocator.free(site_ids);
    const cxs = try allocator.alloc(f64, n);
    defer allocator.free(cxs);
    const cys = try allocator.alloc(f64, n);
    defer allocator.free(cys);
    const czs = try allocator.alloc(f64, n);
    defer allocator.free(czs);
    const r0s = try allocator.alloc(f64, n);
    defer allocator.free(r0s);
    const v0s = try allocator.alloc(f64, n);
    defer allocator.free(v0s);
    const encs = try allocator.alloc(f64, n);
    defer allocator.free(encs);
    const chis = try allocator.alloc(f64, n);
    defer allocator.free(chis);
    const emins = try allocator.alloc(f64, n);
    defer allocator.free(emins);
    const coops = try allocator.alloc(f64, n);
    defer allocator.free(coops);
    const lstrs = try allocator.alloc(f64, n);
    defer allocator.free(lstrs);
    const lev_us = try allocator.alloc(f64, n);
    defer allocator.free(lev_us);
    const lev_ts = try allocator.alloc(f64, n);
    defer allocator.free(lev_ts);
    const dpas = try allocator.alloc(f64, n);
    defer allocator.free(dpas);
    const kcvs = try allocator.alloc(f64, n);
    defer allocator.free(kcvs);
    const prss = try allocator.alloc(f64, n);
    defer allocator.free(prss);
    const derots = try allocator.alloc(f64, n);
    defer allocator.free(derots);
    const drrots = try allocator.alloc(f64, n);
    defer allocator.free(drrots);
    const dvrots = try allocator.alloc(f64, n);
    defer allocator.free(dvrots);
    const vinfs = try allocator.alloc(f64, n);
    defer allocator.free(vinfs);
    const dvtots = try allocator.alloc(f64, n);
    defer allocator.free(dvtots);
    const s_seed = try allocator.alloc(f64, n);
    defer allocator.free(s_seed);
    const s_lrt = try allocator.alloc(f64, n);
    defer allocator.free(s_lrt);
    const s_lev = try allocator.alloc(f64, n);
    defer allocator.free(s_lev);
    const s_dpa = try allocator.alloc(f64, n);
    defer allocator.free(s_dpa);
    const s_rot = try allocator.alloc(f64, n);
    defer allocator.free(s_rot);
    const s_hyd = try allocator.alloc(f64, n);
    defer allocator.free(s_hyd);
    const s_inf = try allocator.alloc(f64, n);
    defer allocator.free(s_inf);

    for (sites, 0..) |s, i| {
        entry_ids[i] = entry_id;
        site_ids[i] = @intCast(s.id);
        cxs[i] = s.center[0];
        cys[i] = s.center[1];
        czs[i] = s.center[2];
        r0s[i] = s.r0;
        v0s[i] = s.v0;
        encs[i] = s.enclosure;
        chis[i] = s.chi_open;
        emins[i] = s.min_elastic_energy;
        coops[i] = s.coop_ratio;
        lstrs[i] = s.local_strain_ratio;
        lev_us[i] = s.binding_leverage_unit;
        lev_ts[i] = s.binding_leverage_thermal;
        dpas[i] = s.fast_dpa_entropy;
        kcvs[i] = s.wall_rigidity_cv;
        prss[i] = s.prs_effectiveness;
        derots[i] = s.rotamer_patch.total_dE_rot;
        drrots[i] = s.rotamer_patch.total_dr_rot;
        dvrots[i] = s.rotamer_patch.total_dV_rot;
        vinfs[i] = s.v_inflated;
        dvtots[i] = s.dv_total;
        s_seed[i] = s.seed_score;
        s_lrt[i] = s.lrt_score;
        s_lev[i] = s.leverage_score;
        s_dpa[i] = s.dpa_score;
        s_rot[i] = s.rotamer_score;
        s_hyd[i] = s.hydro_gain_score;
        s_inf[i] = s.inflate_score;
    }

    const cols = [_]pq_writer.ColumnSpec{
        .{ .name = "entry_id", .values = .{ .string = entry_ids } },
        .{ .name = "site_id", .values = .{ .int32 = site_ids } },
        .{ .name = "center_x", .values = .{ .double = cxs } },
        .{ .name = "center_y", .values = .{ .double = cys } },
        .{ .name = "center_z", .values = .{ .double = czs } },
        .{ .name = "r0", .values = .{ .double = r0s } },
        .{ .name = "v0", .values = .{ .double = v0s } },
        .{ .name = "enclosure", .values = .{ .double = encs } },
        .{ .name = "chi_open", .values = .{ .double = chis } },
        .{ .name = "min_elastic_energy", .values = .{ .double = emins } },
        .{ .name = "coop_ratio", .values = .{ .double = coops } },
        .{ .name = "local_strain_ratio", .values = .{ .double = lstrs } },
        .{ .name = "binding_leverage_unit", .values = .{ .double = lev_us } },
        .{ .name = "binding_leverage_thermal", .values = .{ .double = lev_ts } },
        .{ .name = "fast_dpa_entropy", .values = .{ .double = dpas } },
        .{ .name = "wall_rigidity_cv", .values = .{ .double = kcvs } },
        .{ .name = "prs_effectiveness", .values = .{ .double = prss } },
        .{ .name = "dE_rot", .values = .{ .double = derots } },
        .{ .name = "dr_rot", .values = .{ .double = drrots } },
        .{ .name = "dV_rot", .values = .{ .double = dvrots } },
        .{ .name = "v_inflated", .values = .{ .double = vinfs } },
        .{ .name = "dv_total", .values = .{ .double = dvtots } },
        .{ .name = "seed_score", .values = .{ .double = s_seed } },
        .{ .name = "lrt_score", .values = .{ .double = s_lrt } },
        .{ .name = "leverage_score", .values = .{ .double = s_lev } },
        .{ .name = "dpa_score", .values = .{ .double = s_dpa } },
        .{ .name = "rotamer_score", .values = .{ .double = s_rot } },
        .{ .name = "hydro_gain_score", .values = .{ .double = s_hyd } },
        .{ .name = "inflate_score", .values = .{ .double = s_inf } },
    };

    try pq_writer.writeTable(allocator, writer, &cols, .{
        .codec = .snappy,
        .created_by = "zpocket inflate 0.2.0",
    });
}

/// Export the exact single-shot Directed-LRT + Rotamer opened all-atom receptor conformation
/// as a valid standard mmCIF structure (`_atom_site` + `_zpocket_inflate_meta`).
pub fn writeOpenedInflateMmcif(
    writer: *std.Io.Writer,
    entry_id: []const u8,
    base_view: sv.StructureView,
    opened: *const inflate.OpenedConformation,
    site: inflate.InflateSite,
) std.Io.Writer.Error!void {
    var cw = CifWriter.init(writer);
    const block_id = if (entry_id.len > 0) entry_id else "ZPO_INFLATE";
    try cw.writeDataBlock(block_id);
    try cw.writePair("_entry.id", block_id);

    var bufs: [8][32]u8 = undefined;
    try cw.writePair("_zpocket_inflate_meta.site_id", fmtInt(&bufs[0], site.id));
    try cw.writePair("_zpocket_inflate_meta.inflate_score", fmtF64(&bufs[1], site.inflate_score, 4));
    try cw.writePair("_zpocket_inflate_meta.lrt_damping", fmtF64(&bufs[2], opened.lrt_damping, 4));
    try cw.writePair("_zpocket_inflate_meta.n_rotamer_gates", fmtInt(&bufs[3], opened.n_rotamer_gates));
    try cw.writePair("_zpocket_inflate_meta.dv_total", fmtF64(&bufs[4], site.dv_total, 2));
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
            fmtF64(&bufs[2], opened.x[i], 3),
            fmtF64(&bufs[3], opened.y[i], 3),
            fmtF64(&bufs[4], opened.z[i], 3),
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

test "inflate app: bit-identical JSON across threads 1 vs 8, all I0..I4 ablations, and valid Parquet/MRC/mmCIF/Vina/Boltz" {
    const alloc = std.testing.allocator;
    var loaded = loader.loadFile(alloc, std.testing.io, "test_data/mini_bench/small.pdb", .{}) catch return error.SkipZigTest;
    defer loaded.deinit();

    const p1 = inflate.InflateParams{
        .enm_kind = .pfanm,
        .n_modes = 10,
        .target_dr = 1.5,
        .ablation = .full,
        .leverage_weight = .unit,
        .device = .cpu,
        .n_threads = 1,
        .compute_volume_map = true,
        .volume_grid_spacing = 1.5,
    };
    var p8 = p1;
    p8.n_threads = 8;

    var r1 = try inflate.runInflate(alloc, loaded.detectionView(), p1);
    defer r1.deinit();
    var r8 = try inflate.runInflate(alloc, loaded.detectionView(), p8);
    defer r8.deinit();

    // 1. Bit-identical JSON across threads 1 vs 8.
    var aw1: std.Io.Writer.Allocating = .init(alloc);
    defer aw1.deinit();
    try writeInflateJson(&aw1.writer, loaded.entry_id, &r1, p1);

    var aw8: std.Io.Writer.Allocating = .init(alloc);
    defer aw8.deinit();
    try writeInflateJson(&aw8.writer, loaded.entry_id, &r8, p8);

    try std.testing.expectEqualStrings(aw1.written(), aw8.written());

    // Valid JSON parse.
    var parsed_json = try std.json.parseFromSlice(std.json.Value, alloc, aw1.written(), .{});
    defer parsed_json.deinit();
    try std.testing.expect(parsed_json.value.object.get("sites") != null);
    try std.testing.expect(parsed_json.value.object.get("residues") != null);

    // 2. Valid Parquet round-trip.
    var pq_aw: std.Io.Writer.Allocating = .init(alloc);
    defer pq_aw.deinit();
    try writeInflateParquet(alloc, &pq_aw.writer, loaded.entry_id, r1.sites);
    var pf = try commons.io.parquet.ParquetFile.openSlice(alloc, pq_aw.written());
    defer pf.deinit();
    try std.testing.expectEqual(r1.sites.len, pf.numRows());

    // 3. Valid MRC2014 round-trip.
    const vm = r1.volume_map.?;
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
        vm.inflate_density,
    );
    var parsed_mrc = try commons.io.grid.mrc.parseAsF32(alloc, mrc_aw.written());
    defer parsed_mrc.deinit();
    try std.testing.expectEqual(vm.grid.nx, parsed_mrc.header.nx);

    // 4. Valid opened-mmCIF, Vina, and Boltz round-trips.
    if (r1.sites.len > 0) {
        var cif_aw: std.Io.Writer.Allocating = .init(alloc);
        defer cif_aw.deinit();
        try writeOpenedInflateMmcif(&cif_aw.writer, loaded.entry_id, loaded.detectionView(), &r1.top_opened.?, r1.sites[0]);
        var reloaded = try loader.loadBytes(alloc, "opened_inflate.cif", cif_aw.written(), .{});
        defer reloaded.deinit();
        try std.testing.expectEqual(loaded.detectionView().atomCount(), reloaded.detectionView().atomCount());

        var vina_aw: std.Io.Writer.Allocating = .init(alloc);
        defer vina_aw.deinit();
        try adapters.writeVinaBox(&vina_aw.writer, r1.sites[0].toPocketCandidate(), 4.0);
        try std.testing.expect(std.mem.indexOf(u8, vina_aw.written(), "center_x") != null);

        var boltz_aw: std.Io.Writer.Allocating = .init(alloc);
        defer boltz_aw.deinit();
        try adapters.writeBoltzPocketYaml(&boltz_aw.writer, r1.sites[0].toPocketCandidate(), "L");
        try std.testing.expect(std.mem.indexOf(u8, boltz_aw.written(), "constraints:") != null);
    }

    // 5. All I0..I4 ablations and thermal leverage weighting execute cleanly.
    for ([_]inflate.AblationMode{ .seeds, .lrt, .mechanics, .rotamer }) |ab| {
        var pa = p1;
        pa.ablation = ab;
        pa.compute_volume_map = false;
        pa.leverage_weight = .thermal;
        var ra = try inflate.runInflate(alloc, loaded.detectionView(), pa);
        defer ra.deinit();
        try std.testing.expectEqual(ab, ra.ablation);
    }
}
