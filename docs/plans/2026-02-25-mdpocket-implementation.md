# mdpocket Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Add `zpocket md` subcommand for MD trajectory pocket detection with JSON Lines + CSV output.

**Architecture:** Extend the batch processing pattern — sequential frame loop calling `pipeline.detectPockets()` per frame. Trajectory readers (XTC/DCD) copied from freesasa-zig. Topology PDB parsed once, coordinates updated per frame.

**Tech Stack:** Zig 0.15.2, existing zpocket pipeline, freesasa-zig XTC/DCD readers.

---

### Task 1: Copy XTC reader from freesasa-zig

**Files:**
- Create: `src/xtc.zig`

**Step 1: Copy the XTC reader**

Copy `/Users/nagaet/freesasa-zig/src/xtc.zig` to `src/xtc.zig`. This is a self-contained XTC
trajectory reader with XDR decoding and 3D coordinate decompression.

Adjust the import if freesasa-zig uses any project-specific modules (it shouldn't — the reader is
standalone using only `std`).

**Step 2: Verify it compiles**

Run: `zig build test --zig-lib-dir $(zig env | grep lib_dir | cut -d'"' -f4) 2>&1 | head -20`

If there are compile errors from xtc.zig, fix them. The reader should only depend on `std`.

**Step 3: Commit**

```bash
git add src/xtc.zig
git commit -m "feat: add XTC trajectory reader (from freesasa-zig)"
```

---

### Task 2: Copy DCD reader from freesasa-zig

**Files:**
- Create: `src/dcd.zig`

**Step 1: Copy the DCD reader**

Copy `/Users/nagaet/freesasa-zig/src/dcd.zig` to `src/dcd.zig`. Self-contained DCD reader with
Fortran record parsing and endianness auto-detection.

**Step 2: Verify it compiles**

Run: `zig build test 2>&1 | head -20`

**Step 3: Commit**

```bash
git add src/dcd.zig
git commit -m "feat: add DCD trajectory reader (from freesasa-zig)"
```

---

### Task 3: Register new modules in root.zig

**Files:**
- Modify: `src/root.zig:26-28` (add before CLI modules comment)

**Step 1: Add module exports**

After `pub const cif_tokenizer = @import("cif_tokenizer.zig");` (line 25), add:

```zig
pub const xtc = @import("xtc.zig");
pub const dcd = @import("dcd.zig");
```

After the batch line (line 28), add:

```zig
pub const mdpocket = @import("mdpocket.zig");
pub const csv_writer = @import("csv_writer.zig");
```

In the test block, add:

```zig
    _ = xtc;
    _ = dcd;
    _ = mdpocket;
    _ = csv_writer;
```

**Note:** Don't do this step until mdpocket.zig and csv_writer.zig exist (Task 6+). Register
xtc and dcd now, mdpocket and csv_writer later.

**Step 2: Verify it compiles**

Run: `zig build test 2>&1 | head -20`

**Step 3: Commit**

```bash
git add src/root.zig
git commit -m "feat: register xtc and dcd modules in root.zig"
```

---

### Task 4: Create CSV writer module

**Files:**
- Create: `src/csv_writer.zig`

**Step 1: Write tests for CSV writer**

```zig
//! CSV writer for mdpocket per-frame descriptor output.
//!
//! Writes a header row followed by one row per pocket per frame.
//! Columns: frame, pocket_rank, score, drug_score, volume, n_alpha_spheres,
//! mean_alpha_radius, alpha_density, mean_local_hyd_density, polarity_score,
//! apolar_sasa, polar_sasa

const std = @import("std");
const types = @import("types.zig");

/// CSV column header (written once at the start).
const csv_header = "frame,pocket_rank,score,drug_score,volume,n_alpha_spheres," ++
    "mean_alpha_radius,alpha_density,mean_local_hyd_density,polarity_score," ++
    "surf_apol_vdw14,surf_pol_vdw14\n";

/// Write CSV header row.
pub fn writeHeader(writer: *std.io.Writer) !void {
    try writer.writeAll(csv_header);
}

/// Write one CSV row per pocket for a given frame.
pub fn writeFrameRows(
    writer: *std.io.Writer,
    frame_idx: u32,
    pockets: []const types.Pocket,
) !void {
    for (pockets, 0..) |pocket, rank| {
        try writer.print("{d},{d},", .{ frame_idx, rank + 1 });
        try writer.print("{d:.4},{d:.4},", .{ pocket.score, pocket.drug_score });
        if (pocket.descriptors) |desc| {
            try writer.print("{d:.2},{d},{d:.4},{d:.4},{d:.4},{d},", .{
                desc.volume,
                @as(u64, pocket.sphere_indices.len),
                desc.mean_alpha_radius,
                desc.alpha_density,
                desc.mean_local_hyd_density,
                desc.polarity_score,
            });
            try writer.print("{d:.2},{d:.2}\n", .{
                desc.surf_apol_vdw14,
                desc.surf_pol_vdw14,
            });
        } else {
            // No descriptors — fill with zeros.
            try writer.print("0,{d},0,0,0,0,0,0\n", .{
                @as(u64, pocket.sphere_indices.len),
            });
        }
    }
}

// ===== Tests =====

test "writeHeader: produces correct header line" {
    var out: std.io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeHeader(&out.writer);

    const result = out.written();
    try std.testing.expect(std.mem.startsWith(u8, result, "frame,pocket_rank,"));
    try std.testing.expect(result[result.len - 1] == '\n');
}

test "writeFrameRows: empty pockets produces no rows" {
    var out: std.io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeFrameRows(&out.writer, 0, &.{});

    try std.testing.expectEqualStrings("", out.written());
}

test "writeFrameRows: single pocket with descriptors" {
    var out: std.io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    const desc = types.Descriptors{
        .volume = 100.5,
        .mean_alpha_radius = 4.2,
        .alpha_density = 0.8,
        .max_alpha_distance = 10.0,
        .mean_local_hyd_density = 15.3,
        .hydrophobicity_score = 2.0,
        .volume_score = 1.0,
        .polarity_score = 3,
        .charge_score = 0,
        .prop_polar_atoms = 0.5,
        .prop_apolar_alpha = 0.6,
        .flexibility = 0.3,
        .surf_pol_vdw22 = 50.0,
        .surf_apol_vdw22 = 80.0,
        .surf_vdw22 = 130.0,
        .surf_pol_vdw14 = 40.0,
        .surf_apol_vdw14 = 60.0,
        .surf_vdw14 = 100.0,
        .aa_composition = [_]u32{0} ** 20,
    };
    var indices = [_]u32{ 0, 1, 2 };
    const pockets = [_]types.Pocket{.{
        .sphere_indices = &indices,
        .score = 0.75,
        .drug_score = 0.88,
        .center = .{ 1.0, 2.0, 3.0 },
        .n_alpha_apol = 2,
        .n_alpha_pol = 1,
        .descriptors = desc,
    }};

    try writeFrameRows(&out.writer, 5, &pockets);

    const result = out.written();
    // Should start with frame index.
    try std.testing.expect(std.mem.startsWith(u8, result, "5,1,"));
    // Should end with newline.
    try std.testing.expect(result[result.len - 1] == '\n');
    // Should contain volume.
    try std.testing.expect(std.mem.indexOf(u8, result, "100.50") != null);
}

test "writeFrameRows: pocket without descriptors uses zeros" {
    var out: std.io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    var indices = [_]u32{0};
    const pockets = [_]types.Pocket{.{
        .sphere_indices = &indices,
        .score = 0.5,
        .drug_score = 0.6,
        .center = .{ 0.0, 0.0, 0.0 },
        .n_alpha_apol = 1,
        .n_alpha_pol = 0,
        .descriptors = null,
    }};

    try writeFrameRows(&out.writer, 0, &pockets);

    const result = out.written();
    try std.testing.expect(std.mem.startsWith(u8, result, "0,1,"));
}
```

**Step 2: Run tests to verify they pass**

Run: `zig build test 2>&1 | grep -E "(csv_writer|PASS|FAIL)" | head -10`

**Step 3: Commit**

```bash
git add src/csv_writer.zig
git commit -m "feat: add CSV writer for mdpocket descriptor table"
```

---

### Task 5: Add writeMdLine and writeMdError to json_writer.zig

**Files:**
- Modify: `src/json_writer.zig` (add after writeBatchError, line ~184)

**Step 1: Write tests for MD JSON Lines**

Add at the end of json_writer.zig (before the closing `}`):

```zig
/// Write a single MD frame result as one JSON line.
///
/// Trajectory mode: `{"frame":N,"step":S,"time":T,"n_pockets":P,"pockets":[...]}\n`
pub fn writeMdLine(
    writer: *std.io.Writer,
    frame_idx: u32,
    step: i32,
    time: f32,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
) !void {
    var jw: std.json.Stringify = .{ .writer = writer };

    try jw.beginObject();

    try jw.objectField("frame");
    try jw.write(@as(u64, frame_idx));

    try jw.objectField("step");
    try jw.write(@as(i64, step));

    try jw.objectField("time");
    try jw.write(time);

    try jw.objectField("n_pockets");
    try jw.write(@as(u64, pockets.len));

    try jw.objectField("pockets");
    try writePocketsArray(&jw, pockets, spheres);

    try jw.endObject();
    try writer.writeByte('\n');
}

/// Write a single MD frame result for PDB list mode (includes file path instead of step/time).
///
/// PDB list mode: `{"frame":N,"file":"path","n_pockets":P,"pockets":[...]}\n`
pub fn writeMdListLine(
    writer: *std.io.Writer,
    frame_idx: u32,
    file_path: []const u8,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
) !void {
    var jw: std.json.Stringify = .{ .writer = writer };

    try jw.beginObject();

    try jw.objectField("frame");
    try jw.write(@as(u64, frame_idx));

    try jw.objectField("file");
    try jw.write(file_path);

    try jw.objectField("n_pockets");
    try jw.write(@as(u64, pockets.len));

    try jw.objectField("pockets");
    try writePocketsArray(&jw, pockets, spheres);

    try jw.endObject();
    try writer.writeByte('\n');
}

/// Write an MD frame error as one JSON line.
///
/// `{"frame":N,"file":"path","error":"message"}\n`
pub fn writeMdError(
    writer: *std.io.Writer,
    frame_idx: u32,
    file_path: []const u8,
    error_msg: []const u8,
) !void {
    var jw: std.json.Stringify = .{ .writer = writer };

    try jw.beginObject();

    try jw.objectField("frame");
    try jw.write(@as(u64, frame_idx));

    try jw.objectField("file");
    try jw.write(file_path);

    try jw.objectField("error");
    try jw.write(error_msg);

    try jw.endObject();
    try writer.writeByte('\n');
}
```

Tests:

```zig
test "writeMdLine: produces valid JSON with frame, step, time" {
    var out: std.io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeMdLine(&out.writer, 3, 300, 3.0, &.{}, &.{});

    const result = out.written();
    try std.testing.expect(result[result.len - 1] == '\n');

    const line = std.mem.trimRight(u8, result, "\n");
    const reparsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, line, .{});
    defer reparsed.deinit();

    const obj = reparsed.value.object;
    try std.testing.expectEqual(@as(i64, 3), obj.get("frame").?.integer);
    try std.testing.expectEqual(@as(i64, 300), obj.get("step").?.integer);
    try std.testing.expectEqual(@as(i64, 0), obj.get("n_pockets").?.integer);
    try std.testing.expect(obj.get("time") != null);
    try std.testing.expect(obj.get("pockets") != null);
}

test "writeMdListLine: produces valid JSON with frame and file" {
    var out: std.io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeMdListLine(&out.writer, 1, "frame_001.pdb", &.{}, &.{});

    const result = out.written();
    const line = std.mem.trimRight(u8, result, "\n");
    const reparsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, line, .{});
    defer reparsed.deinit();

    const obj = reparsed.value.object;
    try std.testing.expectEqual(@as(i64, 1), obj.get("frame").?.integer);
    try std.testing.expectEqualStrings("frame_001.pdb", obj.get("file").?.string);
    try std.testing.expect(obj.get("pockets") != null);
}

test "writeMdError: produces valid JSON with frame, file, and error" {
    var out: std.io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeMdError(&out.writer, 5, "bad.pdb", "parse error");

    const result = out.written();
    const line = std.mem.trimRight(u8, result, "\n");
    const reparsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, line, .{});
    defer reparsed.deinit();

    const obj = reparsed.value.object;
    try std.testing.expectEqual(@as(i64, 5), obj.get("frame").?.integer);
    try std.testing.expectEqualStrings("bad.pdb", obj.get("file").?.string);
    try std.testing.expectEqualStrings("parse error", obj.get("error").?.string);
    try std.testing.expect(obj.get("pockets") == null);
}
```

**Step 2: Run tests**

Run: `zig build test 2>&1 | grep -E "(json_writer|PASS|FAIL)" | head -10`

**Step 3: Commit**

```bash
git add src/json_writer.zig
git commit -m "feat: add MD-specific JSON Lines writers (writeMdLine, writeMdListLine, writeMdError)"
```

---

### Task 6: Create mdpocket.zig — CLI parsing and frame loop

This is the main module. It handles:
1. CLI arg parsing for the `md` subcommand
2. Two input modes: trajectory (-t) and PDB list (--list)
3. Frame iteration loop calling `pipeline.detectPockets()` per frame
4. JSON Lines output (mandatory) + CSV output (optional)

**Files:**
- Create: `src/mdpocket.zig`

**Step 1: Create the module**

```zig
//! MD trajectory pocket detection mode for zpocket.
//!
//! Processes molecular dynamics trajectory frames (XTC/DCD) or pre-aligned PDB
//! lists, detecting pockets per frame. Outputs JSON Lines (one line per frame)
//! and an optional CSV descriptor table.
//!
//! Usage:
//!   zpocket md [options] -t <trajectory.xtc|.dcd> <topology.pdb>
//!   zpocket md [options] --list <pdb_list.txt>

const std = @import("std");
const zpocket = @import("root.zig");
const cli = @import("cli.zig");
const types = @import("types.zig");
const csv_writer = @import("csv_writer.zig");
const xtc = @import("xtc.zig");
const dcd = @import("dcd.zig");

pub const MdParams = struct {
    pipeline_params: types.PipelineParams = .{},
    output_path: ?[]const u8 = null, // JSON Lines output (null = stdout)
    csv_path: ?[]const u8 = null, // CSV descriptor table (null = disabled)
    traj_path: ?[]const u8 = null, // Trajectory file path
    topology_path: ?[]const u8 = null, // Topology PDB path
    list_path: ?[]const u8 = null, // PDB list file path
    stride: u32 = 1,
    start_frame: u32 = 0,
    end_frame: ?u32 = null,
};

/// Supported trajectory formats.
const TrajectoryFormat = enum { xtc_fmt, dcd_fmt };

const md_usage_text =
    \\Usage: zpocket md [options] -t <trajectory.xtc|.dcd> <topology.pdb>
    \\       zpocket md [options] --list <pdb_list.txt>
    \\
    \\  Detect pockets across MD trajectory frames.
    \\
    \\Input modes:
    \\  -t <path> <topology.pdb>  Trajectory file (XTC or DCD) + topology PDB
    \\  --list <path>             PDB file list (one path per line, # comments)
    \\
    \\Output options:
    \\  -o, --output <path>       JSON Lines output file (default: stdout)
    \\  --csv <path>              CSV descriptor table output
    \\
    \\Frame filtering:
    \\  --stride <N>              Process every Nth frame (default: 1)
    \\  --start <N>               Start frame index (default: 0)
    \\  --end <N>                 End frame index (default: last)
    \\
    \\Pipeline options:
    \\  -m, --min-radius <f64>    Min alpha sphere radius (default: 3.4)
    \\  -M, --max-radius <f64>    Max alpha sphere radius (default: 6.2)
    \\  -d, --distance <f64>      Clustering distance (default: 2.4)
    \\  -n, --min-spheres <u32>   Min spheres per pocket (default: 15)
    \\  -h, --help                Show this help message
    \\
;

/// Entry point for `zpocket md ...`. Parses MD-specific args and runs the frame loop.
pub fn runMd(allocator: std.mem.Allocator, raw_args: []const []const u8) !void {
    var params = MdParams{};
    var positional = std.ArrayListUnmanaged([]const u8){};
    defer positional.deinit(allocator);

    var i: usize = 0;
    while (i < raw_args.len) : (i += 1) {
        const arg = raw_args[i];

        if (cli.eql(arg, "-h") or cli.eql(arg, "--help")) {
            try printMdUsage();
            return;
        } else if (cli.eql(arg, "-t")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -t");
            params.traj_path = raw_args[i];
        } else if (cli.eql(arg, "--list")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --list");
            params.list_path = raw_args[i];
        } else if (cli.eql(arg, "-o") or cli.eql(arg, "--output")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -o/--output");
            params.output_path = raw_args[i];
        } else if (cli.eql(arg, "--csv")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --csv");
            params.csv_path = raw_args[i];
        } else if (cli.eql(arg, "--stride")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --stride");
            params.stride = cli.parseU32(raw_args[i], "--stride");
            if (params.stride == 0) cli.fatal("--stride must be >= 1");
        } else if (cli.eql(arg, "--start")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --start");
            params.start_frame = cli.parseU32(raw_args[i], "--start");
        } else if (cli.eql(arg, "--end")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for --end");
            params.end_frame = cli.parseU32(raw_args[i], "--end");
        } else if (cli.eql(arg, "-m") or cli.eql(arg, "--min-radius")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -m/--min-radius");
            params.pipeline_params.min_alpha_radius = cli.parseF64(raw_args[i], "-m/--min-radius");
        } else if (cli.eql(arg, "-M") or cli.eql(arg, "--max-radius")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -M/--max-radius");
            params.pipeline_params.max_alpha_radius = cli.parseF64(raw_args[i], "-M/--max-radius");
        } else if (cli.eql(arg, "-d") or cli.eql(arg, "--distance")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -d/--distance");
            params.pipeline_params.clustering_distance = cli.parseF64(raw_args[i], "-d/--distance");
        } else if (cli.eql(arg, "-n") or cli.eql(arg, "--min-spheres")) {
            i += 1;
            if (i >= raw_args.len) cli.fatal("missing argument for -n/--min-spheres");
            params.pipeline_params.min_spheres_per_pocket = cli.parseU32(raw_args[i], "-n/--min-spheres");
        } else if (arg.len > 0 and arg[0] == '-') {
            var msg_buf: [256]u8 = undefined;
            const msg = std.fmt.bufPrint(&msg_buf, "unknown option: {s}", .{arg}) catch "unknown option";
            cli.fatal(msg);
        } else {
            try positional.append(allocator, arg);
        }
    }

    // Validate pipeline parameters.
    params.pipeline_params.validate() catch |err| {
        var buf: [256]u8 = undefined;
        const msg = std.fmt.bufPrint(&buf, "invalid parameters: {s}", .{@errorName(err)}) catch "invalid parameters";
        cli.fatal(msg);
    };

    // Validate input mode: exactly one of -t or --list must be specified.
    if (params.traj_path != null and params.list_path != null) {
        cli.fatal("cannot use both -t and --list");
    }
    if (params.traj_path == null and params.list_path == null) {
        cli.fatal("must specify either -t <trajectory> <topology> or --list <pdb_list>");
    }

    if (params.traj_path != null) {
        // Trajectory mode: first positional arg is topology PDB.
        if (positional.items.len == 0) {
            cli.fatal("missing topology PDB file (positional argument after -t <trajectory>)");
        }
        if (positional.items.len > 1) {
            cli.fatal("unexpected extra arguments after topology PDB");
        }
        params.topology_path = positional.items[0];
        try runTrajectoryMode(allocator, params);
    } else {
        // PDB list mode.
        if (positional.items.len > 0) {
            cli.fatal("unexpected positional arguments with --list");
        }
        try runListMode(allocator, params);
    }
}

/// Detect trajectory format from file extension.
fn detectTrajectoryFormat(path: []const u8) ?TrajectoryFormat {
    if (std.mem.endsWith(u8, path, ".xtc") or std.mem.endsWith(u8, path, ".XTC")) return .xtc_fmt;
    if (std.mem.endsWith(u8, path, ".dcd") or std.mem.endsWith(u8, path, ".DCD")) return .dcd_fmt;
    return null;
}

/// Update AtomData coordinates from a trajectory frame.
/// XTC coords are in nanometers (scale = 10.0), DCD in Angstroms (scale = 1.0).
fn updateCoordinates(atoms_x: []f64, atoms_y: []f64, atoms_z: []f64, coords: []const f32, scale: f64) void {
    const natoms = atoms_x.len;
    for (0..natoms) |j| {
        atoms_x[j] = @as(f64, coords[j * 3 + 0]) * scale;
        atoms_y[j] = @as(f64, coords[j * 3 + 1]) * scale;
        atoms_z[j] = @as(f64, coords[j * 3 + 2]) * scale;
    }
}

/// Check if a frame index passes the stride/start/end filter.
fn shouldProcessFrame(frame_idx: u32, params: MdParams) bool {
    if (frame_idx < params.start_frame) return false;
    if (params.end_frame) |end| {
        if (frame_idx > end) return false;
    }
    return (frame_idx - params.start_frame) % params.stride == 0;
}

/// Trajectory mode: topology PDB + XTC/DCD trajectory.
fn runTrajectoryMode(allocator: std.mem.Allocator, params: MdParams) !void {
    const traj_path = params.traj_path.?;
    const topo_path = params.topology_path.?;

    // Detect trajectory format.
    const traj_fmt = detectTrajectoryFormat(traj_path) orelse {
        cli.stderrPrint("error: unsupported trajectory format for '{s}' (use .xtc or .dcd)\n", .{traj_path});
        std.process.exit(1);
    };

    // Read topology PDB.
    const topo_bytes = std.fs.cwd().readFileAlloc(allocator, topo_path, 256 * 1024 * 1024) catch |err| {
        cli.stderrPrint("error: cannot read topology '{s}': {s}\n", .{ topo_path, @errorName(err) });
        std.process.exit(1);
    };
    defer allocator.free(topo_bytes);

    var atoms = zpocket.pdb_reader.parsePdbAtomData(allocator, topo_bytes) catch |err| {
        cli.stderrPrint("error: failed to parse topology PDB '{s}': {s}\n", .{ topo_path, @errorName(err) });
        std.process.exit(1);
    };
    defer atoms.deinit();

    const natoms = atoms.atomCount();

    // Open output writers.
    const out_file: ?std.fs.File = if (params.output_path) |path|
        std.fs.cwd().createFile(path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create output '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (out_file) |f| f.close();

    const raw_out = out_file orelse std.fs.File.stdout();
    var out_buf: [65536]u8 = undefined;
    var writer = raw_out.writer(&out_buf);
    const w = &writer.interface;

    // Optional CSV output.
    const csv_file: ?std.fs.File = if (params.csv_path) |path|
        std.fs.cwd().createFile(path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create CSV '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (csv_file) |f| f.close();

    var csv_buf: [16384]u8 = undefined;
    var csv_w_storage = if (csv_file) |f| f.writer(&csv_buf) else undefined;
    const csv_w: ?*std.io.Writer = if (csv_file != null) &csv_w_storage.interface else null;

    if (csv_w) |cw| {
        try csv_writer.writeHeader(cw);
    }

    // Coordinate scale: XTC uses nanometers, DCD uses Angstroms.
    const scale: f64 = switch (traj_fmt) {
        .xtc_fmt => 10.0,
        .dcd_fmt => 1.0,
    };

    // Open trajectory reader.
    var frame_idx: u32 = 0;
    var processed_count: u32 = 0;
    var timer = std.time.Timer.start() catch null;

    switch (traj_fmt) {
        .xtc_fmt => {
            var reader = xtc.XtcReader.open(allocator, traj_path) catch |err| {
                cli.stderrPrint("error: cannot open XTC '{s}': {s}\n", .{ traj_path, @errorName(err) });
                std.process.exit(1);
            };
            defer reader.close();

            // Verify atom count match.
            const traj_natoms: usize = @intCast(reader.getNumAtoms());
            if (traj_natoms != natoms) {
                cli.stderrPrint("error: atom count mismatch: topology has {d}, trajectory has {d}\n", .{ natoms, traj_natoms });
                std.process.exit(1);
            }

            while (true) {
                var frame = reader.readFrame() catch |err| {
                    if (err == error.EndOfFile) break;
                    cli.stderrPrint("error: failed to read frame {d}: {s}\n", .{ frame_idx, @errorName(err) });
                    break;
                };
                defer frame.deinit(allocator);

                if (params.end_frame) |end| {
                    if (frame_idx > end) break;
                }

                if (shouldProcessFrame(frame_idx, params)) {
                    updateCoordinates(atoms.x, atoms.y, atoms.z, frame.coords, scale);

                    cli.stderrPrint("[frame {d}] detecting pockets...", .{frame_idx});

                    var file_timer = std.time.Timer.start() catch null;

                    var result = zpocket.pipeline.detectPockets(allocator, atoms, params.pipeline_params) catch |err| {
                        cli.stderrPrint(" error: {s}\n", .{@errorName(err)});
                        frame_idx += 1;
                        continue;
                    };
                    defer result.deinit();

                    try zpocket.json_writer.writeMdLine(w, frame_idx, frame.step, frame.time, result.pockets, result.spheres);

                    if (csv_w) |cw| {
                        try csv_writer.writeFrameRows(cw, frame_idx, result.pockets);
                    }

                    processed_count += 1;
                    if (file_timer) |*ft| {
                        const elapsed_ns = ft.read();
                        const elapsed_s = @as(f64, @floatFromInt(elapsed_ns)) / 1_000_000_000.0;
                        cli.stderrPrint(" {d} pockets ({d:.1}s)\n", .{ result.pockets.len, elapsed_s });
                    } else {
                        cli.stderrPrint(" {d} pockets\n", .{result.pockets.len});
                    }
                }

                frame_idx += 1;
            }
        },
        .dcd_fmt => {
            var reader = dcd.DcdReader.open(allocator, traj_path) catch |err| {
                cli.stderrPrint("error: cannot open DCD '{s}': {s}\n", .{ traj_path, @errorName(err) });
                std.process.exit(1);
            };
            defer reader.close();

            const traj_natoms: usize = @intCast(reader.getNumAtoms());
            if (traj_natoms != natoms) {
                cli.stderrPrint("error: atom count mismatch: topology has {d}, trajectory has {d}\n", .{ natoms, traj_natoms });
                std.process.exit(1);
            }

            while (true) {
                var frame = reader.readFrame() catch |err| {
                    if (err == error.EndOfFile) break;
                    cli.stderrPrint("error: failed to read frame {d}: {s}\n", .{ frame_idx, @errorName(err) });
                    break;
                };
                defer frame.deinit(allocator);

                if (params.end_frame) |end| {
                    if (frame_idx > end) break;
                }

                if (shouldProcessFrame(frame_idx, params)) {
                    updateCoordinates(atoms.x, atoms.y, atoms.z, frame.coords, scale);

                    cli.stderrPrint("[frame {d}] detecting pockets...", .{frame_idx});

                    var file_timer = std.time.Timer.start() catch null;

                    var result = zpocket.pipeline.detectPockets(allocator, atoms, params.pipeline_params) catch |err| {
                        cli.stderrPrint(" error: {s}\n", .{@errorName(err)});
                        frame_idx += 1;
                        continue;
                    };
                    defer result.deinit();

                    try zpocket.json_writer.writeMdLine(w, frame_idx, frame.step, frame.time, result.pockets, result.spheres);

                    if (csv_w) |cw| {
                        try csv_writer.writeFrameRows(cw, frame_idx, result.pockets);
                    }

                    processed_count += 1;
                    if (file_timer) |*ft| {
                        const elapsed_ns = ft.read();
                        const elapsed_s = @as(f64, @floatFromInt(elapsed_ns)) / 1_000_000_000.0;
                        cli.stderrPrint(" {d} pockets ({d:.1}s)\n", .{ result.pockets.len, elapsed_s });
                    } else {
                        cli.stderrPrint(" {d} pockets\n", .{result.pockets.len});
                    }
                }

                frame_idx += 1;
            }
        },
    }

    // Flush outputs.
    try w.flush();
    if (csv_w) |cw| try cw.flush();

    // Summary.
    if (timer) |*t| {
        const total_ns = t.read();
        const total_s = @as(f64, @floatFromInt(total_ns)) / 1_000_000_000.0;
        cli.stderrPrint("Processed {d} frames ({d:.1}s)\n", .{ processed_count, total_s });
    } else {
        cli.stderrPrint("Processed {d} frames\n", .{processed_count});
    }
}

/// PDB list mode: each file is parsed independently.
fn runListMode(allocator: std.mem.Allocator, params: MdParams) !void {
    const list_path_val = params.list_path.?;

    // Read the file list (reuse batch's expandFileList pattern).
    var file_paths = std.ArrayListUnmanaged([]const u8){};
    defer file_paths.deinit(allocator);
    var owned_strings = std.ArrayListUnmanaged([]const u8){};
    defer {
        for (owned_strings.items) |s| allocator.free(s);
        owned_strings.deinit(allocator);
    }

    const content = std.fs.cwd().readFileAlloc(allocator, list_path_val, 16 * 1024 * 1024) catch |err| {
        cli.stderrPrint("error: cannot read list file '{s}': {s}\n", .{ list_path_val, @errorName(err) });
        return err;
    };
    defer allocator.free(content);

    var lines = std.mem.splitScalar(u8, content, '\n');
    while (lines.next()) |raw_line| {
        const line = std.mem.trim(u8, raw_line, " \t\r");
        if (line.len == 0) continue;
        if (line[0] == '#') continue;

        const owned = try allocator.dupe(u8, line);
        errdefer allocator.free(owned);
        try owned_strings.append(allocator, owned);
        try file_paths.append(allocator, owned);
    }

    if (file_paths.items.len == 0) {
        cli.fatal("no files in list");
    }

    // Open output writers.
    const out_file: ?std.fs.File = if (params.output_path) |path|
        std.fs.cwd().createFile(path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create output '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (out_file) |f| f.close();

    const raw_out = out_file orelse std.fs.File.stdout();
    var out_buf: [65536]u8 = undefined;
    var writer = raw_out.writer(&out_buf);
    const w = &writer.interface;

    const csv_file: ?std.fs.File = if (params.csv_path) |path|
        std.fs.cwd().createFile(path, .{}) catch |err| {
            cli.stderrPrint("error: cannot create CSV '{s}': {s}\n", .{ path, @errorName(err) });
            return err;
        }
    else
        null;
    defer if (csv_file) |f| f.close();

    var csv_buf: [16384]u8 = undefined;
    var csv_w_storage = if (csv_file) |f| f.writer(&csv_buf) else undefined;
    const csv_w: ?*std.io.Writer = if (csv_file != null) &csv_w_storage.interface else null;

    if (csv_w) |cw| {
        try csv_writer.writeHeader(cw);
    }

    var success_count: u32 = 0;
    var timer = std.time.Timer.start() catch null;

    for (file_paths.items, 0..) |path, idx| {
        const frame_idx: u32 = @intCast(idx);

        if (!shouldProcessFrame(frame_idx, params)) continue;

        cli.stderrPrint("[{d}/{d}] processing {s}...", .{ idx + 1, file_paths.items.len, path });

        var file_timer = std.time.Timer.start() catch null;

        // Read and parse file.
        const file_bytes = std.fs.cwd().readFileAlloc(allocator, path, 256 * 1024 * 1024) catch |err| {
            zpocket.json_writer.writeMdError(w, frame_idx, path, @errorName(err)) catch {};
            cli.stderrPrint(" error: {s}\n", .{@errorName(err)});
            continue;
        };
        defer allocator.free(file_bytes);

        const format = cli.detectFormat(path);
        var atoms = switch (format) {
            .pdb => zpocket.pdb_reader.parsePdbAtomData(allocator, file_bytes) catch |err| {
                zpocket.json_writer.writeMdError(w, frame_idx, path, @errorName(err)) catch {};
                cli.stderrPrint(" parse error: {s}\n", .{@errorName(err)});
                continue;
            },
            .mmcif => zpocket.mmcif_reader.parseMmcifAtomData(allocator, file_bytes) catch |err| {
                zpocket.json_writer.writeMdError(w, frame_idx, path, @errorName(err)) catch {};
                cli.stderrPrint(" parse error: {s}\n", .{@errorName(err)});
                continue;
            },
            .json => zpocket.json_reader.parseAtomData(allocator, file_bytes) catch |err| {
                zpocket.json_writer.writeMdError(w, frame_idx, path, @errorName(err)) catch {};
                cli.stderrPrint(" parse error: {s}\n", .{@errorName(err)});
                continue;
            },
        };
        defer atoms.deinit();

        var result = zpocket.pipeline.detectPockets(allocator, atoms, params.pipeline_params) catch |err| {
            zpocket.json_writer.writeMdError(w, frame_idx, path, @errorName(err)) catch {};
            cli.stderrPrint(" pipeline error: {s}\n", .{@errorName(err)});
            continue;
        };
        defer result.deinit();

        try zpocket.json_writer.writeMdListLine(w, frame_idx, path, result.pockets, result.spheres);

        if (csv_w) |cw| {
            try csv_writer.writeFrameRows(cw, frame_idx, result.pockets);
        }

        success_count += 1;
        if (file_timer) |*ft| {
            const elapsed_ns = ft.read();
            const elapsed_s = @as(f64, @floatFromInt(elapsed_ns)) / 1_000_000_000.0;
            cli.stderrPrint(" {d} pockets ({d:.1}s)\n", .{ result.pockets.len, elapsed_s });
        } else {
            cli.stderrPrint(" {d} pockets\n", .{result.pockets.len});
        }
    }

    try w.flush();
    if (csv_w) |cw| try cw.flush();

    if (timer) |*t| {
        const total_ns = t.read();
        const total_s = @as(f64, @floatFromInt(total_ns)) / 1_000_000_000.0;
        cli.stderrPrint("Processed {d}/{d} files successfully ({d:.1}s)\n", .{ success_count, file_paths.items.len, total_s });
    } else {
        cli.stderrPrint("Processed {d}/{d} files successfully\n", .{ success_count, file_paths.items.len });
    }

    if (success_count == 0) {
        std.process.exit(1);
    }
}

fn printMdUsage() !void {
    var buf: [2048]u8 = undefined;
    var w = std.fs.File.Writer.initStreaming(std.fs.File.stdout(), &buf);
    try w.interface.writeAll(md_usage_text);
    try w.interface.flush();
}

// ===== Tests =====

test "detectTrajectoryFormat: recognizes XTC and DCD" {
    try std.testing.expectEqual(TrajectoryFormat.xtc_fmt, detectTrajectoryFormat("traj.xtc").?);
    try std.testing.expectEqual(TrajectoryFormat.xtc_fmt, detectTrajectoryFormat("traj.XTC").?);
    try std.testing.expectEqual(TrajectoryFormat.dcd_fmt, detectTrajectoryFormat("traj.dcd").?);
    try std.testing.expectEqual(TrajectoryFormat.dcd_fmt, detectTrajectoryFormat("traj.DCD").?);
    try std.testing.expect(detectTrajectoryFormat("traj.pdb") == null);
    try std.testing.expect(detectTrajectoryFormat("traj.txt") == null);
}

test "shouldProcessFrame: stride 1 start 0 no end" {
    const params = MdParams{};
    try std.testing.expect(shouldProcessFrame(0, params));
    try std.testing.expect(shouldProcessFrame(1, params));
    try std.testing.expect(shouldProcessFrame(100, params));
}

test "shouldProcessFrame: stride 3 start 2" {
    var params = MdParams{};
    params.stride = 3;
    params.start_frame = 2;
    try std.testing.expect(!shouldProcessFrame(0, params));
    try std.testing.expect(!shouldProcessFrame(1, params));
    try std.testing.expect(shouldProcessFrame(2, params)); // 2-2=0, 0%3==0
    try std.testing.expect(!shouldProcessFrame(3, params));
    try std.testing.expect(!shouldProcessFrame(4, params));
    try std.testing.expect(shouldProcessFrame(5, params)); // 5-2=3, 3%3==0
}

test "shouldProcessFrame: end frame" {
    var params = MdParams{};
    params.end_frame = 5;
    try std.testing.expect(shouldProcessFrame(0, params));
    try std.testing.expect(shouldProcessFrame(5, params));
    try std.testing.expect(!shouldProcessFrame(6, params));
}

test "updateCoordinates: scales correctly" {
    var x = [_]f64{ 0.0, 0.0 };
    var y = [_]f64{ 0.0, 0.0 };
    var z = [_]f64{ 0.0, 0.0 };
    const coords = [_]f32{ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0 };

    // DCD scale (1.0)
    updateCoordinates(&x, &y, &z, &coords, 1.0);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), x[0], 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 2.0), y[0], 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 3.0), z[0], 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 4.0), x[1], 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 5.0), y[1], 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 6.0), z[1], 1e-6);

    // XTC scale (10.0, nm -> Angstroms)
    updateCoordinates(&x, &y, &z, &coords, 10.0);
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), x[0], 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 20.0), y[0], 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 30.0), z[0], 1e-6);
}
```

**Step 2: Build and test**

Run: `zig build test 2>&1 | head -30`

**Step 3: Commit**

```bash
git add src/mdpocket.zig
git commit -m "feat: add mdpocket module with trajectory and PDB list modes"
```

---

### Task 7: Add `md` subcommand dispatch to main.zig

**Files:**
- Modify: `src/main.zig:5-6` (update usage doc)
- Modify: `src/main.zig:19` (update usage text)
- Modify: `src/main.zig:48-53` (add md dispatch before batch)

**Step 1: Update usage text**

In main.zig, update the doc comment (lines 4-5) to include `md`:

```zig
//!   zpocket md [options] -t <trajectory> <topology.pdb>
```

Update usage_text to add the `md` subcommand line:

```
\\Subcommands:
\\  batch                   Process multiple files (JSON Lines output)
\\  md                      MD trajectory pocket detection
```

**Step 2: Add md dispatch**

After the batch dispatch block (line 53), add:

```zig
    // Subcommand: md (MD trajectory mode)
    if (args.len > 1 and cli.eql(args[1], "md")) {
        try zpocket.mdpocket.runMd(gpa, args[2..]);
        return;
    }
```

**Step 3: Build and verify**

Run: `zig build 2>&1 | head -10`
Run: `zig build run -- md --help 2>&1`

**Step 4: Commit**

```bash
git add src/main.zig
git commit -m "feat: add md subcommand dispatch to CLI"
```

---

### Task 8: Register all new modules in root.zig

**Files:**
- Modify: `src/root.zig`

**Step 1: Add remaining module exports**

After the `dcd` line, add `mdpocket` and `csv_writer`:

```zig
pub const mdpocket = @import("mdpocket.zig");
pub const csv_writer = @import("csv_writer.zig");
```

In the test block, add:

```zig
    _ = mdpocket;
    _ = csv_writer;
```

**Step 2: Build and test**

Run: `zig build test 2>&1 | head -20`

**Step 3: Commit**

```bash
git add src/root.zig
git commit -m "feat: register mdpocket and csv_writer modules"
```

---

### Task 9: Update CLAUDE.md with md subcommand docs

**Files:**
- Modify: `CLAUDE.md`

**Step 1: Add md command examples**

In the Build Commands section, add:

```bash
# MD trajectory mode
zig build run -- md -t traj.xtc topology.pdb               # XTC trajectory
zig build run -- md -t traj.dcd topology.pdb --csv out.csv  # DCD + CSV output
zig build run -- md --list frames.txt                       # PDB file list
zig build run -- md -t traj.xtc topology.pdb --stride 10    # Every 10th frame
```

**Step 2: Commit**

```bash
git add CLAUDE.md
git commit -m "docs: add md subcommand to CLAUDE.md"
```

---

### Task 10: Integration test with mini_bench PDB list

**Step 1: Create a test file list**

```bash
ls test_data/mini_bench/*.pdb > /tmp/zpocket_md_test.txt
```

**Step 2: Run PDB list mode**

```bash
zig build run -- md --list /tmp/zpocket_md_test.txt -o /tmp/md_out.jsonl --csv /tmp/md_out.csv
```

Expected: 5 frames processed, JSON Lines output with `"frame"` keys, CSV with descriptor rows.

**Step 3: Verify output**

```bash
# Check JSON Lines structure
head -2 /tmp/md_out.jsonl | jq -c '{frame: .frame, file: .file, n_pockets: .n_pockets}'

# Check CSV header and first few rows
head -5 /tmp/md_out.csv

# Count total frames
wc -l /tmp/md_out.jsonl  # should be 5
```

**Step 4: Run with stride**

```bash
zig build run -- md --list /tmp/zpocket_md_test.txt --stride 2 -o /tmp/md_stride.jsonl
wc -l /tmp/md_stride.jsonl  # should be 3 (frames 0,2,4)
```

No commit needed — this is verification only.

---

### Task 11: Full test suite run

**Step 1: Run all tests**

```bash
zig build test
```

All tests must pass, including new tests in csv_writer.zig, json_writer.zig, and mdpocket.zig.

**Step 2: Run single-file mode (regression check)**

```bash
zig build run -- test_data/mini_bench/small.pdb | jq '.pockets | length'
# Should be 4 (unchanged from before)
```

**Step 3: Run batch mode (regression check)**

```bash
zig build run -- batch --dir test_data/mini_bench/ 2>/dev/null | jq -c '{file: .file, n: .n_pockets}'
```

No commit needed — verification only.

---

### Task 12: Create PR

Follow the standard PR creation workflow. Create feature branch if not already on one,
push and create PR.

---

## Verification Checklist

```bash
# Build
zig build
zig build test

# Single file (regression)
zig build run -- test_data/mini_bench/small.pdb | jq .pockets[0].rank

# Batch mode (regression)
zig build run -- batch --dir test_data/mini_bench/ 2>/dev/null | wc -l

# MD PDB list mode
echo "test_data/mini_bench/tiny.pdb" > /tmp/md_test.txt
echo "test_data/mini_bench/small.pdb" >> /tmp/md_test.txt
zig build run -- md --list /tmp/md_test.txt | jq -c '{frame, file, n_pockets}'

# MD PDB list with CSV
zig build run -- md --list /tmp/md_test.txt --csv /tmp/test.csv
head -3 /tmp/test.csv

# MD with stride
echo "test_data/mini_bench/tiny.pdb" > /tmp/md_stride.txt
echo "test_data/mini_bench/small.pdb" >> /tmp/md_stride.txt
echo "test_data/mini_bench/medium.pdb" >> /tmp/md_stride.txt
zig build run -- md --list /tmp/md_stride.txt --stride 2 | wc -l  # should be 2

# Error handling
echo "/nonexistent.pdb" > /tmp/md_err.txt
echo "test_data/mini_bench/tiny.pdb" >> /tmp/md_err.txt
zig build run -- md --list /tmp/md_err.txt | jq -c '.error // .n_pockets'
```

---
- [ ] **DONE** - Implementation complete
