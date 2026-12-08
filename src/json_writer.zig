//! JSON writer for zpocket pocket detection results.
//!
//! Serialises an array of `Pocket` values together with the corresponding
//! `AlphaSphere` slice into a JSON document following this schema:
//!
//! ```json
//! {
//!   "pockets": [
//!     {
//!       "rank": 1,
//!       "score": 0.85,
//!       "drug_score": 0.92,
//!       "center": [12.3, 45.1, 22.7],
//!       "n_alpha_spheres": 42,
//!       "n_alpha_apol": 30,
//!       "n_alpha_pol": 12,
//!       "descriptors": { ... },
//!       "alpha_spheres": [ {"center": [...], "radius": r, "is_apolar": bool, "neighbors": [...]}, ... ]
//!     }
//!   ]
//! }
//! ```

const std = @import("std");
const types = @import("types.zig");

/// Write an array of pockets to the given `std.Io.Writer`.
///
/// `pockets`  — slice of pockets in rank order (index 0 = rank 1).
/// `spheres`  — the global alpha-sphere array; pocket.sphere_indices index into it.
/// `writer`   — output destination; any `*std.Io.Writer` is accepted.
pub fn writePockets(
    writer: *std.Io.Writer,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
) !void {
    var jw: std.json.Stringify = .{ .writer = writer };

    try jw.beginObject();
    try jw.objectField("pockets");
    try writePocketsArray(&jw, pockets, spheres);
    try jw.endObject();
}

/// Write a `Descriptors` value as a JSON object.
fn writeDescriptors(jw: *std.json.Stringify, desc: types.Descriptors) !void {
    try jw.beginObject();

    try jw.objectField("volume");
    try jw.write(desc.volume);

    try jw.objectField("volume_method");
    try jw.write(desc.volume_method);

    try jw.objectField("convex_hull_volume");
    try jw.write(desc.convex_hull_volume);

    try jw.objectField("mean_alpha_radius");
    try jw.write(desc.mean_alpha_radius);

    try jw.objectField("alpha_density");
    try jw.write(desc.alpha_density);

    try jw.objectField("max_alpha_distance");
    try jw.write(desc.max_alpha_distance);

    try jw.objectField("mean_local_hyd_density");
    try jw.write(desc.mean_local_hyd_density);

    try jw.objectField("hydrophobicity_score");
    try jw.write(desc.hydrophobicity_score);

    try jw.objectField("volume_score");
    try jw.write(desc.volume_score);

    try jw.objectField("polarity_score");
    try jw.write(desc.polarity_score);

    try jw.objectField("charge_score");
    try jw.write(desc.charge_score);

    try jw.objectField("prop_polar_atoms");
    try jw.write(desc.prop_polar_atoms);

    try jw.objectField("prop_apolar_alpha");
    try jw.write(desc.prop_apolar_alpha);

    try jw.objectField("flexibility");
    try jw.write(desc.flexibility);

    try jw.objectField("surf_pol_vdw22");
    try jw.write(desc.surf_pol_vdw22);

    try jw.objectField("surf_apol_vdw22");
    try jw.write(desc.surf_apol_vdw22);

    try jw.objectField("surf_vdw22");
    try jw.write(desc.surf_vdw22);

    try jw.objectField("surf_pol_vdw14");
    try jw.write(desc.surf_pol_vdw14);

    try jw.objectField("surf_apol_vdw14");
    try jw.write(desc.surf_apol_vdw14);

    try jw.objectField("surf_vdw14");
    try jw.write(desc.surf_vdw14);

    try jw.objectField("mean_asph_solv_access");
    try jw.write(desc.mean_asph_solv_access);

    try jw.objectField("nas_norm");
    try jw.write(desc.nas_norm);

    try jw.objectField("prop_asapol_norm");
    try jw.write(desc.prop_asapol_norm);

    try jw.objectField("mean_loc_hyd_dens_norm");
    try jw.write(desc.mean_loc_hyd_dens_norm);

    try jw.objectField("as_density_norm");
    try jw.write(desc.as_density_norm);

    try jw.objectField("as_max_dst_norm");
    try jw.write(desc.as_max_dst_norm);

    try jw.objectField("polarity_score_norm");
    try jw.write(desc.polarity_score_norm);

    try jw.objectField("aa_composition");
    try jw.beginArray();
    for (desc.aa_composition) |count| try jw.write(count);
    try jw.endArray();

    try jw.endObject();
}

/// Write a single batch result as one JSON line (for JSON Lines output).
///
/// Produces: `{"file":"<path>","n_pockets":N,"pockets":[...]}\n`
pub fn writeBatchLine(
    writer: *std.Io.Writer,
    file_path: []const u8,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
) !void {
    var jw: std.json.Stringify = .{ .writer = writer };

    try jw.beginObject();

    try jw.objectField("file");
    try jw.write(file_path);

    try jw.objectField("n_pockets");
    try jw.write(@as(u64, pockets.len));

    try jw.objectField("pockets");
    try writePocketsArray(&jw, pockets, spheres);

    try jw.endObject();

    // JSON Lines: each record ends with a newline.
    try writer.writeByte('\n');
}

/// Write a batch error as one JSON line.
///
/// Produces: `{"file":"<path>","error":"<message>"}\n`
pub fn writeBatchError(
    writer: *std.Io.Writer,
    file_path: []const u8,
    error_msg: []const u8,
) !void {
    var jw: std.json.Stringify = .{ .writer = writer };

    try jw.beginObject();

    try jw.objectField("file");
    try jw.write(file_path);

    try jw.objectField("error");
    try jw.write(error_msg);

    try jw.endObject();

    try writer.writeByte('\n');
}

/// Write a single MD trajectory frame result as one JSON line.
///
/// Produces: `{"frame":N,"step":S,"time":T,"n_pockets":P,"pockets":[...]}\n`
pub fn writeMdLine(
    writer: *std.Io.Writer,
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

/// Write a single MD trajectory frame result (file-list mode) as one JSON line.
///
/// Produces: `{"frame":N,"file":"path","n_pockets":P,"pockets":[...]}\n`
pub fn writeMdListLine(
    writer: *std.Io.Writer,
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

/// Write an MD trajectory frame error as one JSON line.
///
/// Produces: `{"frame":N,"file":"path","error":"message"}\n`
pub fn writeMdError(
    writer: *std.Io.Writer,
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

/// Write the pockets array content (shared by writePockets and writeBatchLine).
fn writePocketsArray(
    jw: *std.json.Stringify,
    pockets: []const types.Pocket,
    spheres: []const types.AlphaSphere,
) !void {
    try jw.beginArray();

    for (pockets, 0..) |pocket, i| {
        try jw.beginObject();

        try jw.objectField("rank");
        try jw.write(@as(u64, i + 1));

        try jw.objectField("score");
        try jw.write(pocket.score);

        try jw.objectField("drug_score");
        try jw.write(pocket.drug_score);

        try jw.objectField("center");
        try jw.beginArray();
        for (pocket.center) |c| try jw.write(c);
        try jw.endArray();

        try jw.objectField("n_alpha_spheres");
        try jw.write(@as(u64, pocket.sphere_indices.len));

        try jw.objectField("n_alpha_apol");
        try jw.write(pocket.n_alpha_apol);

        try jw.objectField("n_alpha_pol");
        try jw.write(pocket.n_alpha_pol);

        try jw.objectField("descriptors");
        if (pocket.descriptors) |desc| {
            try writeDescriptors(jw, desc);
        } else {
            try jw.write(null);
        }

        try jw.objectField("alpha_spheres");
        try jw.beginArray();
        for (pocket.sphere_indices) |idx| {
            const sp = spheres[idx];
            try jw.beginObject();
            try jw.objectField("center");
            try jw.beginArray();
            for (sp.center) |c| try jw.write(c);
            try jw.endArray();
            try jw.objectField("radius");
            try jw.write(sp.radius);
            try jw.objectField("is_apolar");
            try jw.write(sp.is_apolar);
            try jw.objectField("neighbors");
            try jw.beginArray();
            for (sp.neighbor_atoms) |n| try jw.write(@as(u64, n));
            try jw.endArray();
            try jw.endObject();
        }
        try jw.endArray();

        try jw.endObject();
    }

    try jw.endArray();
}

// ===== Tests =====

/// Build a minimal pocket for testing without needing an allocator.
fn makePocket(indices: []u32) types.Pocket {
    return types.Pocket{
        .sphere_indices = indices,
        .score = 0.75,
        .drug_score = 0.88,
        .center = .{ 1.0, 2.0, 3.0 },
        .n_alpha_apol = 5,
        .n_alpha_pol = 3,
        .descriptors = null,
    };
}

test "writePockets: empty pocket list produces minimal JSON" {
    var out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writePockets(&out.writer, &.{}, &.{});

    const result = out.written();
    try std.testing.expectEqualStrings("{\"pockets\":[]}", result);
}

test "writePockets: single pocket with no spheres and no descriptors" {
    var out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    // Empty sphere_indices slice — pocket references no spheres in this test.
    var indices = [_]u32{};
    const pockets = [_]types.Pocket{makePocket(&indices)};

    try writePockets(&out.writer, &pockets, &.{});

    const result = out.written();

    // Result must be non-empty and start with '{'.
    try std.testing.expect(result.len > 0);
    try std.testing.expect(result[0] == '{');
    // Must contain rank 1.
    try std.testing.expect(std.mem.find(u8, result, "\"rank\":1") != null);
    // Must contain the score.
    try std.testing.expect(std.mem.find(u8, result, "\"score\"") != null);
}

test "writePockets: output starts with '{'" {
    const allocator = std.testing.allocator;

    var out: std.Io.Writer.Allocating = .init(allocator);
    defer out.deinit();

    // Provide one sphere and a pocket referencing it.
    const spheres = [_]types.AlphaSphere{.{
        .center = .{ 0.0, 0.0, 0.0 },
        .radius = 3.5,
        .neighbor_atoms = .{ 0, 1, 2, 3 },
        .is_apolar = true,
    }};
    var indices = [_]u32{0};
    const pockets = [_]types.Pocket{makePocket(&indices)};

    try writePockets(&out.writer, &pockets, &spheres);

    const result = out.written();
    try std.testing.expect(result.len > 0);
    try std.testing.expect(result[0] == '{');
}

test "writePockets: pocket with descriptors emits descriptor fields" {
    var out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    const desc = types.Descriptors{
        .volume = 123.45,
        .mean_alpha_radius = 4.5,
        .alpha_density = 0.0,
        .max_alpha_distance = 0.0,
        .mean_local_hyd_density = 0.0,
        .hydrophobicity_score = 2.1,
        .volume_score = 0.0,
        .polarity_score = 3,
        .charge_score = -1,
        .prop_polar_atoms = 0.0,
        .prop_apolar_alpha = 0.6,
        .flexibility = 0.0,
        .surf_pol_vdw22 = 0.0,
        .surf_apol_vdw22 = 0.0,
        .surf_vdw22 = 0.0,
        .surf_pol_vdw14 = 0.0,
        .surf_apol_vdw14 = 0.0,
        .surf_vdw14 = 0.0,
        .aa_composition = @splat(0),
    };
    var indices = [_]u32{};
    const pockets = [_]types.Pocket{.{
        .sphere_indices = &indices,
        .score = 0.5,
        .drug_score = 0.7,
        .center = .{ 1.0, 2.0, 3.0 },
        .n_alpha_apol = 2,
        .n_alpha_pol = 1,
        .descriptors = desc,
    }};

    try writePockets(&out.writer, &pockets, &.{});

    const result = out.written();
    // Must contain descriptor field names rather than null.
    try std.testing.expect(std.mem.find(u8, result, "\"volume\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"mean_alpha_radius\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"hydrophobicity_score\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"polarity_score\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"aa_composition\"") != null);
    // Normalized and solvent accessibility fields must be present.
    try std.testing.expect(std.mem.find(u8, result, "\"mean_asph_solv_access\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"nas_norm\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"prop_asapol_norm\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"mean_loc_hyd_dens_norm\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"as_density_norm\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"as_max_dst_norm\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"polarity_score_norm\"") != null);
    // New SASA descriptor fields must be present.
    try std.testing.expect(std.mem.find(u8, result, "\"surf_pol_vdw22\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"surf_apol_vdw22\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"surf_vdw22\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"surf_pol_vdw14\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"surf_apol_vdw14\"") != null);
    try std.testing.expect(std.mem.find(u8, result, "\"surf_vdw14\"") != null);
    // Must NOT contain "null" for descriptors (it has a value).
    // Parse to verify it's valid JSON.
    const reparsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, result, .{});
    defer reparsed.deinit();
    const pocket_arr = reparsed.value.object.get("pockets").?.array;
    const desc_val = pocket_arr.items[0].object.get("descriptors").?;
    // descriptors should be an object, not null.
    try std.testing.expect(desc_val != .null);
}

test "writePockets: round-trip structure check" {
    // Write pockets and confirm the output can be parsed back as valid JSON.
    const allocator = std.testing.allocator;

    var out: std.Io.Writer.Allocating = .init(allocator);
    defer out.deinit();

    try writePockets(&out.writer, &.{}, &.{});

    const written = out.written();
    // Verify that the written bytes form valid JSON by re-parsing them.
    const reparsed = try std.json.parseFromSlice(std.json.Value, allocator, written, .{});
    defer reparsed.deinit();

    // The root must be an object containing "pockets".
    const root = reparsed.value;
    const obj = root.object;
    try std.testing.expect(obj.get("pockets") != null);
}

test "writeBatchLine: produces valid JSON with file and pockets keys" {
    var out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    var indices = [_]u32{};
    const pockets = [_]types.Pocket{makePocket(&indices)};

    try writeBatchLine(&out.writer, "test.pdb", &pockets, &.{});

    const result = out.written();
    // Must end with newline (JSON Lines).
    try std.testing.expect(result.len > 0);
    try std.testing.expect(result[result.len - 1] == '\n');

    // Parse the line (without trailing newline) as JSON.
    const line = std.mem.trimEnd(u8, result, "\n");
    const reparsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, line, .{});
    defer reparsed.deinit();

    const obj = reparsed.value.object;
    try std.testing.expectEqualStrings("test.pdb", obj.get("file").?.string);
    try std.testing.expectEqual(@as(i64, 1), obj.get("n_pockets").?.integer);
    try std.testing.expect(obj.get("pockets") != null);
}

test "writeBatchLine: empty pockets" {
    var out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeBatchLine(&out.writer, "empty.pdb", &.{}, &.{});

    const line = std.mem.trimEnd(u8, out.written(), "\n");
    const reparsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, line, .{});
    defer reparsed.deinit();

    const obj = reparsed.value.object;
    try std.testing.expectEqual(@as(i64, 0), obj.get("n_pockets").?.integer);
    try std.testing.expectEqual(@as(usize, 0), obj.get("pockets").?.array.items.len);
}

test "writeBatchLine: n_pockets matches pockets slice length" {
    var out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    var idx0 = [_]u32{};
    var idx1 = [_]u32{};
    var idx2 = [_]u32{};
    const pockets = [_]types.Pocket{
        makePocket(&idx0),
        makePocket(&idx1),
        makePocket(&idx2),
    };

    try writeBatchLine(&out.writer, "multi.pdb", &pockets, &.{});

    const line = std.mem.trimEnd(u8, out.written(), "\n");
    const reparsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, line, .{});
    defer reparsed.deinit();

    const obj = reparsed.value.object;
    try std.testing.expectEqual(@as(i64, 3), obj.get("n_pockets").?.integer);
    try std.testing.expectEqual(@as(usize, 3), obj.get("pockets").?.array.items.len);
}

test "writeBatchError: produces valid JSON with file and error keys" {
    var out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeBatchError(&out.writer, "bad.pdb", "failed to parse PDB");

    const result = out.written();
    try std.testing.expect(result[result.len - 1] == '\n');

    const line = std.mem.trimEnd(u8, result, "\n");
    const reparsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, line, .{});
    defer reparsed.deinit();

    const obj = reparsed.value.object;
    try std.testing.expectEqualStrings("bad.pdb", obj.get("file").?.string);
    try std.testing.expectEqualStrings("failed to parse PDB", obj.get("error").?.string);
    // Must NOT have pockets or n_pockets keys.
    try std.testing.expect(obj.get("pockets") == null);
    try std.testing.expect(obj.get("n_pockets") == null);
}

test "writeMdLine: produces valid JSON with frame, step, time" {
    var out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeMdLine(&out.writer, 3, 300, 3.0, &.{}, &.{});

    const result = out.written();
    try std.testing.expect(result.len > 0);
    try std.testing.expect(result[result.len - 1] == '\n');

    const line = std.mem.trimEnd(u8, result, "\n");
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
    var out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeMdListLine(&out.writer, 1, "frame_001.pdb", &.{}, &.{});

    const result = out.written();
    try std.testing.expect(result.len > 0);
    try std.testing.expect(result[result.len - 1] == '\n');

    const line = std.mem.trimEnd(u8, result, "\n");
    const reparsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, line, .{});
    defer reparsed.deinit();

    const obj = reparsed.value.object;
    try std.testing.expectEqual(@as(i64, 1), obj.get("frame").?.integer);
    try std.testing.expectEqualStrings("frame_001.pdb", obj.get("file").?.string);
    try std.testing.expect(obj.get("pockets") != null);
}

test "writeMdError: produces valid JSON with frame, file, and error" {
    var out: std.Io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeMdError(&out.writer, 5, "bad.pdb", "parse error");

    const result = out.written();
    try std.testing.expect(result.len > 0);
    try std.testing.expect(result[result.len - 1] == '\n');

    const line = std.mem.trimEnd(u8, result, "\n");
    const reparsed = try std.json.parseFromSlice(std.json.Value, std.testing.allocator, line, .{});
    defer reparsed.deinit();

    const obj = reparsed.value.object;
    try std.testing.expectEqual(@as(i64, 5), obj.get("frame").?.integer);
    try std.testing.expectEqualStrings("bad.pdb", obj.get("file").?.string);
    try std.testing.expectEqualStrings("parse error", obj.get("error").?.string);
    // Must NOT have pockets key.
    try std.testing.expect(obj.get("pockets") == null);
}
