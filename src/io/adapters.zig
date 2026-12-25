//! Downstream tool export adapters:
//!   - `--export-vina`  : AutoDock Vina / GNINA search box configuration (+4 A padding)
//!   - `--export-boltz` : Boltz-2 pocket constraints YAML snippet
//!   - `--export-mvsj`  : MolViewSpec JSON (`.mvsj`) for Mol* visualization

const std = @import("std");
const JsonWriter = @import("zbiokit_commons").io.jsonl.JsonWriter;
const candidate = @import("../model/candidate.zig");

/// Write AutoDock Vina / GNINA box config for `pocket` with `padding` Angstroms
/// added on each side of the pocket AABB (default: 4.0 A per side = +8.0 A box span).
pub fn writeVinaBox(
    writer: *std.Io.Writer,
    pocket: candidate.PocketCandidate,
    padding: f64,
) std.Io.Writer.Error!void {
    const cx = 0.5 * (pocket.aabb_min[0] + pocket.aabb_max[0]);
    const cy = 0.5 * (pocket.aabb_min[1] + pocket.aabb_max[1]);
    const cz = 0.5 * (pocket.aabb_min[2] + pocket.aabb_max[2]);
    const sx = @max(1.0, (pocket.aabb_max[0] - pocket.aabb_min[0]) + 2.0 * padding);
    const sy = @max(1.0, (pocket.aabb_max[1] - pocket.aabb_min[1]) + 2.0 * padding);
    const sz = @max(1.0, (pocket.aabb_max[2] - pocket.aabb_min[2]) + 2.0 * padding);

    try writer.print(
        \\# zpocket AutoDock Vina / GNINA box (pocket #{d}, padding={d:.1} A)
        \\center_x = {d:.3}
        \\center_y = {d:.3}
        \\center_z = {d:.3}
        \\size_x = {d:.3}
        \\size_y = {d:.3}
        \\size_z = {d:.3}
        \\
    , .{ pocket.id, padding, cx, cy, cz, sx, sy, sz });
}

/// Write a Boltz-2 pocket constraint YAML block using `label_asym_id` / `label_seq_id`
/// (falling back to `auth_*` when label numbering is absent).
pub fn writeBoltzPocketYaml(
    writer: *std.Io.Writer,
    pocket: candidate.PocketCandidate,
    binder_chain: []const u8,
) std.Io.Writer.Error!void {
    try writer.print(
        \\# zpocket Boltz-2 pocket constraint (pocket #{d}, score={d:.4})
        \\constraints:
        \\  - pocket:
        \\      binder: {s}
        \\      contacts:
        \\
    , .{ pocket.id, pocket.score, binder_chain });

    for (pocket.lining_residues) |r| {
        const ch = if (r.label_asym_id.len > 0) r.label_asym_id.slice() else r.auth_asym_id.slice();
        const seq = if (r.hasLabelSeq()) r.label_seq_id else r.auth_seq_id;
        try writer.print("        - [{s}, {d}]\n", .{ ch, seq });
    }
}

/// Write a MolViewSpec JSON (`.mvsj`) state file for Mol* showing the structure
/// and highlighting the top `max_pockets` pockets (lining residues + centroid spheres).
pub fn writeMolViewSpec(
    writer: *std.Io.Writer,
    structure_url: []const u8,
    format: []const u8,
    pockets: []const candidate.PocketCandidate,
    max_pockets: usize,
) std.Io.Writer.Error!void {
    const palette = [_][]const u8{
        "#e63946", "#2a9d8f", "#f4a261", "#457b9d", "#9b5de5",
        "#00bbf9", "#f15bb5", "#fee440", "#00f5d4", "#ff6b6b",
    };
    const show = @min(pockets.len, max_pockets);

    var jw = JsonWriter.init(writer);
    try jw.beginObject();
    try jw.fieldKey("metadata");
    try jw.beginObject();
    try jw.fieldString("version", "1.0");
    try jw.fieldString("title", "zpocket binding pockets");
    try jw.endObject();

    try jw.fieldKey("root");
    try jw.beginObject();
    try jw.fieldString("kind", "root");
    try jw.fieldKey("children");
    try jw.beginArray();

    // Download -> parse -> structure -> polymer cartoon + per-pocket residue highlights.
    try jw.beginObject();
    try jw.fieldString("kind", "download");
    try jw.fieldKey("params");
    try jw.beginObject();
    try jw.fieldString("url", structure_url);
    try jw.endObject();
    try jw.fieldKey("children");
    try jw.beginArray();

    try jw.beginObject();
    try jw.fieldString("kind", "parse");
    try jw.fieldKey("params");
    try jw.beginObject();
    try jw.fieldString("format", format);
    try jw.endObject();
    try jw.fieldKey("children");
    try jw.beginArray();

    try jw.beginObject();
    try jw.fieldString("kind", "structure");
    try jw.fieldKey("params");
    try jw.beginObject();
    try jw.fieldString("type", "model");
    try jw.endObject();
    try jw.fieldKey("children");
    try jw.beginArray();

    // Base polymer cartoon.
    try jw.beginObject();
    try jw.fieldString("kind", "component");
    try jw.fieldKey("params");
    try jw.beginObject();
    try jw.fieldString("selector", "polymer");
    try jw.endObject();
    try jw.fieldKey("children");
    try jw.beginArray();
    try jw.beginObject();
    try jw.fieldString("kind", "representation");
    try jw.fieldKey("params");
    try jw.beginObject();
    try jw.fieldString("type", "cartoon");
    try jw.endObject();
    try jw.fieldKey("children");
    try jw.beginArray();
    try jw.beginObject();
    try jw.fieldString("kind", "color");
    try jw.fieldKey("params");
    try jw.beginObject();
    try jw.fieldString("color", "#cbd5e1");
    try jw.endObject();
    try jw.endObject();
    try jw.endArray();
    try jw.endObject();
    try jw.endArray();
    try jw.endObject();

    // Highlight lining residues for each pocket.
    for (pockets[0..show], 0..) |p, pi| {
        if (p.lining_residues.len == 0) continue;
        const color = palette[pi % palette.len];
        try jw.beginObject();
        try jw.fieldString("kind", "component");
        try jw.fieldKey("params");
        try jw.beginObject();
        try jw.fieldKey("selector");
        try jw.beginArray();
        for (p.lining_residues) |r| {
            try jw.beginObject();
            if (r.auth_asym_id.len > 0) try jw.fieldString("auth_asym_id", r.auth_asym_id.slice());
            try jw.fieldInt("auth_seq_id", r.auth_seq_id);
            try jw.endObject();
        }
        try jw.endArray();
        try jw.endObject();
        try jw.fieldKey("children");
        try jw.beginArray();
        try jw.beginObject();
        try jw.fieldString("kind", "representation");
        try jw.fieldKey("params");
        try jw.beginObject();
        try jw.fieldString("type", "ball_and_stick");
        try jw.endObject();
        try jw.fieldKey("children");
        try jw.beginArray();
        try jw.beginObject();
        try jw.fieldString("kind", "color");
        try jw.fieldKey("params");
        try jw.beginObject();
        try jw.fieldString("color", color);
        try jw.endObject();
        try jw.endObject();
        try jw.endArray();
        try jw.endObject();
        try jw.endArray();
        try jw.endObject();
    }

    try jw.endArray(); // structure children
    try jw.endObject(); // structure
    try jw.endArray(); // parse children
    try jw.endObject(); // parse
    try jw.endArray(); // download children
    try jw.endObject(); // download

    // Primitive translucent spheres marking pocket centroids & bounding radii.
    if (show > 0) {
        try jw.beginObject();
        try jw.fieldString("kind", "primitives");
        try jw.fieldKey("params");
        try jw.beginObject();
        try jw.fieldFloat("opacity", 0.35);
        try jw.endObject();
        try jw.fieldKey("children");
        try jw.beginArray();
        for (pockets[0..show], 0..) |p, pi| {
            const color = palette[pi % palette.len];
            var label_buf: [64]u8 = undefined;
            const label = std.fmt.bufPrint(&label_buf, "Pocket {d} (score={d:.2})", .{ p.id, p.score }) catch "Pocket";
            try jw.beginObject();
            try jw.fieldString("kind", "primitive");
            try jw.fieldKey("params");
            try jw.beginObject();
            try jw.fieldString("kind", "ellipsoid");
            try jw.fieldKey("center");
            try jw.beginArray();
            try jw.writeFloat(p.centroid[0]);
            try jw.writeFloat(p.centroid[1]);
            try jw.writeFloat(p.centroid[2]);
            try jw.endArray();
            const rad = @max(1.5, p.bounding_radius * 0.5);
            try jw.fieldKey("radius");
            try jw.beginArray();
            try jw.writeFloat(rad);
            try jw.writeFloat(rad);
            try jw.writeFloat(rad);
            try jw.endArray();
            try jw.fieldString("color", color);
            try jw.fieldString("tooltip", label);
            try jw.endObject();
            try jw.endObject();
        }
        try jw.endArray();
        try jw.endObject();
    }

    try jw.endArray(); // root children
    try jw.endObject(); // root
    try jw.endObject(); // top
    try jw.endLine();
}

test "adapters: vina, boltz, and mvsj emit valid outputs" {
    const alloc = std.testing.allocator;
    const res = [_]candidate.ResidueRef{.{
        .label_asym_id = candidate.ShortStr.fromSlice("A"),
        .label_seq_id = 42,
        .auth_asym_id = candidate.ShortStr.fromSlice("A"),
        .auth_seq_id = 42,
        .comp_id = candidate.ShortStr.fromSlice("TRP"),
    }};
    const p = candidate.PocketCandidate{
        .id = 1,
        .detector = .alpha_sphere,
        .geometry = .{ .alpha_spheres = .{ .sphere_indices = &.{}, .n_apolar = 0, .n_polar = 0 } },
        .lining_residues = @constCast(&res),
        .centroid = .{ 10, 20, 30 },
        .aabb_min = .{ 5, 15, 25 },
        .aabb_max = .{ 15, 25, 35 },
        .bounding_radius = 6.0,
        .score = 0.85,
    };

    var vina: std.Io.Writer.Allocating = .init(alloc);
    defer vina.deinit();
    try writeVinaBox(&vina.writer, p, 4.0);
    try std.testing.expect(std.mem.indexOf(u8, vina.written(), "size_x = 18.000") != null);

    var boltz: std.Io.Writer.Allocating = .init(alloc);
    defer boltz.deinit();
    try writeBoltzPocketYaml(&boltz.writer, p, "L");
    try std.testing.expect(std.mem.indexOf(u8, boltz.written(), "- [A, 42]") != null);

    var mvsj: std.Io.Writer.Allocating = .init(alloc);
    defer mvsj.deinit();
    try writeMolViewSpec(&mvsj.writer, "protein.cif", "mmcif", &.{p}, 5);
    var parsed = try std.json.parseFromSlice(std.json.Value, alloc, mvsj.written(), .{});
    defer parsed.deinit();
    try std.testing.expect(parsed.value.object.get("root") != null);
}
