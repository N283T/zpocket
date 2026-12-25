//! Clean mmCIF and BinaryCIF site annotation writer built on
//! `zbiokit_commons.io.{cif_parser.Writer, bcif.encode}`.
//!
//! Emits three compact, schema-clean categories WITHOUT duplicating full
//! receptor coordinates:
//!   - `_zpocket_site`    : per-pocket summary, centroid, AABB, scores, volume, SASA
//!   - `_zpocket_residue` : dual-numbered (`label_*` + `auth_*`) lining residues
//!   - `_zpocket_point`   : representative geometry elements (alpha spheres / voxels / probes)

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const CifWriter = commons.io.cif_parser.Writer;
const bcif = commons.io.bcif;
const candidate = @import("../model/candidate.zig");

/// Write pocket annotations as mmCIF text.
pub fn writeMmcif(
    writer: *std.Io.Writer,
    entry_id: []const u8,
    result: *const candidate.DetectionResult,
) std.Io.Writer.Error!void {
    var cw = CifWriter.init(writer);
    try cw.writeDataBlock(if (entry_id.len > 0) entry_id else "ZPO");
    try cw.writePair("_entry.id", if (entry_id.len > 0) entry_id else "ZPO");
    try cw.writePair("_zpocket_meta.detector", result.detector.name());
    try cw.writePair("_zpocket_meta.scorer", result.scorer.name());
    try cw.endCategory();

    var num_bufs: [16][32]u8 = undefined;

    // 1. _zpocket_site
    if (result.pockets.len > 0) {
        try cw.beginLoop(&.{
            "_zpocket_site.id",
            "_zpocket_site.detector",
            "_zpocket_site.score",
            "_zpocket_site.drug_score",
            "_zpocket_site.volume",
            "_zpocket_site.surface_area",
            "_zpocket_site.depth_max",
            "_zpocket_site.enclosure",
            "_zpocket_site.is_void",
            "_zpocket_site.centroid_x",
            "_zpocket_site.centroid_y",
            "_zpocket_site.centroid_z",
            "_zpocket_site.bounding_radius",
            "_zpocket_site.n_elements",
        });
        for (result.pockets, 0..) |p, idx| {
            const d = p.descriptors orelse @import("../model/descriptors.zig").PocketDescriptors{};
            const rank: u32 = if (p.id > 0) p.id else @intCast(idx + 1);
            try cw.writeLoopRow(&.{
                fmtInt(&num_bufs[0], rank),
                p.detector.name(),
                fmtF64(&num_bufs[1], p.score, 4),
                fmtF64(&num_bufs[2], p.drug_score, 4),
                fmtF64(&num_bufs[3], d.volume, 3),
                fmtF64(&num_bufs[4], d.surface_area, 3),
                fmtF64(&num_bufs[5], d.depth_max, 3),
                fmtF64(&num_bufs[6], d.enclosure, 4),
                if (p.is_void) "Y" else "N",
                fmtF64(&num_bufs[7], p.centroid[0], 3),
                fmtF64(&num_bufs[8], p.centroid[1], 3),
                fmtF64(&num_bufs[9], p.centroid[2], 3),
                fmtF64(&num_bufs[10], p.bounding_radius, 3),
                fmtInt(&num_bufs[11], p.geometry.elementCount()),
            });
        }
        try cw.endCategory();
    }

    // 2. _zpocket_residue
    var total_res: usize = 0;
    for (result.pockets) |p| total_res += p.lining_residues.len;
    if (total_res > 0) {
        try cw.beginLoop(&.{
            "_zpocket_residue.site_id",
            "_zpocket_residue.label_asym_id",
            "_zpocket_residue.label_seq_id",
            "_zpocket_residue.auth_asym_id",
            "_zpocket_residue.auth_seq_id",
            "_zpocket_residue.pdbx_PDB_ins_code",
            "_zpocket_residue.comp_id",
        });
        for (result.pockets, 0..) |p, idx| {
            const rank: u32 = if (p.id > 0) p.id else @intCast(idx + 1);
            const rank_s = fmtInt(&num_bufs[0], rank);
            for (p.lining_residues) |r| {
                const ic_buf = [1]u8{r.ins_code};
                try cw.writeLoopRow(&.{
                    rank_s,
                    optStr(r.label_asym_id.slice()),
                    if (r.hasLabelSeq()) fmtSigned(&num_bufs[1], r.label_seq_id) else null,
                    optStr(r.auth_asym_id.slice()),
                    fmtSigned(&num_bufs[2], r.auth_seq_id),
                    if (r.ins_code != 0) &ic_buf else null,
                    optStr(r.comp_id.slice()),
                });
            }
        }
        try cw.endCategory();
    }

    // 3. _zpocket_point
    var total_pts: usize = 0;
    for (result.pockets) |p| {
        total_pts += switch (p.geometry) {
            .alpha_spheres => |as| as.sphere_indices.len,
            .voxels => |vg| vg.points.len,
            .probe_points => |pg| pg.points.len,
            .tetrahedra => 0,
        };
    }
    if (total_pts > 0) {
        try cw.beginLoop(&.{
            "_zpocket_point.site_id",
            "_zpocket_point.id",
            "_zpocket_point.kind",
            "_zpocket_point.Cartn_x",
            "_zpocket_point.Cartn_y",
            "_zpocket_point.Cartn_z",
            "_zpocket_point.radius",
            "_zpocket_point.is_apolar",
        });
        var pt_id: usize = 0;
        for (result.pockets, 0..) |p, idx| {
            const rank: u32 = if (p.id > 0) p.id else @intCast(idx + 1);
            const rank_s = fmtInt(&num_bufs[0], rank);
            switch (p.geometry) {
                .alpha_spheres => |as| {
                    for (as.sphere_indices) |si| {
                        pt_id += 1;
                        const sp = result.spheres[si];
                        try cw.writeLoopRow(&.{
                            rank_s,
                            fmtInt(&num_bufs[1], pt_id),
                            "alpha_sphere",
                            fmtF64(&num_bufs[2], sp.center[0], 3),
                            fmtF64(&num_bufs[3], sp.center[1], 3),
                            fmtF64(&num_bufs[4], sp.center[2], 3),
                            fmtF64(&num_bufs[5], sp.radius, 3),
                            if (sp.is_apolar) "Y" else "N",
                        });
                    }
                },
                .voxels => |vg| {
                    for (vg.points) |pt| {
                        pt_id += 1;
                        try cw.writeLoopRow(&.{
                            rank_s,
                            fmtInt(&num_bufs[1], pt_id),
                            "voxel",
                            fmtF64(&num_bufs[2], pt[0], 3),
                            fmtF64(&num_bufs[3], pt[1], 3),
                            fmtF64(&num_bufs[4], pt[2], 3),
                            fmtF64(&num_bufs[5], vg.voxel_size * 0.5, 3),
                            null,
                        });
                    }
                },
                .probe_points => |pg| {
                    for (pg.points) |pt| {
                        pt_id += 1;
                        try cw.writeLoopRow(&.{
                            rank_s,
                            fmtInt(&num_bufs[1], pt_id),
                            "probe",
                            fmtF64(&num_bufs[2], pt[0], 3),
                            fmtF64(&num_bufs[3], pt[1], 3),
                            fmtF64(&num_bufs[4], pt[2], 3),
                            null,
                            null,
                        });
                    }
                },
                .tetrahedra => {},
            }
        }
        try cw.endCategory();
    }
}

/// Encode pocket annotations directly to BinaryCIF 0.3.0 bytes (owned by caller).
pub fn encodeBcif(
    allocator: Allocator,
    entry_id: []const u8,
    result: *const candidate.DetectionResult,
) ![]u8 {
    // Emit clean mmCIF first, parse into Document, then encode via zbiokit_commons.io.bcif.
    var cif_buf: std.Io.Writer.Allocating = .init(allocator);
    defer cif_buf.deinit();
    try writeMmcif(&cif_buf.writer, entry_id, result);

    var cif_doc = try commons.io.cif_parser.Document.parse(allocator, cif_buf.written());
    defer cif_doc.deinit();

    var arena = std.heap.ArenaAllocator.init(allocator);
    defer arena.deinit();
    const aa = arena.allocator();

    const blocks = try aa.alloc(bcif.DataBlock, cif_doc.blocks.len);
    for (cif_doc.blocks, 0..) |b, bi| {
        const cats = try aa.alloc(bcif.Category, b.categories.len);
        for (b.categories, 0..) |c, ci| {
            const cols = try aa.alloc(bcif.Column, c.items.len);
            for (c.items, 0..) |item_name, col_i| {
                const vals = try aa.alloc(bcif.Value, c.row_count);
                for (0..c.row_count) |r| {
                    const cell = c.cell(r, col_i);
                    if (!cell.quoted and cell.text.len == 1 and cell.text[0] == '?') {
                        vals[r] = .{ .text = "", .kind = .unknown };
                    } else if (!cell.quoted and cell.text.len == 1 and cell.text[0] == '.') {
                        vals[r] = .{ .text = "", .kind = .not_applicable };
                    } else {
                        vals[r] = .{ .text = cell.text, .kind = .present };
                    }
                }
                cols[col_i] = .{ .name = item_name, .values = vals };
            }
            cats[ci] = .{ .name = c.name, .columns = cols };
        }
        blocks[bi] = .{ .name = b.name, .categories = cats };
    }

    const doc = bcif.Document{ .arena = arena, .blocks = blocks };
    return bcif.encode(allocator, doc);
}

fn optStr(s: []const u8) ?[]const u8 {
    return if (s.len == 0) null else s;
}

fn fmtInt(buf: *[32]u8, v: anytype) []const u8 {
    return std.fmt.bufPrint(buf, "{d}", .{v}) catch "0";
}

fn fmtSigned(buf: *[32]u8, v: i32) []const u8 {
    return std.fmt.bufPrint(buf, "{d}", .{v}) catch "0";
}

fn fmtF64(buf: *[32]u8, v: f64, comptime prec: u8) ?[]const u8 {
    if (!std.math.isFinite(v)) return null;
    return switch (prec) {
        3 => std.fmt.bufPrint(buf, "{d:.3}", .{v}) catch "0.000",
        4 => std.fmt.bufPrint(buf, "{d:.4}", .{v}) catch "0.0000",
        else => std.fmt.bufPrint(buf, "{d:.4}", .{v}) catch "0.0000",
    };
}

test "writeMmcif and encodeBcif round-trip cleanly" {
    const alloc = std.testing.allocator;
    var res = candidate.DetectionResult{
        .allocator = alloc,
        .detector = .alpha_sphere,
        .scorer = .fpocket,
        .pockets = &.{},
    };
    const bcif_bytes = try encodeBcif(alloc, "1CRN", &res);
    defer alloc.free(bcif_bytes);
    try std.testing.expect(bcif.looksLike(bcif_bytes));
}
