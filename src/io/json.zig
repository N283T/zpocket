//! Unified JSON & JSONL output writer built on `zbiokit_commons.io.jsonl.JsonWriter`.
//!
//! Automatically sanitizes non-finite floats (NaN/Inf -> JSON null).
//! Preserves top-level `pockets` keys compatible with `scripts/cmp_pockets.py`
//! while adding unified multi-detector geometry, dual-numbered lining residues,
//! mouths, and extended descriptors.

const std = @import("std");
const JsonWriter = @import("zbiokit_commons").io.jsonl.JsonWriter;
const candidate = @import("../model/candidate.zig");
const desc_mod = @import("../model/descriptors.zig");
const params_mod = @import("../model/params.zig");

/// Write a full single-structure detection result as JSON.
pub fn writeDetectionResult(
    writer: *std.Io.Writer,
    result: *const candidate.DetectionResult,
) std.Io.Writer.Error!void {
    var jw = JsonWriter.init(writer);
    try jw.beginObject();
    try jw.fieldString("detector", result.detector.name());
    try jw.fieldString("scorer", result.scorer.name());
    try jw.fieldKey("pockets");
    try writePocketArray(&jw, result.pockets, result.spheres, true);
    try jw.endObject();
    try jw.endLine();
}

/// Write a single JSONL record for batch mode (`zpocket batch`).
pub fn writeBatchLine(
    writer: *std.Io.Writer,
    file_path: []const u8,
    result: *const candidate.DetectionResult,
    elapsed_ms: f64,
) std.Io.Writer.Error!void {
    var jw = JsonWriter.init(writer);
    try jw.beginObject();
    try jw.fieldString("file", file_path);
    try jw.fieldString("status", "ok");
    try jw.fieldString("detector", result.detector.name());
    try jw.fieldString("scorer", result.scorer.name());
    try jw.fieldInt("n_pockets", result.pockets.len);
    try jw.fieldFloat("elapsed_ms", elapsed_ms);
    try jw.fieldKey("pockets");
    try writePocketArray(&jw, result.pockets, result.spheres, false);
    try jw.endObject();
    try jw.endLine();
}

/// Write a single JSONL error record for batch mode.
pub fn writeBatchError(
    writer: *std.Io.Writer,
    file_path: []const u8,
    err_msg: []const u8,
) std.Io.Writer.Error!void {
    var jw = JsonWriter.init(writer);
    try jw.beginObject();
    try jw.fieldString("file", file_path);
    try jw.fieldString("status", "error");
    try jw.fieldString("error", err_msg);
    try jw.endObject();
    try jw.endLine();
}

/// Write a single JSONL frame record for MD trajectory mode (`zpocket md`).
pub fn writeMdLine(
    writer: *std.Io.Writer,
    frame_idx: usize,
    step: i32,
    time_ps: f32,
    result: *const candidate.DetectionResult,
    elapsed_ms: f64,
) std.Io.Writer.Error!void {
    var jw = JsonWriter.init(writer);
    try jw.beginObject();
    try jw.fieldInt("frame", frame_idx);
    try jw.fieldInt("step", step);
    try jw.fieldFloat("time_ps", @floatCast(time_ps));
    try jw.fieldString("status", "ok");
    try jw.fieldInt("n_pockets", result.pockets.len);
    try jw.fieldFloat("elapsed_ms", elapsed_ms);
    try jw.fieldKey("pockets");
    try writePocketArray(&jw, result.pockets, result.spheres, false);
    try jw.endObject();
    try jw.endLine();
}

/// Write a single JSONL frame record for MD PDB-list mode.
pub fn writeMdListLine(
    writer: *std.Io.Writer,
    frame_idx: usize,
    file_path: []const u8,
    result: *const candidate.DetectionResult,
    elapsed_ms: f64,
) std.Io.Writer.Error!void {
    var jw = JsonWriter.init(writer);
    try jw.beginObject();
    try jw.fieldInt("frame", frame_idx);
    try jw.fieldString("file", file_path);
    try jw.fieldString("status", "ok");
    try jw.fieldInt("n_pockets", result.pockets.len);
    try jw.fieldFloat("elapsed_ms", elapsed_ms);
    try jw.fieldKey("pockets");
    try writePocketArray(&jw, result.pockets, result.spheres, false);
    try jw.endObject();
    try jw.endLine();
}

/// Write a single JSONL error record for MD mode.
pub fn writeMdError(
    writer: *std.Io.Writer,
    frame_idx: usize,
    err_msg: []const u8,
) std.Io.Writer.Error!void {
    var jw = JsonWriter.init(writer);
    try jw.beginObject();
    try jw.fieldInt("frame", frame_idx);
    try jw.fieldString("status", "error");
    try jw.fieldString("error", err_msg);
    try jw.endObject();
    try jw.endLine();
}

fn writePocketArray(
    jw: *JsonWriter,
    pockets: []const candidate.PocketCandidate,
    spheres: []const candidate.AlphaSphere,
    include_geometry_elements: bool,
) std.Io.Writer.Error!void {
    try jw.beginArray();
    for (pockets, 0..) |p, idx| {
        try jw.beginObject();
        try jw.fieldInt("rank", if (p.id > 0) p.id else idx + 1);
        try jw.fieldString("detector", p.detector.name());
        try jw.fieldFloat("score", p.score);
        try jw.fieldFloat("drug_score", p.drug_score);
        try jw.fieldKey("center");
        try writeVec3(jw, p.centroid);
        try jw.fieldKey("aabb_min");
        try writeVec3(jw, p.aabb_min);
        try jw.fieldKey("aabb_max");
        try writeVec3(jw, p.aabb_max);
        try jw.fieldFloat("bounding_radius", p.bounding_radius);
        try jw.fieldBool("is_void", p.is_void);

        switch (p.geometry) {
            .alpha_spheres => |as| {
                try jw.fieldInt("n_alpha_spheres", as.sphere_indices.len);
                try jw.fieldInt("n_alpha_apol", as.n_apolar);
                try jw.fieldInt("n_alpha_pol", as.n_polar);
            },
            else => {
                try jw.fieldInt("n_elements", p.geometry.elementCount());
            },
        }

        if (p.descriptors) |d| {
            try jw.fieldKey("descriptors");
            try writeDescriptors(jw, d);
        } else {
            try jw.fieldNull("descriptors");
        }

        try jw.fieldKey("lining_residues");
        try writeLiningResidues(jw, p.lining_residues);

        if (p.mouths.len > 0) {
            try jw.fieldKey("mouths");
            try jw.beginArray();
            for (p.mouths) |m| {
                try jw.beginObject();
                try jw.fieldKey("center");
                try writeVec3(jw, m.center);
                try jw.fieldFloat("area", m.area);
                try jw.fieldFloat("perimeter", m.perimeter);
                try jw.fieldFloat("effective_radius", m.effective_radius);
                try jw.fieldKey("normal");
                try writeVec3(jw, m.normal);
                try jw.fieldInt("n_triangles", m.n_triangles);
                try jw.endObject();
            }
            try jw.endArray();
        }

        if (p.tunnels.len > 0) {
            try jw.fieldKey("tunnels");
            try jw.beginArray();
            for (p.tunnels) |t| {
                try jw.beginObject();
                try jw.fieldFloat("bottleneck_radius", t.bottleneck_radius);
                try jw.fieldKey("bottleneck_point");
                try writeVec3(jw, t.bottleneck_point);
                try jw.fieldFloat("length", t.length);
                try jw.fieldFloat("straight_length", t.straight_length);
                try jw.fieldFloat("curvature", t.curvature);
                try jw.fieldInt("n_spheres", t.centerline.len);
                try jw.endObject();
            }
            try jw.endArray();
        }

        if (p.portals.len > 0) {
            try jw.fieldKey("portals");
            try jw.beginArray();
            for (p.portals) |pt| {
                try jw.beginObject();
                try jw.fieldInt("neighbor_idx", pt.neighbor_idx);
                try jw.fieldKey("position");
                try writeVec3(jw, pt.position);
                try jw.fieldFloat("portal_radius", pt.portal_radius);
                try jw.endObject();
            }
            try jw.endArray();
        }

        if (p.consensus_detectors > 0) {
            try jw.fieldInt("n_detectors", p.consensus_detectors);
            try jw.fieldKey("detector_votes");
            try jw.beginArray();
            for (p.detector_votes) |dv| try jw.writeString(dv.name());
            try jw.endArray();
        }

        if (include_geometry_elements) {
            switch (p.geometry) {
                .alpha_spheres => |as| {
                    try jw.fieldKey("alpha_spheres");
                    try jw.beginArray();
                    for (as.sphere_indices) |si| {
                        const sp = spheres[si];
                        try jw.beginObject();
                        try jw.fieldKey("center");
                        try writeVec3(jw, sp.center);
                        try jw.fieldFloat("radius", sp.radius);
                        try jw.fieldBool("is_apolar", sp.is_apolar);
                        try jw.fieldKey("neighbors");
                        try jw.beginArray();
                        for (sp.neighbor_atoms) |na| try jw.writeInt(na);
                        try jw.endArray();
                        try jw.endObject();
                    }
                    try jw.endArray();
                },
                .voxels => |vg| {
                    try jw.fieldKey("voxels");
                    try jw.beginObject();
                    try jw.fieldFloat("voxel_size", vg.voxel_size);
                    try jw.fieldInt("count", vg.points.len);
                    try jw.endObject();
                },
                .probe_points => |pg| {
                    try jw.fieldKey("probe_points");
                    try jw.beginObject();
                    try jw.fieldInt("count", pg.points.len);
                    try jw.endObject();
                },
                .tetrahedra => |tg| {
                    try jw.fieldKey("tetrahedra");
                    try jw.beginObject();
                    try jw.fieldInt("count", tg.tet_indices.len);
                    try jw.fieldFloat("tet_volume", tg.tet_volume);
                    try jw.fieldFloat("sa_volume", tg.sa_volume);
                    try jw.fieldFloat("sa_area", tg.sa_area);
                    try jw.endObject();
                },
            }
        }

        try jw.endObject();
    }
    try jw.endArray();
}

fn writeLiningResidues(jw: *JsonWriter, residues: []const candidate.ResidueRef) std.Io.Writer.Error!void {
    try jw.beginArray();
    for (residues) |r| {
        try jw.beginObject();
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
        try jw.endObject();
    }
    try jw.endArray();
}

fn writeDescriptors(jw: *JsonWriter, d: desc_mod.PocketDescriptors) std.Io.Writer.Error!void {
    try jw.beginObject();
    try jw.fieldFloat("volume", d.volume);
    try jw.fieldString("volume_method", d.volume_method.name());
    try jw.fieldFloat("surface_area", d.surface_area);
    try jw.fieldFloat("convex_hull_volume", d.convex_hull_volume);
    try jw.fieldFloat("mean_alpha_radius", d.mean_alpha_radius);
    try jw.fieldFloat("alpha_density", d.alpha_density);
    try jw.fieldFloat("max_alpha_distance", d.max_alpha_distance);
    try jw.fieldFloat("mean_local_hyd_density", d.mean_local_hyd_density);
    try jw.fieldFloat("hydrophobicity_score", d.hydrophobicity_score);
    try jw.fieldFloat("volume_score", d.volume_score);
    try jw.fieldInt("polarity_score", d.polarity_score);
    try jw.fieldInt("charge_score", d.charge_score);
    try jw.fieldFloat("prop_polar_atoms", d.prop_polar_atoms);
    try jw.fieldFloat("prop_apolar_alpha", d.prop_apolar_alpha);
    try jw.fieldFloat("mean_bfactor", d.mean_bfactor);
    try jw.fieldFloat("flexibility", d.flexibility);
    try jw.fieldInt("n_hbd", d.n_hbd);
    try jw.fieldInt("n_hba", d.n_hba);
    try jw.fieldFloat("depth_max", d.depth_max);
    try jw.fieldFloat("depth_mean", d.depth_mean);
    try jw.fieldFloat("enclosure", d.enclosure);
    try jw.fieldFloat("buriedness", d.buriedness);
    try jw.fieldFloat("radius_gyration", d.radius_gyration);
    try jw.fieldFloat("sphericity", d.sphericity);
    try jw.fieldFloat("elongation", d.elongation);
    try jw.fieldFloat("flatness", d.flatness);
    try jw.fieldFloat("anisotropy", d.anisotropy);
    try jw.fieldFloat("rugosity", d.rugosity);
    try jw.fieldFloat("shape_index_mean", d.shape_index_mean);
    try jw.fieldFloat("shape_index_p10", d.shape_index_p10);
    try jw.fieldFloat("curvedness_mean", d.curvedness_mean);
    try jw.fieldFloat("vol_norm_sasa", d.vol_norm_sasa);
    try jw.fieldFloat("area_norm_sasa", d.area_norm_sasa);
    try jw.fieldInt("n_protein_res", d.n_protein_res);
    try jw.fieldInt("mouth_count", d.mouth_count);
    try jw.fieldFloat("mouth_area", d.mouth_area);
    try jw.fieldFloat("surf_pol_vdw22", d.surf_pol_vdw22);
    try jw.fieldFloat("surf_apol_vdw22", d.surf_apol_vdw22);
    try jw.fieldFloat("surf_vdw22", d.surf_vdw22);
    try jw.fieldFloat("surf_pol_vdw14", d.surf_pol_vdw14);
    try jw.fieldFloat("surf_apol_vdw14", d.surf_apol_vdw14);
    try jw.fieldFloat("surf_vdw14", d.surf_vdw14);
    try jw.fieldInt("n_abpa", d.n_abpa);
    try jw.fieldFloat("mean_asph_solv_access", d.mean_asph_solv_access);
    try jw.fieldFloat("nas_norm", d.nas_norm);
    try jw.fieldFloat("prop_asapol_norm", d.prop_asapol_norm);
    try jw.fieldFloat("mean_loc_hyd_dens_norm", d.mean_loc_hyd_dens_norm);
    try jw.fieldFloat("as_density_norm", d.as_density_norm);
    try jw.fieldFloat("as_max_dst_norm", d.as_max_dst_norm);
    try jw.fieldFloat("polarity_score_norm", d.polarity_score_norm);
    if (d.energy_vdw_min) |v| try jw.fieldFloat("energy_vdw_min", v);
    if (d.energy_vdw_mean) |v| try jw.fieldFloat("energy_vdw_mean", v);
    if (d.energy_elec_min) |v| try jw.fieldFloat("energy_elec_min", v);
    if (d.energy_elec_mean) |v| try jw.fieldFloat("energy_elec_mean", v);
    if (d.probe_energy_sum) |v| try jw.fieldFloat("probe_energy_sum", v);
    if (d.n_probe_c > 0 or d.n_probe_oa > 0 or d.n_probe_hd > 0) {
        try jw.fieldInt("n_probe_c", d.n_probe_c);
        try jw.fieldInt("n_probe_oa", d.n_probe_oa);
        try jw.fieldInt("n_probe_hd", d.n_probe_hd);
    }
    if (d.h2_birth) |v| try jw.fieldFloat("h2_birth", v);
    if (d.h2_death) |v| try jw.fieldFloat("h2_death", v);
    if (d.h2_persistence) |v| try jw.fieldFloat("h2_persistence", v);
    if (d.r_inaccess_min) |v| try jw.fieldFloat("r_inaccess_min", v);
    if (d.r_inaccess_mean) |v| try jw.fieldFloat("r_inaccess_mean", v);
    if (d.pocketness) |v| try jw.fieldFloat("pocketness", v);
    if (d.r_clear_max) |v| try jw.fieldFloat("r_clear_max", v);
    if (d.burial_mean) |v| try jw.fieldFloat("burial_mean", v);
    if (d.flow_sa_volume) |v| try jw.fieldFloat("flow_sa_volume", v);
    if (d.tunnel_bottleneck) |v| try jw.fieldFloat("tunnel_bottleneck", v);
    if (d.tunnel_length) |v| try jw.fieldFloat("tunnel_length", v);
    if (d.tunnel_curvature) |v| try jw.fieldFloat("tunnel_curvature", v);
    if (d.n_portals > 0) try jw.fieldInt("n_portals", d.n_portals);
    try jw.fieldKey("aa_composition");
    try jw.beginArray();
    for (d.aa_composition) |c| try jw.writeInt(c);
    try jw.endArray();
    try jw.endObject();
}

fn writeVec3(jw: *JsonWriter, v: [3]f64) std.Io.Writer.Error!void {
    try jw.beginArray();
    try jw.writeFloat(v[0]);
    try jw.writeFloat(v[1]);
    try jw.writeFloat(v[2]);
    try jw.endArray();
}

test "writeDetectionResult produces valid JSON" {
    const alloc = std.testing.allocator;
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();

    const res = candidate.DetectionResult{
        .allocator = alloc,
        .detector = .alpha_sphere,
        .scorer = .fpocket,
        .pockets = &.{},
    };
    try writeDetectionResult(&aw.writer, &res);
    var parsed = try std.json.parseFromSlice(std.json.Value, alloc, aw.written(), .{});
    defer parsed.deinit();
    try std.testing.expectEqualStrings("alpha_sphere", parsed.value.object.get("detector").?.string);
}
