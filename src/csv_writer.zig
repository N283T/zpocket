//! CSV writer for mdpocket descriptor output.
//!
//! Writes a header row followed by one row per pocket per frame,
//! suitable for MD trajectory analysis. Each row contains the frame
//! index, pocket rank, score, drug score, and key descriptors.
//!
//! Columns:
//! frame, pocket_rank, score, drug_score, volume, n_alpha_spheres,
//! mean_alpha_radius, alpha_density, mean_local_hyd_density,
//! polarity_score, surf_apol_vdw14, surf_pol_vdw14

const std = @import("std");
const types = @import("types.zig");

/// CSV header line (without trailing newline).
pub const csv_header = "frame,pocket_rank,score,drug_score,volume,n_alpha_spheres," ++
    "mean_alpha_radius,alpha_density,mean_local_hyd_density," ++
    "polarity_score,surf_apol_vdw14,surf_pol_vdw14";

/// Write the CSV header row to the given writer.
pub fn writeHeader(writer: *std.io.Writer) !void {
    try writer.writeAll(csv_header);
    try writer.writeByte('\n');
}

/// Write one CSV row per pocket for the given frame.
///
/// `frame_idx` — zero-based frame index from the MD trajectory.
/// `pockets`   — pockets in rank order (index 0 = rank 1).
///
/// Pockets without descriptors (`.descriptors = null`) get zeros
/// for all descriptor columns.
pub fn writeFrameRows(
    writer: *std.io.Writer,
    frame_idx: u32,
    pockets: []const types.Pocket,
) !void {
    for (pockets, 0..) |pocket, i| {
        const rank: u64 = i + 1;
        const n_alpha: u64 = pocket.sphere_indices.len;

        // Extract descriptor values, defaulting to zero when absent.
        const volume: f64 = if (pocket.descriptors) |d| d.volume else 0.0;
        const mean_alpha_radius: f64 = if (pocket.descriptors) |d| d.mean_alpha_radius else 0.0;
        const alpha_density: f64 = if (pocket.descriptors) |d| d.alpha_density else 0.0;
        const mean_local_hyd_density: f64 = if (pocket.descriptors) |d| d.mean_local_hyd_density else 0.0;
        const polarity_score: i32 = if (pocket.descriptors) |d| d.polarity_score else 0;
        const surf_apol_vdw14: f64 = if (pocket.descriptors) |d| d.surf_apol_vdw14 else 0.0;
        const surf_pol_vdw14: f64 = if (pocket.descriptors) |d| d.surf_pol_vdw14 else 0.0;

        try writer.print(
            "{d},{d},{d:.6},{d:.6},{d:.4},{d},{d:.4},{d:.4},{d:.4},{d},{d:.4},{d:.4}\n",
            .{
                frame_idx,
                rank,
                pocket.score,
                pocket.drug_score,
                volume,
                n_alpha,
                mean_alpha_radius,
                alpha_density,
                mean_local_hyd_density,
                polarity_score,
                surf_apol_vdw14,
                surf_pol_vdw14,
            },
        );
    }
}

// ===== Tests =====

test "writeHeader: produces correct header line" {
    var out: std.io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeHeader(&out.writer);

    const result = out.written();
    // Must start with "frame,pocket_rank,"
    try std.testing.expect(std.mem.startsWith(u8, result, "frame,pocket_rank,"));
    // Must end with newline
    try std.testing.expect(result.len > 0);
    try std.testing.expect(result[result.len - 1] == '\n');
    // Must contain all column names
    try std.testing.expect(std.mem.indexOf(u8, result, "score") != null);
    try std.testing.expect(std.mem.indexOf(u8, result, "drug_score") != null);
    try std.testing.expect(std.mem.indexOf(u8, result, "volume") != null);
    try std.testing.expect(std.mem.indexOf(u8, result, "n_alpha_spheres") != null);
    try std.testing.expect(std.mem.indexOf(u8, result, "surf_apol_vdw14") != null);
    try std.testing.expect(std.mem.indexOf(u8, result, "surf_pol_vdw14") != null);
}

test "writeFrameRows: empty pockets produces no rows" {
    var out: std.io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    try writeFrameRows(&out.writer, 0, &.{});

    const result = out.written();
    try std.testing.expectEqualStrings("", result);
}

test "writeFrameRows: single pocket with descriptors" {
    var out: std.io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    const desc = types.Descriptors{
        .volume = 456.78,
        .mean_alpha_radius = 4.2,
        .alpha_density = 1.3,
        .max_alpha_distance = 10.0,
        .mean_local_hyd_density = 0.8,
        .hydrophobicity_score = 0.0,
        .volume_score = 0.0,
        .polarity_score = 5,
        .charge_score = 0,
        .prop_polar_atoms = 0.0,
        .prop_apolar_alpha = 0.0,
        .flexibility = 0.0,
        .surf_pol_vdw22 = 0.0,
        .surf_apol_vdw22 = 0.0,
        .surf_vdw22 = 0.0,
        .surf_pol_vdw14 = 12.34,
        .surf_apol_vdw14 = 56.78,
        .surf_vdw14 = 0.0,
        .aa_composition = [_]u32{0} ** 20,
    };
    var indices = [_]u32{ 0, 1, 2 };
    const pockets = [_]types.Pocket{.{
        .sphere_indices = &indices,
        .score = 0.95,
        .drug_score = 0.88,
        .center = .{ 1.0, 2.0, 3.0 },
        .n_alpha_apol = 2,
        .n_alpha_pol = 1,
        .descriptors = desc,
    }};

    try writeFrameRows(&out.writer, 5, &pockets);

    const result = out.written();
    // Must start with "5,1," (frame=5, rank=1)
    try std.testing.expect(std.mem.startsWith(u8, result, "5,1,"));
    // Must contain the volume value
    try std.testing.expect(std.mem.indexOf(u8, result, "456.78") != null);
    // Must end with newline
    try std.testing.expect(result.len > 0);
    try std.testing.expect(result[result.len - 1] == '\n');
    // Must contain only one line (one pocket)
    const trimmed = std.mem.trimRight(u8, result, "\n");
    try std.testing.expect(std.mem.indexOf(u8, trimmed, "\n") == null);
}

test "writeFrameRows: pocket without descriptors uses zeros" {
    var out: std.io.Writer.Allocating = .init(std.testing.allocator);
    defer out.deinit();

    var indices = [_]u32{0};
    const pockets = [_]types.Pocket{.{
        .sphere_indices = &indices,
        .score = 0.5,
        .drug_score = 0.3,
        .center = .{ 0.0, 0.0, 0.0 },
        .n_alpha_apol = 1,
        .n_alpha_pol = 0,
        .descriptors = null,
    }};

    try writeFrameRows(&out.writer, 0, &pockets);

    const result = out.written();
    // Must start with "0,1," (frame=0, rank=1)
    try std.testing.expect(std.mem.startsWith(u8, result, "0,1,"));
    // Descriptor columns should all be zero: volume=0, n_alpha=1,
    // mean_alpha_radius=0, alpha_density=0, mean_local_hyd_density=0,
    // polarity_score=0, surf_apol_vdw14=0, surf_pol_vdw14=0
    // Check that the row contains the expected zero pattern for volume
    // (the 5th field after frame,rank,score,drug_score).
    const trimmed = std.mem.trimRight(u8, result, "\n");
    // Split and verify descriptor fields are zero-ish.
    var col_iter = std.mem.splitScalar(u8, trimmed, ',');
    // Skip frame, rank, score, drug_score
    _ = col_iter.next(); // frame
    _ = col_iter.next(); // rank
    _ = col_iter.next(); // score
    _ = col_iter.next(); // drug_score
    // volume should be 0
    const volume_str = col_iter.next().?;
    try std.testing.expect(std.mem.startsWith(u8, volume_str, "0"));
}
