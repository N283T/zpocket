const std = @import("std");
const types = @import("types.zig");

/// Write an fpocket-compatible *_info.txt file to `writer`.
/// Format matches fpocket's `write_out_fpocket_info_file` byte-for-byte.
pub fn writeInfo(
    writer: *std.Io.Writer,
    pockets: []const types.Pocket,
) !void {
    if (pockets.len == 0) {
        try writer.writeAll("No pockets found\n");
        return;
    }

    for (pockets, 0..) |pocket, i| {
        const desc = pocket.descriptors orelse continue;
        const n_spheres: usize = pocket.sphere_indices.len;

        try writer.print("Pocket {d} :\n", .{i + 1});
        try writer.print("\tScore : \t{d:.3}\n", .{pocket.score});
        try writer.print("\tDruggability Score : \t{d:.3}\n", .{pocket.drug_score});
        try writer.print("\tNumber of Alpha Spheres : \t{d}\n", .{n_spheres});
        try writer.print("\tTotal SASA : \t{d:.3}\n", .{desc.surf_vdw14});
        try writer.print("\tPolar SASA : \t{d:.3}\n", .{desc.surf_pol_vdw14});
        try writer.print("\tApolar SASA : \t{d:.3}\n", .{desc.surf_apol_vdw14});
        try writer.print("\tVolume : \t{d:.3}\n", .{desc.volume});
        try writer.print("\tMean local hydrophobic density : \t{d:.3}\n", .{desc.mean_local_hyd_density});
        try writer.print("\tMean alpha sphere radius :\t{d:.3}\n", .{desc.mean_alpha_radius});
        try writer.print("\tMean alp. sph. solvent access : \t{d:.3}\n", .{desc.mean_asph_solv_access});
        try writer.print("\tApolar alpha sphere proportion : \t{d:.3}\n", .{desc.prop_apolar_alpha});
        try writer.print("\tHydrophobicity score:\t{d:.3}\n", .{desc.hydrophobicity_score});
        try writer.print("\tVolume score: \t {d:.3}\n", .{desc.volume_score});
        try writer.print("\tPolarity score:\t {d}\n", .{desc.polarity_score});
        try writer.print("\tCharge score :\t {d}\n", .{desc.charge_score});
        try writer.print("\tProportion of polar atoms: \t{d:.3}\n", .{desc.prop_polar_atoms});
        try writer.print("\tAlpha sphere density : \t{d:.3}\n", .{desc.alpha_density});
        try writer.print("\tCent. of mass - Alpha Sphere max dist: \t{d:.3}\n", .{desc.max_alpha_distance});
        try writer.print("\tFlexibility : \t{d:.3}\n", .{desc.flexibility});
        try writer.writeByte('\n');
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

fn makeDescriptors() types.Descriptors {
    return types.Descriptors{
        .volume = 214.972,
        .mean_alpha_radius = 4.012,
        .alpha_density = 1.939,
        .max_alpha_distance = 4.650,
        .mean_local_hyd_density = 9.000,
        .hydrophobicity_score = -15.333,
        .volume_score = 3.333,
        .polarity_score = 3,
        .charge_score = -1,
        .prop_polar_atoms = 40.000,
        .prop_apolar_alpha = 0.476,
        .flexibility = 0.652,
        .surf_pol_vdw22 = 0.0,
        .surf_apol_vdw22 = 0.0,
        .surf_vdw22 = 0.0,
        .surf_pol_vdw14 = 37.501,
        .surf_apol_vdw14 = 28.983,
        .surf_vdw14 = 66.484,
        .aa_composition = [_]u32{0} ** 20,
        .convex_hull_volume = 0.0,
        .mean_asph_solv_access = 0.731,
        .nas_norm = 0.0,
        .prop_asapol_norm = 0.0,
        .mean_loc_hyd_dens_norm = 0.0,
        .as_density_norm = 0.0,
        .as_max_dst_norm = 0.0,
        .polarity_score_norm = 0.0,
    };
}

test "no pockets writes sentinel line" {
    var aw = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();

    try writeInfo(&aw.writer, &[_]types.Pocket{});

    const out = try aw.toOwnedSlice();
    defer std.testing.allocator.free(out);

    try std.testing.expectEqualStrings("No pockets found\n", out);
}

test "single pocket matches expected format" {
    var spheres = [_]u32{ 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20 };
    const pocket = types.Pocket{
        .sphere_indices = &spheres,
        .score = 0.356,
        .drug_score = 0.057,
        .center = .{ 0.0, 0.0, 0.0 },
        .n_alpha_apol = 10,
        .n_alpha_pol = 11,
        .descriptors = makeDescriptors(),
    };

    var aw = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();

    try writeInfo(&aw.writer, &[_]types.Pocket{pocket});

    const out = try aw.toOwnedSlice();
    defer std.testing.allocator.free(out);

    const expected =
        "Pocket 1 :\n" ++
        "\tScore : \t0.356\n" ++
        "\tDruggability Score : \t0.057\n" ++
        "\tNumber of Alpha Spheres : \t21\n" ++
        "\tTotal SASA : \t66.484\n" ++
        "\tPolar SASA : \t37.501\n" ++
        "\tApolar SASA : \t28.983\n" ++
        "\tVolume : \t214.972\n" ++
        "\tMean local hydrophobic density : \t9.000\n" ++
        "\tMean alpha sphere radius :\t4.012\n" ++
        "\tMean alp. sph. solvent access : \t0.731\n" ++
        "\tApolar alpha sphere proportion : \t0.476\n" ++
        "\tHydrophobicity score:\t-15.333\n" ++
        "\tVolume score: \t 3.333\n" ++
        "\tPolarity score:\t 3\n" ++
        "\tCharge score :\t -1\n" ++
        "\tProportion of polar atoms: \t40.000\n" ++
        "\tAlpha sphere density : \t1.939\n" ++
        "\tCent. of mass - Alpha Sphere max dist: \t4.650\n" ++
        "\tFlexibility : \t0.652\n" ++
        "\n";

    try std.testing.expectEqualStrings(expected, out);
}

test "pocket with null descriptors is skipped" {
    var spheres = [_]u32{0};
    const pocket_no_desc = types.Pocket{
        .sphere_indices = &spheres,
        .score = 0.5,
        .drug_score = 0.1,
        .center = .{ 0.0, 0.0, 0.0 },
        .n_alpha_apol = 0,
        .n_alpha_pol = 1,
        .descriptors = null,
    };

    var aw = std.Io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();

    try writeInfo(&aw.writer, &[_]types.Pocket{pocket_no_desc});

    const out = try aw.toOwnedSlice();
    defer std.testing.allocator.free(out);

    // Pocket header is written then skipped body — result is empty (continue before header)
    try std.testing.expectEqualStrings("", out);
}
