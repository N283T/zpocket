//! Tabular CSV and Apache Parquet writers built on `zbiokit_commons.io.{csv, parquet}`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const commons = @import("zbiokit_commons");
const pq_writer = commons.io.parquet.writer;
const candidate = @import("../model/candidate.zig");

/// Single flat row representing one detected pocket (for CSV or Parquet tables).
pub const PocketRow = struct {
    entry_id: []const u8,
    frame: i32 = 0,
    rank: i32,
    detector: []const u8,
    scorer: []const u8,
    score: f64,
    drug_score: f64,
    volume: f64,
    surface_area: f64,
    depth_max: f64,
    enclosure: f64,
    radius_gyration: f64,
    hydrophobicity: f64,
    prop_polar_atoms: f64,
    charge_score: i32,
    n_hbd: i32,
    n_hba: i32,
    n_elements: i32,
    n_lining_residues: i32,
    is_void: bool,
    center_x: f64,
    center_y: f64,
    center_z: f64,
    surf_apol_vdw14: f64,
    surf_pol_vdw14: f64,
    mean_alpha_radius: f64,
    alpha_density: f64,
    mean_local_hyd_density: f64,
    polarity_score: i32,
};

pub fn rowFromPocket(
    entry_id: []const u8,
    frame: i32,
    p: candidate.PocketCandidate,
    scorer_name: []const u8,
) PocketRow {
    const d = p.descriptors orelse @import("../model/descriptors.zig").PocketDescriptors{};
    return .{
        .entry_id = entry_id,
        .frame = frame,
        .rank = @intCast(p.id),
        .detector = p.detector.name(),
        .scorer = scorer_name,
        .score = p.score,
        .drug_score = p.drug_score,
        .volume = d.volume,
        .surface_area = d.surface_area,
        .depth_max = d.depth_max,
        .enclosure = d.enclosure,
        .radius_gyration = d.radius_gyration,
        .hydrophobicity = d.hydrophobicity_score,
        .prop_polar_atoms = d.prop_polar_atoms,
        .charge_score = d.charge_score,
        .n_hbd = @intCast(d.n_hbd),
        .n_hba = @intCast(d.n_hba),
        .n_elements = @intCast(p.geometry.elementCount()),
        .n_lining_residues = @intCast(p.lining_residues.len),
        .is_void = p.is_void,
        .center_x = p.centroid[0],
        .center_y = p.centroid[1],
        .center_z = p.centroid[2],
        .surf_apol_vdw14 = d.surf_apol_vdw14,
        .surf_pol_vdw14 = d.surf_pol_vdw14,
        .mean_alpha_radius = d.mean_alpha_radius,
        .alpha_density = d.alpha_density,
        .mean_local_hyd_density = d.mean_local_hyd_density,
        .polarity_score = d.polarity_score,
    };
}

pub const csv_header =
    "entry_id,frame,rank,detector,scorer,score,drug_score,volume,surface_area," ++
    "depth_max,enclosure,radius_gyration,hydrophobicity,prop_polar_atoms," ++
    "charge_score,n_hbd,n_hba,n_elements,n_lining_residues,is_void," ++
    "center_x,center_y,center_z,surf_apol_vdw14,surf_pol_vdw14," ++
    "mean_alpha_radius,alpha_density,mean_local_hyd_density,polarity_score";

pub fn writeCsvHeader(writer: *std.Io.Writer) std.Io.Writer.Error!void {
    try writer.writeAll(csv_header);
    try writer.writeByte('\n');
}

pub fn writeCsvRow(writer: *std.Io.Writer, r: PocketRow) std.Io.Writer.Error!void {
    var cw = commons.io.csv.Writer.init(writer, .{});
    try cw.writeField(r.entry_id);
    try writer.print(
        ",{d},{d},{s},{s},{d:.6},{d:.6},{d:.4},{d:.4},{d:.4},{d:.4},{d:.4},{d:.4},{d:.4},{d},{d},{d},{d},{d},{s},{d:.4},{d:.4},{d:.4},{d:.4},{d:.4},{d:.4},{d:.4},{d:.4},{d}\n",
        .{
            r.frame,
            r.rank,
            r.detector,
            r.scorer,
            r.score,
            r.drug_score,
            r.volume,
            r.surface_area,
            r.depth_max,
            r.enclosure,
            r.radius_gyration,
            r.hydrophobicity,
            r.prop_polar_atoms,
            r.charge_score,
            r.n_hbd,
            r.n_hba,
            r.n_elements,
            r.n_lining_residues,
            if (r.is_void) "true" else "false",
            r.center_x,
            r.center_y,
            r.center_z,
            r.surf_apol_vdw14,
            r.surf_pol_vdw14,
            r.mean_alpha_radius,
            r.alpha_density,
            r.mean_local_hyd_density,
            r.polarity_score,
        },
    );
}

/// Write `rows` as a Snappy-compressed Apache Parquet table.
pub fn writeParquet(
    allocator: Allocator,
    writer: *std.Io.Writer,
    rows: []const PocketRow,
) !void {
    const n = rows.len;
    const entry_ids = try allocator.alloc([]const u8, n);
    defer allocator.free(entry_ids);
    const frames = try allocator.alloc(i32, n);
    defer allocator.free(frames);
    const ranks = try allocator.alloc(i32, n);
    defer allocator.free(ranks);
    const detectors = try allocator.alloc([]const u8, n);
    defer allocator.free(detectors);
    const scorers = try allocator.alloc([]const u8, n);
    defer allocator.free(scorers);
    const scores = try allocator.alloc(f64, n);
    defer allocator.free(scores);
    const drug_scores = try allocator.alloc(f64, n);
    defer allocator.free(drug_scores);
    const volumes = try allocator.alloc(f64, n);
    defer allocator.free(volumes);
    const surface_areas = try allocator.alloc(f64, n);
    defer allocator.free(surface_areas);
    const depth_maxs = try allocator.alloc(f64, n);
    defer allocator.free(depth_maxs);
    const enclosures = try allocator.alloc(f64, n);
    defer allocator.free(enclosures);
    const rgs = try allocator.alloc(f64, n);
    defer allocator.free(rgs);
    const hydros = try allocator.alloc(f64, n);
    defer allocator.free(hydros);
    const pol_atoms = try allocator.alloc(f64, n);
    defer allocator.free(pol_atoms);
    const charges = try allocator.alloc(i32, n);
    defer allocator.free(charges);
    const hbds = try allocator.alloc(i32, n);
    defer allocator.free(hbds);
    const hbas = try allocator.alloc(i32, n);
    defer allocator.free(hbas);
    const elems = try allocator.alloc(i32, n);
    defer allocator.free(elems);
    const n_res = try allocator.alloc(i32, n);
    defer allocator.free(n_res);
    const voids = try allocator.alloc(bool, n);
    defer allocator.free(voids);
    const cxs = try allocator.alloc(f64, n);
    defer allocator.free(cxs);
    const cys = try allocator.alloc(f64, n);
    defer allocator.free(cys);
    const czs = try allocator.alloc(f64, n);
    defer allocator.free(czs);
    const sasa_a14 = try allocator.alloc(f64, n);
    defer allocator.free(sasa_a14);
    const sasa_p14 = try allocator.alloc(f64, n);
    defer allocator.free(sasa_p14);

    for (rows, 0..) |r, i| {
        entry_ids[i] = r.entry_id;
        frames[i] = r.frame;
        ranks[i] = r.rank;
        detectors[i] = r.detector;
        scorers[i] = r.scorer;
        scores[i] = r.score;
        drug_scores[i] = r.drug_score;
        volumes[i] = r.volume;
        surface_areas[i] = r.surface_area;
        depth_maxs[i] = r.depth_max;
        enclosures[i] = r.enclosure;
        rgs[i] = r.radius_gyration;
        hydros[i] = r.hydrophobicity;
        pol_atoms[i] = r.prop_polar_atoms;
        charges[i] = r.charge_score;
        hbds[i] = r.n_hbd;
        hbas[i] = r.n_hba;
        elems[i] = r.n_elements;
        n_res[i] = r.n_lining_residues;
        voids[i] = r.is_void;
        cxs[i] = r.center_x;
        cys[i] = r.center_y;
        czs[i] = r.center_z;
        sasa_a14[i] = r.surf_apol_vdw14;
        sasa_p14[i] = r.surf_pol_vdw14;
    }

    const cols = [_]pq_writer.ColumnSpec{
        .{ .name = "entry_id", .values = .{ .string = entry_ids } },
        .{ .name = "frame", .values = .{ .int32 = frames } },
        .{ .name = "rank", .values = .{ .int32 = ranks } },
        .{ .name = "detector", .values = .{ .string = detectors } },
        .{ .name = "scorer", .values = .{ .string = scorers } },
        .{ .name = "score", .values = .{ .double = scores } },
        .{ .name = "drug_score", .values = .{ .double = drug_scores } },
        .{ .name = "volume", .values = .{ .double = volumes } },
        .{ .name = "surface_area", .values = .{ .double = surface_areas } },
        .{ .name = "depth_max", .values = .{ .double = depth_maxs } },
        .{ .name = "enclosure", .values = .{ .double = enclosures } },
        .{ .name = "radius_gyration", .values = .{ .double = rgs } },
        .{ .name = "hydrophobicity", .values = .{ .double = hydros } },
        .{ .name = "prop_polar_atoms", .values = .{ .double = pol_atoms } },
        .{ .name = "charge_score", .values = .{ .int32 = charges } },
        .{ .name = "n_hbd", .values = .{ .int32 = hbds } },
        .{ .name = "n_hba", .values = .{ .int32 = hbas } },
        .{ .name = "n_elements", .values = .{ .int32 = elems } },
        .{ .name = "n_lining_residues", .values = .{ .int32 = n_res } },
        .{ .name = "is_void", .values = .{ .boolean = voids } },
        .{ .name = "center_x", .values = .{ .double = cxs } },
        .{ .name = "center_y", .values = .{ .double = cys } },
        .{ .name = "center_z", .values = .{ .double = czs } },
        .{ .name = "surf_apol_vdw14", .values = .{ .double = sasa_a14 } },
        .{ .name = "surf_pol_vdw14", .values = .{ .double = sasa_p14 } },
    };

    try pq_writer.writeTable(allocator, writer, &cols, .{
        .codec = .snappy,
        .created_by = "zpocket 0.2.0",
    });
}

test "writeParquet writes valid Parquet magic header and footer" {
    const alloc = std.testing.allocator;
    const rows = [_]PocketRow{.{
        .entry_id = "1CRN",
        .rank = 1,
        .detector = "alpha_sphere",
        .scorer = "fpocket",
        .score = 0.75,
        .drug_score = 0.62,
        .volume = 350.0,
        .surface_area = 180.0,
        .depth_max = 6.5,
        .enclosure = 0.71,
        .radius_gyration = 3.2,
        .hydrophobicity = 12.0,
        .prop_polar_atoms = 35.0,
        .charge_score = 0,
        .n_hbd = 4,
        .n_hba = 5,
        .n_elements = 25,
        .n_lining_residues = 12,
        .is_void = false,
        .center_x = 1.0,
        .center_y = 2.0,
        .center_z = 3.0,
        .surf_apol_vdw14 = 120.0,
        .surf_pol_vdw14 = 60.0,
        .mean_alpha_radius = 4.1,
        .alpha_density = 2.2,
        .mean_local_hyd_density = 10.0,
        .polarity_score = 4,
    }};
    var aw: std.Io.Writer.Allocating = .init(alloc);
    defer aw.deinit();
    try writeParquet(alloc, &aw.writer, &rows);
    const bytes = aw.written();
    try std.testing.expect(bytes.len > 12);
    try std.testing.expectEqualStrings("PAR1", bytes[0..4]);
    try std.testing.expectEqualStrings("PAR1", bytes[bytes.len - 4 ..]);

    // Read back with zbiokit_commons pure-Zig Parquet reader.
    var pf = try commons.io.parquet.ParquetFile.openSlice(alloc, bytes);
    defer pf.deinit();
    try std.testing.expectEqual(@as(usize, 1), pf.numRows());
    try std.testing.expectEqual(@as(usize, 25), pf.numColumns());
}
