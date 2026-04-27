//! zpocket: Pure Zig port of fpocket protein pocket detection.
const std = @import("std");

pub const types = @import("types.zig");
pub const geometry = @import("geometry.zig");
pub const predicates = @import("predicates.zig");
pub const quickhull4d = @import("quickhull4d.zig");
pub const delaunay = @import("delaunay.zig");
pub const periodic_table = @import("periodic_table.zig");
pub const voronoi = @import("voronoi.zig");
pub const neighbor = @import("neighbor.zig");
pub const clustering = @import("clustering.zig");
pub const pocket = @import("pocket.zig");
pub const amino_acid = @import("amino_acid.zig");
pub const descriptors = @import("descriptors.zig");
pub const scoring = @import("scoring.zig");
pub const sasa = @import("sasa.zig");
pub const convex_hull = @import("convex_hull.zig");
pub const json_reader = @import("json_reader.zig");
pub const pdb_reader = @import("pdb_reader.zig");
pub const mmcif_reader = @import("mmcif_reader.zig");
pub const json_writer = @import("json_writer.zig");
pub const pdb_writer = @import("pdb_writer.zig");
pub const pqr_writer = @import("pqr_writer.zig");
pub const info_writer = @import("info_writer.zig");
pub const cif_writer = @import("cif_writer.zig");
pub const pocket_writer = @import("pocket_writer.zig");
pub const visu_writer = @import("visu_writer.zig");
pub const fpocket_output = @import("fpocket_output.zig");
pub const pipeline = @import("pipeline.zig");
pub const allocators = @import("allocators.zig");
pub const cif_tokenizer = @import("cif_tokenizer.zig");
// Trajectory readers
pub const zxdrfile = @import("zxdrfile");
pub const dcd = @import("dcd.zig");
// CLI modules — used by the executable; published here for test coverage.
pub const cli = @import("cli.zig");
pub const batch = @import("batch.zig");
pub const mdpocket = @import("mdpocket.zig");
pub const csv_writer = @import("csv_writer.zig");
pub const simd = @import("simd.zig");
pub const thread_pool = @import("thread_pool.zig");
// Energy grid modules
pub const ff_params = @import("ff_params.zig");
pub const residue_charges = @import("residue_charges.zig");
pub const topology = @import("topology.zig");
pub const coord_grid = @import("coord_grid.zig");
pub const energy = @import("energy.zig");
pub const dx_writer = @import("dx_writer.zig");

pub fn bufferedPrint(io: std.Io) !void {
    var stdout_buffer: [1024]u8 = undefined;
    var stdout_writer = std.Io.File.stdout().writerStreaming(io, &stdout_buffer);
    const stdout = &stdout_writer.interface;

    try stdout.print("zpocket: protein pocket detection\n", .{});

    try stdout.flush();
}

test {
    _ = types;
    _ = geometry;
    _ = predicates;
    _ = quickhull4d;
    _ = delaunay;
    _ = periodic_table;
    _ = voronoi;
    _ = neighbor;
    _ = clustering;
    _ = pocket;
    _ = amino_acid;
    _ = descriptors;
    _ = scoring;
    _ = sasa;
    _ = convex_hull;
    _ = json_reader;
    _ = pdb_reader;
    _ = mmcif_reader;
    _ = json_writer;
    _ = pdb_writer;
    _ = pqr_writer;
    _ = info_writer;
    _ = cif_writer;
    _ = pocket_writer;
    _ = visu_writer;
    _ = fpocket_output;
    _ = pipeline;
    _ = allocators;
    _ = cif_tokenizer;
    _ = zxdrfile;
    _ = dcd;
    _ = cli;
    _ = batch;
    _ = mdpocket;
    _ = csv_writer;
    _ = simd;
    _ = thread_pool;
    _ = ff_params;
    _ = residue_charges;
    _ = topology;
    _ = coord_grid;
    _ = energy;
    _ = dx_writer;
}
