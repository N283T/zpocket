const std = @import("std");

/// Write PyMOL visualization script (.pml).
/// When use_stp=false, residue name "STP" is replaced with "01".
pub fn writePymol(
    writer: *std.io.Writer,
    pdb_out_name: []const u8,
    use_stp: bool,
) !void {
    const resn = if (use_stp) "STP" else "01";
    // Two tab characters appear in the original fpocket .pml output; they cannot
    // be embedded in Zig multiline string literals, so the lines are written
    // individually with explicit "\t" escapes.
    try writer.print("from pymol import cmd,stored\n", .{});
    try writer.print("load {s}\n", .{pdb_out_name});
    try writer.print("#select pockets, resn {s}\n", .{resn});
    try writer.print("stored.list=[]\n", .{});
    try writer.print(
        "cmd.iterate(\"(resn {s})\",\"stored.list.append(resi)\")\t#read info about residues {s}\n",
        .{ resn, resn },
    );
    try writer.print("#print stored.list\n", .{});
    try writer.print("lastSTP=stored.list[-1]\t#get the index of the last residu\n", .{});
    try writer.print("hide lines, resn {s}\n", .{resn});
    try writer.print("\n", .{});
    try writer.print("#show spheres, resn {s}\n", .{resn});
    try writer.print(
        "for my_index in range(1,int(lastSTP)+1): cmd.select(\"pocket\"+str(my_index), \"resn {s} and resi \"+str(my_index))\n",
        .{resn},
    );
    try writer.print(
        "for my_index in range(2,int(lastSTP)+2): cmd.color(my_index,\"pocket\"+str(my_index))\n",
        .{},
    );
    try writer.print(
        "for my_index in range(1,int(lastSTP)+1): cmd.show(\"spheres\",\"pocket\"+str(my_index))\n",
        .{},
    );
    try writer.print(
        "for my_index in range(1,int(lastSTP)+1): cmd.set(\"sphere_scale\",\"0.3\",\"pocket\"+str(my_index))\n",
        .{},
    );
    try writer.print(
        "for my_index in range(1,int(lastSTP)+1): cmd.set(\"sphere_transparency\",\"0.1\",\"pocket\"+str(my_index))\n",
        .{},
    );
}

/// Write PyMOL launcher shell script.
pub fn writePymolSh(
    writer: *std.io.Writer,
    pml_name: []const u8,
) !void {
    try writer.print(
        \\#!/bin/bash
        \\pymol {s}
        \\
    , .{pml_name});
}

/// Write VMD Tcl visualization script (.tcl).
/// When use_stp=false, residue name "STP" is replaced with "01".
pub fn writeVmd(
    writer: *std.io.Writer,
    pdb_out_name: []const u8,
    pqr_name: []const u8,
    use_stp: bool,
) !void {
    const resn = if (use_stp) "STP" else "01";
    // Irregular indentation matches fpocket's output exactly.
    try writer.print(
        \\proc highlighting {{ colorId representation id selection }} {{
        \\   puts "highlighting $id"
        \\   mol representation $representation
        \\   mol material "Diffuse"
        \\    mol color $colorId
        \\   mol selection $selection
        \\   mol addrep $id
        \\}}
        \\
        \\set id [mol new {s} type pdb]
        \\mol delrep top $id
        \\highlighting Name "Lines" $id "protein"
        \\highlighting Name "Licorice" $id "not protein and not resname {s}"
        \\highlighting Element "NewCartoon" $id "protein"
        \\highlighting "ColorID 7" "VdW 0.4" $id "protein and occupancy>0.95"
        \\set id [mol new {s} type pqr]
        \\                        mol selection "all"
        \\                         mol material "Glass3"
        \\                         mol delrep top $id
        \\                         mol representation "QuickSurf 0.3"
        \\                         mol color ResId $id
        \\                         mol addrep $id
        \\highlighting Index "Points 1" $id "resname {s}"
        \\display rendermode GLSL
        \\
    , .{ pdb_out_name, resn, pqr_name, resn });
}

/// Write VMD launcher shell script.
pub fn writeVmdSh(
    writer: *std.io.Writer,
    pdb_out_name: []const u8,
    tcl_name: []const u8,
) !void {
    try writer.print(
        \\#!/bin/bash
        \\vmd {s} -e {s}
        \\
    , .{ pdb_out_name, tcl_name });
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

test "writePymol with STP" {
    var aw = std.io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();
    try writePymol(&aw.writer, "tiny_out.pdb", true);
    const out = aw.writer.buffer[0..aw.writer.end];
    try std.testing.expect(std.mem.indexOf(u8, out, "load tiny_out.pdb") != null);
    try std.testing.expect(std.mem.indexOf(u8, out, "resn STP") != null);
    try std.testing.expect(std.mem.indexOf(u8, out, "resn 01") == null);
    try std.testing.expect(std.mem.indexOf(u8, out, "sphere_transparency") != null);
}

test "writePymol without STP" {
    var aw = std.io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();
    try writePymol(&aw.writer, "tiny_out.pdb", false);
    const out = aw.writer.buffer[0..aw.writer.end];
    try std.testing.expect(std.mem.indexOf(u8, out, "resn 01") != null);
    try std.testing.expect(std.mem.indexOf(u8, out, "resn STP") == null);
    try std.testing.expect(std.mem.indexOf(u8, out, "residues 01") != null);
}

test "writePymolSh" {
    var aw = std.io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();
    try writePymolSh(&aw.writer, "tiny.pml");
    const out = aw.writer.buffer[0..aw.writer.end];
    try std.testing.expect(std.mem.indexOf(u8, out, "#!/bin/bash") != null);
    try std.testing.expect(std.mem.indexOf(u8, out, "pymol tiny.pml") != null);
}

test "writeVmd with STP" {
    var aw = std.io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();
    try writeVmd(&aw.writer, "tiny_out.pdb", "tiny_pockets.pqr", true);
    const out = aw.writer.buffer[0..aw.writer.end];
    try std.testing.expect(std.mem.indexOf(u8, out, "mol new tiny_out.pdb type pdb") != null);
    try std.testing.expect(std.mem.indexOf(u8, out, "mol new tiny_pockets.pqr type pqr") != null);
    try std.testing.expect(std.mem.indexOf(u8, out, "resname STP") != null);
    try std.testing.expect(std.mem.indexOf(u8, out, "display rendermode GLSL") != null);
}

test "writeVmd without STP" {
    var aw = std.io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();
    try writeVmd(&aw.writer, "tiny_out.pdb", "tiny_pockets.pqr", false);
    const out = aw.writer.buffer[0..aw.writer.end];
    try std.testing.expect(std.mem.indexOf(u8, out, "resname 01") != null);
    try std.testing.expect(std.mem.indexOf(u8, out, "resname STP") == null);
}

test "writeVmdSh" {
    var aw = std.io.Writer.Allocating.init(std.testing.allocator);
    defer aw.deinit();
    try writeVmdSh(&aw.writer, "tiny_out.pdb", "tiny.tcl");
    const out = aw.writer.buffer[0..aw.writer.end];
    try std.testing.expect(std.mem.indexOf(u8, out, "#!/bin/bash") != null);
    try std.testing.expect(std.mem.indexOf(u8, out, "vmd tiny_out.pdb -e tiny.tcl") != null);
}
