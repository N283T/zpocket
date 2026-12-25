const std = @import("std");

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    // Shared ZBioKit infrastructure (PDB/mmCIF/BCIF/traj/JSONL/Parquet/MRC/DX,
    // Lean 4-proven spatial.Grid/AutoGrid, parallel/batch execution, elements).
    const commons_mod = b.dependency("zbiokit_commons", .{
        .target = target,
        .optimize = optimize,
    }).module("zbiokit_commons");

    // Regular (weighted Delaunay) triangulation and exact union-of-balls volume.
    const ztopo = b.dependency("ztopo", .{
        .target = target,
        .optimize = optimize,
    }).module("ztopo");

    // Elastic Network Model (ANM / pfANM / GNM / RTB), Perturbation Response
    // Scanning (PRS / LRT allostery), and rigid-residue all-atom mode lifting.
    const znma = b.dependency("znma", .{
        .target = target,
        .optimize = optimize,
    }).module("znma");

    const mod = b.addModule("zpocket", .{
        .root_source_file = b.path("src/root.zig"),
        .target = target,
        .optimize = optimize,
        .imports = &.{
            .{ .name = "zbiokit_commons", .module = commons_mod },
            .{ .name = "ztopo", .module = ztopo },
            .{ .name = "znma", .module = znma },
        },
    });

    const exe = b.addExecutable(.{
        .name = "zpocket",
        .root_module = b.createModule(.{
            .root_source_file = b.path("src/main.zig"),
            .target = target,
            .optimize = optimize,
            .imports = &.{
                .{ .name = "zpocket", .module = mod },
                .{ .name = "zbiokit_commons", .module = commons_mod },
            },
        }),
    });
    b.installArtifact(exe);

    const run_step = b.step("run", "Run zpocket");
    const run_cmd = b.addRunArtifact(exe);
    run_cmd.step.dependOn(b.getInstallStep());
    run_cmd.addPassthruArgs();
    run_step.dependOn(&run_cmd.step);

    const mod_tests = b.addTest(.{ .root_module = mod });
    const exe_tests = b.addTest(.{ .root_module = exe.root_module });
    const test_step = b.step("test", "Run unit tests");
    test_step.dependOn(&b.addRunArtifact(mod_tests).step);
    test_step.dependOn(&b.addRunArtifact(exe_tests).step);

    // Benchmark executable: zig build bench -Doptimize=ReleaseFast -- <input> [iterations] [threads]
    const bench_exe = b.addExecutable(.{
        .name = "zpocket-bench",
        .root_module = b.createModule(.{
            .root_source_file = b.path("bench/main.zig"),
            .target = target,
            .optimize = .ReleaseFast,
            .imports = &.{
                .{ .name = "zpocket", .module = mod },
            },
        }),
    });
    b.installArtifact(bench_exe);

    const bench_step = b.step("bench", "Run benchmarks");
    const bench_cmd = b.addRunArtifact(bench_exe);
    bench_cmd.step.dependOn(b.getInstallStep());
    bench_cmd.addPassthruArgs();
    bench_step.dependOn(&bench_cmd.step);
}
