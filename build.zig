const std = @import("std");

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    // Trajectory readers (XTC, DCD) for `zpocket md`. `io_only` exposes just
    // ztraj's `ztraj-io` module, so ztraj's own (lazy) zsasa dependency is
    // never fetched.
    const ztraj_io = b.dependency("ztraj", .{
        .target = target,
        .optimize = optimize,
        .io_only = true,
    }).module("ztraj-io");

    // Delaunay triangulation (ztopo.regular, a 4D quickhull with exact
    // predicates).
    const ztopo = b.dependency("ztopo", .{
        .target = target,
        .optimize = optimize,
    }).module("ztopo");

    const mod = b.addModule("zpocket", .{
        .root_source_file = b.path("src/root.zig"),
        .target = target,
        .imports = &.{
            .{ .name = "ztraj-io", .module = ztraj_io },
            .{ .name = "ztopo", .module = ztopo },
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
