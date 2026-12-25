//! Unified multi-detector dispatch interface.
//!
//! Phase 1 ships Engine 1 (`alpha_sphere`). Phase 2 workers add `.castp`,
//! `.grid_ray`, `.dual_probe`, `.energy_probe`, and `.topofield` as separate
//! sibling modules wired into `run()` here.

const std = @import("std");
const sv = @import("../model/structure_view.zig");
const params_mod = @import("../model/params.zig");
const candidate = @import("../model/candidate.zig");
const timing_mod = @import("../timing.zig");

pub const alpha_sphere = @import("alpha_sphere.zig");

pub const DetectorError = error{
    DetectorNotImplemented,
    NonFiniteInput,
    InputOutOfRange,
    OutOfMemory,
};

pub const RawDetection = struct {
    allocator: std.mem.Allocator,
    detector: params_mod.DetectorKind,
    candidates: []candidate.PocketCandidate,
    spheres: []candidate.AlphaSphere = &.{},

    pub fn deinit(self: *RawDetection) void {
        for (self.candidates) |*p| p.deinit(self.allocator);
        if (self.candidates.len > 0) self.allocator.free(self.candidates);
        if (self.spheres.len > 0) self.allocator.free(self.spheres);
        self.* = undefined;
    }
};

/// Run the selected non-AI pocket detector engine on `atoms`.
pub fn run(
    allocator: std.mem.Allocator,
    atoms: sv.StructureView,
    params: params_mod.PipelineParams,
    timing: ?*timing_mod.Timing,
) DetectorError!RawDetection {
    return switch (params.detector) {
        .alpha_sphere => blk: {
            const raw = try alpha_sphere.detect(allocator, atoms, params.alpha_sphere, timing);
            break :blk .{
                .allocator = allocator,
                .detector = .alpha_sphere,
                .candidates = raw.candidates,
                .spheres = raw.spheres,
            };
        },
        .castp, .grid_ray, .dual_probe, .energy_probe, .topofield => error.DetectorNotImplemented,
    };
}
