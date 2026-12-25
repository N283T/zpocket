//! Unified configuration and parameter types for multi-detector zpocket.

const std = @import("std");

/// Non-AI pocket detection engine selector.
/// Phase 1 ships `.alpha_sphere`; Phase 2 drops in `.castp`, `.grid_ray`,
/// `.dual_probe`, `.energy_probe`, and `.topofield` behind the same interface.
pub const DetectorKind = enum {
    alpha_sphere,
    castp,
    grid_ray,
    dual_probe,
    energy_probe,
    topofield,

    pub fn name(self: DetectorKind) []const u8 {
        return switch (self) {
            .alpha_sphere => "alpha_sphere",
            .castp => "castp",
            .grid_ray => "grid_ray",
            .dual_probe => "dual_probe",
            .energy_probe => "energy_probe",
            .topofield => "topofield",
        };
    }

    pub fn fromString(s: []const u8) ?DetectorKind {
        if (std.ascii.eqlIgnoreCase(s, "alpha_sphere") or std.ascii.eqlIgnoreCase(s, "alpha-sphere") or std.ascii.eqlIgnoreCase(s, "fpocket")) return .alpha_sphere;
        if (std.ascii.eqlIgnoreCase(s, "castp")) return .castp;
        if (std.ascii.eqlIgnoreCase(s, "grid_ray") or std.ascii.eqlIgnoreCase(s, "grid-ray") or std.ascii.eqlIgnoreCase(s, "ligsite")) return .grid_ray;
        if (std.ascii.eqlIgnoreCase(s, "dual_probe") or std.ascii.eqlIgnoreCase(s, "dual-probe") or std.ascii.eqlIgnoreCase(s, "ghecom")) return .dual_probe;
        if (std.ascii.eqlIgnoreCase(s, "energy_probe") or std.ascii.eqlIgnoreCase(s, "energy-probe") or std.ascii.eqlIgnoreCase(s, "sitemap")) return .energy_probe;
        if (std.ascii.eqlIgnoreCase(s, "topofield")) return .topofield;
        return null;
    }
};

/// Pluggable pocket scoring / ranking model.
pub const ScorerKind = enum {
    fpocket,
    geometric,
    druggability,
    energy,

    pub fn name(self: ScorerKind) []const u8 {
        return switch (self) {
            .fpocket => "fpocket",
            .geometric => "geometric",
            .druggability => "druggability",
            .energy => "energy",
        };
    }

    pub fn fromString(s: []const u8) ?ScorerKind {
        if (std.ascii.eqlIgnoreCase(s, "fpocket")) return .fpocket;
        if (std.ascii.eqlIgnoreCase(s, "geometric")) return .geometric;
        if (std.ascii.eqlIgnoreCase(s, "druggability")) return .druggability;
        if (std.ascii.eqlIgnoreCase(s, "energy")) return .energy;
        return null;
    }
};

/// How pocket volume was computed.
pub const VolumeMethod = enum {
    /// Exact union of spheres via `ztopo.measure.unionOfBallsOf`.
    exact,
    /// Deterministic Monte Carlo estimate (100 x mc_iterations).
    monte_carlo,
    /// Exact analytical tetrahedra-minus-balls volume (CASTp).
    analytical_tet,
    /// Discretized voxel volume (`n_voxels * voxel_size^3`).
    voxel,

    pub fn name(self: VolumeMethod) []const u8 {
        return switch (self) {
            .exact => "exact",
            .monte_carlo => "monte_carlo",
            .analytical_tet => "analytical_tet",
            .voxel => "voxel",
        };
    }
};

/// Parameters controlling the alpha-sphere (fpocket-style) detector.
pub const AlphaSphereParams = struct {
    min_alpha_radius: f64 = 3.4,
    max_alpha_radius: f64 = 6.2,
    clustering_distance: f64 = 2.4,
    min_spheres_per_pocket: u32 = 15,
    min_apolar_neighbors: u32 = 3,
    volume_method: VolumeMethod = .exact,
    mc_iterations: u32 = 300,
    min_alpha_density: f64 = 0.7,
    apolar_electroneg_threshold: f64 = 2.8,
    refine_min_apolar_proportion: f64 = 0.0,

    pub const ValidationError = error{InvalidParams};

    pub fn validate(self: AlphaSphereParams) ValidationError!void {
        if (!std.math.isFinite(self.min_alpha_radius)) return error.InvalidParams;
        if (!std.math.isFinite(self.max_alpha_radius)) return error.InvalidParams;
        if (!std.math.isFinite(self.clustering_distance)) return error.InvalidParams;
        if (self.min_alpha_radius < 0.0) return error.InvalidParams;
        if (self.max_alpha_radius < 0.0) return error.InvalidParams;
        if (self.min_alpha_radius > self.max_alpha_radius) return error.InvalidParams;
        if (self.clustering_distance <= 0.0) return error.InvalidParams;
        if (self.min_spheres_per_pocket == 0) return error.InvalidParams;
        if (self.mc_iterations == 0) return error.InvalidParams;
        if (!std.math.isFinite(self.min_alpha_density) or self.min_alpha_density < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.refine_min_apolar_proportion) or self.refine_min_apolar_proportion < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.apolar_electroneg_threshold) or self.apolar_electroneg_threshold < 0.0) return error.InvalidParams;
    }
};

/// Top-level pipeline parameters.
pub const PipelineParams = struct {
    detector: DetectorKind = .alpha_sphere,
    scorer: ScorerKind = .fpocket,
    alpha_sphere: AlphaSphereParams = .{},
    /// Worker threads for per-pocket descriptors & energy grids (1 = sequential).
    n_threads: u32 = 1,
    /// Compute per-pocket VdW & electrostatic energy grids.
    enable_energy: bool = false,

    pub const ValidationError = error{InvalidParams};

    pub fn validate(self: PipelineParams) ValidationError!void {
        try self.alpha_sphere.validate();
        if (self.n_threads == 0) return error.InvalidParams;
    }
};

test "PipelineParams defaults and validation" {
    const p = PipelineParams{};
    try p.validate();
    try std.testing.expectEqual(DetectorKind.alpha_sphere, p.detector);
    try std.testing.expectEqual(ScorerKind.fpocket, p.scorer);

    const bad = PipelineParams{ .alpha_sphere = .{ .min_alpha_radius = 10.0, .max_alpha_radius = 3.0 } };
    try std.testing.expectError(error.InvalidParams, bad.validate());
    try std.testing.expectError(error.InvalidParams, (PipelineParams{ .n_threads = 0 }).validate());
}

test "DetectorKind and ScorerKind string parsing" {
    try std.testing.expectEqual(DetectorKind.alpha_sphere, DetectorKind.fromString("fpocket").?);
    try std.testing.expectEqual(DetectorKind.castp, DetectorKind.fromString("CASTp").?);
    try std.testing.expectEqual(DetectorKind.grid_ray, DetectorKind.fromString("ligsite").?);
    try std.testing.expectEqual(DetectorKind.dual_probe, DetectorKind.fromString("ghecom").?);
    try std.testing.expectEqual(DetectorKind.energy_probe, DetectorKind.fromString("sitemap").?);
    try std.testing.expectEqual(DetectorKind.topofield, DetectorKind.fromString("topofield").?);
    try std.testing.expectEqual(@as(?DetectorKind, null), DetectorKind.fromString("unknown"));
}
