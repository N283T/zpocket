//! Embedded Pure-Zig GBDT Models for `zpocket sasrank`.
//!
//! NOTE: Initial bootstrap heuristic trees are shipped here so `zpocket sasrank`
//! operates end-to-end with zero external files before trained LightGBM weights
//! are exported by `sasrank-trainer` (`models_export.zig`) and dropped directly
//! into this file.
//!
//! Public model symbols (stable contract for `models_export.zig`):
//!   - `pub const ligand_model: gbdt.Model`
//!   - `pub const cryptic_static_model: gbdt.Model`
//!   - `pub const cryptic_physics_model: gbdt.Model`

const std = @import("std");
const gbdt = @import("gbdt.zig");

/// Profile selector for built-in embedded models.
pub const Profile = enum {
    /// General ligand binding-site model (34 static SAS features).
    ligand,
    /// Cryptic binding-site model (34 static SAS features, or 40 features with `--physics`).
    cryptic,

    pub fn name(self: Profile) []const u8 {
        return switch (self) {
            .ligand => "ligand",
            .cryptic => "cryptic",
        };
    }

    pub fn fromString(s: []const u8) ?Profile {
        if (std.ascii.eqlIgnoreCase(s, "ligand") or std.ascii.eqlIgnoreCase(s, "general")) return .ligand;
        if (std.ascii.eqlIgnoreCase(s, "cryptic")) return .cryptic;
        return null;
    }
};

/// Select the embedded compiled model for `(profile, use_physics)`.
pub fn selectEmbedded(profile: Profile, use_physics: bool) gbdt.Model {
    return switch (profile) {
        .ligand => ligand_model,
        .cryptic => if (use_physics) cryptic_physics_model else cryptic_static_model,
    };
}

// ===== Bootstrap Heuristic Trees (Replaced by LightGBM `models_export.zig`) =====
// Feature indices (matching `features.FEATURE_NAMES`):
//   2 = protrusion_10, 7 = enclosure_42, 9 = apolar_c_frac, 10 = aromatic_wsum,
//   28 = gatekeeper_frac, 33 = probe_helmholtz,
//   35 = local_rigidity_cv, 36 = prs_effectiveness, 39 = rotamer_gate_gain

const boot_tree_enclosure = gbdt.Tree{
    .feature_idx = &.{ 7, 7 },
    .threshold = &.{ 0.42, 0.62 },
    .left_child = &.{ -1, -2 },
    .right_child = &.{ 1, -3 },
    .leaf_values = &.{ -0.95, 0.15, 0.85 },
};

const boot_tree_protrusion = gbdt.Tree{
    .feature_idx = &.{ 2, 2 },
    .threshold = &.{ 55.0, 95.0 },
    .left_child = &.{ -1, -2 },
    .right_child = &.{ 1, -3 },
    .leaf_values = &.{ -0.60, 0.25, 0.70 },
};

const boot_tree_chemistry = gbdt.Tree{
    .feature_idx = &.{ 9, 10 },
    .threshold = &.{ 0.28, 0.35 },
    .left_child = &.{ -1, -2 },
    .right_child = &.{ 1, -3 },
    .leaf_values = &.{ -0.35, 0.20, 0.55 },
};

const boot_tree_helmholtz = gbdt.Tree{
    .feature_idx = &.{ 33, 33 },
    .threshold = &.{ -1.8, -0.9 },
    .left_child = &.{ -1, -2 },
    .right_child = &.{ 1, -3 },
    .leaf_values = &.{ 0.75, 0.25, -0.45 },
};

const boot_tree_cryptic_static = gbdt.Tree{
    .feature_idx = &.{ 28, 7 },
    .threshold = &.{ 0.45, 0.50 },
    .left_child = &.{ -1, -2 },
    .right_child = &.{ 1, -3 },
    .leaf_values = &.{ -0.25, 0.20, 0.55 },
};

const boot_tree_cryptic_physics = gbdt.Tree{
    .feature_idx = &.{ 35, 39 },
    .threshold = &.{ 0.35, 0.15 },
    .left_child = &.{ -1, -2 },
    .right_child = &.{ 1, -3 },
    .leaf_values = &.{ -0.15, 0.25, 0.65 },
};

const boot_tree_prs = gbdt.Tree{
    .feature_idx = &.{36},
    .threshold = &.{0.55},
    .left_child = &.{-1},
    .right_child = &.{-2},
    .leaf_values = &.{ -0.10, 0.35 },
};

/// Embedded general ligand-binding SASRank model (bootstrap; replaced by LightGBM weights).
pub const ligand_model: gbdt.Model = .{
    .name = "sasrank-ligand-bootstrap",
    .n_features = 40,
    .use_physics = false,
    .base_score = -0.30,
    .default_point_threshold = 0.35,
    .trees = &.{
        boot_tree_enclosure,
        boot_tree_protrusion,
        boot_tree_chemistry,
        boot_tree_helmholtz,
    },
};

/// Embedded cryptic-site static SASRank model (34 static features; bootstrap).
pub const cryptic_static_model: gbdt.Model = .{
    .name = "sasrank-cryptic-static-bootstrap",
    .n_features = 40,
    .use_physics = false,
    .base_score = -0.35,
    .default_point_threshold = 0.35,
    .trees = &.{
        boot_tree_enclosure,
        boot_tree_protrusion,
        boot_tree_chemistry,
        boot_tree_helmholtz,
        boot_tree_cryptic_static,
    },
};

/// Embedded cryptic-site physics-augmented SASRank model (34 static + 6 physics features; bootstrap).
pub const cryptic_physics_model: gbdt.Model = .{
    .name = "sasrank-cryptic-physics-bootstrap",
    .n_features = 40,
    .use_physics = true,
    .base_score = -0.35,
    .default_point_threshold = 0.35,
    .trees = &.{
        boot_tree_enclosure,
        boot_tree_protrusion,
        boot_tree_chemistry,
        boot_tree_helmholtz,
        boot_tree_cryptic_static,
        boot_tree_cryptic_physics,
        boot_tree_prs,
    },
};

test "models: all embedded models pass structural validation" {
    try ligand_model.validate();
    try cryptic_static_model.validate();
    try cryptic_physics_model.validate();
}
