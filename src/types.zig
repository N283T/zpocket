const std = @import("std");

/// Truncation error for checked FixedString construction.
pub const TruncationError = error{StringTooLong};

/// Fixed-size string for atom/chain names (max 4 characters).
/// Eliminates per-atom string allocations.
pub const FixedString4 = struct {
    data: [4]u8 = .{ 0, 0, 0, 0 },
    len: u8 = 0,

    /// Create from a slice (truncates silently if > 4 chars).
    /// Prefer fromSliceChecked() at input boundaries.
    pub fn fromSlice(s: []const u8) FixedString4 {
        var result = FixedString4{};
        const copy_len: u8 = @intCast(@min(s.len, 4));
        @memcpy(result.data[0..copy_len], s[0..copy_len]);
        result.len = copy_len;
        return result;
    }

    /// Create from a slice, returning error if input exceeds 4 characters.
    pub fn fromSliceChecked(s: []const u8) TruncationError!FixedString4 {
        if (s.len > 4) return error.StringTooLong;
        return fromSlice(s);
    }

    /// Get as slice.
    pub fn slice(self: *const FixedString4) []const u8 {
        return self.data[0..self.len];
    }

    /// Check equality with another FixedString4.
    pub fn eql(self: *const FixedString4, other: *const FixedString4) bool {
        return self.len == other.len and std.mem.eql(u8, self.slice(), other.slice());
    }

    /// Check equality with a slice.
    pub fn eqlSlice(self: *const FixedString4, s: []const u8) bool {
        return self.len == s.len and std.mem.eql(u8, self.slice(), s);
    }
};

/// Fixed-size string for residue names (max 5 characters).
/// Supports mmCIF 5-character comp_id (extended CCD IDs).
pub const FixedString5 = struct {
    data: [5]u8 = .{ 0, 0, 0, 0, 0 },
    len: u8 = 0,

    /// Create from a slice (truncates silently if > 5 chars).
    /// Prefer fromSliceChecked() at input boundaries.
    pub fn fromSlice(s: []const u8) FixedString5 {
        var result = FixedString5{};
        const copy_len: u8 = @intCast(@min(s.len, 5));
        @memcpy(result.data[0..copy_len], s[0..copy_len]);
        result.len = copy_len;
        return result;
    }

    /// Create from a slice, returning error if input exceeds 5 characters.
    pub fn fromSliceChecked(s: []const u8) TruncationError!FixedString5 {
        if (s.len > 5) return error.StringTooLong;
        return fromSlice(s);
    }

    /// Get as slice.
    pub fn slice(self: *const FixedString5) []const u8 {
        return self.data[0..self.len];
    }

    /// Check equality with another FixedString5.
    pub fn eql(self: *const FixedString5, other: *const FixedString5) bool {
        return self.len == other.len and std.mem.eql(u8, self.slice(), other.slice());
    }

    /// Check equality with a slice.
    pub fn eqlSlice(self: *const FixedString5, s: []const u8) bool {
        return self.len == s.len and std.mem.eql(u8, self.slice(), s);
    }
};

/// Atom data in Structure-of-Arrays layout for cache-friendly access.
/// Each field is a contiguous slice of length atomCount().
pub const AtomData = struct {
    /// X coordinates in Angstroms.
    x: []f64,
    /// Y coordinates in Angstroms.
    y: []f64,
    /// Z coordinates in Angstroms.
    z: []f64,
    /// Van der Waals radii in Angstroms.
    vdw_radius: []f64,
    /// B-factors (temperature factors) for flexibility estimation.
    bfactor: []f64,
    /// Atom names (e.g., "CA", "CB", "N", "O").
    atom_name: []FixedString4,
    /// Residue names (e.g., "ALA", "GLY").
    residue_name: []FixedString5,
    /// Chain identifiers (e.g., "A", "B").
    chain_id: []FixedString4,
    /// Residue sequence numbers.
    residue_num: []i32,
    /// Atomic numbers (e.g., 6=C, 7=N, 8=O, 16=S).
    element: []u8,
    /// Whether each atom is polar (N, O, S, etc.).
    is_polar: []bool,
    /// Allocator used for all slices.
    allocator: std.mem.Allocator,

    /// Return the number of atoms.
    pub fn atomCount(self: AtomData) usize {
        return self.x.len;
    }

    /// Free all allocated slices. The struct is poisoned to `undefined`
    /// afterwards to catch use-after-free in debug builds.
    pub fn deinit(self: *AtomData) void {
        self.allocator.free(self.x);
        self.allocator.free(self.y);
        self.allocator.free(self.z);
        self.allocator.free(self.vdw_radius);
        self.allocator.free(self.bfactor);
        self.allocator.free(self.atom_name);
        self.allocator.free(self.residue_name);
        self.allocator.free(self.chain_id);
        self.allocator.free(self.residue_num);
        self.allocator.free(self.element);
        self.allocator.free(self.is_polar);
        self.* = undefined;
    }
};

/// The two atom sets of one structure: ATOM records for pocket detection,
/// and ATOM plus non-water HETATM records for SASA burial (fpocket's
/// pdb_w_lig). Both come from a single pass over the file.
pub const AtomSets = struct {
    detection: AtomData,
    sasa: AtomData,

    pub fn deinit(self: *AtomSets) void {
        self.detection.deinit();
        self.sasa.deinit();
        self.* = undefined;
    }
};

/// Growable Structure-of-Arrays lists that become an `AtomData`.
pub const AtomDataBuilder = struct {
    x: std.ArrayListUnmanaged(f64) = .empty,
    y: std.ArrayListUnmanaged(f64) = .empty,
    z: std.ArrayListUnmanaged(f64) = .empty,
    vdw_radius: std.ArrayListUnmanaged(f64) = .empty,
    bfactor: std.ArrayListUnmanaged(f64) = .empty,
    atom_name: std.ArrayListUnmanaged(FixedString4) = .empty,
    residue_name: std.ArrayListUnmanaged(FixedString5) = .empty,
    chain_id: std.ArrayListUnmanaged(FixedString4) = .empty,
    residue_num: std.ArrayListUnmanaged(i32) = .empty,
    element: std.ArrayListUnmanaged(u8) = .empty,
    is_polar: std.ArrayListUnmanaged(bool) = .empty,

    const builder_fields = @typeInfo(AtomDataBuilder).@"struct".field_names;

    /// One atom's fields.
    pub const Atom = struct {
        x: f64,
        y: f64,
        z: f64,
        vdw_radius: f64,
        bfactor: f64,
        atom_name: FixedString4,
        residue_name: FixedString5,
        chain_id: FixedString4,
        residue_num: i32,
        element: u8,
        is_polar: bool,
    };

    pub fn len(self: AtomDataBuilder) usize {
        return self.x.items.len;
    }

    pub fn ensureTotalCapacity(self: *AtomDataBuilder, allocator: std.mem.Allocator, n: usize) std.mem.Allocator.Error!void {
        inline for (builder_fields) |name| {
            try @field(self, name).ensureTotalCapacity(allocator, n);
        }
    }

    pub fn append(self: *AtomDataBuilder, allocator: std.mem.Allocator, atom: Atom) std.mem.Allocator.Error!void {
        inline for (builder_fields) |name| {
            try @field(self, name).append(allocator, @field(atom, name));
        }
    }

    pub fn deinit(self: *AtomDataBuilder, allocator: std.mem.Allocator) void {
        inline for (builder_fields) |name| {
            @field(self, name).deinit(allocator);
        }
        self.* = undefined;
    }

    /// Move the lists into an `AtomData` owned by the caller. The builder is
    /// left empty (still valid for `deinit`).
    pub fn toOwned(self: *AtomDataBuilder, allocator: std.mem.Allocator) std.mem.Allocator.Error!AtomData {
        var result: AtomData = undefined;
        result.allocator = allocator;
        var done: usize = 0;
        errdefer inline for (builder_fields, 0..) |name, i| {
            if (i < done) allocator.free(@field(result, name));
        };
        inline for (builder_fields) |name| {
            @field(result, name) = try @field(self, name).toOwnedSlice(allocator);
            done += 1;
        }
        return result;
    }
};

/// Test helper: fail unless `a` and `b` hold the same atoms, field by field.
pub fn expectEqualAtomData(a: AtomData, b: AtomData) !void {
    inline for (@typeInfo(AtomDataBuilder).@"struct".field_names) |name| {
        try std.testing.expectEqualSlices(@typeInfo(@TypeOf(@field(a, name))).pointer.child, @field(a, name), @field(b, name));
    }
}

/// A Voronoi alpha sphere used in pocket detection.
/// Each sphere is the circumsphere of a Delaunay tetrahedron formed by four neighboring atoms.
pub const AlphaSphere = struct {
    /// Center of the sphere in Angstroms.
    center: [3]f64,
    /// Radius of the sphere in Angstroms.
    radius: f64,
    /// Indices of the four neighboring atoms that define this sphere.
    neighbor_atoms: [4]u32,
    /// True if the sphere is surrounded primarily by apolar atoms.
    is_apolar: bool,
    /// Electrostatic energy assigned from energy grid (0.0 when grids not computed).
    electrostatic_energy: f32 = 0.0,
};

/// Per-atom SASA values for PDB output (fpocket's a0/dA/abpa fields).
/// Indexed by global atom index. Only populated for atoms contacted by pockets.
pub const AtomSasa = struct {
    /// SASA with 1.4 Å probe (written as bfactor in PDB output).
    a0: f64 = 0.0,
    /// Proportion of apolar atoms among those burying this atom's test points.
    /// Written as occupancy in PDB output (fpocket's abpa_sourrounding_prob).
    abpa_prob: f64 = 0.0,
    /// Alpha Binding Pocket Atom flag (polar atom where SASA decreased within threshold).
    abpa: bool = false,
};

/// Descriptors characterizing a detected pocket.
/// Mirrors the descriptor set computed by fpocket.
pub const Descriptors = struct {
    /// Pocket volume in cubic Angstroms: the union of the alpha spheres,
    /// each shrunk by 1.6 A.
    volume: f64,
    /// How `volume` was computed. `.monte_carlo` under `.exact` means the
    /// exact computation failed for this pocket and the estimate was used.
    volume_method: VolumeMethod = .exact,
    /// Mean radius of alpha spheres in the pocket.
    mean_alpha_radius: f64,
    /// Alpha sphere density: mean pairwise distance between sphere centers.
    alpha_density: f64,
    /// Maximum distance between any two alpha sphere centers.
    max_alpha_distance: f64,
    /// Mean local hydrophobic density around pocket spheres.
    mean_local_hyd_density: f64,
    /// Hydrophobicity score based on surrounding residue composition.
    hydrophobicity_score: f64,
    /// Mean amino acid side-chain volume score for unique surrounding residues.
    volume_score: f64,
    /// Count of unique polar residues (polarity == 1) contributing to the pocket.
    polarity_score: i32,
    /// Net charge contribution from surrounding residues.
    charge_score: i32,
    /// Percentage of polar atoms lining the pocket (0.0–100.0).
    prop_polar_atoms: f64,
    /// Proportion of apolar alpha spheres in the pocket (0.0–1.0).
    prop_apolar_alpha: f64,
    /// Mean B-factor of pocket-lining atoms (flexibility proxy).
    flexibility: f64,
    /// Polar van der Waals surface area using 2.2 Å probe.
    surf_pol_vdw22: f64,
    /// Apolar van der Waals surface area using 2.2 Å probe.
    surf_apol_vdw22: f64,
    /// Total van der Waals surface area using 2.2 Å probe (polar + apolar).
    surf_vdw22: f64,
    /// Polar van der Waals surface area using 1.4 Å probe.
    surf_pol_vdw14: f64,
    /// Apolar van der Waals surface area using 1.4 Å probe.
    surf_apol_vdw14: f64,
    /// Total van der Waals surface area using 1.4 Å probe.
    surf_vdw14: f64,
    /// Amino acid composition: counts for the 20 standard residues.
    aa_composition: [20]u32,
    /// Volume of the convex hull of alpha sphere centers (cubic Angstroms).
    /// Used in scoring formula (fpocket pscoring.c:245).
    /// 0.0 when fewer than 10 alpha spheres (fpocket convention).
    convex_hull_volume: f64 = 0.0,
    /// Mean alpha sphere solvent accessibility: for each sphere,
    /// dist(center, barycenter_of_4_neighbor_atoms) / radius, averaged.
    mean_asph_solv_access: f64 = 0.0,
    /// Normalized number of alpha spheres (min-max across pockets).
    nas_norm: f64 = 0.0,
    /// Normalized proportion of apolar alpha spheres (min-max across pockets).
    prop_asapol_norm: f64 = 0.0,
    /// Normalized mean local hydrophobic density (min-max across pockets).
    mean_loc_hyd_dens_norm: f64 = 0.0,
    /// Normalized alpha sphere density (min-max across pockets).
    as_density_norm: f64 = 0.0,
    /// Normalized maximum alpha sphere distance (min-max across pockets).
    as_max_dst_norm: f64 = 0.0,
    /// Normalized polarity score (min-max across pockets).
    polarity_score_norm: f64 = 0.0,
    /// Number of Alpha Binding Pocket Atoms (polar atoms with decreased SASA).
    n_abpa: u32 = 0,
};

/// A detected protein pocket, referencing alpha spheres by index.
pub const Pocket = struct {
    /// Indices into the global AlphaSphere slice.
    sphere_indices: []u32,
    /// Binding-site prediction score (higher = more likely to be a real binding pocket).
    score: f64,
    /// Drug-score combining volume, polarity, and hydrophobicity.
    drug_score: f64,
    /// Geometric center of the pocket in Angstroms.
    center: [3]f64,
    /// Number of apolar alpha spheres in this pocket.
    n_alpha_apol: u32,
    /// Number of polar alpha spheres in this pocket.
    n_alpha_pol: u32,
    /// Detailed descriptors; null if not yet computed.
    descriptors: ?Descriptors,
};

/// Parameters controlling the fpocket pipeline.
/// Default values match the fpocket publication.
/// How the pocket `volume` descriptor is computed.
pub const VolumeMethod = enum {
    /// Volume of the union of the alpha spheres, each shrunk by 1.6 A,
    /// computed exactly from their regular triangulation
    /// (`ztopo.measure.unionOfBalls`).
    exact,
    /// fpocket's Monte Carlo estimate of the same union (100 x
    /// `mc_iterations` samples in a bounding box).
    monte_carlo,
};

pub const PipelineParams = struct {
    /// Minimum allowed alpha sphere radius in Angstroms.
    min_alpha_radius: f64 = 3.4,
    /// Maximum allowed alpha sphere radius in Angstroms.
    max_alpha_radius: f64 = 6.2,
    /// Distance cutoff for single-linkage clustering of alpha spheres (Angstroms).
    clustering_distance: f64 = 2.4,
    /// Minimum number of alpha spheres required to form a pocket.
    min_spheres_per_pocket: u32 = 15,
    /// Minimum number of apolar neighbors for an apolar alpha sphere.
    min_apolar_neighbors: u32 = 3,
    /// How the pocket volume is computed.
    volume_method: VolumeMethod = .exact,
    /// Number of Monte Carlo iterations for volume estimation.
    mc_iterations: u32 = 300,
    /// Minimum alpha sphere density threshold for pocket acceptance.
    min_alpha_density: f64 = 0.7,
    /// Electronegativity threshold for classifying atoms as apolar.
    apolar_electroneg_threshold: f64 = 2.8,
    /// Minimum proportion of apolar alpha spheres to keep a pocket during
    /// the quality filter (fpocket's refine_min_apolar_asphere_prop).
    refine_min_apolar_proportion: f64 = 0.0,
    /// Worker threads for the per-pocket descriptors (1 = no threads). With
    /// more than one, the pipeline's allocator must be thread-safe. Results
    /// do not depend on the thread count.
    n_threads: u32 = 1,

    /// Validation error returned by validate().
    pub const ValidationError = error{InvalidParams};

    /// Validate that parameter values are consistent and within sensible ranges.
    /// Call this before running the pipeline to catch configuration mistakes.
    pub fn validate(self: PipelineParams) ValidationError!void {
        // Reject NaN/infinity first (NaN comparisons are always false in IEEE 754).
        if (!std.math.isFinite(self.min_alpha_radius)) return error.InvalidParams;
        if (!std.math.isFinite(self.max_alpha_radius)) return error.InvalidParams;
        if (!std.math.isFinite(self.clustering_distance)) return error.InvalidParams;
        if (self.min_alpha_radius < 0.0) return error.InvalidParams;
        if (self.max_alpha_radius < 0.0) return error.InvalidParams;
        if (self.min_alpha_radius > self.max_alpha_radius) return error.InvalidParams;
        if (self.clustering_distance <= 0.0) return error.InvalidParams;
        if (self.min_spheres_per_pocket == 0) return error.InvalidParams;
        if (self.mc_iterations == 0) return error.InvalidParams;
        if (!std.math.isFinite(self.min_alpha_density)) return error.InvalidParams;
        if (self.min_alpha_density < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.refine_min_apolar_proportion)) return error.InvalidParams;
        if (self.refine_min_apolar_proportion < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.apolar_electroneg_threshold)) return error.InvalidParams;
        if (self.apolar_electroneg_threshold < 0.0) return error.InvalidParams;
        if (self.n_threads == 0) return error.InvalidParams;
    }
};

// ===== Tests =====

test "PipelineParams default values" {
    const params = PipelineParams{};

    try std.testing.expectEqual(@as(f64, 3.4), params.min_alpha_radius);
    try std.testing.expectEqual(@as(f64, 6.2), params.max_alpha_radius);
    try std.testing.expectEqual(@as(f64, 2.4), params.clustering_distance);
    try std.testing.expectEqual(@as(u32, 15), params.min_spheres_per_pocket);
    try std.testing.expectEqual(@as(u32, 3), params.min_apolar_neighbors);
    try std.testing.expectEqual(@as(u32, 300), params.mc_iterations);
    try std.testing.expectEqual(@as(f64, 0.7), params.min_alpha_density);
    try std.testing.expectEqual(@as(f64, 2.8), params.apolar_electroneg_threshold);
}

test "PipelineParams validate: defaults pass" {
    const params = PipelineParams{};
    try params.validate();
}

test "PipelineParams validate: inverted radius range fails" {
    const params = PipelineParams{ .min_alpha_radius = 10.0, .max_alpha_radius = 3.4 };
    try std.testing.expectError(error.InvalidParams, params.validate());
}

test "PipelineParams validate: negative radius fails" {
    const params = PipelineParams{ .min_alpha_radius = -1.0 };
    try std.testing.expectError(error.InvalidParams, params.validate());
}

test "PipelineParams validate: zero min_spheres fails" {
    const params = PipelineParams{ .min_spheres_per_pocket = 0 };
    try std.testing.expectError(error.InvalidParams, params.validate());
}

test "PipelineParams validate: zero mc_iterations fails" {
    const params = PipelineParams{ .mc_iterations = 0 };
    try std.testing.expectError(error.InvalidParams, params.validate());
}

test "PipelineParams validate: NaN radius fails" {
    const params = PipelineParams{ .min_alpha_radius = std.math.nan(f64) };
    try std.testing.expectError(error.InvalidParams, params.validate());
}

test "PipelineParams validate: infinity clustering_distance fails" {
    const params = PipelineParams{ .clustering_distance = std.math.inf(f64) };
    try std.testing.expectError(error.InvalidParams, params.validate());
}

test "PipelineParams validate: negative min_alpha_density fails" {
    const params = PipelineParams{ .min_alpha_density = -0.1 };
    try std.testing.expectError(error.InvalidParams, params.validate());
}

test "PipelineParams validate: NaN refine_min_apolar_proportion fails" {
    const params = PipelineParams{ .refine_min_apolar_proportion = std.math.nan(f64) };
    try std.testing.expectError(error.InvalidParams, params.validate());
}

test "PipelineParams validate: negative apolar_electroneg_threshold fails" {
    const params = PipelineParams{ .apolar_electroneg_threshold = -1.0 };
    try std.testing.expectError(error.InvalidParams, params.validate());
}

test "FixedString4 fromSlice and slice" {
    const s1 = FixedString4.fromSlice("CA");
    try std.testing.expectEqualStrings("CA", s1.slice());
    try std.testing.expectEqual(@as(u8, 2), s1.len);

    const s2 = FixedString4.fromSlice("ALA");
    try std.testing.expectEqualStrings("ALA", s2.slice());
    try std.testing.expectEqual(@as(u8, 3), s2.len);

    // Truncation for > 4 chars
    const s3 = FixedString4.fromSlice("WATER");
    try std.testing.expectEqualStrings("WATE", s3.slice());
    try std.testing.expectEqual(@as(u8, 4), s3.len);

    // Empty string
    const s4 = FixedString4.fromSlice("");
    try std.testing.expectEqualStrings("", s4.slice());
    try std.testing.expectEqual(@as(u8, 0), s4.len);
}

test "FixedString4 fromSliceChecked: valid inputs" {
    const s1 = try FixedString4.fromSliceChecked("CA");
    try std.testing.expectEqualStrings("CA", s1.slice());

    const s2 = try FixedString4.fromSliceChecked("ABCD");
    try std.testing.expectEqualStrings("ABCD", s2.slice());

    const s3 = try FixedString4.fromSliceChecked("");
    try std.testing.expectEqualStrings("", s3.slice());
}

test "FixedString4 fromSliceChecked: too long returns error" {
    const result = FixedString4.fromSliceChecked("TOOLONG");
    try std.testing.expectError(error.StringTooLong, result);
}

test "FixedString4 equality" {
    const s1 = FixedString4.fromSlice("CA");
    const s2 = FixedString4.fromSlice("CA");
    const s3 = FixedString4.fromSlice("CB");

    try std.testing.expect(s1.eql(&s2));
    try std.testing.expect(!s1.eql(&s3));
    try std.testing.expect(s1.eqlSlice("CA"));
    try std.testing.expect(!s1.eqlSlice("CB"));
}

test "FixedString5 fromSlice and slice" {
    const s1 = FixedString5.fromSlice("ALA");
    try std.testing.expectEqualStrings("ALA", s1.slice());
    try std.testing.expectEqual(@as(u8, 3), s1.len);

    // 5-character comp_id (mmCIF extended CCD)
    const s2 = FixedString5.fromSlice("A1234");
    try std.testing.expectEqualStrings("A1234", s2.slice());
    try std.testing.expectEqual(@as(u8, 5), s2.len);

    // Truncation for > 5 chars
    const s3 = FixedString5.fromSlice("ABCDEF");
    try std.testing.expectEqualStrings("ABCDE", s3.slice());
    try std.testing.expectEqual(@as(u8, 5), s3.len);

    // Empty string
    const s4 = FixedString5.fromSlice("");
    try std.testing.expectEqualStrings("", s4.slice());
    try std.testing.expectEqual(@as(u8, 0), s4.len);
}

test "FixedString5 fromSliceChecked: valid inputs" {
    const s1 = try FixedString5.fromSliceChecked("ALA");
    try std.testing.expectEqualStrings("ALA", s1.slice());

    const s2 = try FixedString5.fromSliceChecked("A1234");
    try std.testing.expectEqualStrings("A1234", s2.slice());

    const s3 = try FixedString5.fromSliceChecked("");
    try std.testing.expectEqualStrings("", s3.slice());
}

test "FixedString5 fromSliceChecked: too long returns error" {
    const result = FixedString5.fromSliceChecked("ABCDEF");
    try std.testing.expectError(error.StringTooLong, result);
}

test "FixedString5 equality" {
    const s1 = FixedString5.fromSlice("ALA");
    const s2 = FixedString5.fromSlice("ALA");
    const s3 = FixedString5.fromSlice("GLY");

    try std.testing.expect(s1.eql(&s2));
    try std.testing.expect(!s1.eql(&s3));
    try std.testing.expect(s1.eqlSlice("ALA"));
    try std.testing.expect(!s1.eqlSlice("GLY"));
}

test "AtomData atomCount" {
    const allocator = std.testing.allocator;

    const n = 3;
    var data = AtomData{
        .x = try allocator.alloc(f64, n),
        .y = try allocator.alloc(f64, n),
        .z = try allocator.alloc(f64, n),
        .vdw_radius = try allocator.alloc(f64, n),
        .bfactor = try allocator.alloc(f64, n),
        .atom_name = try allocator.alloc(FixedString4, n),
        .residue_name = try allocator.alloc(FixedString5, n),
        .chain_id = try allocator.alloc(FixedString4, n),
        .residue_num = try allocator.alloc(i32, n),
        .element = try allocator.alloc(u8, n),
        .is_polar = try allocator.alloc(bool, n),
        .allocator = allocator,
    };
    defer data.deinit();

    try std.testing.expectEqual(@as(usize, 3), data.atomCount());
}

test "AtomData deinit no leaks" {
    const allocator = std.testing.allocator;

    const n = 5;
    var data = AtomData{
        .x = try allocator.alloc(f64, n),
        .y = try allocator.alloc(f64, n),
        .z = try allocator.alloc(f64, n),
        .vdw_radius = try allocator.alloc(f64, n),
        .bfactor = try allocator.alloc(f64, n),
        .atom_name = try allocator.alloc(FixedString4, n),
        .residue_name = try allocator.alloc(FixedString5, n),
        .chain_id = try allocator.alloc(FixedString4, n),
        .residue_num = try allocator.alloc(i32, n),
        .element = try allocator.alloc(u8, n),
        .is_polar = try allocator.alloc(bool, n),
        .allocator = allocator,
    };
    // Populate a few fields to ensure no double-free or use-after-free
    data.x[0] = 1.0;
    data.y[0] = 2.0;
    data.z[0] = 3.0;
    data.element[0] = 6; // Carbon
    data.is_polar[0] = false;
    data.atom_name[0] = FixedString4.fromSlice("CA");
    data.residue_name[0] = FixedString5.fromSlice("ALA");
    data.chain_id[0] = FixedString4.fromSlice("A");

    // deinit frees all slices; std.testing.allocator detects leaks
    data.deinit();
}

test "AtomDataBuilder: toOwned moves the atoms and leaves the builder empty" {
    const allocator = std.testing.allocator;
    var builder: AtomDataBuilder = .{};
    defer builder.deinit(allocator);
    try builder.append(allocator, .{
        .x = 1,
        .y = 2,
        .z = 3,
        .vdw_radius = 1.7,
        .bfactor = 10,
        .atom_name = FixedString4.fromSlice("CA"),
        .residue_name = FixedString5.fromSlice("ALA"),
        .chain_id = FixedString4.fromSlice("A"),
        .residue_num = 7,
        .element = 6,
        .is_polar = false,
    });
    var data = try builder.toOwned(allocator);
    defer data.deinit();
    try std.testing.expectEqual(@as(usize, 0), builder.len());
    try std.testing.expectEqual(@as(usize, 1), data.atomCount());
    try std.testing.expectEqual(@as(f64, 2), data.y[0]);
    try std.testing.expectEqualStrings("ALA", data.residue_name[0].slice());
    try std.testing.expectEqual(@as(i32, 7), data.residue_num[0]);
}
