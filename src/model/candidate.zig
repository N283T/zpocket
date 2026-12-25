//! Unified `PocketCandidate` representation shared across all pocket detectors,
//! descriptor calculators, scorers, and output writers.

const std = @import("std");
const Allocator = std.mem.Allocator;
const params_mod = @import("params.zig");
const desc_mod = @import("descriptors.zig");
const sv = @import("structure_view.zig");

/// Compact stack-allocated ASCII identifier (up to 8 bytes) so `ResidueRef`
/// is a self-contained value type with no lifetime coupling to input buffers.
pub const ShortStr = struct {
    data: [8]u8 = @splat(0),
    len: u8 = 0,

    pub fn fromSlice(s: []const u8) ShortStr {
        var out: ShortStr = .{};
        const n: u8 = @intCast(@min(s.len, 8));
        @memcpy(out.data[0..n], s[0..n]);
        out.len = n;
        return out;
    }

    pub fn slice(self: *const ShortStr) []const u8 {
        return self.data[0..self.len];
    }

    pub fn eql(self: ShortStr, other: ShortStr) bool {
        return self.len == other.len and std.mem.eql(u8, self.data[0..self.len], other.data[0..other.len]);
    }
};

/// Dual-numbered residue identity (preserves both mmCIF `label_*` and PDB/author `auth_*`).
pub const ResidueRef = struct {
    label_asym_id: ShortStr = .{},
    label_seq_id: i32 = sv.null_seq_id,
    auth_asym_id: ShortStr = .{},
    auth_seq_id: i32 = 0,
    ins_code: u8 = 0,
    comp_id: ShortStr = .{},

    pub fn hasLabelSeq(self: ResidueRef) bool {
        return self.label_seq_id != sv.null_seq_id;
    }
};

/// A pocket mouth opening connecting a cavity to the bulk exterior.
pub const Mouth = struct {
    center: [3]f64,
    area: f64,
    effective_radius: f64,
    n_triangles: u32 = 0,
    perimeter: f64 = 0.0,
    normal: [3]f64 = .{ 0, 0, 0 },
};

/// A single centerline sphere along a Voronoi exit tunnel (CAVER/MOLE style).
pub const TunnelSphere = struct {
    center: [3]f64,
    radius: f64,
};

/// Exit tunnel connecting a pocket interior to the bulk exterior.
pub const TunnelInfo = struct {
    bottleneck_radius: f64 = 0.0,
    bottleneck_point: [3]f64 = .{ 0, 0, 0 },
    length: f64 = 0.0,
    straight_length: f64 = 0.0,
    curvature: f64 = 1.0,
    centerline: []TunnelSphere = &.{},

    pub fn deinit(self: *TunnelInfo, allocator: Allocator) void {
        if (self.centerline.len > 0) allocator.free(self.centerline);
        self.* = undefined;
    }
};

/// Inter-pocket steric portal connecting two adjacent sub-pockets (TopoField).
pub const Portal = struct {
    /// 0-based index of the neighbor sub-pocket in the detection result (updated to 1-based rank after ranking if applicable, or stable pocket index).
    neighbor_idx: u32,
    /// World-space 3D saddle position of the steric constriction in Angstroms.
    position: [3]f64,
    /// Exact continuous clearance radius at the portal saddle in Angstroms.
    portal_radius: f64,
};

/// A Voronoi alpha sphere (circumsphere of a Delaunay tetrahedron).
pub const AlphaSphere = struct {
    center: [3]f64,
    radius: f64,
    neighbor_atoms: [4]u32,
    is_apolar: bool,
    electrostatic_energy: f32 = 0.0,
};

/// Per-atom pocket-facing SASA values (a0 / abpa_prob / abpa).
pub const AtomSasa = struct {
    a0: f64 = 0.0,
    abpa_prob: f64 = 0.0,
    abpa: bool = false,
};

/// Detector-specific geometry payload of a `PocketCandidate`.
pub const Geometry = union(enum) {
    alpha_spheres: AlphaSphereGeometry,
    tetrahedra: TetrahedraGeometry,
    voxels: VoxelGeometry,
    probe_points: ProbePointGeometry,

    pub const AlphaSphereGeometry = struct {
        /// Indices into `DetectionResult.spheres`.
        sphere_indices: []u32,
        n_apolar: u32,
        n_polar: u32,
    };

    pub const TetrahedraGeometry = struct {
        /// Indices into a triangulation's tetrahedra list.
        tet_indices: []u32,
        tet_volume: f64,
        /// Exact analytical solvent-accessible (SA) volume in A^3 (CASTp).
        sa_volume: f64 = 0.0,
        /// Exact analytical solvent-accessible (SA) surface area in A^2 (CASTp).
        sa_area: f64 = 0.0,
        /// Optional H2 persistence birth/death alpha values.
        h2_birth: ?f64 = null,
        h2_death: ?f64 = null,
    };

    pub const VoxelGeometry = struct {
        /// World-space centers of pocket voxels in Angstroms.
        points: [][3]f64,
        voxel_size: f64,
        /// Optional per-voxel PSP/burial ray counts.
        burial_counts: ?[]u16 = null,
        /// Optional per-voxel depth from bulk solvent frontier in Angstroms (KVFinder).
        depths: ?[]f64 = null,
        /// Optional per-voxel minimum inaccessible probe radius in Angstroms (GHECOM / TopoField).
        r_inaccess: ?[]f64 = null,
        /// Optional dimensionless GHECOM pocketness score (`mean(R_min / R_inaccess)`).
        pocketness: ?f64 = null,
        /// Optional per-voxel exact continuous clearance in Angstroms (TopoField).
        r_clear: ?[]f64 = null,
        /// Optional per-voxel 42-ray solid-angle burial in [0, 1] (TopoField).
        burial: ?[]f64 = null,
        /// Optional per-voxel burial-weighted physical affinity density phi(g) (TopoField).
        phi: ?[]f64 = null,
        /// Optional per-voxel dominant pharmacophore probe type (0=HYD, 1=HBD, 2=HBA).
        probe_types: ?[]u8 = null,
        /// Optional exact analytical SA volume from `ztopo.flow` (TopoField void/flow basin).
        flow_sa_volume: ?f64 = null,
    };

    pub const ProbePointGeometry = struct {
        /// World-space coordinates of favorable energy probe points.
        points: [][3]f64,
        /// Interaction energy at each point (kcal/mol).
        energies: []f32,
        /// Probe type ID per point (`@intFromEnum(ff_params.ProbeKind)`).
        probe_types: []u8,
        /// Grid spacing in Angstroms (default 1.0 A for AutoSite/SiteMap/Q-SiteFinder).
        grid_spacing: f64 = 1.0,
    };

    pub fn deinit(self: *Geometry, allocator: Allocator) void {
        switch (self.*) {
            .alpha_spheres => |g| if (g.sphere_indices.len > 0) allocator.free(g.sphere_indices),
            .tetrahedra => |g| if (g.tet_indices.len > 0) allocator.free(g.tet_indices),
            .voxels => |g| {
                if (g.points.len > 0) allocator.free(g.points);
                if (g.burial_counts) |bc| if (bc.len > 0) allocator.free(bc);
                if (g.depths) |dp| if (dp.len > 0) allocator.free(dp);
                if (g.r_inaccess) |ri| if (ri.len > 0) allocator.free(ri);
                if (g.r_clear) |rc| if (rc.len > 0) allocator.free(rc);
                if (g.burial) |b| if (b.len > 0) allocator.free(b);
                if (g.phi) |ph| if (ph.len > 0) allocator.free(ph);
                if (g.probe_types) |pt| if (pt.len > 0) allocator.free(pt);
            },
            .probe_points => |g| {
                if (g.points.len > 0) allocator.free(g.points);
                if (g.energies.len > 0) allocator.free(g.energies);
                if (g.probe_types.len > 0) allocator.free(g.probe_types);
            },
        }
        self.* = undefined;
    }

    pub fn elementCount(self: Geometry) usize {
        return switch (self) {
            .alpha_spheres => |g| g.sphere_indices.len,
            .tetrahedra => |g| g.tet_indices.len,
            .voxels => |g| g.points.len,
            .probe_points => |g| g.points.len,
        };
    }
};

/// Unified detected pocket candidate produced by any detector engine.
pub const PocketCandidate = struct {
    /// 1-based rank after scoring & sorting (0 before ranking).
    id: u32 = 0,
    detector: params_mod.DetectorKind = .alpha_sphere,
    geometry: Geometry,
    /// Unique sorted atom indices (into detection `StructureView`) lining this pocket.
    lining_atoms: []u32 = &.{},
    /// Unique dual-numbered residues lining this pocket.
    lining_residues: []ResidueRef = &.{},
    /// Geometric centroid of the pocket in Angstroms.
    centroid: [3]f64 = .{ 0, 0, 0 },
    /// Axis-aligned bounding box of the pocket geometry in Angstroms.
    aabb_min: [3]f64 = .{ 0, 0, 0 },
    aabb_max: [3]f64 = .{ 0, 0, 0 },
    /// Max distance from `centroid` to pocket boundary / points.
    bounding_radius: f64 = 0.0,
    /// True if completely enclosed (0 mouths / topological void).
    is_void: bool = false,
    /// Pocket mouths (populated by CASTp / topological / surface detectors).
    mouths: []Mouth = &.{},
    /// Exit tunnels from pocket interior to bulk exterior (CASTp `--tunnels`).
    tunnels: []TunnelInfo = &.{},
    /// Inter-pocket portals connecting adjacent sub-pockets (TopoField).
    portals: []Portal = &.{},
    /// Number of agreeing detectors in multi-detector consensus mode (0 for single-detector mode).
    consensus_detectors: u32 = 0,
    /// Per-detector votes in consensus mode (sorted by DetectorKind).
    detector_votes: []params_mod.DetectorKind = &.{},
    /// Primary ranking score (higher = better).
    score: f64 = 0.0,
    /// Druggability score in [0, 1].
    drug_score: f64 = 0.0,
    /// Unified descriptors (populated by descriptor calculator).
    descriptors: ?desc_mod.PocketDescriptors = null,

    pub fn deinit(self: *PocketCandidate, allocator: Allocator) void {
        self.geometry.deinit(allocator);
        if (self.lining_atoms.len > 0) allocator.free(self.lining_atoms);
        if (self.lining_residues.len > 0) allocator.free(self.lining_residues);
        if (self.mouths.len > 0) allocator.free(self.mouths);
        if (self.tunnels.len > 0) {
            for (self.tunnels) |*t| t.deinit(allocator);
            allocator.free(self.tunnels);
        }
        if (self.portals.len > 0) allocator.free(self.portals);
        if (self.detector_votes.len > 0) allocator.free(self.detector_votes);
        self.* = undefined;
    }
};

/// Owned output of a full pocket detection run.
pub const DetectionResult = struct {
    allocator: Allocator,
    detector: params_mod.DetectorKind,
    scorer: params_mod.ScorerKind,
    /// Ranked pockets (descending score).
    pockets: []PocketCandidate,
    /// Global alpha sphere table (non-empty for `.alpha_sphere` detector).
    spheres: []AlphaSphere = &.{},
    /// Per-atom pocket-facing SASA values (indexed by detection atom index).
    atom_sasa: []AtomSasa = &.{},

    pub fn deinit(self: *DetectionResult) void {
        for (self.pockets) |*p| p.deinit(self.allocator);
        if (self.pockets.len > 0) self.allocator.free(self.pockets);
        if (self.spheres.len > 0) self.allocator.free(self.spheres);
        if (self.atom_sasa.len > 0) self.allocator.free(self.atom_sasa);
        self.* = undefined;
    }
};

/// Populate `lining_atoms` and `lining_residues` from a list of atom indices
/// (deduplicated, sorted by atom index).
pub fn populateLining(
    allocator: Allocator,
    view: sv.StructureView,
    raw_atom_indices: []const u32,
) Allocator.Error!struct { atoms: []u32, residues: []ResidueRef } {
    if (raw_atom_indices.len == 0) {
        return .{ .atoms = &.{}, .residues = &.{} };
    }

    var atom_list = try allocator.dupe(u32, raw_atom_indices);
    errdefer allocator.free(atom_list);
    std.mem.sort(u32, atom_list, {}, std.sort.asc(u32));
    var n_atoms: usize = 0;
    for (atom_list) |ai| {
        if (ai >= view.atomCount()) continue;
        if (n_atoms > 0 and atom_list[n_atoms - 1] == ai) continue;
        atom_list[n_atoms] = ai;
        n_atoms += 1;
    }
    const atoms = try allocator.realloc(atom_list, n_atoms);
    errdefer allocator.free(atoms);

    const ResKey = struct {
        auth_chain: [8]u8,
        auth_seq: i32,
        ins_code: u8,
    };
    var seen: std.AutoHashMapUnmanaged(ResKey, void) = .empty;
    defer seen.deinit(allocator);
    var res_list: std.ArrayList(ResidueRef) = .empty;
    errdefer res_list.deinit(allocator);

    for (atoms) |ai| {
        const ach = ShortStr.fromSlice(view.auth_asym_id[ai]);
        const key: ResKey = .{
            .auth_chain = ach.data,
            .auth_seq = view.auth_seq_id[ai],
            .ins_code = view.ins_code[ai],
        };
        const gop = try seen.getOrPut(allocator, key);
        if (!gop.found_existing) {
            try res_list.append(allocator, .{
                .label_asym_id = ShortStr.fromSlice(view.label_asym_id[ai]),
                .label_seq_id = view.label_seq_id[ai],
                .auth_asym_id = ach,
                .auth_seq_id = view.auth_seq_id[ai],
                .ins_code = view.ins_code[ai],
                .comp_id = ShortStr.fromSlice(view.comp_id[ai]),
            });
        }
    }

    return .{
        .atoms = atoms,
        .residues = try res_list.toOwnedSlice(allocator),
    };
}

test "ShortStr and PocketCandidate lifecycle" {
    const alloc = std.testing.allocator;
    const s = ShortStr.fromSlice("ALA");
    try std.testing.expectEqualStrings("ALA", s.slice());
    try std.testing.expect(s.eql(ShortStr.fromSlice("ALA")));

    const idx = try alloc.dupe(u32, &.{ 0, 1, 2 });
    var cand = PocketCandidate{
        .id = 1,
        .detector = .alpha_sphere,
        .geometry = .{ .alpha_spheres = .{ .sphere_indices = idx, .n_apolar = 2, .n_polar = 1 } },
        .centroid = .{ 1, 2, 3 },
    };
    try std.testing.expectEqual(@as(usize, 3), cand.geometry.elementCount());
    cand.deinit(alloc);
}
