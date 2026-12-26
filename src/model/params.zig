//! Unified configuration and parameter types for multi-detector zpocket.

const std = @import("std");

/// Non-AI pocket detection engine selector.
pub const DetectorKind = enum {
    alpha_sphere,
    castp,
    grid_ray,
    dual_probe,
    energy_probe,
    autosite,
    sitemap,
    qsitefinder,
    topofield,
    ligsite,
    pocketpicker,
    ghecom,
    kvfinder,
    sasrank,
    consensus,

    pub fn name(self: DetectorKind) []const u8 {
        return switch (self) {
            .alpha_sphere => "alpha_sphere",
            .castp => "castp",
            .grid_ray => "grid_ray",
            .dual_probe => "dual_probe",
            .energy_probe => "energy_probe",
            .autosite => "autosite",
            .sitemap => "sitemap",
            .qsitefinder => "qsitefinder",
            .topofield => "topofield",
            .ligsite => "ligsite",
            .pocketpicker => "pocketpicker",
            .ghecom => "ghecom",
            .kvfinder => "kvfinder",
            .sasrank => "sasrank",
            .consensus => "consensus",
        };
    }

    pub fn fromString(s: []const u8) ?DetectorKind {
        if (std.ascii.eqlIgnoreCase(s, "alpha_sphere") or std.ascii.eqlIgnoreCase(s, "alpha-sphere") or std.ascii.eqlIgnoreCase(s, "fpocket")) return .alpha_sphere;
        if (std.ascii.eqlIgnoreCase(s, "castp")) return .castp;
        if (std.ascii.eqlIgnoreCase(s, "grid_ray") or std.ascii.eqlIgnoreCase(s, "grid-ray")) return .grid_ray;
        if (std.ascii.eqlIgnoreCase(s, "ligsite")) return .ligsite;
        if (std.ascii.eqlIgnoreCase(s, "pocketpicker") or std.ascii.eqlIgnoreCase(s, "pocket-picker") or std.ascii.eqlIgnoreCase(s, "pocket_picker")) return .pocketpicker;
        if (std.ascii.eqlIgnoreCase(s, "dual_probe") or std.ascii.eqlIgnoreCase(s, "dual-probe")) return .dual_probe;
        if (std.ascii.eqlIgnoreCase(s, "ghecom")) return .ghecom;
        if (std.ascii.eqlIgnoreCase(s, "kvfinder") or std.ascii.eqlIgnoreCase(s, "kv-finder") or std.ascii.eqlIgnoreCase(s, "kv_finder")) return .kvfinder;
        if (std.ascii.eqlIgnoreCase(s, "energy_probe") or std.ascii.eqlIgnoreCase(s, "energy-probe")) return .energy_probe;
        if (std.ascii.eqlIgnoreCase(s, "autosite") or std.ascii.eqlIgnoreCase(s, "auto-site") or std.ascii.eqlIgnoreCase(s, "auto_site")) return .autosite;
        if (std.ascii.eqlIgnoreCase(s, "sitemap") or std.ascii.eqlIgnoreCase(s, "site-map") or std.ascii.eqlIgnoreCase(s, "site_map")) return .sitemap;
        if (std.ascii.eqlIgnoreCase(s, "qsitefinder") or std.ascii.eqlIgnoreCase(s, "q-sitefinder") or std.ascii.eqlIgnoreCase(s, "q_sitefinder")) return .qsitefinder;
        if (std.ascii.eqlIgnoreCase(s, "topofield") or std.ascii.eqlIgnoreCase(s, "topo-field") or std.ascii.eqlIgnoreCase(s, "topo_field")) return .topofield;
        if (std.ascii.eqlIgnoreCase(s, "sasrank") or std.ascii.eqlIgnoreCase(s, "sas-rank") or std.ascii.eqlIgnoreCase(s, "sas_rank")) return .sasrank;
        if (std.ascii.eqlIgnoreCase(s, "consensus")) return .consensus;
        return null;
    }
};

/// Pluggable pocket scoring / ranking model.
pub const ScorerKind = enum {
    calibrated,
    fpocket,
    geometric,
    druggability,
    energy,
    sitemap,
    autosite,
    topofield,
    sasrank,

    pub fn name(self: ScorerKind) []const u8 {
        return switch (self) {
            .calibrated => "calibrated",
            .fpocket => "fpocket",
            .geometric => "geometric",
            .druggability => "druggability",
            .energy => "energy",
            .sitemap => "sitemap",
            .autosite => "autosite",
            .topofield => "topofield",
            .sasrank => "sasrank",
        };
    }

    pub fn fromString(s: []const u8) ?ScorerKind {
        if (std.ascii.eqlIgnoreCase(s, "calibrated") or std.ascii.eqlIgnoreCase(s, "zscore") or std.ascii.eqlIgnoreCase(s, "z-score") or std.ascii.eqlIgnoreCase(s, "z_score")) return .calibrated;
        if (std.ascii.eqlIgnoreCase(s, "fpocket")) return .fpocket;
        if (std.ascii.eqlIgnoreCase(s, "geometric")) return .geometric;
        if (std.ascii.eqlIgnoreCase(s, "druggability")) return .druggability;
        if (std.ascii.eqlIgnoreCase(s, "energy")) return .energy;
        if (std.ascii.eqlIgnoreCase(s, "sitemap") or std.ascii.eqlIgnoreCase(s, "site-map") or std.ascii.eqlIgnoreCase(s, "sitescore") or std.ascii.eqlIgnoreCase(s, "dscore")) return .sitemap;
        if (std.ascii.eqlIgnoreCase(s, "autosite") or std.ascii.eqlIgnoreCase(s, "auto-site") or std.ascii.eqlIgnoreCase(s, "auto_site")) return .autosite;
        if (std.ascii.eqlIgnoreCase(s, "topofield") or std.ascii.eqlIgnoreCase(s, "topo-field") or std.ascii.eqlIgnoreCase(s, "topo_field")) return .topofield;
        if (std.ascii.eqlIgnoreCase(s, "sasrank") or std.ascii.eqlIgnoreCase(s, "sas-rank") or std.ascii.eqlIgnoreCase(s, "sas_rank")) return .sasrank;
        return null;
    }
};

/// Default scorer paired with a detector when `--scorer` is omitted or set to `auto`.
///
/// Uses the zero-leakage calibrated scale-free scorer (`.calibrated` / `zscore` + `zdrug`)
/// for detectors where it is verified strongest, and preserves native scorers where
/// benchmarks show a measurable advantage:
/// - `kvfinder` -> `.geometric` (`kvfinder` was excluded from pooled `zscore` training;
///   its bulk-frontier-eroded `depth_mean`/`buriedness` scale mismatches pooled weights,
///   so `.geometric` leads `.calibrated` by +14.0% to +25.9% Top-1 DCA across all 4 holdouts).
/// - `sitemap` -> `.sitemap` (Halgren `SiteScore`/`Dscore` leads `.calibrated` on Top-1 DCA
///   across all 4 holdouts by +0.4% to +2.4%, maintains tighter Pred/GT5 ratios, and avoids
///   cross-detector `zdrug` threshold shift on NRDLD).
///
/// Explicit `--scorer calibrated` (or `--scorer fpocket`, etc.) always overrides `auto`.
pub fn defaultScorerForDetector(detector: DetectorKind) ScorerKind {
    return switch (detector) {
        .kvfinder => .geometric,
        .sitemap => .sitemap,
        .sasrank => .sasrank,
        else => .calibrated,
    };
}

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

/// Parameters controlling LIGSITE 7-direction PSP pocket detection.
pub const LigsiteParams = struct {
    grid_spacing: f64 = 1.0,
    psp_threshold: u16 = 6,
    min_voxels: u32 = 15,
    min_volume: f64 = 15.0,
    grid_padding: f64 = 4.0,
    lining_margin: f64 = 2.8,

    pub const ValidationError = error{InvalidParams};

    pub fn validate(self: LigsiteParams) ValidationError!void {
        if (!std.math.isFinite(self.grid_spacing) or self.grid_spacing <= 0.0) return error.InvalidParams;
        if (self.psp_threshold == 0 or self.psp_threshold > 7) return error.InvalidParams;
        if (!std.math.isFinite(self.min_volume) or self.min_volume < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.grid_padding) or self.grid_padding < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.lining_margin) or self.lining_margin <= 0.0) return error.InvalidParams;
    }
};

/// Parameters controlling PocketPicker 30-isotropic-ray pocket detection.
pub const PocketPickerParams = struct {
    grid_spacing: f64 = 1.0,
    surface_shell_distance: f64 = 4.5,
    ray_length: f64 = 10.0,
    corridor_width: f64 = 0.9,
    min_buriedness: u16 = 20,
    max_buriedness: u16 = 26,
    min_voxels: u32 = 15,
    min_volume: f64 = 15.0,
    grid_padding: f64 = 6.0,
    lining_margin: f64 = 2.8,

    pub const ValidationError = error{InvalidParams};

    pub fn validate(self: PocketPickerParams) ValidationError!void {
        if (!std.math.isFinite(self.grid_spacing) or self.grid_spacing <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.surface_shell_distance) or self.surface_shell_distance <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.ray_length) or self.ray_length <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.corridor_width) or self.corridor_width <= 0.0) return error.InvalidParams;
        if (self.min_buriedness > self.max_buriedness or self.max_buriedness > 30) return error.InvalidParams;
        if (!std.math.isFinite(self.min_volume) or self.min_volume < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.grid_padding) or self.grid_padding < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.lining_margin) or self.lining_margin <= 0.0) return error.InvalidParams;
    }
};

/// Parameters controlling GHECOM multiscale morphological closing pocket detection.
pub const GhecomParams = struct {
    grid_spacing: f64 = 0.75,
    r_min: f64 = 1.4,
    probe_radii: [8]f64 = .{ 2.0, 2.8, 4.0, 5.6, 8.0, 0.0, 0.0, 0.0 },
    n_probes: u8 = 5,
    /// Maximum `R_inaccess` (A) kept for pocket cores to trim shallow exposed surface films.
    max_r_inaccess: f64 = 6.0,
    min_volume: f64 = 20.0,
    lining_margin: f64 = 2.8,

    pub const ValidationError = error{InvalidParams};

    pub fn probes(self: *const GhecomParams) []const f64 {
        return self.probe_radii[0..@min(self.n_probes, 8)];
    }

    pub fn validate(self: GhecomParams) ValidationError!void {
        if (!std.math.isFinite(self.grid_spacing) or self.grid_spacing <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.r_min) or self.r_min <= 0.0) return error.InvalidParams;
        if (self.n_probes == 0 or self.n_probes > 8) return error.InvalidParams;
        var prev = self.r_min;
        for (self.probe_radii[0..self.n_probes]) |r| {
            if (!std.math.isFinite(r) or r <= prev) return error.InvalidParams;
            prev = r;
        }
        if (!std.math.isFinite(self.max_r_inaccess) or self.max_r_inaccess <= self.r_min) return error.InvalidParams;
        if (!std.math.isFinite(self.min_volume) or self.min_volume < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.lining_margin) or self.lining_margin <= 0.0) return error.InvalidParams;
    }
};

/// Parameters controlling KVFinder dual-probe + bulk-frontier erosion detection.
pub const KvFinderParams = struct {
    grid_spacing: f64 = 0.6,
    probe_in: f64 = 1.4,
    probe_out: f64 = 4.0,
    removal_distance: f64 = 2.4,
    min_volume: f64 = 20.0,
    lining_margin: f64 = 2.8,

    pub const ValidationError = error{InvalidParams};

    pub fn validate(self: KvFinderParams) ValidationError!void {
        if (!std.math.isFinite(self.grid_spacing) or self.grid_spacing <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.probe_in) or self.probe_in <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.probe_out) or self.probe_out <= self.probe_in) return error.InvalidParams;
        if (!std.math.isFinite(self.removal_distance) or self.removal_distance < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.min_volume) or self.min_volume < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.lining_margin) or self.lining_margin <= 0.0) return error.InvalidParams;
    }
};

/// Parameters controlling Engine 5 (`autosite`, `sitemap`, `qsitefinder`).
pub const EnergyProbeParams = struct {
    /// Cartesian grid spacing in Angstroms (default: 1.0 A).
    grid_spacing: f64 = 1.0,
    /// Padding around receptor bounding box in Angstroms.
    grid_padding: f64 = 4.0,
    /// Outer shell distance from nearest receptor atom in Angstroms.
    shell_outer_radius: f64 = 6.0,
    /// Minimum number of probe points per emitted pocket cluster.
    min_cluster_points: u32 = 15,
    /// AutoSite sp3 carbon probe affinity cutoff (kcal/mol).
    cutoff_c: f32 = -0.30,
    /// AutoSite H-bond acceptor oxygen probe affinity cutoff (kcal/mol).
    cutoff_oa: f32 = -0.50,
    /// AutoSite H-bond donor hydrogen probe affinity cutoff (kcal/mol).
    cutoff_hd: f32 = -0.66,
    /// Q-SiteFinder methyl vdW-only probe energy cutoff (kcal/mol).
    cutoff_ch3: f32 = -1.20,
    /// SiteMap minimum 110-ray enclosure threshold for sheltered site points.
    sitemap_min_enclosure: f64 = 0.4,
    /// SiteMap maximum favorable vdW energy cutoff (kcal/mol) for site points.
    sitemap_vdw_cutoff: f32 = -0.20,
    /// Distance cutoff for assigning receptor lining atoms around probe points (Angstroms).
    lining_cutoff: f64 = 4.5,

    pub const ValidationError = error{InvalidParams};

    pub fn validate(self: EnergyProbeParams) ValidationError!void {
        if (!std.math.isFinite(self.grid_spacing) or self.grid_spacing <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.grid_padding) or self.grid_padding < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.shell_outer_radius) or self.shell_outer_radius <= 0.0) return error.InvalidParams;
        if (self.min_cluster_points == 0) return error.InvalidParams;
        if (!std.math.isFinite(self.sitemap_min_enclosure) or self.sitemap_min_enclosure < 0.0 or self.sitemap_min_enclosure > 1.0) return error.InvalidParams;
        if (!std.math.isFinite(self.lining_cutoff) or self.lining_cutoff <= 0.0) return error.InvalidParams;
    }
};

/// Parameters controlling Engine 2 (CASTp Discrete Flow + Optional Voronoi Tunnels).
pub const CastpParams = struct {
    /// Solvent probe radius in Angstroms (default: 1.4 A; SAS weights w_i = (r_i + r_p)^2).
    probe_radius: f64 = 1.4,
    /// Minimum exact analytical SA volume (A^3) to emit a pocket/void.
    min_volume: f64 = 10.0,
    /// Also compute H2 persistent homology (`birth`/`death`) on the weighted alpha filtration.
    compute_persistence: bool = true,
    /// Compute Voronoi dual-graph exit tunnels (CAVER/MOLE) from each pocket's deepest finite sink.
    compute_tunnels: bool = false,
    /// Tunnel path objective (`caver` or `widest`).
    tunnel_cost_model: enum { caver, widest } = .caver,
    /// Minimum allowed bottleneck clearance (A) along tunnel dual edges.
    tunnel_min_radius: f64 = 0.0,

    pub const ValidationError = error{InvalidParams};

    pub fn validate(self: CastpParams) ValidationError!void {
        if (!std.math.isFinite(self.probe_radius) or self.probe_radius < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.min_volume) or self.min_volume < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.tunnel_min_radius) or self.tunnel_min_radius < 0.0) return error.InvalidParams;
    }
};

/// Ablation mode for Engine 6 (`TopoField`), mapping directly onto the TF-A0..A5 matrix.
pub const TopoFieldAblation = enum {
    /// TF-A3: Full TopoField (flow U closing + persistence watershed + B_Omega^2 * Helmholtz + V_cap + metals).
    full,
    /// TF-A0: ztopo.flow basins only (no closing, no watershed split) + geometric score.
    flow_only,
    /// TF-A1: flow U closing + plain 26-CC (no watershed split) + geometric score.
    geom_only,
    /// TF-A2: flow U closing + persistence watershed split + geometric score.
    geom_split,
    /// TF-A4: Full TopoField without V_cap upper volume cap.
    uncapped,
    /// TF-A5: Full TopoField with metal coordination wells disabled.
    no_metals,

    pub fn fromString(s: []const u8) ?TopoFieldAblation {
        if (std.ascii.eqlIgnoreCase(s, "full") or std.ascii.eqlIgnoreCase(s, "tf-a3")) return .full;
        if (std.ascii.eqlIgnoreCase(s, "flow-only") or std.ascii.eqlIgnoreCase(s, "flow_only") or std.ascii.eqlIgnoreCase(s, "tf-a0")) return .flow_only;
        if (std.ascii.eqlIgnoreCase(s, "geom-only") or std.ascii.eqlIgnoreCase(s, "geom_only") or std.ascii.eqlIgnoreCase(s, "tf-a1")) return .geom_only;
        if (std.ascii.eqlIgnoreCase(s, "geom-split") or std.ascii.eqlIgnoreCase(s, "geom_split") or std.ascii.eqlIgnoreCase(s, "tf-a2")) return .geom_split;
        if (std.ascii.eqlIgnoreCase(s, "uncapped") or std.ascii.eqlIgnoreCase(s, "tf-a4")) return .uncapped;
        if (std.ascii.eqlIgnoreCase(s, "no-metals") or std.ascii.eqlIgnoreCase(s, "no_metals") or std.ascii.eqlIgnoreCase(s, "tf-a5")) return .no_metals;
        return null;
    }
};

/// Parameters controlling Engine 6 (`TopoField`: Persistence-Decomposed Multiscale-Enclosure Physical-Field).
pub const TopoFieldParams = struct {
    /// Regular 3D grid spacing in Angstroms (default: 0.75 A; high-res: 0.50 A).
    grid_spacing: f64 = 0.75,
    /// Water probe radius for `ztopo.flow` discrete flow core (default: 1.4 A).
    probe_radius: f64 = 1.4,
    /// Inner clearance radius (default: 1.25 A = 2.8 A heavy-atom H-bond clearance).
    r_min: f64 = 1.25,
    /// 5 logarithmically spaced closing probe scales in Angstroms.
    closing_radii: [5]f64 = .{ 2.0, 2.8, 4.0, 5.6, 8.0 },
    /// Persistence threshold for sub-pocket seed survival (default: 0.65 A).
    tau_pers: f64 = 0.65,
    /// Maximum relative neck ratio `d(m) / r_clear(peak)` for splitting (default: 0.78).
    eta_max: f64 = 0.78,
    /// Minimum probe-center volume at death (A^3) for a sub-pocket seed (default: 15.0 A^3).
    v_min_sub: f64 = 15.0,
    /// Minimum probe-center volume (A^3) to emit a pocket (default: 20.0 A^3).
    v_min_pocket: f64 = 20.0,
    /// Ligand-sized core volume cap (A^3 probe-center vol; ~450-500 A^3 SES; default: 180.0).
    v_cap: f64 = 180.0,
    /// Probe-center volume per heavy atom (default: 7.5 A^3; V_cap / V_atom = 24 atoms).
    v_atom_center: f64 = 7.5,
    /// 42-ray solid-angle burial horizon length in Angstroms (default: 12.0 A).
    l_burial: f64 = 12.0,
    /// Nonbonded interaction cutoff in Angstroms (default: 8.5 A, C^1 switch 7.0-8.5 A).
    r_cut: f64 = 8.5,
    /// Lining atom distance margin outside receptor VdW surface (default: 2.8 A).
    lining_margin: f64 = 2.8,
    /// Ablation preset (`full`, `flow_only`, `geom_only`, `geom_split`, `uncapped`, `no_metals`).
    ablation: TopoFieldAblation = .full,

    pub const EffectiveFlags = struct {
        enable_flow: bool,
        enable_closing: bool,
        enable_watershed: bool,
        enable_physics: bool,
        enable_v_cap: bool,
        enable_metals: bool,
    };

    pub fn effectiveFlags(self: TopoFieldParams) EffectiveFlags {
        return switch (self.ablation) {
            .full => .{ .enable_flow = true, .enable_closing = true, .enable_watershed = true, .enable_physics = true, .enable_v_cap = true, .enable_metals = true },
            .flow_only => .{ .enable_flow = true, .enable_closing = false, .enable_watershed = false, .enable_physics = false, .enable_v_cap = true, .enable_metals = false },
            .geom_only => .{ .enable_flow = true, .enable_closing = true, .enable_watershed = false, .enable_physics = false, .enable_v_cap = true, .enable_metals = false },
            .geom_split => .{ .enable_flow = true, .enable_closing = true, .enable_watershed = true, .enable_physics = false, .enable_v_cap = true, .enable_metals = false },
            .uncapped => .{ .enable_flow = true, .enable_closing = true, .enable_watershed = true, .enable_physics = true, .enable_v_cap = false, .enable_metals = true },
            .no_metals => .{ .enable_flow = true, .enable_closing = true, .enable_watershed = true, .enable_physics = true, .enable_v_cap = true, .enable_metals = false },
        };
    }

    pub const ValidationError = error{InvalidParams};

    pub fn validate(self: TopoFieldParams) ValidationError!void {
        if (!std.math.isFinite(self.grid_spacing) or self.grid_spacing <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.probe_radius) or self.probe_radius < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.r_min) or self.r_min <= 0.0) return error.InvalidParams;
        var prev = self.r_min;
        for (self.closing_radii) |r| {
            if (!std.math.isFinite(r) or r <= prev) return error.InvalidParams;
            prev = r;
        }
        if (!std.math.isFinite(self.tau_pers) or self.tau_pers < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.eta_max) or self.eta_max <= 0.0 or self.eta_max > 1.0) return error.InvalidParams;
        if (!std.math.isFinite(self.v_min_sub) or self.v_min_sub < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.v_min_pocket) or self.v_min_pocket < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.v_cap) or self.v_cap <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.v_atom_center) or self.v_atom_center <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.l_burial) or self.l_burial <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.r_cut) or self.r_cut <= 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.lining_margin) or self.lining_margin <= 0.0) return error.InvalidParams;
    }
};

/// Parameters controlling Multi-Detector Consensus Mode (`--method consensus`).
pub const ConsensusParams = struct {
    /// Orthogonal non-percolating detector panel (default: alpha_sphere + castp + sitemap + topofield).
    panel: [8]DetectorKind = .{ .alpha_sphere, .castp, .sitemap, .topofield, .alpha_sphere, .alpha_sphere, .alpha_sphere, .alpha_sphere },
    n_panel: u8 = 4,
    /// Maximum centroid distance (A) for spatial pocket overlap merging against cluster anchor.
    centroid_distance: f64 = 4.0,
    /// Minimum lining-residue Jaccard index to merge overlapping pockets against cluster anchor.
    min_residue_jaccard: f64 = 0.35,
    /// Giant-pocket guard: ignore member pockets exceeding this many lining residues.
    max_lining_residues: u32 = 80,
    /// Minimum detector agreement count required to emit a consensus pocket.
    min_agreement: u32 = 1,

    pub fn detectors(self: *const ConsensusParams) []const DetectorKind {
        return self.panel[0..@min(self.n_panel, 8)];
    }

    pub const ValidationError = error{InvalidParams};

    pub fn validate(self: ConsensusParams) ValidationError!void {
        if (self.n_panel == 0 or self.n_panel > 8) return error.InvalidParams;
        if (!std.math.isFinite(self.centroid_distance) or self.centroid_distance < 0.0) return error.InvalidParams;
        if (!std.math.isFinite(self.min_residue_jaccard) or self.min_residue_jaccard < 0.0 or self.min_residue_jaccard > 1.0) return error.InvalidParams;
        if (self.max_lining_residues == 0) return error.InvalidParams;
        if (self.min_agreement == 0) return error.InvalidParams;
    }
};

/// Parameters controlling Engine 7 (`SASRank`: P2Rank-inspired SAS-point + GBDT detector).
pub const SasRankParams = struct {
    profile: enum { ligand, cryptic } = .ligand,
    enable_physics: bool = false,
    probe_radius: f64 = 1.4,
    points_per_atom: u32 = 24,
    point_threshold: ?f64 = null,
    cluster_distance: f64 = 3.0,
    min_cluster_points: u32 = 3,
    lining_distance: f64 = 4.0,

    pub const ValidationError = error{InvalidParams};

    pub fn validate(self: SasRankParams) ValidationError!void {
        if (!std.math.isFinite(self.probe_radius) or self.probe_radius < 0.0) return error.InvalidParams;
        if (self.points_per_atom == 0 or self.points_per_atom > 4096) return error.InvalidParams;
        if (self.point_threshold) |pt| {
            if (!std.math.isFinite(pt) or pt < 0.0 or pt > 1.0) return error.InvalidParams;
        }
        if (!std.math.isFinite(self.cluster_distance) or self.cluster_distance <= 0.0) return error.InvalidParams;
        if (self.min_cluster_points == 0) return error.InvalidParams;
        if (!std.math.isFinite(self.lining_distance) or self.lining_distance <= 0.0) return error.InvalidParams;
    }
};

/// Top-level pipeline parameters.
pub const PipelineParams = struct {
    detector: DetectorKind = .alpha_sphere,
    scorer: ScorerKind = .calibrated,
    alpha_sphere: AlphaSphereParams = .{},
    castp: CastpParams = .{},
    ligsite: LigsiteParams = .{},
    pocketpicker: PocketPickerParams = .{},
    ghecom: GhecomParams = .{},
    kvfinder: KvFinderParams = .{},
    energy_probe: EnergyProbeParams = .{},
    topofield: TopoFieldParams = .{},
    sasrank: SasRankParams = .{},
    consensus: ConsensusParams = .{},
    /// Worker threads for per-pocket descriptors & energy grids (1 = sequential).
    n_threads: u32 = 1,
    /// Compute per-pocket VdW & electrostatic energy grids.
    enable_energy: bool = false,

    pub const ValidationError = error{InvalidParams};

    pub fn validate(self: PipelineParams) ValidationError!void {
        try self.alpha_sphere.validate();
        try self.castp.validate();
        try self.ligsite.validate();
        try self.pocketpicker.validate();
        try self.ghecom.validate();
        try self.kvfinder.validate();
        try self.energy_probe.validate();
        try self.topofield.validate();
        try self.sasrank.validate();
        try self.consensus.validate();
        if (self.n_threads == 0) return error.InvalidParams;
    }
};

test "PipelineParams defaults and validation" {
    const p = PipelineParams{};
    try p.validate();
    try std.testing.expectEqual(DetectorKind.alpha_sphere, p.detector);
    try std.testing.expectEqual(ScorerKind.calibrated, p.scorer);

    const bad = PipelineParams{ .alpha_sphere = .{ .min_alpha_radius = 10.0, .max_alpha_radius = 3.0 } };
    try std.testing.expectError(error.InvalidParams, bad.validate());
    try std.testing.expectError(error.InvalidParams, (PipelineParams{ .n_threads = 0 }).validate());
    try std.testing.expectError(error.InvalidParams, (PipelineParams{ .energy_probe = .{ .grid_spacing = 0.0 } }).validate());
    try std.testing.expectError(error.InvalidParams, (PipelineParams{ .energy_probe = .{ .sitemap_min_enclosure = 1.5 } }).validate());
}

test "DetectorKind and ScorerKind string parsing" {
    try std.testing.expectEqual(DetectorKind.alpha_sphere, DetectorKind.fromString("fpocket").?);
    try std.testing.expectEqual(DetectorKind.castp, DetectorKind.fromString("CASTp").?);
    try std.testing.expectEqual(DetectorKind.grid_ray, DetectorKind.fromString("grid_ray").?);
    try std.testing.expectEqual(DetectorKind.ligsite, DetectorKind.fromString("ligsite").?);
    try std.testing.expectEqual(DetectorKind.pocketpicker, DetectorKind.fromString("pocketpicker").?);
    try std.testing.expectEqual(DetectorKind.dual_probe, DetectorKind.fromString("dual_probe").?);
    try std.testing.expectEqual(DetectorKind.ghecom, DetectorKind.fromString("ghecom").?);
    try std.testing.expectEqual(DetectorKind.kvfinder, DetectorKind.fromString("kvfinder").?);
    try std.testing.expectEqual(DetectorKind.energy_probe, DetectorKind.fromString("energy_probe").?);
    try std.testing.expectEqual(DetectorKind.autosite, DetectorKind.fromString("autosite").?);
    try std.testing.expectEqual(DetectorKind.sitemap, DetectorKind.fromString("sitemap").?);
    try std.testing.expectEqual(DetectorKind.qsitefinder, DetectorKind.fromString("qsitefinder").?);
    try std.testing.expectEqual(DetectorKind.topofield, DetectorKind.fromString("topofield").?);
    try std.testing.expectEqual(@as(?DetectorKind, null), DetectorKind.fromString("unknown"));

    try std.testing.expectEqual(ScorerKind.calibrated, ScorerKind.fromString("calibrated").?);
    try std.testing.expectEqual(ScorerKind.calibrated, ScorerKind.fromString("zscore").?);
    try std.testing.expectEqual(ScorerKind.fpocket, ScorerKind.fromString("fpocket").?);
    try std.testing.expectEqual(ScorerKind.sitemap, ScorerKind.fromString("sitemap").?);
    try std.testing.expectEqual(ScorerKind.autosite, ScorerKind.fromString("autosite").?);
    try std.testing.expectEqual(@as(?ScorerKind, null), ScorerKind.fromString("unknown"));
}
