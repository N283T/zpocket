//! zpocket v0.2: Modular multi-detector protein pocket detection library and CLI.
//!
//! Public library surface uses plain-slice / POD `model.StructureView` so downstream
//! consumers (e.g. `zbiokit`) can integrate zero-copy without diamond-dependency collisions.

pub const model = struct {
    pub const structure_view = @import("model/structure_view.zig");
    pub const params = @import("model/params.zig");
    pub const candidate = @import("model/candidate.zig");
    pub const descriptors = @import("model/descriptors.zig");

    pub const StructureView = structure_view.StructureView;
    pub const OwnedAtoms = structure_view.OwnedAtoms;
    pub const LoadedStructure = structure_view.LoadedStructure;
    pub const DetectorKind = params.DetectorKind;
    pub const ScorerKind = params.ScorerKind;
    pub const VolumeMethod = params.VolumeMethod;
    pub const AlphaSphereParams = params.AlphaSphereParams;
    pub const CastpParams = params.CastpParams;
    pub const LigsiteParams = params.LigsiteParams;
    pub const PocketPickerParams = params.PocketPickerParams;
    pub const GhecomParams = params.GhecomParams;
    pub const KvFinderParams = params.KvFinderParams;
    pub const EnergyProbeParams = params.EnergyProbeParams;
    pub const TopoFieldAblation = params.TopoFieldAblation;
    pub const TopoFieldParams = params.TopoFieldParams;
    pub const SasRankParams = params.SasRankParams;
    pub const ConsensusParams = params.ConsensusParams;
    pub const PipelineParams = params.PipelineParams;
    pub const PocketCandidate = candidate.PocketCandidate;
    pub const DetectionResult = candidate.DetectionResult;
    pub const PocketDescriptors = descriptors.PocketDescriptors;
};

pub const chem = struct {
    pub const amino_acid = @import("chem/amino_acid.zig");
    pub const electroneg = @import("chem/electroneg.zig");
    pub const ff_params = @import("chem/ff_params.zig");
    pub const residue_charges = @import("chem/residue_charges.zig");
    pub const topology = @import("chem/topology.zig");
    pub const energy_grid = @import("chem/energy_grid.zig");
    pub const probe_field = @import("chem/probe_field.zig");
};

pub const geom = struct {
    pub const vec = @import("geom/vec.zig");
    pub const simd = @import("geom/simd.zig");
    pub const triangulation = @import("geom/triangulation.zig");
    pub const convex_hull = @import("geom/convex_hull.zig");
    pub const clustering = @import("geom/clustering.zig");
    pub const pocket_sasa = @import("geom/pocket_sasa.zig");
    pub const voxel_grid = @import("geom/voxel_grid.zig");
    pub const watershed = @import("geom/watershed.zig");
    pub const shape_curvature = @import("geom/shape_curvature.zig");
};

pub const detectors = @import("detectors/detector.zig");
pub const score = @import("score/scorer.zig");
pub const describe = struct {
    pub const consensus = @import("describe/consensus.zig");
    pub const region = @import("describe/region.zig");
};

pub const io = struct {
    pub const loader = @import("io/loader.zig");
    pub const json = @import("io/json.zig");
    pub const table = @import("io/table.zig");
    pub const struct_out = @import("io/struct_out.zig");
    pub const volume_out = @import("io/volume_out.zig");
    pub const adapters = @import("io/adapters.zig");
};

pub const apps = struct {
    pub const pipeline = @import("apps/pipeline.zig");
    pub const batch = @import("apps/batch.zig");
    pub const md = @import("apps/md.zig");
    pub const dyn = @import("apps/dyn.zig");
    pub const inflate = @import("apps/inflate.zig");
    pub const sasrank = @import("apps/sasrank.zig");
};

pub const dyn = @import("dyn/root.zig");
pub const inflate = @import("inflate/root.zig");
pub const sasrank = @import("sasrank/root.zig");

pub const timing = @import("timing.zig");
pub const cli = @import("cli.zig");

// Top-level convenience re-exports.
pub const StructureView = model.StructureView;
pub const LoadedStructure = model.LoadedStructure;
pub const PipelineParams = model.PipelineParams;
pub const PocketCandidate = model.PocketCandidate;
pub const DetectionResult = model.DetectionResult;
pub const detectPockets = apps.pipeline.detectPockets;
pub const detectPocketsTimed = apps.pipeline.detectPocketsTimed;

test {
    _ = model.structure_view;
    _ = model.params;
    _ = model.candidate;
    _ = model.descriptors;
    _ = chem.amino_acid;
    _ = chem.electroneg;
    _ = chem.ff_params;
    _ = chem.residue_charges;
    _ = chem.topology;
    _ = chem.energy_grid;
    _ = chem.probe_field;
    _ = geom.vec;
    _ = geom.simd;
    _ = geom.triangulation;
    _ = geom.convex_hull;
    _ = geom.clustering;
    _ = geom.pocket_sasa;
    _ = geom.voxel_grid;
    _ = geom.watershed;
    _ = geom.shape_curvature;
    _ = detectors;
    _ = detectors.alpha_sphere;
    _ = detectors.castp;
    _ = detectors.grid_ray;
    _ = detectors.dual_probe;
    _ = detectors.energy_probe;
    _ = detectors.topofield;
    _ = score;
    _ = score.calibrated;
    _ = score.fpocket;
    _ = score.sitemap;
    _ = score.autosite;
    _ = score.topofield;
    _ = describe.consensus;
    _ = describe.region;
    _ = io.loader;
    _ = io.json;
    _ = io.table;
    _ = io.struct_out;
    _ = io.volume_out;
    _ = io.adapters;
    _ = apps.pipeline;
    _ = apps.batch;
    _ = apps.md;
    _ = apps.dyn;
    _ = apps.inflate;
    _ = apps.sasrank;
    _ = dyn;
    _ = inflate;
    _ = sasrank;
    _ = timing;
    _ = cli;
}
