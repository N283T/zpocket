# zpocket — multi-detector non-AI protein pocket detection in Zig

## Checks

```bash
zig fmt --check build.zig build.zig.zon src bench
zig build test --summary all
zig build -Doptimize=ReleaseFast
./zig-out/bin/zpocket test_data/mini_bench/huge.pdb > /tmp/huge.json

# Compare alpha_sphere legacy parity when results may change
./zig-out/bin/zpocket --scorer fpocket test_data/mini_bench/huge.pdb > /tmp/huge_fp.json
python3 scripts/cmp_pockets.py old.json new.json

# When proofs/ changed
cd proofs && lake build
```

Any change that alters detection or scoring outputs requires a unit test and a
`CHANGELOG.md` entry noting impact on `test_data/mini_bench` or holdout benchmarks.

## Architecture Overview

- `src/model/`: `StructureView` (SoA, dual `label_*`/`auth_*` residue numbering),
  `PocketCandidate` (polymorphic geometry: alpha spheres, tetrahedra, voxels,
  probe points), `PocketDescriptors` (detector-agnostic + 110-ray enclosure),
  `PipelineParams` & `defaultScorerForDetector`.
- `src/detectors/`: `detector.zig` dispatch across `alpha_sphere`, `castp`,
  `grid_ray` (`ligsite`, `pocketpicker`), `dual_probe` (`ghecom`, `kvfinder`),
  `energy_probe` (`autosite`, `sitemap`, `qsitefinder`), `topofield`, and `sasrank`.
- `src/describe/consensus.zig`: orthogonal non-percolating panel
  (`alpha_sphere`, `castp`, `sitemap`, `topofield`), non-chaining greedy anchor
  clustering (`<= 4.0 Å` or residue Jaccard `>= 0.35`, max 1 pocket/detector/cluster),
  giant-pocket guard (`max_lining_residues = 80`).
- `src/score/`: `scorer.zig` (`resolveScorer` + dispatch), `calibrated.zig`
  (zero-leakage scale-free `zscore` + NRDLD `zdrug`), `fpocket.zig`,
  `sitemap.zig`, `autosite.zig`, `topofield.zig`.
- `src/geom/`: `triangulation.zig` (`ztopo`), `clustering.zig`, `pocket_sasa.zig`,
  `convex_hull.zig`, `voxel_grid.zig` (3D-EDT + percolation controls),
  `watershed.zig` (persistence watershed), `simd.zig`, `vec.zig`.
- `src/chem/`: `energy_grid.zig` (8.5 Å `AutoGrid`), `probe_field.zig`,
  `topology.zig`, `ff_params.zig`, `residue_charges.zig`, `amino_acid.zig`,
  `electroneg.zig`.
- `src/io/`: `loader.zig` (PDB/mmCIF/BCIF/GRO + `.gz`/`.zst`/`.lz4`), `json.zig`,
  `table.zig` (CSV/Snappy Parquet), `struct_out.zig` (compact mmCIF/BCIF),
  `volume_out.zig` (MRC2014/OpenDX), `adapters.zig` (Vina/Boltz-2/MolViewSpec).
- `src/apps/`: `pipeline.zig`, `batch.zig` (LPT + `OrderedEmitter`), `md.zig`
  (XTC/TRR/DCD/NetCDF), `dyn.zig` (`zpocket dyn` CLI), `inflate.zig` (`zpocket inflate` CLI + JSON/JSONL/Parquet/MRC/DX/opened-mmCIF/Vina/Boltz exporters), `sasrank.zig` (`zpocket sasrank` CLI + JSON/JSONL/CSV/Parquet/mmCIF/BCIF/Vina/Boltz/MVSJ + `--dump-features`).
- `src/sasrank/`: `root.zig`, `surface.zig` (deterministic parallel Fibonacci SAS
  generator), `features.zig` (40 local chemical/energy/optional-physics features +
  `ZSRK` v1 binary/JSONL exporter), `gbdt.zig` (flat-array GBDT + runtime JSON
  loader with exact `floorToF32` split parity), `cluster.zig` (Lean-proven
  `spatial.Grid` single-linkage clustering, P2Rank `sum(p_i²)` scoring,
  `ResidueSasRankProfile`), `models.zig` (embedded zero-leakage LightGBM weights:
  `ligand_model`, `cryptic_static_model`, `cryptic_physics_model`).
- `src/inflate/`: `root.zig`, `seeds.zig` (subsurface `r ∈ [2.0, 4.5] Å` micro-void
  seeding + exact 42-ray analytic enclosure), `rotamer_gate.zig` (Zero-MD Top8000
  14-gatekeeper Rodrigues χ1/χ2 opener, `< 1e-12 Å` bond preservation), `engine.zig`
  (`znma.mechanics` Directed-LRT / Binding Leverage / Fast-DPA / Sacquin-Mora rigidity
  contrast + localized top-K single-shot physical probe inflation + zero-leakage
  calibrated `L2-17` scoring + `--ablation seeds|lrt|mechanics|rotamer|full`).
- `src/dyn/`: `root.zig`, `ensemble.zig` (`znma.enm` `--enm auto|pfanm|anm|rtb`,
  `znma.prs.displaceAllAtomRigid` Kabsch lifting, `AutoGrid` steric-clash damping
  guard, Boltzmann/Halton ensembles), `tracker.zig` (deterministic parallel
  ensemble tracking + 3D openness/cryptic maps), `cryptic.zig` (noise-gated
  `cryptic_score`, `hybrid_score`, `allosteric_score`, `--rank`, `znma.prs`
  effectiveness/sensitivity/compliance & distal `>= 8.0 Å` top-20 couplings,
  `ResidueDynProfile`).

## Invariants

- **Precision.** Geometry, clustering, SASA, descriptors, and scoring run in
  `f64`. `f32` is confined to trajectory frames (XTC/DCD/TRR/NC) and volumetric
  energy grids. Never reintroduce `f32` rounding to imitate fpocket.
- **Bit-identical determinism.** Output must be byte-identical for any `--threads`
  across every detector, `batch`, and `md`. Per-pocket SASA logs merge in pocket
  order; MC seeds derive from pocket spheres; voxel/probe flood-fills traverse in
  canonical lexicographical `(ix, iy, iz)` order; consensus tie-breaks on
  `(score, consensus_detectors, centroid)`.
- **SASA burial skips the atom itself** via `pocket_sasa.selfIndex` mapping each
  detection atom (`ATOM`) to its entry in the SASA set (`ATOM` + non-water
  `HETATM`). Never conflate the two sets.
- **Scorer separation & `--scorer auto`.**
  - `calibrated` (`zscore`/`zdrug`) must stay strictly local (no per-protein
    min-max normalization) and strictly separate ligandability (`zscore`) from
    druggability (`zdrug`).
  - `defaultScorerForDetector` (`src/model/params.zig`, exposed via
    `scorer.resolveScorer`) maps `kvfinder -> .geometric`, `sitemap -> .sitemap`,
    `sasrank -> .sasrank`, and all other detectors -> `.calibrated`. Explicit
    `--scorer` always overrides `auto`.
  - `consensus.zig` always scores panel members with `.calibrated` so all member
    votes share a `[0, 1]` probability scale.
  - `score/fpocket.zig` retains `fpocket_sasa_calibration = 0.5` to match legacy
    fpocket weights on corrected SASA; reported SASA is never scaled.
- **Energy grid neighbor reach.** `chem/energy_grid.zig` must use
  `zbiokit_commons.spatial.AutoGrid` with `reach = interaction_cutoff` (8.5 Å);
  never revert to a 1.0 Å 3×3×3 cell scan.
- **Exact volume.** Always call `ztopo.measure.unionOfBallsOf(points, weights)` in
  one shot so triangulation and measure share the same perturbed weights. Any
  error (including `error.Unreliable`) must fall back to Monte Carlo with
  `volume_method = .monte_carlo`; never report a flagged value as exact.
- **Lean 4 proofs (`proofs/`).**
  - `geom/clustering.zig` and `geom/pocket_sasa.zig` rely on the `spatial.Grid`
    theorems (`proofs/ZpocketProofs/{Cell,Clustering,Queries,Float,Pruned,UnionFind}.lean`):
    keep identical float expressions in grid and brute-force scans, reach >= every
    accept distance, `(min, max)` pairs in clustering, and brute-force fallback on
    box overflow. Keep brute-force oracles in tests.
  - `TopoField` (`detectors/topofield.zig`, `geom/watershed.zig`,
    `chem/probe_field.zig`, `score/topofield.zig`) relies on the 14 theorems in
    `proofs/ZpocketProofs/TopoField.lean` (0 `sorry`): closing monotonicity,
    persistence seed stability, Helmholtz bounds, and `V_cap` locality.
  - `DynPocket` (`dyn/{ensemble,tracker,cryptic}.zig`) relies on the 37 theorems
    in `proofs/ZpocketProofs/DynPocket.lean` (0 `sorry`): rigid-lift & 3×3
    orthogonal bond-length invariance, Boltzmann weight normalization, LRT
    Green's function symmetry & PSD, and gated cryptic/hybrid/allosteric score
    bounds.
  - `ProbeInflate` (`inflate/{seeds,rotamer_gate,engine}.zig`) relies on the 27
    theorems in `proofs/ZpocketProofs/ProbeInflate.lean` (0 `sorry`): Directed-LRT
    variational minimum-energy bound & attainment, `coop_ratio` positivity,
    Rodrigues dihedral dot/distance/axis-bond invariance, thermodynamic cavitation
    score monotonicity/antitonicity, Fast-DPA & rigidity CV bounds, and logistic
    sigmoid `(0, 1)` bounds & monotonicity.
  - `SASRank` (`sasrank/{surface,features,gbdt,cluster}.zig`) relies on the 21
    theorems in `proofs/ZpocketProofs/SasRank.lean` (0 `sorry`): flat-array GBDT
    bounded traversal termination & leaf range bounds, ensemble sum bounds,
    logistic sigmoid `(0, 1)` strict monotonicity, P2Rank squared-probability
    cluster score non-negativity & strict monotonicity, and linear-decay weight
    `[0, 1]` bounds & antitonicity.

## Gotchas

- `std.Io` is passed explicitly throughout (Zig 0.17.1). Release builds use
  `ReleaseFast`: out-of-range indices or invalid floats silently corrupt instead
  of panicking.
- `ztopo` and `znma` are pinned by commit in `build.zig.zon`; update via
  `zig fetch --save=<dep> "git+https://github.com/N283T/<dep>.git#<commit>"` once
  upstream changes are pushed (or pass `--fork=/path/to/<dep>` temporarily when
  testing unpushed local changes; never commit a path dependency).
- `--timing` descriptor sub-stages are summed across worker threads and can
  exceed wall time when `--threads > 1`.

## Do Not

- Edit `ztopo`, `znma`, `zbiokit-commons`, or `~/datasets` from this repo.
- Copy fpocket bugs into `zpocket`.
- Link to private internal planning repos in public docs (`README.md`, `CHANGELOG.md`).
