# zpocket — multi-detector non-AI protein pocket detection in Zig

## Checks

> **Local `ztopo` note**: Until the `ztopo` commit/tag carrying `ztopo.flow` and
> tunnel APIs is pinned in `build.zig.zon`, pass `--fork=/path/to/ztopo` to
> `zig build` commands. Never commit a path dependency in `build.zig.zon`.

```bash
zig fmt --check build.zig build.zig.zon src bench
zig build test --fork=/path/to/ztopo --summary all
zig build -Doptimize=ReleaseFast --fork=/path/to/ztopo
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
  `energy_probe` (`autosite`, `sitemap`, `qsitefinder`), and `topofield`.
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
  (XTC/TRR/DCD/NetCDF).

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
    and all other detectors -> `.calibrated`. Explicit `--scorer` always overrides
    `auto`.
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

## Gotchas

- `std.Io` is passed explicitly throughout (Zig 0.17.1). Release builds use
  `ReleaseFast`: out-of-range indices or invalid floats silently corrupt instead
  of panicking.
- `ztopo` is pinned by commit in `build.zig.zon`; update via
  `zig fetch --save=ztopo "git+https://github.com/N283T/ztopo.git#<commit>"` once
  upstream changes are pushed.
- `--timing` descriptor sub-stages are summed across worker threads and can
  exceed wall time when `--threads > 1`.

## Do Not

- Edit `ztopo`, `zbiokit-commons`, or `~/datasets` from this repo.
- Copy fpocket bugs into `zpocket`.
- Link to private internal planning repos in public docs (`README.md`, `CHANGELOG.md`).
