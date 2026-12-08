# AGENTS.md

`zpocket` detects protein pockets the way fpocket does (alpha spheres from a
Delaunay triangulation, clustering, descriptors, scores), in Zig. Where
fpocket has a bug, zpocket implements the corrected behaviour; it is not a
bug-for-bug port.

## Layout

- `src/` — library, CLI and tests. `root.zig` is the library root, `main.zig`
  the CLI.
- `bench/main.zig` — `zpocket-bench`: pipeline timing without output.
- `scripts/` — `vs_fpocket.py` (zpocket vs a patched fpocket, pockets matched
  by spheres), `cmp_pockets.py` (two zpocket JSON outputs), `pdb_to_json.py`.
- `test_data/` — `mini_bench/` (tiny to huge), `mdpocket_bench/`,
  `test_parity.py` (needs a patched fpocket), `mdpocket_grid.py`.
- `plans/notes/fpocket-verification*` — the fpocket patch used as the
  reference and what still differs from it.
- `proofs/` — Lean 4 proofs that the grid scans equal the brute-force scans.

## Pipeline (`pipeline.zig`)

| Stage | Module |
|---|---|
| parse: ATOM records for detection; ATOM + non-water HETATM for SASA burial (one pass: `cli.parseAtoms`) | `pdb_reader`, `mmcif_reader`, `json_reader` |
| Delaunay triangulation of atom centres | `triangulation` (ztopo `regular.triangulate`) |
| alpha spheres: circumsphere radius filter, B-factor, barycentre and polarity filters | `voronoi` |
| single-linkage clustering through a cell list | `clustering`, `spatial` |
| pockets: minimum size, grouping | `pocket` |
| descriptors per kept cluster, in parallel (`--threads`) | `descriptors`, `sasa`, `convex_hull` |
| volume: exact union of spheres shrunk by 1.6 Å (default) or Monte Carlo | `descriptors` (ztopo `measure.unionOfBallsOf`) |
| normalisation, scores, quality filter, ranking | `scoring`, `pocket` |
| output: fpocket-style directory, `--json`, batch JSON Lines, md CSV | `fpocket_output`, `*_writer` |

`batch.zig` runs files in parallel, `mdpocket.zig` runs trajectory frames
(XTC/DCD through ztraj's `ztraj-io`) in parallel; both run one thread per
structure. Energy grids (`-e`, `-y`) are in `energy`, `residue_charges`,
`topology`, `ff_params`, `coord_grid`, `dx_writer`.

## Rules

- Branch as `feature/<desc>` or `fix/<desc>`; conventional commits.
- Do not edit ztopo, ztraj or fpocket from here. Changes to them go to their
  own repositories.
- A change in results comes with a test and a `CHANGELOG.md` entry under
  `[Unreleased]`; say how pockets, descriptors and ranks moved on
  `test_data/mini_bench` (`scripts/cmp_pockets.py`).
- Compare against fpocket only as built with
  `plans/notes/fpocket-verification.patch`. Do not copy an fpocket bug into
  zpocket; add the fix to the patch and its README instead.

## Checks

```bash
zig fmt --check build.zig build.zig.zon src bench
zig build test                      # prints nothing when it passes
zig build -Doptimize=ReleaseFast
./zig-out/bin/zpocket --json test_data/mini_bench/huge.pdb > /tmp/huge.json

# when results may change: compare with the previous build's output
python3 scripts/cmp_pockets.py old.json new.json

# against the patched fpocket (see plans/notes/fpocket-verification-patches-README.md)
FPOCKET_BIN=/path/to/patched/fpocket uv run --script test_data/test_parity.py

# when proofs/ changed
cd proofs && lake build
```

## Things that are easy to get wrong

- **Zig 0.17.1.** `std.Io` is passed explicitly. Release builds are
  ReleaseFast: out-of-range values are silent corruption, not a panic.
- **ztopo is a path dependency** (`../ztopo` in `build.zig.zon`, unpublished).
  A git worktree under `.worktrees/<name>/` resolves it to
  `.worktrees/ztopo`; add a symlink there (`ln -s ../../ztopo .worktrees/ztopo`)
  or the build fails to find the package.
- **Precision.** The pipeline runs in f64. f32 remains only where a format
  stores it (XTC/DCD frames) and in the opt-in energy grids. Do not
  reintroduce f32 rounding to imitate fpocket.
- **SASA burial skips the atom itself** through `sasa.selfIndex` (detection
  atom -> its entry in the SASA atom set). The SASA atom set differs from the
  detection set whenever HETATM records exist.
- **Determinism.** Descriptors run in parallel, but each pocket writes its
  per-atom SASA to its own log and the logs are applied in pocket order, and
  the Monte Carlo seed is derived from the pocket's spheres. Output must be
  byte-identical for any `--threads`.
- **Scores use fpocket's weights.** `scoring.fpocket_sasa_calibration` (0.5)
  scales the SASA terms of `pocketScore` and `drugScore` back to the halved
  areas the weights were fitted on. Reported SASA is not scaled. Remove the
  constant only together with refitted weights.
- **Exact volume.** One call, `ztopo.measure.unionOfBallsOf(points,
  weights)`; it triangulates, builds the dual complex and measures with the
  same (relatively perturbed) weights. Every error, `error.Unreliable`
  included, must fall back to Monte Carlo with `volume_method =
  monte_carlo`; never report a flagged value as exact. Do not go back to the
  separate `regular.triangulate`, `alpha.buildCells`, `measure.unionOfBalls`
  sequence: its triangulation perturbs weights the measure does not see.
  Tests compare against closed forms within 1.5 * 2^-27 relative, and a
  pocket of huge.pdb with nearly flat tetrahedra against quadrature.
- **Grid scans and the proofs.** `linkNearPairs` and
  `collectSurroundingAtomsGrid` are only correct because of the theorems in
  `proofs/`. Keep: the same float expression in the grid scan and the
  brute-force scan; one cell function (`spatial.cellIndex` with
  `spatial.invCell`) for building and querying; the box check with
  brute-force fallback; a reach at least every accept distance; pairs as
  (min, max) in clustering; candidates in brute-force order for any
  first-match scan. The brute-force versions stay as test oracles.
- **`--threads`** sets the per-pocket descriptor threads in single-file mode
  (default: CPU count) and the per-structure threads in batch and md mode.
  `--timing` prints stage times to stderr; descriptor sub-stages are summed
  over threads, so with several threads they exceed the wall time.

## Deliberate differences from fpocket

Each is fixed on the fpocket side in `plans/notes/fpocket-verification.patch`
unless noted.

- SASA: the atom itself does not bury its own test points (fpocket's
  `a != cura` compares pointers from two atom arrays). Areas are about twice
  fpocket's; scores scale them back (see above).
- mmCIF input uses the same radii as PDB input (fpocket takes molfile radii
  for mmCIF, e.g. Mg 1.2 Å instead of 1.73 Å). HETATM records bury surface
  for every input path, batch mode included.
- Residues are keyed by chain and number (fpocket ignores the chain).
- Volume: exact union by default. The Monte Carlo option fixes fpocket's
  bounding box (else-if skips the max update; min 3.2 Å too low) and seeds
  per pocket.
- Alpha sphere radius is the circumradius, not the distance to the first
  vertex. Not in the patch (sub-1e-5 Å effect).
- Calculation in f64 instead of f32. Not in the patch; it accounts for the
  remaining single-test-point SASA differences and one 1aon cluster.
- From the earlier patch: the qvoronoi fflush, the nvert<=1 descriptor guard,
  the min B-factor initialisation.

## Benchmarks

```bash
zig build -Doptimize=ReleaseFast
./zig-out/bin/zpocket-bench test_data/mini_bench/huge.pdb 5 1    # input, iterations, threads (0 = CPU count)
./zig-out/bin/zpocket --timing --json input.cif > /dev/null
```

`README.md` has the table and the inputs used.
