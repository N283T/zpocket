# zpocket — protein pocket detection in Zig (follows fpocket)

Alpha spheres from a Delaunay triangulation, clustering, descriptors, scores,
as fpocket does. Where fpocket has a bug, zpocket implements the corrected
behaviour; it is not a bug-for-bug port.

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

A change in results comes with a test and a `CHANGELOG.md` entry under
`[Unreleased]`; say how pockets, descriptors and ranks moved on
`test_data/mini_bench` (`scripts/cmp_pockets.py`).

## Reference & data

- Reference: fpocket master (16ff6d5) built with
  `plans/notes/fpocket-verification.patch` (fixes the SASA self-burial, adds
  JSON output). Compare against no other fpocket build.
- `test_data/mini_bench/` (tiny to huge), `test_data/mdpocket_bench/`.
- `proofs/`: Lean 4 proofs that the grid scans equal the brute-force scans.

## Invariants

- **Precision.** The pipeline runs in f64. f32 remains only where a format
  stores it (XTC/DCD frames) and in the opt-in energy grids. Do not
  reintroduce f32 rounding to imitate fpocket.
- **SASA burial skips the atom itself** through `sasa.selfIndex` (detection
  atom -> its entry in the SASA atom set). The SASA atom set (ATOM +
  non-water HETATM) differs from the detection set (ATOM) whenever HETATM
  records exist.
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

### Deliberate differences from fpocket

The other bugs zpocket avoids (qvoronoi flush, one-sphere NaN, min B-factor,
Monte Carlo box, mmCIF radii, residues without chain) are fixed in fpocket
master, though in no release up to 4.2.4.

- SASA: the atom itself does not bury its own test points (fpocket's
  `a != cura` compares pointers from two atom arrays; upstream issue #193,
  open). Areas are about twice fpocket's; scores scale them back (see above).
- Volume: exact union by default; `--volume mc` seeds per pocket.
- Alpha sphere radius is the circumradius, not the distance to the first
  vertex. Not in the patch (sub-1e-5 Å effect).
- f64 instead of f32. Not in the patch; it accounts for the remaining
  single-test-point SASA differences and one 1aon cluster.

## Gotchas

- `std.Io` is passed explicitly. Release builds are ReleaseFast:
  out-of-range values are silent corruption, not a panic.
- **ztopo is a URL dependency** pinned to a commit in `build.zig.zon` (no
  tags yet; pin a tag once ztopo has releases). To pick up a new ztopo, run
  `zig fetch --save=ztopo "git+https://github.com/N283T/ztopo.git#<commit>"`.
  To try unpushed ztopo changes, override it locally
  (`zig build --fork=/path/to/ztopo`); do not commit a path dependency.
- **`--threads`** sets the per-pocket descriptor threads in single-file mode
  (default: CPU count) and the per-structure threads in batch and md mode.
  `--timing` prints stage times to stderr; descriptor sub-stages are summed
  over threads, so with several threads they exceed the wall time.

## Do not

- Edit ztopo, zbiokit-commons or fpocket from here; changes to them go to their own
  repositories.
- Copy an fpocket bug into zpocket; add the fix to
  `plans/notes/fpocket-verification.patch` and its README instead.
