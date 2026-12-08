# zpocket proofs

Machine-checked proofs, in Lean 4 (v4.36.0) with Mathlib, that the
spatial-grid (cell list) versions of O(n²) scans in zpocket return exactly
the results of the brute-force scans, floating-point rounding included.

## What backs which code

In use:

| Zig code | Scan | Theorems |
|---|---|---|
| `linkNearPairs` (`src/clustering.zig`), cells from `spatial.Grid` | union every pair `i < j` with `dx*dx+dy*dy+dz*dz <= thr²` (f64), then label clusters by first appearance | `clusterLabels_grid_eq_float` |
| `collectSurroundingAtomsGrid` (`src/sasa.zig`), cells from `spatial.Grid` | atoms with `dist2(atom, centre) < (radius + padding)²` (f64) for any pocket sphere, as a sorted set | `any_grid_eq_float`, `filter_filter_of_imp` |
| `spatial.invCell`, `spatial.cellIndex` | the cell rule for both | `Rounding.accept_adjacent_concrete_plain` |

Proven but not used, because the grid version measured slower than the
plain scan on real pockets (a few dozen candidates):

| Scan | Theorem |
|---|---|
| burial loop of `atomSasa` (`src/sasa.zig`): first surrounding atom with `dist2 < e²`; its polarity is counted | `find?_grid_eq_float` |
| `isInsidePocket` (`src/descriptors.zig`), Monte Carlo volume | `any_grid_eq_float` |

`find?_grid_eq_float` was stated for the earlier f32 SASA code (f32 fused
distances, f64 threshold and cells). The SASA code is now f64 throughout;
using the burial grid again would need the plain-f64 variant, which follows
the same pattern as `any_grid_eq_float`.

For the theorems to keep applying, the Zig code must keep:

- the same float expression in the grid scan and the brute-force scan (no
  `@mulAdd` on one side, no `sqrt` and distance comparison);
- one cell function, `spatial.cellIndex` with `spatial.invCell`, for building
  the grid and for queries, and the 27-cell neighbourhood;
- the box check (`|x - origin| <= 2^19 * reach`, brute force outside it) and
  `2^-50 <= reach <= 2^50`;
- a reach at least as large as every accept distance of the scan;
- for clustering, pairs tested as (min index, max index);
- for a first-match scan (`find?`), candidates visited in the brute-force
  order (gather from the 27 cells, sort, then scan).

Nothing here uses `sorry`, extra axioms or `native_decide`. `lake build`
prints the axioms of every headline theorem (`ZpocketProofs/Audit.lean`) and
fails if any is outside `propext`, `Classical.choice`, `Quot.sound`.
`ZpocketProofs/Tests.lean` has `#guard` checks that the clustering model
produces the labels the Zig code produces on small inputs.

## Building

```bash
cd proofs
lake build
```

Toolchain `leanprover/lean4:v4.36.0` (`lean-toolchain`), Mathlib `v4.36.0`
(`lake-manifest.json`). Do not let Lake build Mathlib from source. Populate
`.lake/packages` with prebuilt oleans instead, either from a local project
that already has this Mathlib built (an APFS clone is instant:
`cp -c -R <other>/.lake/packages .lake/packages`) or with
`lake exe cache get`. With prebuilt Mathlib the build takes a few minutes.
Lake prints a warning per file that Mathlib "is designed for use with the
module system"; it is harmless. `.lake/` is not tracked.

## The pieces and how they fit

The grid version of each scan evaluates the **same** test expression as the
brute force, only on fewer elements. So it suffices to show:

1. dropping elements on which the scan does nothing does not change its result
   (`Pruned.lean`), and for clustering that the result depends only on the
   *set* of accepted edges (`Labels.lean`, `UnionFind.lean`, `Clustering.lean`);
2. every element the test accepts is in a neighbouring cell: in exact
   arithmetic (`Cell.lean`) and in floating point (`Float.lean`,
   `FloatConcrete.lean`);
3. the combinations (`Clustering.lean`, `FloatConcrete.lean`, `Queries.lean`).

### 1. Pruned scans — `ZpocketProofs/Pruned.lean`

The pruned list `l'` is described by `l'.filter p = l.filter p`: it has the
relevant (`p`-) elements of `l`, each as often and in the same order, plus any
irrelevant elements anywhere.

| Theorem | Statement |
|---|---|
| `any_eq_of_filter_eq` | `l'.filter p = l.filter p → l'.any p = l.any p` |
| `any_eq_of_mem` | `any` needs only membership: `l' ⊆ l` and every `p`-element of `l` is in `l'` (order, repeats free) |
| `any_filter_of_imp` | `(l.filter q).any p = l.any p` when `p → q` (grid: `q` = "in an adjacent cell") |
| `find?_eq_of_filter_eq` | same `p`-elements in the same order ⇒ same first match |
| `find?_filter_of_imp` | `(l.filter q).find? p = l.find? p` when `p → q` |
| `find?_eq_of_sublist` | `l'` an order-preserving sublist of a duplicate-free `l` keeping all `p`-elements ⇒ same first match |
| `foldl_eq_of_filter_eq`, `foldl_filter_of_imp` | a `foldl` whose step is the identity on non-`p` elements gives the same state |
| `filter_filter_of_imp`, `filter_eq_of_sublist` | the two standard ways to satisfy the `filter` condition |

Justifies: the `any` of the surrounding-atom search and of `isInsidePocket`,
the first-match burial loop of `atomSasa` (`find?`; **order matters**:
gather the candidates from the 27 cells, then sort the indices back into
the order of the surrounding-atom list before scanning, or
`find?_eq_of_sublist` does not apply), and the guarded `merge` loop of the
clustering (`bruteLoop_eq_unionAll`).

### 2. Cell soundness — `ZpocketProofs/Cell.lean`

| Theorem | Statement |
|---|---|
| `floor_div_sub_le` | ℝ, `c > 0`: `|x - y| ≤ k·c → |⌊x/c⌋ - ⌊y/c⌋| ≤ k` |
| `floor_div_adjacent` | the case `k = 1` |
| `int_ediv_adjacent` | ℤ, `c > 0`, floor division: `|x - y| ≤ c → |x/c - y/c| ≤ 1` |
| `cell_adjacent` | `dist2 p q ≤ r*r`, `|r| ≤ c` ⇒ cells adjacent (every axis differs by ≤ 1) |
| `mem_stencil27_of_dist2_le` | same, as "offset ∈ `stencil27`" (`{-1,0,1}³`, `card_stencil27 = 27`) |
| `cell_adjacent_of_radius_le` | variable radius: `|ρ| ≤ R ≤ c`, `dist2 p centre ≤ ρ²` ⇒ `p` is in the 27-neighbourhood of the centre's cell |

`dist2` is the exact-arithmetic squared distance; the cell of `p` is
`(⌊p.x/c⌋, ⌊p.y/c⌋, ⌊p.z/c⌋)`.

### 3. Clustering

**(a) Labels — `ZpocketProofs/Labels.lean`.** `canonicalLabels key n` is
literally the last loop of the clustering (`src/clustering.zig`): a map
`root_to_cluster : α → Option ℕ` (`none` = `maxInt(u32)`), a counter
`next_id`, one pass over `i = 0..n-1`.

- `canonicalLabels_congr`: if `key i = key j ↔ key' i = key' j` for all
  `i, j < n`, the two label arrays are equal. The key values (which root
  wins) are irrelevant; only the partition matters.
- `canonicalLabels_eq_of_represents`: two root arrays that both represent the
  same relation `r` give the same labels.
- `length_canonicalLabels`: one label per point.

**(b) Union-find — `ZpocketProofs/UnionFind.lean`.** The model is the
*representative function* `i ↦ find(i)`, which is all the rest of the
function observes. Initially `id`. `MergeStep root (x, y) root'`: with
`{w, l} = {root x, root y}` (either orientation, chosen freely at each step),
`root' i = if root i = l then w else root i`; when `root x = root y` this is
the identity. `Reaches es root` = `root` is reachable by merging the list
`es` in order, with arbitrary winner choices.

- `reaches_iff`: `Reaches es root → (root i = root j ↔ EqvGen (EdgeRel es) i j)`.
  The partition is the equivalence closure of the edges.
- `eqvGen_edgeRel_iff`, `reaches_same_partition`: two runs over edge lists with
  the same edges up to orientation, in any order, with any multiplicity and
  any winner choices, give the same partition.
- `reaches_unionAll`: the executable `unionAll choose es` (a fold of `mergeBy`)
  satisfies `Reaches`, so the specification is inhabited for every winner
  policy `choose` (which may depend on the current state, like rank).

**Modelling gap (b).** The Zig parent-pointer forest, `find` with path
halving, and union by rank are *not* modelled. What is assumed is the
standard union-find invariant: after any sequence of `merge` calls,
`find(i)` on the forest equals the representative function above, where the
winner of each `merge` is one of the two roots. Path compression only
reshapes trees (it does not change any `find` result) and union by rank only
decides which of the two roots wins; the theorem already holds for every
winner choice. The proof covers everything downstream of that invariant.

**(c) Grid = brute force — `ZpocketProofs/Clustering.lean`.** The test is an
arbitrary `close : ℕ × ℕ → Bool` (exact or float).
`bruteEdges n close` = the pairs `i < j < n` in Zig loop order that pass;
`gridEdges n cands close` = for each `i`, the candidates `j ∈ cands i` with
`i < j` that pass (any order, repeats allowed).

- `bruteLoop_eq_unionAll`: the Zig loop "for all pairs, if close then merge" is
  `unionAll` on `bruteEdges` (a pruned `foldl`).
- `clusterLabels_grid_eq`: if every accepted pair `i < j < n` has
  `j ∈ cands i` and all candidates are `< n`, then for any runs
  `Reaches (bruteEdges …) r₁`, `Reaches (gridEdges …) r₂`:
  `canonicalLabels r₁ n = canonicalLabels r₂ n`.
- `clusterLabels_grid_eq_of_adjacent`: the same with completeness split into
  "candidates include every `j < n` in an adjacent cell" and "accepted pairs
  have adjacent cells".
- `clusterLabels_grid_eq_real`: exact-arithmetic instance (`dist2 ≤ r²`,
  cell edge `c ≥ |r|`).
- `clusterLabels_grid_eq_float` (`FloatConcrete.lean`): the `f64` instance,
  see item 4.

Note that the grid must evaluate `close` on the pair in a way that gives the
same Boolean as the brute force. The brute force computes `ci - cj` with
`i < j`; if the grid computes `cj - ci` instead, the result is still identical
because IEEE subtraction and squaring are sign-symmetric
(`fl(b - a) = -fl(a - b)`, `(-d)*(-d) = d*d`), but this is not stated in Lean:
emit and test pairs as `(min, max)` to stay literally inside the theorem.

### 4. Floating point — `ZpocketProofs/Float.lean`, `ZpocketProofs/FloatConcrete.lean`

**Rounding model** (`Rounding`). A function `fl : ℝ → ℝ` that is monotone,
idempotent, has `fl 0 = 0` and `|fl x - x| ≤ u|x| + η`. IEEE-754 round to
nearest satisfies this with `u = 2⁻⁵³, η = 2⁻¹⁰⁷⁵` (binary64) and
`u = 2⁻²⁴, η = 2⁻¹⁵⁰` (binary32), subnormals included, when nothing
overflows. Each operation is `fl` of the exact result on its float operands;
an FMA is one `fl` around `a*b + c`. `Rounding.exact` (`fl = id`) shows the
hypotheses are consistent.

**Why the argument is simple.** Adding a non-negative float to a float sum
never rounds it down (monotone + idempotent), so the computed
`dx*dx + dy*dy + dz*dz` is at least each rounded square
(`fl_sq_le_dist2Plain`, and for the fused SASA order `fl_sq_le_dist2Fma`).
Hence if the test accepts, `fl(dx²) ≤ T` on each axis, which bounds the true
coordinate difference (`abs_sub_le_of_fl_sq_le`):
`|a - b| ≤ D` for every `D` with `T < (1-u)((1-u)D - η)² - η`. The cell
index `⌊fl(fl(x - o) * inv)⌋` then differs by at most one
(`cellIndex_adjacent`) provided

```
inv·D + 2·inv·(u·L + η) + 2·(u·inv·((1+u)·L + η) + η) ≤ 1
```

where all points are within `L` of the origin `o` on each axis.

| Theorem | Statement |
|---|---|
| `Rounding.abs_sub_le_of_accept_plain` / `_fma` | float test accepts ⇒ each true coordinate difference ≤ `D` |
| `Rounding.cellIndex_adjacent` | rounded indices of coordinates ≤ `D` apart differ by ≤ 1 under the inequality above |
| `Rounding.adjacent_of_abs_sub_le` | the 3D combination |
| `Rounding.fl_mul_self_le` | `fl(ρ*ρ) ≤ M²(1+u) + η` for `|ρ| ≤ M` (the threshold) |
| `Rounding.concrete_dist`, `Rounding.concrete_index` | the numeric side conditions for the recommendation below |
| `Rounding.accept_adjacent_concrete_plain` / `_fma` | concrete: accepted pair ⇒ adjacent float cells |
| `clusterLabels_grid_eq_float` | `f64` grid clustering returns the brute-force label array |

#### The cell rule (`src/spatial.zig`)

With `reach` = the clustering distance `max_distance` (for the
surrounding-atom search: the largest `radius + padding` of the spheres; for
`isInsidePocket`: the largest `|radius + correction|`; for the burial loop:
the largest `vdw + probe`):

```zig
const inv_cell: f64 = (1.0 - 0x1p-16) / reach;   // cell edge = reach / (1 - 2^-16)
// origin = component-wise minimum of all points (query points included)
const ix: i32 = @intFromFloat(@floor((x - origin_x) * inv_cell));
```

computed in `f64`, the same function for building the grid and for queries.
Proven (`accept_adjacent_concrete_*`) under:

- `2⁻⁵⁰ ≤ reach ≤ 2⁵⁰`;
- every point (and query point) within `L ≤ 2²⁰ · reach` of `origin` on each
  axis (for `reach = 1 Å` that is a box of a million ångström);
- distance arithmetic in `f32` or `f64`, threshold `T ≤ reach²(1+2⁻⁵³) + 2⁻²⁰⁰`
  (true for `T = fl64(ρ*ρ)` with `|ρ| ≤ reach`);
- the 27-cell neighbourhood is scanned.

The slack is a factor `1/(1 - 2⁻¹⁶) ≈ 1 + 1.5·10⁻⁵` on the cell edge: no
measurable cost. `1 - 2⁻¹⁶` is exact in `f64`, so `inv_cell` is a single
rounding of `(1 - 2⁻¹⁶)/reach`. Where the margin goes: the float test can
accept a pair whose true distance exceeds `reach` by a relative `~3u` (`u =
2⁻²⁴` in `f32`, `2⁻⁵³` in `f64`); the proof allows
`2⁻²⁰`. The index computation loses at most `~4u·L/reach ≤ 2⁻³¹` of a cell
for the allowed box; the rest of the `2⁻¹⁶` is unused. Why a slack is needed
at all: with `inv_cell = 1/reach` exactly, a pair at true distance `reach(1+ε)`
can in principle be accepted by the rounded test and land two cells apart. Subtracting the
origin makes all scaled coordinates non-negative, so `@intFromFloat`
(truncation) equals floor; `@floor` is exact on floats.

Do not reuse a different expression in the grid (e.g. `@mulAdd` where the
brute force multiplies and adds, or `sqrt` and a distance comparison): the
theorems assume the same Boolean test on both sides.

**Modelling gaps (4).** Overflow and NaN are outside the model (an overflowing
squared distance becomes `+∞` and is rejected, which only helps, but this is
not formalised). The IEEE rounding facts (monotone, idempotent,
`|fl x - x| ≤ u|x| + η`) are assumed, not derived from a bit-level float
model. Thresholds are taken as given (`fl64(ρ*ρ)` for some `|ρ| ≤ reach`);
how `ρ` was computed does not matter. Query points (sphere centres, SASA
test points) are likewise taken as given.

### Point-in-sphere queries — `ZpocketProofs/Queries.lean`

| Theorem | Statement |
|---|---|
| `any_grid_eq_real` | exact `isInsidePocket` (`dist2 < ρ²`, `|ρ| ≤ R ≤ c`): any candidate list inside `l` containing every sphere in an adjacent cell gives the same answer |
| `find?_grid_eq_real` | exact SASA first burying atom: an order-preserving sublist of a duplicate-free `l` with every atom in an adjacent cell gives the same atom |
| `any_grid_eq_float` | `dist2 < ρ²` in `f64` with the cells of `spatial.Grid`: the surrounding-atom search (in use) and `isInsidePocket` (unused) |
| `find?_grid_eq_float` | first-match burial loop as it was in the f32 SASA code (`f32` fused distances, `f64` threshold and cells); unused |

## What is not proven

- The union-find forest implementation (see 3(b)): assumed to realise the
  representative-function model.
- The sign symmetry `fl(b - a) = -fl(a - b)` (see 3(c)): avoided by emitting
  pairs as `(min, max)`.
- Bit-level IEEE facts, overflow, NaN (see 4).
- That the Zig grid actually builds the candidate lists described in the
  hypotheses (every point in the 27 cells, nothing else; sorted for SASA).
  The theorems state exactly which property the Zig grid must have.
- The SIMD batches (`withinDistanceMask4`, `distanceSquaredBatch4`) are
  assumed to compute the same expression as the scalar code, which holds as
  long as Zig does not contract `a*b + c` into an FMA (it does not by default).

## Layout

| File | Contents |
|---|---|
| `ZpocketProofs/Pruned.lean` | item 1 |
| `ZpocketProofs/Cell.lean` | item 2 |
| `ZpocketProofs/Labels.lean` | item 3(a) |
| `ZpocketProofs/UnionFind.lean` | item 3(b) |
| `ZpocketProofs/Clustering.lean` | item 3(c) |
| `ZpocketProofs/Float.lean`, `ZpocketProofs/FloatConcrete.lean` | item 4 |
| `ZpocketProofs/Queries.lean` | the two point-in-sphere scans |
| `ZpocketProofs/Tests.lean` | `#guard` checks |
| `ZpocketProofs/Audit.lean` | axiom audit |
