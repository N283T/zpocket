import ZpocketProofs.Pruned
import ZpocketProofs.Cell
import ZpocketProofs.Labels
import ZpocketProofs.UnionFind

/-!
# Grid clustering returns the brute-force label array

`singleLinkageClustering` (`src/clustering.zig`) loops over all pairs `i < j`,
evaluates a closeness test (`dx*dx + dy*dy + dz*dz <= threshold_sq` in `f64`)
and calls `merge(i, j)` on the accepted ones; then it labels the clusters by
first appearance. The grid version only evaluates the test on pairs whose
cells are adjacent.

Here the closeness test is an arbitrary `close : ℕ × ℕ → Bool`, so the same
statements cover the exact real test and the `f64` test: both versions
evaluate the *same* `close` on the pairs they look at. The grid side is any
candidate function `cands` (the indices found in the 27 neighbouring cells of
`i`, in any order, repeats allowed) that contains every accepted partner.

* `bruteLoop_eq_unionAll`: the Zig brute-force loop (merge if close) is
  `unionAll` on the accepted edges (a pruned `foldl`, `ZpocketProofs/Pruned.lean`).
* `clusterLabels_grid_eq`: if the candidates contain every accepted partner,
  the label arrays are equal, for any merge order and any union-by-rank choices
  on either side.
* `clusterLabels_grid_eq_of_adjacent`: the same with the candidate hypothesis
  split into "candidates contain all points of adjacent cells" and "accepted
  pairs have adjacent cells".
* `clusterLabels_grid_eq_real`: the exact-arithmetic instance, closing the
  second hypothesis with `cell_adjacent` for a cell edge `c ≥ |r|`.

The floating-point instance is `clusterLabels_grid_eq_float` in
`ZpocketProofs/Float.lean`.
-/

namespace ZpocketProofs

/-- All pairs `i < j < n`, in the order of the Zig loop. -/
def allPairs (n : ℕ) : List (ℕ × ℕ) :=
  (List.range n).flatMap fun i => ((List.range n).filter fun j => i < j).map (i, ·)

/-- The edges the brute-force loop merges. -/
def bruteEdges (n : ℕ) (close : ℕ × ℕ → Bool) : List (ℕ × ℕ) :=
  (allPairs n).filter close

/-- The edges a grid scan merges: for each `i`, the candidates `j > i` that pass
the same test. -/
def gridEdges (n : ℕ) (cands : ℕ → List ℕ) (close : ℕ × ℕ → Bool) : List (ℕ × ℕ) :=
  ((List.range n).flatMap fun i => ((cands i).filter fun j => i < j).map (i, ·)).filter close

theorem mem_allPairs {n : ℕ} {e : ℕ × ℕ} : e ∈ allPairs n ↔ e.1 < e.2 ∧ e.2 < n := by
  obtain ⟨a, b⟩ := e
  simp only [allPairs, List.mem_flatMap, List.mem_range, List.mem_map, List.mem_filter,
    decide_eq_true_eq, Prod.mk.injEq]
  constructor
  · rintro ⟨i, _, j, ⟨hj, hij⟩, rfl, rfl⟩
    exact ⟨hij, hj⟩
  · rintro ⟨hab, hb⟩
    exact ⟨a, by omega, b, ⟨hb, hab⟩, rfl, rfl⟩

theorem mem_bruteEdges {n : ℕ} {close : ℕ × ℕ → Bool} {e : ℕ × ℕ} :
    e ∈ bruteEdges n close ↔ e.1 < e.2 ∧ e.2 < n ∧ close e = true := by
  simp [bruteEdges, mem_allPairs, and_assoc]

theorem mem_gridEdges {n : ℕ} {cands : ℕ → List ℕ} {close : ℕ × ℕ → Bool} {e : ℕ × ℕ} :
    e ∈ gridEdges n cands close ↔ e.1 < n ∧ e.2 ∈ cands e.1 ∧ e.1 < e.2 ∧ close e = true := by
  obtain ⟨a, b⟩ := e
  simp only [gridEdges, List.mem_filter, List.mem_flatMap, List.mem_range, List.mem_map,
    decide_eq_true_eq, Prod.mk.injEq]
  constructor
  · rintro ⟨⟨i, hi, j, ⟨hj, hij⟩, rfl, rfl⟩, hc⟩
    exact ⟨hi, hj, hij, hc⟩
  · rintro ⟨ha, hb, hab, hc⟩
    exact ⟨⟨a, ha, b, ⟨hb, hab⟩, rfl, rfl⟩, hc⟩

/-- The Zig brute-force loop, `merge` guarded by the test, merges exactly the
accepted edges (pruned `foldl`). -/
theorem bruteLoop_eq_unionAll (choose : (ℕ → ℕ) → ℕ × ℕ → Bool) (n : ℕ)
    (close : ℕ × ℕ → Bool) :
    (allPairs n).foldl (fun root e => if close e then mergeBy choose root e else root) id =
      unionAll choose (bruteEdges n close) := by
  unfold unionAll bruteEdges
  rw [List.foldl_filter]

/-- **Grid clustering theorem.** If, for every accepted pair `i < j < n`, the
grid offers `j` as a candidate of `i`, and offers only indices below `n`, then
union-find over the grid edges and over the brute-force edges end in the same
partition, and the label arrays are equal. Merge order, repeated edges and
winner choices may differ between the two runs. -/
theorem clusterLabels_grid_eq {n : ℕ} {cands : ℕ → List ℕ} {close : ℕ × ℕ → Bool}
    {r₁ r₂ : ℕ → ℕ}
    (hbound : ∀ i < n, ∀ j ∈ cands i, j < n)
    (hcomplete : ∀ i j, i < j → j < n → close (i, j) = true → j ∈ cands i)
    (h₁ : Reaches (bruteEdges n close) r₁) (h₂ : Reaches (gridEdges n cands close) r₂) :
    canonicalLabels r₁ n = canonicalLabels r₂ n := by
  apply canonicalLabels_congr
  intro i _ j _
  refine reaches_same_partition h₁ h₂ ?_ ?_ i j
  · intro e he
    left
    obtain ⟨hlt, hn, hc⟩ := mem_bruteEdges.mp he
    exact mem_gridEdges.mpr ⟨by omega, hcomplete e.1 e.2 hlt hn hc, hlt, hc⟩
  · intro e he
    left
    obtain ⟨hn, hcand, hlt, hc⟩ := mem_gridEdges.mp he
    exact mem_bruteEdges.mpr ⟨hlt, hbound e.1 hn e.2 hcand, hc⟩

/-- **Grid clustering theorem, cell form.** The candidates of `i` include every
`j < n` whose cell is adjacent to that of `i`, and every accepted pair has
adjacent cells. -/
theorem clusterLabels_grid_eq_of_adjacent {n : ℕ} {cands : ℕ → List ℕ}
    {close : ℕ × ℕ → Bool} {cell : ℕ → Cell} {r₁ r₂ : ℕ → ℕ}
    (hbound : ∀ i < n, ∀ j ∈ cands i, j < n)
    (hcells : ∀ i < n, ∀ j < n, Adjacent (cell i) (cell j) → j ∈ cands i)
    (hclose : ∀ i j, close (i, j) = true → Adjacent (cell i) (cell j))
    (h₁ : Reaches (bruteEdges n close) r₁) (h₂ : Reaches (gridEdges n cands close) r₂) :
    canonicalLabels r₁ n = canonicalLabels r₂ n :=
  clusterLabels_grid_eq hbound
    (fun i j hij hj hc => hcells i (by omega) j hj (hclose i j hc)) h₁ h₂

/-- **Grid clustering theorem, exact arithmetic.** Points `pt i`, test
`dist2 ≤ r²`, cell edge `c ≥ |r|`, candidates covering the 27 neighbouring
cells: the grid returns the brute-force label array. -/
theorem clusterLabels_grid_eq_real {n : ℕ} {cands : ℕ → List ℕ} {pt : ℕ → Vec3}
    {c r : ℝ} {r₁ r₂ : ℕ → ℕ} (hc : 0 < c) (hrc : |r| ≤ c)
    (hbound : ∀ i < n, ∀ j ∈ cands i, j < n)
    (hcells : ∀ i < n, ∀ j < n, Adjacent (cellOf c (pt i)) (cellOf c (pt j)) → j ∈ cands i)
    (h₁ : Reaches (bruteEdges n fun e => decide (dist2 (pt e.1) (pt e.2) ≤ r * r)) r₁)
    (h₂ : Reaches (gridEdges n cands fun e => decide (dist2 (pt e.1) (pt e.2) ≤ r * r)) r₂) :
    canonicalLabels r₁ n = canonicalLabels r₂ n :=
  clusterLabels_grid_eq_of_adjacent (cell := fun i => cellOf c (pt i)) hbound hcells
    (fun _ _ h => cell_adjacent hc hrc (of_decide_eq_true h)) h₁ h₂

end ZpocketProofs
