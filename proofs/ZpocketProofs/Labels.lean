import Mathlib

/-!
# Canonical cluster labels

The last loop of `singleLinkageClustering` (`src/clustering.zig`) turns the
root array into cluster ids:

```zig
var next_id: u32 = 0;
for (0..n) |i| {
    const root = parent[i];
    if (root_to_cluster[root] == std.math.maxInt(u32)) {
        root_to_cluster[root] = next_id;
        next_id += 1;
    }
    parent[i] = root_to_cluster[root];
}
```

`canonicalLabels key n` is that loop, with `key i` the root of `i`, the map
`root_to_cluster` as a function `α → Option ℕ` (`none` for `maxInt(u32)`), and
the output array as a list. `canonicalLabels_congr` proves that the result
depends only on which indices share a key, not on the key values: two root
arrays that describe the same partition give the same label array.
-/

namespace ZpocketProofs

variable {α β : Type*} [DecidableEq α] [DecidableEq β]

/-- Loop state: `root_to_cluster`, `next_id`, labels emitted so far. -/
abbrev LabelState (α : Type*) := (α → Option ℕ) × ℕ × List ℕ

/-- One iteration of the labelling loop. -/
def labelStep (key : ℕ → α) (st : LabelState α) (i : ℕ) : LabelState α :=
  match st.1 (key i) with
  | some id => (st.1, st.2.1, st.2.2 ++ [id])
  | none => (Function.update st.1 (key i) (some st.2.1), st.2.1 + 1, st.2.2 ++ [st.2.1])

/-- The label array: `i ↦` rank of the class of `i` by first appearance. -/
def canonicalLabels (key : ℕ → α) (n : ℕ) : List ℕ :=
  ((List.range n).foldl (labelStep key) (fun _ => none, 0, [])).2.2

/-- Invariant relating two runs of the loop on keys with the same partition. -/
private def LabelInv (key : ℕ → α) (key' : ℕ → β) (n : ℕ) (s : LabelState α)
    (s' : LabelState β) : Prop :=
  s.2 = s'.2 ∧ ∀ i < n, s.1 (key i) = s'.1 (key' i)

private theorem labelInv_step {key : ℕ → α} {key' : ℕ → β} {n k : ℕ}
    (hkey : ∀ i < n, ∀ j < n, key i = key j ↔ key' i = key' j) (hk : k < n)
    {s : LabelState α} {s' : LabelState β} (h : LabelInv key key' n s s') :
    LabelInv key key' n (labelStep key s k) (labelStep key' s' k) := by
  obtain ⟨s1, s2, s3⟩ := s
  obtain ⟨s1', s2', s3'⟩ := s'
  obtain ⟨h2, hm⟩ := h
  simp only [Prod.mk.injEq] at h2
  obtain ⟨rfl, rfl⟩ := h2
  have hk' := hm k hk
  unfold labelStep
  simp only at hk' ⊢
  cases hs : s1 (key k) with
  | some id =>
    rw [hs] at hk'
    rw [← hk']
    exact ⟨rfl, hm⟩
  | none =>
    rw [hs] at hk'
    rw [← hk']
    refine ⟨rfl, fun i hi => ?_⟩
    simp only [Function.update_apply]
    by_cases hik : key i = key k
    · simp [hik, (hkey i hi k hk).mp hik]
    · have hik' : ¬key' i = key' k := fun h => hik ((hkey i hi k hk).mpr h)
      simpa [hik, hik'] using hm i hi

private theorem labelInv_foldl {key : ℕ → α} {key' : ℕ → β} {n : ℕ}
    (hkey : ∀ i < n, ∀ j < n, key i = key j ↔ key' i = key' j) :
    ∀ (l : List ℕ), (∀ k ∈ l, k < n) → ∀ (s : LabelState α) (s' : LabelState β),
      LabelInv key key' n s s' →
      LabelInv key key' n (l.foldl (labelStep key) s) (l.foldl (labelStep key') s')
  | [], _, _, _, h => h
  | k :: l, hl, s, s', h => by
    simp only [List.foldl_cons]
    exact labelInv_foldl hkey l (fun k' hk' => hl k' (List.mem_cons_of_mem _ hk')) _ _
      (labelInv_step hkey (hl k List.mem_cons_self) h)

/-- **Labels depend only on the partition.** If two key (root) arrays put the
same indices of `[0, n)` together, the labelling loop returns the same array
for both. -/
theorem canonicalLabels_congr {key : ℕ → α} {key' : ℕ → β} {n : ℕ}
    (hkey : ∀ i < n, ∀ j < n, key i = key j ↔ key' i = key' j) :
    canonicalLabels key n = canonicalLabels key' n := by
  have := labelInv_foldl hkey (List.range n) (fun k hk => List.mem_range.mp hk)
    (fun _ => none, 0, []) (fun _ => none, 0, []) ⟨rfl, fun _ _ => rfl⟩
  exact congrArg Prod.snd this.1

/-- **Labels are a function of the equivalence relation.** Any two root arrays
that both represent a relation `r` on `[0, n)` give the same label array. -/
theorem canonicalLabels_eq_of_represents {r : ℕ → ℕ → Prop} {key : ℕ → α} {key' : ℕ → β}
    {n : ℕ} (h : ∀ i < n, ∀ j < n, key i = key j ↔ r i j)
    (h' : ∀ i < n, ∀ j < n, key' i = key' j ↔ r i j) :
    canonicalLabels key n = canonicalLabels key' n :=
  canonicalLabels_congr fun i hi j hj => (h i hi j hj).trans (h' i hi j hj).symm

/-- The label array has one entry per index. -/
theorem length_canonicalLabels (key : ℕ → α) (n : ℕ) : (canonicalLabels key n).length = n := by
  unfold canonicalLabels
  suffices ∀ (l : List ℕ) (s : LabelState α),
      (l.foldl (labelStep key) s).2.2.length = s.2.2.length + l.length by
    simpa using this (List.range n) (fun _ => none, 0, [])
  intro l
  induction l with
  | nil => simp
  | cons k l ih =>
    intro s
    simp only [List.foldl_cons, ih, List.length_cons]
    unfold labelStep
    cases s.1 (key k) <;> simp <;> omega

end ZpocketProofs
