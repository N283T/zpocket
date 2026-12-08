import Mathlib

/-!
# Union-find computes the equivalence closure of the edges

`singleLinkageClustering` (`src/clustering.zig`) calls `merge(i, j)` for every
accepted pair and then reads `find(i)` for every `i`. What the rest of the
function sees of the union-find structure is only the map `i ↦ find(i)`, the
*representative function*. This file models the structure by that function.

Starting from `find = id` (`parent[i] = i`), `merge(x, y)` with roots
`rx = find(x)`, `ry = find(y)` makes one of them the root of the other: after
the merge, `find(i)` is `w` when `find(i)` was `l`, and unchanged otherwise,
for `{w, l} = {rx, ry}` (`MergeStep`). Which of the two wins is left open: the
Zig code decides it by rank, and the theorems hold for every choice, made
differently at every step. When `rx = ry` the step is the identity, which
`MergeStep` includes as the case `w = l`.

`Reaches es root` says `root` is a representative function the structure can
have after merging the edges `es` in order. The main theorem `reaches_iff`
says that then `root i = root j` exactly when `i` and `j` are connected by the
edges, `Relation.EqvGen (EdgeRel es) i j`. So the partition does not depend on
the order of the edges, their orientation, their multiplicity or the winner
choices (`reaches_same_partition`).

**Not modelled.** The parent-pointer forest, path compression and union by
rank themselves. That `find` on the Zig forest returns the representative
function described here (path compression changes only the shape of the
forest, union by rank only which root wins) is the standard correctness of
union-find and is assumed, not proven.
-/

namespace ZpocketProofs

open Relation

/-- The edge list as a relation. -/
def EdgeRel (es : List (ℕ × ℕ)) (a b : ℕ) : Prop := (a, b) ∈ es

/-- One `merge` on the representative function: the root `l` of one endpoint
is attached to the root `w` of the other. -/
def MergeStep (root : ℕ → ℕ) (e : ℕ × ℕ) (root' : ℕ → ℕ) : Prop :=
  ∃ w l, ((w = root e.1 ∧ l = root e.2) ∨ (w = root e.2 ∧ l = root e.1)) ∧
    ∀ i, root' i = if root i = l then w else root i

/-- The representative functions reachable by merging `es` in order from the
initial forest of singletons. -/
inductive Reaches : List (ℕ × ℕ) → (ℕ → ℕ) → Prop
  | nil : Reaches [] id
  | snoc {es : List (ℕ × ℕ)} {e : ℕ × ℕ} {root root' : ℕ → ℕ} :
      Reaches es root → MergeStep root e root' → Reaches (es ++ [e]) root'

/-- A relation contained in the equivalence closure of another has a smaller
equivalence closure. -/
theorem eqvGen_le_of_le {r s : ℕ → ℕ → Prop} (h : ∀ a b, r a b → EqvGen s a b) {a b : ℕ}
    (hab : EqvGen r a b) : EqvGen s a b := by
  induction hab with
  | rel x y hxy => exact h x y hxy
  | refl x => exact EqvGen.refl x
  | symm x y _ ih => exact EqvGen.symm _ _ ih
  | trans x y z _ _ ih1 ih2 => exact EqvGen.trans _ _ _ ih1 ih2

theorem eqvGen_empty {a b : ℕ} (h : EqvGen (EdgeRel []) a b) : a = b := by
  induction h with
  | rel x y hxy => simp [EdgeRel] at hxy
  | refl x => rfl
  | symm x y _ ih => exact ih.symm
  | trans x y z _ _ ih1 ih2 => exact ih1.trans ih2

private theorem edgeRel_snoc {es : List (ℕ × ℕ)} {e : ℕ × ℕ} {a b : ℕ} :
    EdgeRel (es ++ [e]) a b ↔ EdgeRel es a b ∨ (a, b) = e := by
  simp [EdgeRel]

private theorem phi_eq {a b w l : ℕ}
    (h : (if a = l then w else a) = (if b = l then w else b)) (hab : a ≠ b) :
    (a = l ∨ a = w) ∧ (b = l ∨ b = w) := by
  split_ifs at h <;> omega

/-- **Union-find partition theorem.** After merging the edges `es`, two indices
have the same representative iff the edges connect them. -/
theorem reaches_iff {es : List (ℕ × ℕ)} {root : ℕ → ℕ} (h : Reaches es root) (i j : ℕ) :
    root i = root j ↔ EqvGen (EdgeRel es) i j := by
  induction h generalizing i j with
  | nil =>
    refine ⟨fun h => ?_, eqvGen_empty⟩
    simp only [id] at h
    subst h
    exact EqvGen.refl _
  | @snoc es e root root' _ hstep ih =>
    obtain ⟨x, y⟩ := e
    obtain ⟨w, l, hwl, hroot'⟩ := hstep
    simp only at hwl
    -- Old connections survive.
    have hmono : ∀ a b, EqvGen (EdgeRel es) a b → EqvGen (EdgeRel (es ++ [(x, y)])) a b :=
      fun a b hab => eqvGen_le_of_le
        (fun a b h => EqvGen.rel _ _ (edgeRel_snoc.mpr (Or.inl h))) hab
    have hxy : EqvGen (EdgeRel (es ++ [(x, y)])) x y :=
      EqvGen.rel _ _ (edgeRel_snoc.mpr (Or.inr rfl))
    -- Anything with the root of `x` or `y` is now connected to `x`.
    have hto : ∀ a, (root a = root x ∨ root a = root y) →
        EqvGen (EdgeRel (es ++ [(x, y)])) a x := by
      rintro a (ha | ha)
      · exact hmono _ _ ((ih a x).mp ha)
      · exact EqvGen.trans _ _ _ (hmono _ _ ((ih a y).mp ha)) (EqvGen.symm _ _ hxy)
    constructor
    · intro hij
      rw [hroot', hroot'] at hij
      by_cases hsame : root i = root j
      · exact hmono _ _ ((ih i j).mp hsame)
      · obtain ⟨hi, hj⟩ := phi_eq hij hsame
        have hi : root i = root x ∨ root i = root y := by
          rcases hwl with ⟨hw, hl⟩ | ⟨hw, hl⟩ <;> rw [hw, hl] at hi <;> tauto
        have hj : root j = root x ∨ root j = root y := by
          rcases hwl with ⟨hw, hl⟩ | ⟨hw, hl⟩ <;> rw [hw, hl] at hj <;> tauto
        exact EqvGen.trans _ _ _ (hto i hi) (EqvGen.symm _ _ (hto j hj))
    · intro hij
      induction hij with
      | rel a b hab =>
        rcases edgeRel_snoc.mp hab with hab | hab
        · rw [hroot', hroot', (ih a b).mpr (EqvGen.rel _ _ hab)]
        · simp only [Prod.mk.injEq] at hab
          obtain ⟨rfl, rfl⟩ := hab
          rw [hroot', hroot']
          rcases hwl with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> split_ifs <;> simp_all
      | refl a => rfl
      | symm a b _ ihab => exact ihab.symm
      | trans a b c _ _ ih1 ih2 => exact ih1.trans ih2

/-! ## An executable instance -/

/-- `merge` on the representative function with the winner chosen by `choose`
(`true`: the root of `e.1` wins). `choose` may depend on anything in the state,
as union by rank does. -/
def mergeBy (choose : (ℕ → ℕ) → ℕ × ℕ → Bool) (root : ℕ → ℕ) (e : ℕ × ℕ) : ℕ → ℕ :=
  if choose root e then
    fun i => if root i = root e.2 then root e.1 else root i
  else
    fun i => if root i = root e.1 then root e.2 else root i

/-- Merge all edges in order. -/
def unionAll (choose : (ℕ → ℕ) → ℕ × ℕ → Bool) (es : List (ℕ × ℕ)) : ℕ → ℕ :=
  es.foldl (mergeBy choose) id

theorem mergeStep_mergeBy (choose : (ℕ → ℕ) → ℕ × ℕ → Bool) (root : ℕ → ℕ) (e : ℕ × ℕ) :
    MergeStep root e (mergeBy choose root e) := by
  unfold mergeBy
  split_ifs
  · exact ⟨_, _, Or.inl ⟨rfl, rfl⟩, fun _ => rfl⟩
  · exact ⟨_, _, Or.inr ⟨rfl, rfl⟩, fun _ => rfl⟩

theorem reaches_unionAll (choose : (ℕ → ℕ) → ℕ × ℕ → Bool) (es : List (ℕ × ℕ)) :
    Reaches es (unionAll choose es) := by
  induction es using List.reverseRecOn with
  | nil => exact Reaches.nil
  | append_singleton es e ih =>
    unfold unionAll at ih ⊢
    rw [List.foldl_append, List.foldl_cons, List.foldl_nil]
    exact Reaches.snoc ih (mergeStep_mergeBy _ _ _)

/-! ## Independence of order, orientation and multiplicity -/

/-- Two edge lists with the same edges up to orientation (multiplicity and order
free) have the same equivalence closure. -/
theorem eqvGen_edgeRel_iff {es₁ es₂ : List (ℕ × ℕ)}
    (h₁₂ : ∀ e ∈ es₁, e ∈ es₂ ∨ e.swap ∈ es₂) (h₂₁ : ∀ e ∈ es₂, e ∈ es₁ ∨ e.swap ∈ es₁)
    (a b : ℕ) : EqvGen (EdgeRel es₁) a b ↔ EqvGen (EdgeRel es₂) a b := by
  have sub : ∀ {s t : List (ℕ × ℕ)}, (∀ e ∈ s, e ∈ t ∨ e.swap ∈ t) →
      ∀ a b, EqvGen (EdgeRel s) a b → EqvGen (EdgeRel t) a b := by
    intro s t hst a b hab
    refine eqvGen_le_of_le (fun x y hxy => ?_) hab
    rcases hst (x, y) hxy with h | h
    · exact EqvGen.rel _ _ h
    · exact EqvGen.symm _ _ (EqvGen.rel _ _ h)
  exact ⟨sub h₁₂ a b, sub h₂₁ a b⟩

/-- **Partition independence.** Any two merge runs over edge lists with the same
edges up to orientation, in any order, with any multiplicity and any winner
choices, end with representative functions describing the same partition. -/
theorem reaches_same_partition {es₁ es₂ : List (ℕ × ℕ)} {r₁ r₂ : ℕ → ℕ}
    (h₁ : Reaches es₁ r₁) (h₂ : Reaches es₂ r₂)
    (h₁₂ : ∀ e ∈ es₁, e ∈ es₂ ∨ e.swap ∈ es₂) (h₂₁ : ∀ e ∈ es₂, e ∈ es₁ ∨ e.swap ∈ es₁)
    (i j : ℕ) : r₁ i = r₁ j ↔ r₂ i = r₂ j := by
  rw [reaches_iff h₁, reaches_iff h₂, eqvGen_edgeRel_iff h₁₂ h₂₁]

end ZpocketProofs
