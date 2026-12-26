import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Data.Finset.Card
import Mathlib.Tactic

/-!
# Mathematical Invariants of `SASRank` (`zpocket sasrank`)

Formalizes and proves the core mathematical guarantees of `zpocket sasrank`
(`src/sasrank/surface.zig`, `src/sasrank/features.zig`, `src/sasrank/gbdt.zig`,
`src/sasrank/cluster.zig`):

1. **Flat-Array GBDT Bounded Traversal Determinism & Range Bounds**
   (`evalTree_ge_min`, `evalTree_le_max`, `evalFlat_reaches_leaf`,
   `evalFlat_mem_range`, `evalEnsemble_ge_min`, `evalEnsemble_le_max`):
   Both inductive decision trees and preorder-indexed flat-array trees
   (mirroring `gbdt.Tree` where `left_child[i] > i` and `right_child[i] > i`
   for internal children) terminate deterministically within `n_internal` steps,
   always land on a valid leaf, and satisfy `min_leaf ≤ evalTree ≤ max_leaf`.

2. **Logistic Sigmoid `(0, 1)` Bounds & Strict Monotonicity**
   (`logisticSigmoid_pos`, `logisticSigmoid_lt_one`, `logisticSigmoid_zero`,
   `logisticSigmoid_strictMono`, `logisticSigmoid_mono`):
   The GBDT ensemble probability `σ(z) = (1 + exp(-z))⁻¹` lies strictly in
   `(0, 1)`, equals `1/2` at `z = 0`, and is strictly increasing in margin `z`.

3. **P2Rank Cluster Score Non-Negativity & Strict Monotonicity**
   (`clusterScore_nonneg`, `clusterScore_empty`, `clusterScore_mono_subset`,
   `clusterScore_insert_gt`, `clusterScore_le_card`):
   The squared-probability cluster score `S(C) = ∑_{i ∈ C} p_i²` is non-negative,
   vanishes on the empty cluster, is monotone under cluster extension, increases
   strictly whenever a positive-probability SAS point is added, and is bounded
   above by `|C|` when `p_i ∈ [0, 1]`.

4. **Linear-Decay Distance Weight Bounds & Antitonicity**
   (`linearDecayWeight_nonneg`, `linearDecayWeight_le_one`,
   `linearDecayWeight_one_of_nonpos`, `linearDecayWeight_zero_of_ge`,
   `linearDecayWeight_antitone`):
   The local chemistry kernel `w(d, R) = 1 - d / R` clamped to `[0, 1]`
   (matching `features.linearDecayWeight`) lies in `[0, 1]`, equals `1` for
   `d ≤ 0`, vanishes for `d ≥ R`, and is monotonically non-increasing in `d`.
-/

namespace ZpocketProofs.SasRank

section GbdtTraversal

/-- Inductive decision tree over real-valued feature vectors `x : ℕ → ℝ`. -/
inductive DecisionTree where
  | leaf (val : ℝ)
  | split (feat : ℕ) (thresh : ℝ) (left right : DecisionTree)

/-- Exact deterministic evaluation of a `DecisionTree` (`≤` branches left, matching LightGBM). -/
noncomputable def evalTree : DecisionTree → (ℕ → ℝ) → ℝ
  | .leaf v, _ => v
  | .split f th l r, x => if x f ≤ th then evalTree l x else evalTree r x

/-- Minimum leaf value across a `DecisionTree`. -/
noncomputable def treeMin : DecisionTree → ℝ
  | .leaf v => v
  | .split _ _ l r => min (treeMin l) (treeMin r)

/-- Maximum leaf value across a `DecisionTree`. -/
noncomputable def treeMax : DecisionTree → ℝ
  | .leaf v => v
  | .split _ _ l r => max (treeMax l) (treeMax r)

theorem evalTree_ge_min (t : DecisionTree) (x : ℕ → ℝ) : treeMin t ≤ evalTree t x := by
  induction t with
  | leaf v => simp [treeMin, evalTree]
  | split f th l r ihl ihr =>
    simp only [treeMin, evalTree]
    split_ifs
    · exact le_trans (min_le_left _ _) ihl
    · exact le_trans (min_le_right _ _) ihr

theorem evalTree_le_max (t : DecisionTree) (x : ℕ → ℝ) : evalTree t x ≤ treeMax t := by
  induction t with
  | leaf v => simp [treeMax, evalTree]
  | split f th l r ihl ihr =>
    simp only [treeMax, evalTree]
    split_ifs
    · exact le_trans ihl (le_max_left _ _)
    · exact le_trans ihr (le_max_right _ _)

/-- Child reference in a flat-array GBDT tree (`>= 0` internal node vs `< 0` leaf offset). -/
inductive FlatChild (N L : ℕ) where
  | node (i : Fin N)
  | leaf (j : Fin L)

/-- Flat-array GBDT tree mirroring `src/sasrank/gbdt.zig::Tree`. -/
structure FlatTree (N L : ℕ) where
  featureIdx : Fin N → ℕ
  threshold : Fin N → ℝ
  leftChild : Fin N → FlatChild N L
  rightChild : Fin N → FlatChild N L
  leafValues : Fin L → ℝ

/-- Bounded fuel-based traversal of a flat-array GBDT tree (exact model of `gbdt.evalTree`). -/
noncomputable def evalFlatStep {N L : ℕ} (t : FlatTree N L) (x : ℕ → ℝ) :
    ℕ → FlatChild N L → Option (Fin L)
  | _, .leaf j => some j
  | 0, .node _ => none
  | fuel + 1, .node i =>
    let next := if x (t.featureIdx i) ≤ t.threshold i then t.leftChild i else t.rightChild i
    evalFlatStep t x fuel next

/-- Topological ordering invariant: every internal child index strictly exceeds its parent index
(satisfied by preorder flattening in `gbdt.FlatBuilder`). -/
def IsTopologicallyOrdered {N L : ℕ} (t : FlatTree N L) : Prop :=
  (∀ i : Fin N, ∀ c : Fin N, t.leftChild i = .node c → i.val < c.val) ∧
  (∀ i : Fin N, ∀ c : Fin N, t.rightChild i = .node c → i.val < c.val)

theorem evalFlatStep_reaches_leaf {N L : ℕ} (t : FlatTree N L)
    (hord : IsTopologicallyOrdered t) (x : ℕ → ℝ) :
    ∀ (fuel : ℕ) (cur : FlatChild N L),
      (∀ i : Fin N, cur = .node i → N - i.val ≤ fuel) →
      ∃ j : Fin L, evalFlatStep t x fuel cur = some j := by
  intro fuel
  induction fuel with
  | zero =>
    intro cur hbound
    cases cur with
    | leaf j => exact ⟨j, rfl⟩
    | node i =>
      have hle := hbound i rfl
      omega
  | succ k ih =>
    intro cur hbound
    cases cur with
    | leaf j => exact ⟨j, rfl⟩
    | node i =>
      have hi : N - i.val ≤ k + 1 := hbound i rfl
      simp only [evalFlatStep]
      split_ifs with hcmp
      · apply ih (t.leftChild i)
        intro c hc
        have hlt := hord.1 i c hc
        omega
      · apply ih (t.rightChild i)
        intro c hc
        have hlt := hord.2 i c hc
        omega

/-- Bounded flat-array traversal from root node `0` with `N` steps always reaches a valid leaf. -/
theorem evalFlat_reaches_leaf {N L : ℕ} (hN : 0 < N) (t : FlatTree N L)
    (hord : IsTopologicallyOrdered t) (x : ℕ → ℝ) :
    ∃ j : Fin L, evalFlatStep t x N (.node ⟨0, hN⟩) = some j := by
  apply evalFlatStep_reaches_leaf t hord x N (.node ⟨0, hN⟩)
  intro i hi
  cases hi
  omega

/-- Evaluated real value of a flat-array GBDT tree from root node `0` with `N` steps. -/
noncomputable def evalFlat {N L : ℕ} (hN : 0 < N) (t : FlatTree N L) (x : ℕ → ℝ) : ℝ :=
  match evalFlatStep t x N (.node ⟨0, hN⟩) with
  | some j => t.leafValues j
  | none => 0

/-- **Flat-Array GBDT Range Bounds**: For any topologically ordered flat-array tree whose
leaves lie in `[lo, hi]`, `evalFlat` deterministically returns a value in `[lo, hi]`. -/
theorem evalFlat_mem_range {N L : ℕ} (hN : 0 < N) (t : FlatTree N L)
    (hord : IsTopologicallyOrdered t) (x : ℕ → ℝ) {lo hi : ℝ}
    (hlo : ∀ j : Fin L, lo ≤ t.leafValues j)
    (hhi : ∀ j : Fin L, t.leafValues j ≤ hi) :
    lo ≤ evalFlat hN t x ∧ evalFlat hN t x ≤ hi := by
  rcases evalFlat_reaches_leaf hN t hord x with ⟨j, hj⟩
  unfold evalFlat
  rw [hj]
  exact ⟨hlo j, hhi j⟩

/-- Ensemble margin `base_score + ∑_k evalTree(t_k, x)` over `M` trees. -/
noncomputable def evalEnsemble {M : ℕ} (base : ℝ) (trees : Fin M → DecisionTree) (x : ℕ → ℝ) : ℝ :=
  base + ∑ k : Fin M, evalTree (trees k) x

theorem evalEnsemble_ge_min {M : ℕ} (base : ℝ) (trees : Fin M → DecisionTree) (x : ℕ → ℝ) :
    base + ∑ k : Fin M, treeMin (trees k) ≤ evalEnsemble base trees x := by
  unfold evalEnsemble
  gcongr with k _
  exact evalTree_ge_min (trees k) x

theorem evalEnsemble_le_max {M : ℕ} (base : ℝ) (trees : Fin M → DecisionTree) (x : ℕ → ℝ) :
    evalEnsemble base trees x ≤ base + ∑ k : Fin M, treeMax (trees k) := by
  unfold evalEnsemble
  gcongr with k _
  exact evalTree_le_max (trees k) x

end GbdtTraversal

section LogisticSigmoid

/-- Logistic sigmoid `σ(z) = 1 / (1 + exp(-z))`. -/
noncomputable def logisticSigmoid (z : ℝ) : ℝ :=
  1 / (1 + Real.exp (-z))

theorem logisticSigmoid_pos (z : ℝ) : 0 < logisticSigmoid z := by
  unfold logisticSigmoid
  have h : 0 < 1 + Real.exp (-z) := by linarith [Real.exp_pos (-z)]
  exact div_pos one_pos h

theorem logisticSigmoid_lt_one (z : ℝ) : logisticSigmoid z < 1 := by
  unfold logisticSigmoid
  have h1 : 0 < 1 + Real.exp (-z) := by linarith [Real.exp_pos (-z)]
  rw [div_lt_one h1]
  linarith [Real.exp_pos (-z)]

theorem logisticSigmoid_zero : logisticSigmoid 0 = 1 / 2 := by
  unfold logisticSigmoid
  norm_num

theorem logisticSigmoid_strictMono {x y : ℝ} (hxy : x < y) :
    logisticSigmoid x < logisticSigmoid y := by
  unfold logisticSigmoid
  have h1 : 0 < 1 + Real.exp (-y) := by linarith [Real.exp_pos (-y)]
  have h2 : 1 + Real.exp (-y) < 1 + Real.exp (-x) := by
    have hexp : Real.exp (-y) < Real.exp (-x) := Real.exp_lt_exp.mpr (by linarith)
    linarith
  exact one_div_lt_one_div_of_lt h1 h2

theorem logisticSigmoid_mono {x y : ℝ} (hxy : x ≤ y) :
    logisticSigmoid x ≤ logisticSigmoid y := by
  rcases eq_or_lt_of_le hxy with rfl | hlt
  · exact le_rfl
  · exact le_of_lt (logisticSigmoid_strictMono hlt)

end LogisticSigmoid

section ClusterScore

/-- P2Rank squared-probability cluster score `S(C) = ∑_{i ∈ C} p_i²`. -/
def clusterScore {α : Type*} (C : Finset α) (p : α → ℝ) : ℝ :=
  ∑ i ∈ C, (p i) ^ 2

theorem clusterScore_nonneg {α : Type*} (C : Finset α) (p : α → ℝ) :
    0 ≤ clusterScore C p := by
  unfold clusterScore
  exact Finset.sum_nonneg fun i _ => sq_nonneg (p i)

theorem clusterScore_empty {α : Type*} (p : α → ℝ) :
    clusterScore (∅ : Finset α) p = 0 := by
  simp [clusterScore]

theorem clusterScore_mono_subset {α : Type*} [DecidableEq α] {C₁ C₂ : Finset α}
    (hsub : C₁ ⊆ C₂) (p : α → ℝ) :
    clusterScore C₁ p ≤ clusterScore C₂ p := by
  unfold clusterScore
  exact Finset.sum_le_sum_of_subset_of_nonneg hsub fun i _ _ => sq_nonneg (p i)

/-- Adding any new point with strictly positive probability strictly increases the cluster score. -/
theorem clusterScore_insert_gt {α : Type*} [DecidableEq α] {C : Finset α} {x : α}
    {p : α → ℝ} (hx : x ∉ C) (hp : 0 < p x) :
    clusterScore C p < clusterScore (insert x C) p := by
  unfold clusterScore
  rw [Finset.sum_insert hx]
  have hsq : 0 < (p x) ^ 2 := sq_pos_of_pos hp
  linarith

/-- For probabilities in `[0, 1]`, the cluster score never exceeds the cluster cardinality. -/
theorem clusterScore_le_card {α : Type*} (C : Finset α) {p : α → ℝ}
    (hp : ∀ i ∈ C, 0 ≤ p i ∧ p i ≤ 1) :
    clusterScore C p ≤ (C.card : ℝ) := by
  unfold clusterScore
  calc
    ∑ i ∈ C, (p i) ^ 2 ≤ ∑ _i ∈ C, (1 : ℝ) := by
      apply Finset.sum_le_sum
      intro i hi
      rcases hp i hi with ⟨h0, h1⟩
      nlinarith
    _ = (C.card : ℝ) := by simp

end ClusterScore

section LinearDecayWeight

/-- Linear distance-decay weight matching `src/sasrank/features.zig::linearDecayWeight`. -/
noncomputable def linearDecayWeight (d cutoff : ℝ) : ℝ :=
  if d ≤ 0 then 1 else if cutoff ≤ d then 0 else 1 - d / cutoff

theorem linearDecayWeight_nonneg {d cutoff : ℝ} (hc : 0 < cutoff) :
    0 ≤ linearDecayWeight d cutoff := by
  unfold linearDecayWeight
  split_ifs with h1 h2
  · norm_num
  · exact le_rfl
  · have hlt : d < cutoff := not_le.mp h2
    have hle : d / cutoff ≤ 1 := (div_le_one hc).mpr (le_of_lt hlt)
    linarith

theorem linearDecayWeight_le_one {d cutoff : ℝ} (hc : 0 < cutoff) :
    linearDecayWeight d cutoff ≤ 1 := by
  unfold linearDecayWeight
  split_ifs with h1 h2
  · exact le_rfl
  · norm_num
  · have hgt : 0 < d := not_le.mp h1
    have hpos : 0 ≤ d / cutoff := div_nonneg (le_of_lt hgt) (le_of_lt hc)
    linarith

theorem linearDecayWeight_one_of_nonpos {d cutoff : ℝ} (hd : d ≤ 0) :
    linearDecayWeight d cutoff = 1 := by
  simp [linearDecayWeight, hd]

theorem linearDecayWeight_zero_of_ge {d cutoff : ℝ} (hc : 0 < cutoff) (hd : cutoff ≤ d) :
    linearDecayWeight d cutoff = 0 := by
  unfold linearDecayWeight
  have hnot : ¬(d ≤ 0) := by linarith
  simp [hnot, hd]

theorem linearDecayWeight_antitone {d₁ d₂ cutoff : ℝ} (hc : 0 < cutoff) (hle : d₁ ≤ d₂) :
    linearDecayWeight d₂ cutoff ≤ linearDecayWeight d₁ cutoff := by
  by_cases h2le0 : d₂ ≤ 0
  · have h1le0 : d₁ ≤ 0 := le_trans hle h2le0
    rw [linearDecayWeight_one_of_nonpos h2le0, linearDecayWeight_one_of_nonpos h1le0]
  · by_cases h2ge : cutoff ≤ d₂
    · rw [linearDecayWeight_zero_of_ge hc h2ge]
      exact linearDecayWeight_nonneg hc
    · have h2gt0 : 0 < d₂ := not_le.mp h2le0
      have h2ltc : d₂ < cutoff := not_le.mp h2ge
      have hw2 : linearDecayWeight d₂ cutoff = 1 - d₂ / cutoff := by
        unfold linearDecayWeight
        simp [h2le0, h2ge]
      rw [hw2]
      by_cases h1le0 : d₁ ≤ 0
      · rw [linearDecayWeight_one_of_nonpos h1le0]
        have hpos : 0 ≤ d₂ / cutoff := div_nonneg (le_of_lt h2gt0) (le_of_lt hc)
        linarith
      · have h1ltc : d₁ < cutoff := lt_of_le_of_lt hle h2ltc
        have h1notge : ¬(cutoff ≤ d₁) := not_le.mpr h1ltc
        have hw1 : linearDecayWeight d₁ cutoff = 1 - d₁ / cutoff := by
          unfold linearDecayWeight
          simp [h1le0, h1notge]
        rw [hw1]
        have hdiv : d₁ / cutoff ≤ d₂ / cutoff := div_le_div_of_nonneg_right hle (le_of_lt hc)
        linarith

end LinearDecayWeight

end ZpocketProofs.SasRank
