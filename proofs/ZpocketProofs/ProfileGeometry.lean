import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
import Mathlib.Data.Finset.Card
import Mathlib.Tactic

/-!
# Mathematical Invariants of Multi-Physics Pocket Profiling Geometry

Formalizes and proves the core mathematical invariants of `src/geom/shape_curvature.zig`
and `src/describe/region.zig`:

1. **Koenderink Shape Index** `S(k₁, k₂) ∈ [-1, 1]`:
   - Range bounds (`shapeIndex_ge_neg_one`, `shapeIndex_le_one`)
   - Exact positive scale invariance `S(c k₁, c k₂) = S(k₁, k₂)` for `c > 0`
   - Concavity sign `k₁, k₂ < 0 → S(k₁, k₂) < 0` and convexity sign `k₁, k₂ > 0 → 0 < S(k₁, k₂)`
   - Canonical landmarks: spherical cup `S(k, k) = -1` (`k < 0`), spherical cap `S(k, k) = 1`
     (`k > 0`), and minimal saddle `k₁ + k₂ = 0 → S(k₁, k₂) = 0`.

2. **Koenderink Curvedness** `C(k₁, k₂) = √((k₁² + k₂²) / 2)`:
   - Non-negativity (`curvedness_nonneg`)
   - Zero characterization (`curvedness_zero_iff`)
   - Positive 1-homogeneity `C(c k₁, c k₂) = c · C(k₁, k₂)` for `c ≥ 0`
   - Symmetry (`curvedness_symm`).

3. **Principal-Axes Shape-Tensor Ratios** (`elongation`, `flatness`, `anisotropy`):
   - All three lie in `[0, 1]` for ordered covariance eigenvalues `λ₁ ≥ λ₂ ≥ λ₃ ≥ 0`
   - Exact scale invariance under positive uniform scaling `λᵢ ↦ c · λᵢ` (`c > 0`)
   - Vanishing anisotropy for isotropic shapes (`λ₁ = λ₂ = λ₃ → anisotropy = 0`).

4. **Within-Protein Z-Score Shift & Scale Invariance**:
   - Exact affine invariance `Z(a · x + b) = Z(x)` for any `a > 0` and `b ∈ ℝ`
     (`zScore_shift_invariant`, `zScore_scale_invariant`, `zScore_affine_invariant`)
   - Zero sum over the protein (`zScore_sum_zero`).
-/

namespace ZpocketProofs.ProfileGeometry

section KoenderinkShapeIndex

/-- Koenderink & van Doorn (1992) Shape Index for principal curvatures `k₁ ≥ k₂`. -/
noncomputable def shapeIndex (k1 k2 : ℝ) : ℝ :=
  if k1 = k2 then
    if 0 < k1 then 1 else if k1 < 0 then -1 else 0
  else
    (2 / Real.pi) * Real.arctan ((k1 + k2) / (k1 - k2))

theorem shapeIndex_ge_neg_one (k1 k2 : ℝ) : -1 ≤ shapeIndex k1 k2 := by
  unfold shapeIndex
  split_ifs
  · norm_num
  · norm_num
  · norm_num
  · have hpi : 0 < Real.pi := Real.pi_pos
    have hatan : -(Real.pi / 2) < Real.arctan ((k1 + k2) / (k1 - k2)) :=
      Real.neg_pi_div_two_lt_arctan _
    have hmul : (2 / Real.pi) * -(Real.pi / 2) ≤ (2 / Real.pi) * Real.arctan ((k1 + k2) / (k1 - k2)) := by
      have hpos : 0 < 2 / Real.pi := div_pos (by norm_num) hpi
      exact le_of_lt (mul_lt_mul_of_pos_left hatan hpos)
    have hsimp : (2 / Real.pi) * -(Real.pi / 2) = -1 := by
      field_simp [ne_of_gt hpi]
    linarith

theorem shapeIndex_le_one (k1 k2 : ℝ) : shapeIndex k1 k2 ≤ 1 := by
  unfold shapeIndex
  split_ifs
  · norm_num
  · norm_num
  · norm_num
  · have hpi : 0 < Real.pi := Real.pi_pos
    have hatan : Real.arctan ((k1 + k2) / (k1 - k2)) < Real.pi / 2 :=
      Real.arctan_lt_pi_div_two _
    have hmul : (2 / Real.pi) * Real.arctan ((k1 + k2) / (k1 - k2)) ≤ (2 / Real.pi) * (Real.pi / 2) := by
      have hpos : 0 < 2 / Real.pi := div_pos (by norm_num) hpi
      exact le_of_lt (mul_lt_mul_of_pos_left hatan hpos)
    have hsimp : (2 / Real.pi) * (Real.pi / 2) = 1 := by
      field_simp [ne_of_gt hpi]
    linarith

theorem shapeIndex_scale_invariant {c : ℝ} (hc : 0 < c) (k1 k2 : ℝ) :
    shapeIndex (c * k1) (c * k2) = shapeIndex k1 k2 := by
  unfold shapeIndex
  have hcne : c ≠ 0 := ne_of_gt hc
  by_cases heq : k1 = k2
  · subst heq
    simp only [↓reduceIte]
    by_cases hpos : 0 < k1
    · have hcp : 0 < c * k1 := mul_pos hc hpos
      simp [hpos, hcp]
    · by_cases hneg : k1 < 0
      · have hcn : c * k1 < 0 := mul_neg_of_pos_of_neg hc hneg
        have hcnp : ¬(0 < c * k1) := by linarith
        simp [hpos, hneg, hcnp, hcn]
      · have hk0 : k1 = 0 := by linarith
        subst hk0
        simp
  · have hmul_ne : c * k1 ≠ c * k2 := fun h => heq (mul_left_cancel₀ hcne h)
    simp only [heq, hmul_ne, ↓reduceIte]
    have hratio : (c * k1 + c * k2) / (c * k1 - c * k2) = (k1 + k2) / (k1 - k2) := by
      have hsub : k1 - k2 ≠ 0 := sub_ne_zero.mpr heq
      field_simp [hcne, hsub]
    rw [hratio]

theorem shapeIndex_neg_of_concave {k1 k2 : ℝ} (hord : k2 ≤ k1) (hk1 : k1 < 0) (hk2 : k2 < 0) :
    shapeIndex k1 k2 < 0 := by
  unfold shapeIndex
  by_cases heq : k1 = k2
  · subst heq
    have hnotpos : ¬(0 < k1) := by linarith
    simp [hnotpos, hk1]
  · simp only [heq, ↓reduceIte]
    have hdiff : 0 < k1 - k2 := by
      have hlt : k2 < k1 := lt_of_le_of_ne hord (Ne.symm heq)
      linarith
    have hsum : k1 + k2 < 0 := by linarith
    have hdiv : (k1 + k2) / (k1 - k2) < 0 := div_neg_of_neg_of_pos hsum hdiff
    have hatan : Real.arctan ((k1 + k2) / (k1 - k2)) < 0 := by
      rw [← Real.arctan_zero]
      exact Real.arctan_strictMono hdiv
    have hpos : 0 < 2 / Real.pi := div_pos (by norm_num) Real.pi_pos
    exact mul_neg_of_pos_of_neg hpos hatan

theorem shapeIndex_pos_of_convex {k1 k2 : ℝ} (hord : k2 ≤ k1) (hk1 : 0 < k1) (hk2 : 0 < k2) :
    0 < shapeIndex k1 k2 := by
  unfold shapeIndex
  by_cases heq : k1 = k2
  · subst heq
    simp [hk1]
  · simp only [heq, ↓reduceIte]
    have hdiff : 0 < k1 - k2 := by
      have hlt : k2 < k1 := lt_of_le_of_ne hord (Ne.symm heq)
      linarith
    have hsum : 0 < k1 + k2 := by linarith
    have hdiv : 0 < (k1 + k2) / (k1 - k2) := div_pos hsum hdiff
    have hatan : 0 < Real.arctan ((k1 + k2) / (k1 - k2)) := by
      rw [← Real.arctan_zero]
      exact Real.arctan_strictMono hdiv
    have hpos : 0 < 2 / Real.pi := div_pos (by norm_num) Real.pi_pos
    exact mul_pos hpos hatan

theorem shapeIndex_zero_of_saddle {k1 k2 : ℝ} (hsum : k1 + k2 = 0) :
    shapeIndex k1 k2 = 0 := by
  unfold shapeIndex
  by_cases heq : k1 = k2
  · subst heq
    have hk0 : k1 = 0 := by linarith
    subst hk0
    simp
  · simp [heq, hsum]

theorem shapeIndex_cup {k : ℝ} (hk : k < 0) : shapeIndex k k = -1 := by
  unfold shapeIndex
  have hnotpos : ¬(0 < k) := by linarith
  simp [hnotpos, hk]

theorem shapeIndex_cap {k : ℝ} (hk : 0 < k) : shapeIndex k k = 1 := by
  unfold shapeIndex
  simp [hk]

end KoenderinkShapeIndex

section KoenderinkCurvedness

/-- Koenderink Curvedness `C(k₁, k₂) = √((k₁² + k₂²) / 2)`. -/
noncomputable def curvedness (k1 k2 : ℝ) : ℝ :=
  Real.sqrt ((k1 ^ 2 + k2 ^ 2) / 2)

theorem curvedness_nonneg (k1 k2 : ℝ) : 0 ≤ curvedness k1 k2 :=
  Real.sqrt_nonneg _

theorem curvedness_zero_iff (k1 k2 : ℝ) : curvedness k1 k2 = 0 ↔ k1 = 0 ∧ k2 = 0 := by
  unfold curvedness
  have hnn : 0 ≤ (k1 ^ 2 + k2 ^ 2) / 2 := by positivity
  rw [Real.sqrt_eq_zero hnn]
  constructor
  · intro h
    have hsum : k1 ^ 2 + k2 ^ 2 = 0 := by linarith
    have hk1 : k1 ^ 2 = 0 := by nlinarith [sq_nonneg k1, sq_nonneg k2]
    have hk2 : k2 ^ 2 = 0 := by nlinarith [sq_nonneg k1, sq_nonneg k2]
    exact ⟨sq_eq_zero_iff.mp hk1, sq_eq_zero_iff.mp hk2⟩
  · rintro ⟨rfl, rfl⟩
    norm_num

theorem curvedness_homog {c : ℝ} (hc : 0 ≤ c) (k1 k2 : ℝ) :
    curvedness (c * k1) (c * k2) = c * curvedness k1 k2 := by
  unfold curvedness
  have hrew : ((c * k1) ^ 2 + (c * k2) ^ 2) / 2 = c ^ 2 * ((k1 ^ 2 + k2 ^ 2) / 2) := by ring
  rw [hrew, Real.sqrt_mul (sq_nonneg c), Real.sqrt_sq hc]

theorem curvedness_symm (k1 k2 : ℝ) : curvedness k1 k2 = curvedness k2 k1 := by
  unfold curvedness
  ring_nf

end KoenderinkCurvedness

section ShapeTensorRatios

/-- Principal-axes elongation `1 - √(λ₂ / λ₁)`. -/
noncomputable def elongation (l1 l2 : ℝ) : ℝ :=
  if 0 < l1 then 1 - Real.sqrt (l2 / l1) else 0

/-- Principal-axes flatness `1 - √(λ₃ / λ₂)`. -/
noncomputable def flatness (l2 l3 : ℝ) : ℝ :=
  if 0 < l2 then 1 - Real.sqrt (l3 / l2) else 0

/-- Principal-axes fractional anisotropy `(λ₁ - λ₃) / (λ₁ + λ₂ + λ₃)`. -/
noncomputable def anisotropy (l1 l2 l3 : ℝ) : ℝ :=
  if 0 < l1 + l2 + l3 then (l1 - l3) / (l1 + l2 + l3) else 0

theorem elongation_nonneg {l1 l2 : ℝ} (hl1 : 0 < l1) (hle : l2 ≤ l1) :
    0 ≤ elongation l1 l2 := by
  unfold elongation
  simp only [hl1, ↓reduceIte]
  have hdiv : l2 / l1 ≤ 1 := (div_le_one hl1).mpr hle
  have hsq : Real.sqrt (l2 / l1) ≤ 1 := by
    calc Real.sqrt (l2 / l1) ≤ Real.sqrt 1 := Real.sqrt_le_sqrt hdiv
    _ = 1 := Real.sqrt_one
  linarith

theorem elongation_le_one (l1 l2 : ℝ) : elongation l1 l2 ≤ 1 := by
  unfold elongation
  split_ifs
  · linarith [Real.sqrt_nonneg (l2 / l1)]
  · norm_num

theorem elongation_scale_invariant {c l1 l2 : ℝ} (hc : 0 < c) :
    elongation (c * l1) (c * l2) = elongation l1 l2 := by
  unfold elongation
  have hiff : 0 < c * l1 ↔ 0 < l1 := mul_pos_iff_of_pos_left hc
  by_cases h1 : 0 < l1
  · have hc1 : 0 < c * l1 := hiff.mpr h1
    simp only [h1, hc1, ↓reduceIte]
    rw [mul_div_mul_left l2 l1 (ne_of_gt hc)]
  · have hnc1 : ¬(0 < c * l1) := fun h => h1 (hiff.mp h)
    simp [h1, hnc1]

theorem flatness_nonneg {l2 l3 : ℝ} (hle : l3 ≤ l2) :
    0 ≤ flatness l2 l3 := by
  unfold flatness
  by_cases hpos : 0 < l2
  · simp only [hpos, ↓reduceIte]
    have hdiv : l3 / l2 ≤ 1 := (div_le_one hpos).mpr hle
    have hsq : Real.sqrt (l3 / l2) ≤ 1 := by
      calc Real.sqrt (l3 / l2) ≤ Real.sqrt 1 := Real.sqrt_le_sqrt hdiv
      _ = 1 := Real.sqrt_one
    linarith
  · simp [hpos]

theorem flatness_le_one (l2 l3 : ℝ) : flatness l2 l3 ≤ 1 := by
  unfold flatness
  split_ifs
  · linarith [Real.sqrt_nonneg (l3 / l2)]
  · norm_num

theorem flatness_scale_invariant {c l2 l3 : ℝ} (hc : 0 < c) :
    flatness (c * l2) (c * l3) = flatness l2 l3 := by
  unfold flatness
  have hiff : 0 < c * l2 ↔ 0 < l2 := mul_pos_iff_of_pos_left hc
  by_cases h2 : 0 < l2
  · have hc2 : 0 < c * l2 := hiff.mpr h2
    simp only [h2, hc2, ↓reduceIte]
    rw [mul_div_mul_left l3 l2 (ne_of_gt hc)]
  · have hnc2 : ¬(0 < c * l2) := fun h => h2 (hiff.mp h)
    simp [h2, hnc2]

theorem anisotropy_nonneg {l1 l2 l3 : ℝ} (h13 : l3 ≤ l1) :
    0 ≤ anisotropy l1 l2 l3 := by
  unfold anisotropy
  split_ifs with hpos
  · exact div_nonneg (by linarith) (le_of_lt hpos)
  · exact le_rfl

theorem anisotropy_le_one {l1 l2 l3 : ℝ} (hl2 : 0 ≤ l2) (hl3 : 0 ≤ l3) :
    anisotropy l1 l2 l3 ≤ 1 := by
  unfold anisotropy
  split_ifs with hpos
  · exact (div_le_one hpos).mpr (by linarith)
  · norm_num

theorem anisotropy_zero_of_isotropic (l : ℝ) : anisotropy l l l = 0 := by
  unfold anisotropy
  simp

theorem anisotropy_scale_invariant {c l1 l2 l3 : ℝ} (hc : 0 < c) :
    anisotropy (c * l1) (c * l2) (c * l3) = anisotropy l1 l2 l3 := by
  unfold anisotropy
  have hsum : c * l1 + c * l2 + c * l3 = c * (l1 + l2 + l3) := by ring
  rw [hsum]
  have hiff : 0 < c * (l1 + l2 + l3) ↔ 0 < l1 + l2 + l3 := mul_pos_iff_of_pos_left hc
  by_cases hp : 0 < l1 + l2 + l3
  · have hcp : 0 < c * (l1 + l2 + l3) := hiff.mpr hp
    simp only [hp, hcp, ↓reduceIte]
    have hnum : c * l1 - c * l3 = c * (l1 - l3) := by ring
    rw [hnum, mul_div_mul_left (l1 - l3) (l1 + l2 + l3) (ne_of_gt hc)]
  · have hncp : ¬(0 < c * (l1 + l2 + l3)) := fun h => hp (hiff.mp h)
    simp [hp, hncp]

end ShapeTensorRatios

section WithinProteinZScore

/-- Population mean of `f` over a finite set `s`. -/
noncomputable def finMean {α : Type*} (s : Finset α) (f : α → ℝ) : ℝ :=
  (∑ i ∈ s, f i) / (s.card : ℝ)

/-- Population variance of `f` over a finite set `s`. -/
noncomputable def finVar {α : Type*} (s : Finset α) (f : α → ℝ) : ℝ :=
  (∑ i ∈ s, (f i - finMean s f) ^ 2) / (s.card : ℝ)

/-- Population standard deviation of `f` over a finite set `s`. -/
noncomputable def finStd {α : Type*} (s : Finset α) (f : α → ℝ) : ℝ :=
  Real.sqrt (finVar s f)

/-- Within-protein Z-score of `f x` relative to population `s` (`0` when `finStd = 0`). -/
noncomputable def zScore {α : Type*} (s : Finset α) (f : α → ℝ) (x : α) : ℝ :=
  if finStd s f = 0 then 0 else (f x - finMean s f) / finStd s f

theorem finMean_affine {α : Type*} {s : Finset α} (hs : s.Nonempty) (f : α → ℝ) (a b : ℝ) :
    finMean s (fun i => a * f i + b) = a * finMean s f + b := by
  unfold finMean
  have hcard : (s.card : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Finset.card_ne_zero.mpr hs)
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const, nsmul_eq_mul]
  field_simp [hcard]

theorem finVar_nonneg {α : Type*} (s : Finset α) (f : α → ℝ) :
    0 ≤ finVar s f := by
  unfold finVar
  exact div_nonneg (Finset.sum_nonneg fun i _ => sq_nonneg _) (Nat.cast_nonneg _)

theorem finVar_affine {α : Type*} {s : Finset α} (hs : s.Nonempty) (f : α → ℝ) (a b : ℝ) :
    finVar s (fun i => a * f i + b) = a ^ 2 * finVar s f := by
  unfold finVar
  rw [finMean_affine hs f a b]
  have hterm : ∀ i ∈ s, (a * f i + b - (a * finMean s f + b)) ^ 2 = a ^ 2 * (f i - finMean s f) ^ 2 := by
    intro i _
    ring
  rw [Finset.sum_congr rfl hterm, ← Finset.mul_sum, mul_div_assoc]

theorem finStd_affine {α : Type*} {s : Finset α} (hs : s.Nonempty) (f : α → ℝ) {a : ℝ} (ha : 0 ≤ a) (b : ℝ) :
    finStd s (fun i => a * f i + b) = a * finStd s f := by
  unfold finStd
  rw [finVar_affine hs f a b, Real.sqrt_mul (sq_nonneg a), Real.sqrt_sq ha]

/-- **Within-Protein Z-Score Affine Invariance**: `Z(a * x + b) = Z(x)` for any `a > 0`, `b ∈ ℝ`. -/
theorem zScore_affine_invariant {α : Type*} {s : Finset α} (hs : s.Nonempty) (f : α → ℝ)
    {a : ℝ} (ha : 0 < a) (b : ℝ) (x : α) :
    zScore s (fun i => a * f i + b) x = zScore s f x := by
  unfold zScore
  rw [finStd_affine hs f (le_of_lt ha) b, finMean_affine hs f a b]
  have hane : a ≠ 0 := ne_of_gt ha
  by_cases h0 : finStd s f = 0
  · simp [h0]
  · have ha0 : a * finStd s f ≠ 0 := mul_ne_zero hane h0
    simp only [h0, ha0, ↓reduceIte]
    have hnum : a * f x + b - (a * finMean s f + b) = a * (f x - finMean s f) := by ring
    rw [hnum, mul_div_mul_left (f x - finMean s f) (finStd s f) hane]

theorem zScore_shift_invariant {α : Type*} {s : Finset α} (hs : s.Nonempty) (f : α → ℝ)
    (b : ℝ) (x : α) :
    zScore s (fun i => f i + b) x = zScore s f x := by
  have h := zScore_affine_invariant hs f zero_lt_one b x
  simpa using h

theorem zScore_scale_invariant {α : Type*} {s : Finset α} (hs : s.Nonempty) (f : α → ℝ)
    {a : ℝ} (ha : 0 < a) (x : α) :
    zScore s (fun i => a * f i) x = zScore s f x := by
  have h := zScore_affine_invariant hs f ha 0 x
  simpa using h

theorem zScore_sum_zero {α : Type*} {s : Finset α} (hs : s.Nonempty) (f : α → ℝ) :
    ∑ i ∈ s, zScore s f i = 0 := by
  unfold zScore
  by_cases h0 : finStd s f = 0
  · simp [h0]
  · simp only [h0, ↓reduceIte]
    rw [← Finset.sum_div, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul]
    unfold finMean
    have hcard : (s.card : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Finset.card_ne_zero.mpr hs)
    have hnum : ∑ i ∈ s, f i - (s.card : ℝ) * ((∑ i ∈ s, f i) / (s.card : ℝ)) = 0 := by
      field_simp [hcard]
      ring
    rw [hnum, zero_div]

end WithinProteinZScore

end ZpocketProofs.ProfileGeometry
