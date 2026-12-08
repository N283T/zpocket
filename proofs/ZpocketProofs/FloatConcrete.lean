import ZpocketProofs.Float

/-!
# Concrete cell size for the floating-point grid

The recommendation, as a theorem: with `R` an upper bound on the query reach
(the clustering distance, or the largest effective sphere radius),

```zig
const inv_cell: f64 = (1.0 - 0x1p-16) / reach;   // cell edge reach / (1 - 2^-16)
const ix: i32 = @intFromFloat(@floor((x - origin_x) * inv_cell));
```

never misses a pair the float test accepts, when `2⁻⁵⁰ ≤ reach ≤ 2⁵⁰` and all
points lie within `L ≤ 2²⁰ · reach` of `origin` on every axis. The constant
`1 - 2⁻¹⁶` is exact in `f64`, so `inv_cell` is one rounding of
`(1 - 2⁻¹⁶) / reach`.

The distance arithmetic may be `f64` or `f32` (only `u ≤ 2⁻²⁴, η ≤ 2⁻¹⁵⁰` is
used); the index arithmetic is `f64`.
-/

namespace ZpocketProofs

namespace Rounding

/-- Numeric side conditions of `abs_sub_le_of_fl_sq_le` for
`D = M (1 + 2⁻²⁰)`. -/
theorem concrete_dist (Rd : Rounding) (hud : Rd.u ≤ 1 / 2 ^ 24) (hηd : Rd.η ≤ 1 / 2 ^ 150)
    {M T : ℝ} (hM : 1 / 2 ^ 50 ≤ M) (hT : T ≤ M ^ 2 * (1 + 1 / 2 ^ 53) + 1 / 2 ^ 200) :
    0 ≤ (1 - Rd.u) * (M * (1 + 1 / 2 ^ 20)) - Rd.η ∧
      T < (1 - Rd.u) * ((1 - Rd.u) * (M * (1 + 1 / 2 ^ 20)) - Rd.η) ^ 2 - Rd.η := by
  have hu0 := Rd.u_nonneg
  have hη0 := Rd.η_nonneg
  have hM0 : 0 < M := lt_of_lt_of_le (by norm_num) hM
  set D := M * (1 + 1 / 2 ^ 20) with hD
  have hD0 : 0 ≤ D := by positivity
  have h1 : (1 - 1 / 2 ^ 24) * D ≤ (1 - Rd.u) * D :=
    mul_le_mul_of_nonneg_right (by linarith) hD0
  have h2 : Rd.η ≤ 1 / 2 ^ 100 * M := by
    have : (1 : ℝ) / 2 ^ 150 = 1 / 2 ^ 100 * (1 / 2 ^ 50) := by norm_num
    nlinarith
  have hk : (1 + 1 / 2 ^ 21) * M ≤ (1 - Rd.u) * D - Rd.η := by
    have hnum : (1 : ℝ) + 1 / 2 ^ 21 ≤ (1 - 1 / 2 ^ 24) * (1 + 1 / 2 ^ 20) - 1 / 2 ^ 100 := by
      norm_num
    have h3 : (1 + 1 / 2 ^ 21) * M ≤ ((1 - 1 / 2 ^ 24) * (1 + 1 / 2 ^ 20) - 1 / 2 ^ 100) * M :=
      mul_le_mul_of_nonneg_right hnum hM0.le
    have h4 : ((1 - 1 / 2 ^ 24) * (1 + 1 / 2 ^ 20) - 1 / 2 ^ 100) * M =
        (1 - 1 / 2 ^ 24) * D - 1 / 2 ^ 100 * M := by rw [hD]; ring
    linarith
  have hk0 : 0 ≤ (1 + 1 / 2 ^ 21) * M := by positivity
  refine ⟨hk0.trans hk, ?_⟩
  set m := (1 - Rd.u) * D - Rd.η
  have hm2 : ((1 + 1 / 2 ^ 21) * M) ^ 2 ≤ m ^ 2 := pow_le_pow_left₀ hk0 hk 2
  have hsq : (1 + 1 / 2 ^ 20) * M ^ 2 ≤ ((1 + 1 / 2 ^ 21) * M) ^ 2 := by
    have : ((1 + 1 / 2 ^ 21) * M) ^ 2 = (1 + 1 / 2 ^ 20 + 1 / 2 ^ 42) * M ^ 2 := by ring
    rw [this]
    exact mul_le_mul_of_nonneg_right (by norm_num) (sq_nonneg _)
  have hm3 : (1 - 1 / 2 ^ 24) * ((1 + 1 / 2 ^ 20) * M ^ 2) ≤ (1 - Rd.u) * m ^ 2 :=
    mul_le_mul (by linarith) (hsq.trans hm2) (by positivity) (by linarith)
  have hM2 : 1 / 2 ^ 100 ≤ M ^ 2 := by
    have : (1 : ℝ) / 2 ^ 100 = (1 / 2 ^ 50) ^ 2 := by norm_num
    rw [this]
    exact pow_le_pow_left₀ (by norm_num) hM 2
  have hη2 : Rd.η ≤ 1 / 2 ^ 50 * M ^ 2 := by
    have : (1 : ℝ) / 2 ^ 150 = 1 / 2 ^ 50 * (1 / 2 ^ 100) := by norm_num
    nlinarith
  have hc2 : (1 : ℝ) / 2 ^ 200 ≤ 1 / 2 ^ 100 * M ^ 2 := by
    have : (1 : ℝ) / 2 ^ 200 = 1 / 2 ^ 100 * (1 / 2 ^ 100) := by norm_num
    nlinarith
  have hcoef : 0 < (1 - 1 / 2 ^ 24) * (1 + 1 / 2 ^ 20) - 1 / 2 ^ 50 - (1 + 1 / 2 ^ 53) -
      (1 : ℝ) / 2 ^ 100 := by
    norm_num
  have hpos := mul_pos hcoef (show (0 : ℝ) < M ^ 2 by positivity)
  clear_value m D
  linarith only [hT, hc2, hm3, hη2, hpos]

/-- Numeric side condition of `cellIndex_adjacent` for
`inv = fl((1 - 2⁻¹⁶) / M)` and `D = M (1 + 2⁻²⁰)`. -/
theorem concrete_index (Ri : Rounding) (hui : Ri.u ≤ 1 / 2 ^ 53) (hηi : Ri.η ≤ 1 / 2 ^ 200)
    {M L : ℝ} (hM1 : 1 / 2 ^ 50 ≤ M) (hM2 : M ≤ 2 ^ 50) (hL0 : 0 ≤ L) (hL : L ≤ 2 ^ 20 * M) :
    0 ≤ Ri.fl ((1 - 1 / 2 ^ 16) / M) ∧
      Ri.fl ((1 - 1 / 2 ^ 16) / M) * (M * (1 + 1 / 2 ^ 20)) +
        2 * (Ri.fl ((1 - 1 / 2 ^ 16) / M) * (Ri.u * L + Ri.η)) +
        2 * (Ri.u * (Ri.fl ((1 - 1 / 2 ^ 16) / M) * ((1 + Ri.u) * L + Ri.η)) + Ri.η) ≤ 1 := by
  have hu0 := Ri.u_nonneg
  have hη0 := Ri.η_nonneg
  have hM0 : 0 < M := lt_of_lt_of_le (by norm_num) hM1
  set z := (1 - 1 / 2 ^ 16) / M with hz
  have hz0 : 0 ≤ z := by positivity
  set inv := Ri.fl z
  have hinv0 : 0 ≤ inv := Ri.fl_nonneg hz0
  refine ⟨hinv0, ?_⟩
  have hinv := Ri.fl_le hz0
  have hzM : z * M = 1 - 1 / 2 ^ 16 := by rw [hz]; field_simp
  -- X = inv * M is at most just below 1.
  set X := inv * M
  have hX0 : 0 ≤ X := by positivity
  have hXb : X ≤ (1 - 1 / 2 ^ 16) * (1 + 1 / 2 ^ 53) + 1 / 2 ^ 150 := by
    have h1 : X ≤ (z * (1 + Ri.u) + Ri.η) * M := mul_le_mul_of_nonneg_right hinv hM0.le
    have h2 : (z * (1 + Ri.u) + Ri.η) * M = (1 - 1 / 2 ^ 16) * (1 + Ri.u) + Ri.η * M := by
      rw [← hzM]; ring
    have h3 : Ri.η * M ≤ 1 / 2 ^ 200 * 2 ^ 50 :=
      mul_le_mul hηi hM2 hM0.le (by norm_num)
    have h4 : (1 : ℝ) / 2 ^ 200 * 2 ^ 50 = 1 / 2 ^ 150 := by norm_num
    nlinarith
  -- The pieces, each bounded by a multiple of X.
  set P := inv * L
  have hP0 : 0 ≤ P := by positivity
  have hP : P ≤ 2 ^ 20 * X := by
    have := mul_le_mul_of_nonneg_left hL hinv0
    calc P ≤ inv * (2 ^ 20 * M) := this
      _ = 2 ^ 20 * X := by ring
  set Q := inv * Ri.η
  have hQ0 : 0 ≤ Q := by positivity
  have hQ : Q ≤ 1 / 2 ^ 150 * X := by
    have hη' : Ri.η ≤ 1 / 2 ^ 150 * M := by
      have : (1 : ℝ) / 2 ^ 200 = 1 / 2 ^ 150 * (1 / 2 ^ 50) := by norm_num
      nlinarith
    calc Q ≤ inv * (1 / 2 ^ 150 * M) := mul_le_mul_of_nonneg_left hη' hinv0
      _ = 1 / 2 ^ 150 * X := by ring
  have e1 : inv * (M * (1 + 1 / 2 ^ 20)) = X * (1 + 1 / 2 ^ 20) := by ring
  have e2 : inv * (Ri.u * L + Ri.η) = Ri.u * P + Q := by ring
  have e3 : Ri.u * (inv * ((1 + Ri.u) * L + Ri.η)) = Ri.u * ((1 + Ri.u) * P + Q) := by ring
  rw [e1, e2, e3]
  have b1 : Ri.u * P ≤ 1 / 2 ^ 53 * (2 ^ 20 * X) := mul_le_mul hui hP hP0 (by norm_num)
  have b2 : (1 + Ri.u) * P + Q ≤ (1 + 1 / 2 ^ 53) * (2 ^ 20 * X) + 1 / 2 ^ 150 * X := by
    have := mul_le_mul (show 1 + Ri.u ≤ 1 + 1 / 2 ^ 53 by linarith) hP hP0 (by norm_num)
    linarith
  have b3 : Ri.u * ((1 + Ri.u) * P + Q) ≤
      1 / 2 ^ 53 * ((1 + 1 / 2 ^ 53) * (2 ^ 20 * X) + 1 / 2 ^ 150 * X) :=
    mul_le_mul hui b2 (by positivity) (by norm_num)
  have hK : X * ((1 + 1 / 2 ^ 20) + 2 * (1 / 2 ^ 53 * 2 ^ 20 + 1 / 2 ^ 150) +
      2 * (1 / 2 ^ 53 * ((1 + 1 / 2 ^ 53) * 2 ^ 20 + 1 / 2 ^ 150))) + 2 * (1 / 2 ^ 200) ≤ 1 := by
    have hKpos : (0 : ℝ) ≤ (1 + 1 / 2 ^ 20) + 2 * (1 / 2 ^ 53 * 2 ^ 20 + 1 / 2 ^ 150) +
        2 * (1 / 2 ^ 53 * ((1 + 1 / 2 ^ 53) * 2 ^ 20 + 1 / 2 ^ 150)) := by norm_num
    have := mul_le_mul_of_nonneg_right hXb hKpos
    have hnum : ((1 - 1 / 2 ^ 16) * (1 + 1 / 2 ^ 53) + 1 / 2 ^ 150) *
        ((1 + 1 / 2 ^ 20) + 2 * (1 / 2 ^ 53 * 2 ^ 20 + 1 / 2 ^ 150) +
          2 * (1 / 2 ^ 53 * ((1 + 1 / 2 ^ 53) * 2 ^ 20 + 1 / 2 ^ 150))) + 2 * (1 / 2 ^ 200)
        ≤ (1 : ℝ) := by norm_num
    linarith
  nlinarith

/-- **Concrete float soundness, plain expression** (clustering, `isInsidePocket`). -/
theorem accept_adjacent_concrete_plain (Rd Ri : Rounding) (hud : Rd.u ≤ 1 / 2 ^ 24)
    (hηd : Rd.η ≤ 1 / 2 ^ 150) (hui : Ri.u ≤ 1 / 2 ^ 53) (hηi : Ri.η ≤ 1 / 2 ^ 200)
    {M L T : ℝ} {o p q : Vec3} (hM1 : 1 / 2 ^ 50 ≤ M) (hM2 : M ≤ 2 ^ 50) (hL0 : 0 ≤ L)
    (hL : L ≤ 2 ^ 20 * M) (hT : T ≤ M ^ 2 * (1 + 1 / 2 ^ 53) + 1 / 2 ^ 200)
    (hp : InBox o L p) (hq : InBox o L q) (h : Rd.dist2Plain p q ≤ T) :
    Adjacent (Ri.cellOf3 o (Ri.fl ((1 - 1 / 2 ^ 16) / M)) p)
      (Ri.cellOf3 o (Ri.fl ((1 - 1 / 2 ^ 16) / M)) q) := by
  obtain ⟨hm, hT'⟩ := Rd.concrete_dist hud hηd hM1 hT
  obtain ⟨hinv, hcond⟩ := Ri.concrete_index hui hηi hM1 hM2 hL0 hL
  exact adjacent_of_abs_sub_le Ri hinv hp hq hcond (Rd.abs_sub_le_of_accept_plain hm hT' h)

/-- **Concrete float soundness, fused expression** (`calcAtomSasa`, `f32`
distances, `f64` threshold and indices). -/
theorem accept_adjacent_concrete_fma (Rd Ri : Rounding) (hud : Rd.u ≤ 1 / 2 ^ 24)
    (hηd : Rd.η ≤ 1 / 2 ^ 150) (hui : Ri.u ≤ 1 / 2 ^ 53) (hηi : Ri.η ≤ 1 / 2 ^ 200)
    {M L T : ℝ} {o p q : Vec3} (hM1 : 1 / 2 ^ 50 ≤ M) (hM2 : M ≤ 2 ^ 50) (hL0 : 0 ≤ L)
    (hL : L ≤ 2 ^ 20 * M) (hT : T ≤ M ^ 2 * (1 + 1 / 2 ^ 53) + 1 / 2 ^ 200)
    (hp : InBox o L p) (hq : InBox o L q) (h : Rd.dist2Fma p q ≤ T) :
    Adjacent (Ri.cellOf3 o (Ri.fl ((1 - 1 / 2 ^ 16) / M)) p)
      (Ri.cellOf3 o (Ri.fl ((1 - 1 / 2 ^ 16) / M)) q) := by
  obtain ⟨hm, hT'⟩ := Rd.concrete_dist hud hηd hM1 hT
  obtain ⟨hinv, hcond⟩ := Ri.concrete_index hui hηi hM1 hM2 hL0 hL
  exact adjacent_of_abs_sub_le Ri hinv hp hq hcond (Rd.abs_sub_le_of_accept_fma hm hT' h)

end Rounding

open Rounding

/-- **Grid clustering in `f64` returns the brute-force label array.** The test
is the Zig expression `dx*dx + dy*dy + dz*dz <= thr*thr` in `f64` (`R`), cells
are `⌊fl((x - o) * fl((1 - 2⁻¹⁶) / thr))⌋`, the candidates of `i` include
every `j < n` in an adjacent cell, all points lie within `L ≤ 2²⁰ thr` of `o`
on every axis, and `2⁻⁵⁰ ≤ thr ≤ 2⁵⁰`. -/
theorem clusterLabels_grid_eq_float (R : Rounding) (hu : R.u ≤ 1 / 2 ^ 53)
    (hη : R.η ≤ 1 / 2 ^ 200) {n : ℕ} {cands : ℕ → List ℕ} {pt : ℕ → Vec3} {o : Vec3}
    {thr L : ℝ} {r₁ r₂ : ℕ → ℕ} (hthr1 : 1 / 2 ^ 50 ≤ thr) (hthr2 : thr ≤ 2 ^ 50)
    (hL0 : 0 ≤ L) (hL : L ≤ 2 ^ 20 * thr) (hbox : ∀ i < n, InBox o L (pt i))
    (hbound : ∀ i < n, ∀ j ∈ cands i, j < n)
    (hcells : ∀ i < n, ∀ j < n,
      Adjacent (R.cellOf3 o (R.fl ((1 - 1 / 2 ^ 16) / thr)) (pt i))
        (R.cellOf3 o (R.fl ((1 - 1 / 2 ^ 16) / thr)) (pt j)) → j ∈ cands i)
    (h₁ : Reaches (bruteEdges n fun e =>
      decide (R.dist2Plain (pt e.1) (pt e.2) ≤ R.fl (thr * thr))) r₁)
    (h₂ : Reaches (gridEdges n cands fun e =>
      decide (R.dist2Plain (pt e.1) (pt e.2) ≤ R.fl (thr * thr))) r₂) :
    canonicalLabels r₁ n = canonicalLabels r₂ n := by
  have hud : R.u ≤ 1 / 2 ^ 24 := hu.trans (by norm_num)
  have hηd : R.η ≤ 1 / 2 ^ 150 := hη.trans (by norm_num)
  have hthr0 : 0 ≤ thr := le_trans (by norm_num) hthr1
  have hT : R.fl (thr * thr) ≤ thr ^ 2 * (1 + 1 / 2 ^ 53) + 1 / 2 ^ 200 := by
    have := R.fl_mul_self_le (ρ := thr) (M := thr) (le_of_eq (abs_of_nonneg hthr0))
    have : thr ^ 2 * (1 + R.u) ≤ thr ^ 2 * (1 + 1 / 2 ^ 53) :=
      mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg _)
    linarith
  refine clusterLabels_grid_eq hbound (fun i j hij hj hc => ?_) h₁ h₂
  have hi : i < n := by omega
  exact hcells i hi j hj (accept_adjacent_concrete_plain R R hud hηd hu hη hthr1 hthr2 hL0 hL hT
    (hbox i hi) (hbox j hj) (of_decide_eq_true hc))

end ZpocketProofs
