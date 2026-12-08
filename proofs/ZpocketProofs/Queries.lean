import ZpocketProofs.FloatConcrete

/-!
# Grid point-in-sphere queries return the brute-force answer

* `isInsidePocket` (`src/descriptors.zig`): `any` over the pocket's spheres of
  `eff_r * eff_r > dx*dx + dy*dy + dz*dz` (`f64`, `dx = center - p`).
* the burial loop of `calcAtomSasa` (`src/sasa.zig`): the first surrounding
  atom with `@as(f64, dsq2) < e * e`, `dsq2` the fused `f32` expression with
  `dx = t - atom`, `e = sa_r + probe` in `f64`.

A grid query scans a candidate list `l'` instead of the full list `l`. For
`any`, `l'` must contain every element of `l` whose centre lies in a cell
adjacent to the query's cell, and nothing outside `l` (order and repeats are
free). For `find?`, `l'` must in addition be an order-preserving sublist of a
duplicate-free `l` (in practice: the candidate indices sorted back into the
order of `l`).

Each statement comes in an exact-arithmetic form (cell edge `c ≥ R`) and an
`f64`/`f32` form (cells `⌊fl((x - o) * fl((1 - 2⁻¹⁶) / R))⌋`).
-/

namespace ZpocketProofs

open Rounding

variable {ι : Type*}

/-! ## Exact arithmetic -/

/-- **Pocket-volume query, exact arithmetic.** -/
theorem any_grid_eq_real {l l' : List ι} {center : ι → Vec3} {ρ : ι → ℝ} {p : Vec3}
    {c R : ℝ} (hc : 0 < c) (hR : R ≤ c) (hρ : ∀ x ∈ l, |ρ x| ≤ R)
    (hsub : ∀ x ∈ l', x ∈ l)
    (hkeep : ∀ x ∈ l, Adjacent (cellOf c (center x)) (cellOf c p) → x ∈ l') :
    l'.any (fun x => decide (dist2 (center x) p < ρ x * ρ x)) =
      l.any (fun x => decide (dist2 (center x) p < ρ x * ρ x)) := by
  refine any_eq_of_mem hsub fun x hx hpx => hkeep x hx ?_
  have h := (of_decide_eq_true hpx).le
  have := cell_adjacent hc ((hρ x hx).trans hR) h
  exact this

/-- **First burying atom, exact arithmetic.** -/
theorem find?_grid_eq_real {l l' : List ι} {center : ι → Vec3} {ρ : ι → ℝ} {t : Vec3}
    {c R : ℝ} (hc : 0 < c) (hR : R ≤ c) (hρ : ∀ x ∈ l, |ρ x| ≤ R)
    (hsub : l'.Sublist l) (hnd : l.Nodup)
    (hkeep : ∀ x ∈ l, Adjacent (cellOf c t) (cellOf c (center x)) → x ∈ l') :
    l'.find? (fun x => decide (dist2 t (center x) < ρ x * ρ x)) =
      l.find? (fun x => decide (dist2 t (center x) < ρ x * ρ x)) := by
  refine find?_eq_of_sublist hsub hnd fun x hx hpx => hkeep x hx ?_
  exact cell_adjacent hc ((hρ x hx).trans hR) (of_decide_eq_true hpx).le

/-! ## Floating point -/

/-- **`isInsidePocket` on a grid, `f64`.** Sphere `x` has effective radius
`ρ x` (`radius + correction`) with `|ρ x| ≤ M`; the query and all centres lie
within `L` of `o`. -/
theorem any_grid_eq_float (R : Rounding) (hu : R.u ≤ 1 / 2 ^ 53) (hη : R.η ≤ 1 / 2 ^ 200)
    {l l' : List ι} {center : ι → Vec3} {ρ : ι → ℝ} {p o : Vec3} {M L : ℝ}
    (hM1 : 1 / 2 ^ 50 ≤ M) (hM2 : M ≤ 2 ^ 50) (hL0 : 0 ≤ L) (hL : L ≤ 2 ^ 20 * M)
    (hρ : ∀ x ∈ l, |ρ x| ≤ M) (hp : InBox o L p) (hbox : ∀ x ∈ l, InBox o L (center x))
    (hsub : ∀ x ∈ l', x ∈ l)
    (hkeep : ∀ x ∈ l, Adjacent (R.cellOf3 o (R.fl ((1 - 1 / 2 ^ 16) / M)) (center x))
      (R.cellOf3 o (R.fl ((1 - 1 / 2 ^ 16) / M)) p) → x ∈ l') :
    l'.any (fun x => decide (R.dist2Plain (center x) p < R.fl (ρ x * ρ x))) =
      l.any (fun x => decide (R.dist2Plain (center x) p < R.fl (ρ x * ρ x))) := by
  refine any_eq_of_mem hsub fun x hx hpx => hkeep x hx ?_
  have hT : R.fl (ρ x * ρ x) ≤ M ^ 2 * (1 + 1 / 2 ^ 53) + 1 / 2 ^ 200 := by
    have := R.fl_mul_self_le (hρ x hx)
    have : M ^ 2 * (1 + R.u) ≤ M ^ 2 * (1 + 1 / 2 ^ 53) :=
      mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg _)
    linarith
  exact accept_adjacent_concrete_plain R R (hu.trans (by norm_num)) (hη.trans (by norm_num)) hu hη
    hM1 hM2 hL0 hL hT (hbox x hx) hp (of_decide_eq_true hpx).le

/-- **`calcAtomSasa` burial loop on a grid, `f32` distances.** `R32` rounds the
distance arithmetic, `R64` the threshold `e * e` and the cell indices. Atom
`x` has expanded radius `e x` with `|e x| ≤ M`. The first burying atom (whose
polarity is counted) is the same. -/
theorem find?_grid_eq_float (R32 R64 : Rounding) (hu32 : R32.u ≤ 1 / 2 ^ 24)
    (hη32 : R32.η ≤ 1 / 2 ^ 150) (hu : R64.u ≤ 1 / 2 ^ 53) (hη : R64.η ≤ 1 / 2 ^ 200)
    {l l' : List ι} {center : ι → Vec3} {e : ι → ℝ} {t o : Vec3} {M L : ℝ}
    (hM1 : 1 / 2 ^ 50 ≤ M) (hM2 : M ≤ 2 ^ 50) (hL0 : 0 ≤ L) (hL : L ≤ 2 ^ 20 * M)
    (he : ∀ x ∈ l, |e x| ≤ M) (ht : InBox o L t) (hbox : ∀ x ∈ l, InBox o L (center x))
    (hsub : l'.Sublist l) (hnd : l.Nodup)
    (hkeep : ∀ x ∈ l, Adjacent (R64.cellOf3 o (R64.fl ((1 - 1 / 2 ^ 16) / M)) t)
      (R64.cellOf3 o (R64.fl ((1 - 1 / 2 ^ 16) / M)) (center x)) → x ∈ l') :
    l'.find? (fun x => decide (R32.dist2Fma t (center x) < R64.fl (e x * e x))) =
      l.find? (fun x => decide (R32.dist2Fma t (center x) < R64.fl (e x * e x))) := by
  refine find?_eq_of_sublist hsub hnd fun x hx hpx => hkeep x hx ?_
  have hT : R64.fl (e x * e x) ≤ M ^ 2 * (1 + 1 / 2 ^ 53) + 1 / 2 ^ 200 := by
    have := R64.fl_mul_self_le (he x hx)
    have : M ^ 2 * (1 + R64.u) ≤ M ^ 2 * (1 + 1 / 2 ^ 53) :=
      mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg _)
    linarith
  exact accept_adjacent_concrete_fma R32 R64 hu32 hη32 hu hη hM1 hM2 hL0 hL hT ht (hbox x hx)
    (of_decide_eq_true hpx).le

end ZpocketProofs
