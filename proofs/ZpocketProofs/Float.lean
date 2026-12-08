import ZpocketProofs.Clustering

/-!
# Floating point: the grid cannot miss a pair the float test accepts

The Zig tests are evaluated in floating point:

* clustering (`src/clustering.zig`), `f64`:
  `dx*dx + dy*dy + dz*dz <= threshold_sq` with `dx = ci[0] - cj[0]` etc. and
  `threshold_sq = max_distance * max_distance`;
* `isInsidePocket` (`src/descriptors.zig`), `f64`:
  `eff_r * eff_r > dx*dx + dy*dy + dz*dz`;
* the burial test of `calcAtomSasa` (`src/sasa.zig`), `f32` distances with two
  fused multiply-adds, `f64` threshold:
  `@as(f64, @mulAdd(f32, dz, dz, @mulAdd(f32, dx, dx, dy*dy))) < e * e`.

The grid evaluates the *same* expression on its candidates, so it returns the
brute-force answer as soon as every pair the float test accepts is a
candidate. This file proves that for cells indexed by
`⌊fl(fl(x - origin) * inv)⌋` in `f64`.

## Rounding model

`Rounding` is any function `fl : ℝ → ℝ` that is monotone, idempotent, maps
`0` to `0` and satisfies `|fl x - x| ≤ u * |x| + η`. IEEE 754 round to
nearest satisfies it with `u = 2⁻⁵³, η = 2⁻¹⁰⁷⁵` (binary64) and
`u = 2⁻²⁴, η = 2⁻¹⁵⁰` (binary32), gradual underflow included, as long as
nothing overflows. Each floating-point operation is `fl` applied to the exact
result of the operation on its (floating-point) arguments; a fused
multiply-add is one `fl` around `a * b + c`.

**Not modelled.** Overflow to `±∞` and NaN (an overflowing squared distance
becomes `+∞` and is rejected, which only helps, but the model does not cover
it). Compiler contraction of `a * b + c` into an FMA in the plain expression
(Zig does not contract by default; if it ever did, the FMA lemma covers that
order too). That the float type really rounds to nearest is assumed.

## Results

* `Rounding.abs_sub_le_of_accept_plain` / `..._fma`: if the float test
  accepts, each true coordinate difference is at most `D`, for any `D` with
  `T < (1 - u)((1 - u)D - η)² - η`. The key fact is that adding a
  non-negative float never decreases a float sum (`fl_sq_le_*`), so the
  computed sum is at least each rounded square.
* `Rounding.cellIndex_adjacent`: the rounded cell index of two coordinates at
  most `D` apart differs by at most 1 under an explicit inequality on `inv`,
  `D`, the box size `L` and `u, η`.
* `accept_adjacent_concrete_plain` / `..._fma` (`ZpocketProofs/FloatConcrete.lean`):
  concrete numbers. Distances rounded with `u ≤ 2⁻²⁴, η ≤ 2⁻¹⁵⁰` (so `f32` or
  `f64`), indices rounded with `u ≤ 2⁻⁵³, η ≤ 2⁻²⁰⁰` (`f64`: `η = 2⁻¹⁰⁷⁵`),
  threshold `T ≤ R²(1 + 2⁻⁵³) + 2⁻²⁰⁰` (true for `T = fl64(ρ * ρ)` with
  `|ρ| ≤ R`, `fl_mul_self_le`), `2⁻⁵⁰ ≤ R ≤ 2⁵⁰`, points within `L ≤ 2²⁰ R`
  of the origin on each axis, and `inv = fl64((1 - 2⁻¹⁶) / R)`: accepted
  pairs have adjacent cells.
* `clusterLabels_grid_eq_float`: the clustering instance; the grid label
  array equals the brute-force one.
-/

namespace ZpocketProofs

/-- A rounding function with relative error `u` and absolute error `η`. -/
structure Rounding where
  fl : ℝ → ℝ
  u : ℝ
  η : ℝ
  mono : Monotone fl
  idem : ∀ x, fl (fl x) = fl x
  zero : fl 0 = 0
  err : ∀ x, |fl x - x| ≤ u * |x| + η
  u_nonneg : 0 ≤ u
  u_lt_one : u < 1
  η_nonneg : 0 ≤ η

namespace Rounding

/-- Exact arithmetic is a rounding (`u = η = 0`), so the hypotheses are consistent. -/
def exact : Rounding where
  fl := id
  u := 0
  η := 0
  mono := monotone_id
  idem _ := rfl
  zero := rfl
  err _ := by simp
  u_nonneg := le_refl 0
  u_lt_one := zero_lt_one
  η_nonneg := le_refl 0

variable (R : Rounding)

theorem fl_nonneg {x : ℝ} (hx : 0 ≤ x) : 0 ≤ R.fl x := by
  have := R.mono hx
  rwa [R.zero] at this

/-- Adding a non-negative number to a float never rounds below the float. -/
theorem fl_add_ge {a b : ℝ} (hb : 0 ≤ b) : R.fl a ≤ R.fl (R.fl a + b) := by
  have := R.mono (show R.fl a ≤ R.fl a + b by linarith)
  rwa [R.idem] at this

theorem fl_le {x : ℝ} (hx : 0 ≤ x) : R.fl x ≤ x * (1 + R.u) + R.η := by
  have h := (abs_le.mp (R.err x)).2
  rw [abs_of_nonneg hx] at h
  linarith

theorem fl_ge (x : ℝ) : (1 - R.u) * |x| - R.η ≤ |R.fl x| := by
  have h := R.err x
  have := abs_sub_abs_le_abs_sub x (R.fl x)
  rw [abs_sub_comm] at this
  linarith

/-- The `f64` threshold `fl(ρ * ρ)` with `|ρ| ≤ M` is at most `M²(1 + u) + η`. -/
theorem fl_mul_self_le {ρ M : ℝ} (h : |ρ| ≤ M) : R.fl (ρ * ρ) ≤ M ^ 2 * (1 + R.u) + R.η := by
  have h0 : 0 ≤ ρ * ρ := mul_self_nonneg ρ
  have h1 : ρ * ρ ≤ M ^ 2 := by
    have := sq_le_sq' (abs_le.mp h).1 (abs_le.mp h).2
    nlinarith
  have := R.fl_le h0
  have := R.u_nonneg
  nlinarith

/-! ## The float distance test bounds each coordinate difference -/

/-- `fl(a - b)`: a rounded coordinate difference. -/
noncomputable def sub (a b : ℝ) : ℝ := R.fl (a - b)

/-- The plain `f64` expression `dx*dx + dy*dy + dz*dz` (left to right). -/
noncomputable def dist2Plain (p q : Vec3) : ℝ :=
  R.fl (R.fl (R.fl (R.sub p.x q.x * R.sub p.x q.x) + R.fl (R.sub p.y q.y * R.sub p.y q.y)) +
    R.fl (R.sub p.z q.z * R.sub p.z q.z))

/-- The fused expression of `calcAtomSasa`: `@mulAdd(dz, dz, @mulAdd(dx, dx, dy*dy))`. -/
noncomputable def dist2Fma (p q : Vec3) : ℝ :=
  R.fl (R.sub p.z q.z * R.sub p.z q.z +
    R.fl (R.sub p.x q.x * R.sub p.x q.x + R.fl (R.sub p.y q.y * R.sub p.y q.y)))

/-- The computed plain sum is at least each rounded square. -/
theorem fl_sq_le_dist2Plain (p q : Vec3) :
    R.fl (R.sub p.x q.x * R.sub p.x q.x) ≤ R.dist2Plain p q ∧
    R.fl (R.sub p.y q.y * R.sub p.y q.y) ≤ R.dist2Plain p q ∧
    R.fl (R.sub p.z q.z * R.sub p.z q.z) ≤ R.dist2Plain p q := by
  set X := R.sub p.x q.x * R.sub p.x q.x
  set Y := R.sub p.y q.y * R.sub p.y q.y
  set Z := R.sub p.z q.z * R.sub p.z q.z
  have hX := R.fl_nonneg (mul_self_nonneg (R.sub p.x q.x))
  have hY := R.fl_nonneg (mul_self_nonneg (R.sub p.y q.y))
  have hZ := R.fl_nonneg (mul_self_nonneg (R.sub p.z q.z))
  have hXY : R.fl X ≤ R.fl (R.fl X + R.fl Y) := R.fl_add_ge hY
  have hYX : R.fl Y ≤ R.fl (R.fl X + R.fl Y) := by
    rw [add_comm]; exact R.fl_add_ge hX
  have hS : R.fl (R.fl X + R.fl Y) ≤ R.dist2Plain p q := by
    have := R.fl_add_ge (a := R.fl X + R.fl Y) hZ
    exact this
  have hZS : R.fl Z ≤ R.dist2Plain p q := by
    have := R.fl_add_ge (a := Z) (R.fl_nonneg (add_nonneg hX hY))
    unfold dist2Plain
    rw [add_comm]
    exact this
  exact ⟨hXY.trans hS, hYX.trans hS, hZS⟩

/-- The computed fused sum is at least each rounded square. -/
theorem fl_sq_le_dist2Fma (p q : Vec3) :
    R.fl (R.sub p.x q.x * R.sub p.x q.x) ≤ R.dist2Fma p q ∧
    R.fl (R.sub p.y q.y * R.sub p.y q.y) ≤ R.dist2Fma p q ∧
    R.fl (R.sub p.z q.z * R.sub p.z q.z) ≤ R.dist2Fma p q := by
  set X := R.sub p.x q.x * R.sub p.x q.x
  set Y := R.sub p.y q.y * R.sub p.y q.y
  set Z := R.sub p.z q.z * R.sub p.z q.z
  have hX : 0 ≤ X := mul_self_nonneg _
  have hZ : 0 ≤ Z := mul_self_nonneg _
  have hYf := R.fl_nonneg (mul_self_nonneg (R.sub p.y q.y))
  have hinner := R.fl_nonneg (add_nonneg hX hYf)
  -- inner = fl(X + fl Y), outer = fl(Z + inner)
  have hout : R.fl (X + R.fl Y) ≤ R.dist2Fma p q := by
    have := R.mono (show R.fl (X + R.fl Y) ≤ Z + R.fl (X + R.fl Y) by linarith)
    rwa [R.idem] at this
  refine ⟨?_, ?_, ?_⟩
  · exact (R.mono (show X ≤ X + R.fl Y by linarith)).trans hout
  · have : R.fl Y ≤ R.fl (X + R.fl Y) := by
      rw [add_comm]; exact R.fl_add_ge hX
    exact this.trans hout
  · exact R.mono (show Z ≤ Z + R.fl (X + R.fl Y) by linarith)

/-- **One axis.** If the rounded square of the rounded difference passes the
threshold `T`, the true difference is at most `D`, for any `D` that the
threshold cannot reach after rounding. -/
theorem abs_sub_le_of_fl_sq_le {a b D T : ℝ} (hm : 0 ≤ (1 - R.u) * D - R.η)
    (hT : T < (1 - R.u) * ((1 - R.u) * D - R.η) ^ 2 - R.η)
    (h : R.fl (R.sub a b * R.sub a b) ≤ T) : |a - b| ≤ D := by
  by_contra hlt
  push Not at hlt
  have hu1 : 0 < 1 - R.u := by linarith [R.u_lt_one]
  set m := (1 - R.u) * D - R.η
  set d := R.sub a b
  have hd : m < |d| := by
    have := R.fl_ge (a - b)
    have : (1 - R.u) * D < (1 - R.u) * |a - b| := mul_lt_mul_of_pos_left hlt hu1
    unfold d sub
    linarith
  have hdd : m ^ 2 < d * d := by
    rw [← abs_mul_abs_self d, sq]
    exact mul_self_lt_mul_self hm hd
  have hfl := R.fl_ge (d * d)
  rw [abs_of_nonneg (mul_self_nonneg d), abs_of_nonneg (R.fl_nonneg (mul_self_nonneg d))] at hfl
  have : (1 - R.u) * m ^ 2 < (1 - R.u) * (d * d) := mul_lt_mul_of_pos_left hdd hu1
  linarith

/-- **Accepted ⇒ close, plain expression.** -/
theorem abs_sub_le_of_accept_plain {p q : Vec3} {D T : ℝ} (hm : 0 ≤ (1 - R.u) * D - R.η)
    (hT : T < (1 - R.u) * ((1 - R.u) * D - R.η) ^ 2 - R.η) (h : R.dist2Plain p q ≤ T) :
    |p.x - q.x| ≤ D ∧ |p.y - q.y| ≤ D ∧ |p.z - q.z| ≤ D := by
  obtain ⟨hx, hy, hz⟩ := R.fl_sq_le_dist2Plain p q
  exact ⟨R.abs_sub_le_of_fl_sq_le hm hT (hx.trans h), R.abs_sub_le_of_fl_sq_le hm hT (hy.trans h),
    R.abs_sub_le_of_fl_sq_le hm hT (hz.trans h)⟩

/-- **Accepted ⇒ close, fused expression.** -/
theorem abs_sub_le_of_accept_fma {p q : Vec3} {D T : ℝ} (hm : 0 ≤ (1 - R.u) * D - R.η)
    (hT : T < (1 - R.u) * ((1 - R.u) * D - R.η) ^ 2 - R.η) (h : R.dist2Fma p q ≤ T) :
    |p.x - q.x| ≤ D ∧ |p.y - q.y| ≤ D ∧ |p.z - q.z| ≤ D := by
  obtain ⟨hx, hy, hz⟩ := R.fl_sq_le_dist2Fma p q
  exact ⟨R.abs_sub_le_of_fl_sq_le hm hT (hx.trans h), R.abs_sub_le_of_fl_sq_le hm hT (hy.trans h),
    R.abs_sub_le_of_fl_sq_le hm hT (hz.trans h)⟩

/-! ## Rounded cell indices -/

/-- The cell index `⌊fl(fl(x - o) * inv)⌋` (Zig: `@floor((x - origin) * inv_cell)`). -/
noncomputable def cellIndex (o inv x : ℝ) : ℤ := ⌊R.fl (R.fl (x - o) * inv)⌋

/-- The 3D cell of a point with rounded indices. -/
noncomputable def cellOf3 (o : Vec3) (inv : ℝ) (p : Vec3) : Cell :=
  (R.cellIndex o.x inv p.x, R.cellIndex o.y inv p.y, R.cellIndex o.z inv p.z)

theorem floor_adjacent {a b : ℝ} (h : |a - b| ≤ 1) : |⌊a⌋ - ⌊b⌋| ≤ 1 := by
  have := floor_div_adjacent (x := a) (y := b) one_pos (by simpa using h)
  simpa using this

/-- Error of the rounded scaled coordinate `fl(fl(x - o) * inv)` against `(x - o) * inv`. -/
private theorem scaled_err {o inv x L : ℝ} (hinv : 0 ≤ inv) (hx : |x - o| ≤ L) :
    |R.fl (R.fl (x - o) * inv) - (x - o) * inv| ≤
      inv * (R.u * L + R.η) + (R.u * (inv * ((1 + R.u) * L + R.η)) + R.η) := by
  have hu := R.u_nonneg
  set z := R.fl (x - o)
  have hz : |z - (x - o)| ≤ R.u * L + R.η := by
    have := R.err (x - o)
    have : R.u * |x - o| ≤ R.u * L := mul_le_mul_of_nonneg_left hx hu
    linarith
  have hzabs : |z| ≤ (1 + R.u) * L + R.η := by
    have := abs_sub_abs_le_abs_sub z (x - o)
    nlinarith
  have h2 : |R.fl (z * inv) - z * inv| ≤ R.u * (inv * ((1 + R.u) * L + R.η)) + R.η := by
    have := R.err (z * inv)
    rw [abs_mul, abs_of_nonneg hinv] at this
    have : |z| * inv ≤ inv * ((1 + R.u) * L + R.η) := by
      rw [mul_comm]; exact mul_le_mul_of_nonneg_left hzabs hinv
    have : R.u * (|z| * inv) ≤ R.u * (inv * ((1 + R.u) * L + R.η)) :=
      mul_le_mul_of_nonneg_left this hu
    linarith
  have h1 : |z * inv - (x - o) * inv| ≤ inv * (R.u * L + R.η) := by
    rw [← sub_mul, abs_mul, abs_of_nonneg hinv, mul_comm]
    exact mul_le_mul_of_nonneg_left hz hinv
  calc |R.fl (z * inv) - (x - o) * inv|
      = |(R.fl (z * inv) - z * inv) + (z * inv - (x - o) * inv)| := by ring_nf
    _ ≤ |R.fl (z * inv) - z * inv| + |z * inv - (x - o) * inv| := abs_add_le _ _
    _ ≤ _ := by linarith

/-- **Rounded cell index soundness.** Two coordinates within `L` of the origin
and within `D` of each other get indices at most 1 apart, provided
`inv·D + 2·inv·(uL + η) + 2·(u·inv·((1 + u)L + η) + η) ≤ 1`. -/
theorem cellIndex_adjacent {o inv a b L D : ℝ} (hinv : 0 ≤ inv) (ha : |a - o| ≤ L)
    (hb : |b - o| ≤ L) (hab : |a - b| ≤ D)
    (hcond : inv * D + 2 * (inv * (R.u * L + R.η)) +
      2 * (R.u * (inv * ((1 + R.u) * L + R.η)) + R.η) ≤ 1) :
    |R.cellIndex o inv a - R.cellIndex o inv b| ≤ 1 := by
  apply floor_adjacent
  have ea := R.scaled_err hinv ha
  have eb := R.scaled_err hinv hb
  have hd : |(a - o) * inv - (b - o) * inv| ≤ inv * D := by
    rw [← sub_mul, abs_mul, abs_of_nonneg hinv, mul_comm]
    have : a - o - (b - o) = a - b := by ring
    rw [this]
    exact mul_le_mul_of_nonneg_left hab hinv
  set A := R.fl (R.fl (a - o) * inv)
  set B := R.fl (R.fl (b - o) * inv)
  calc |A - B| = |(A - (a - o) * inv) - (B - (b - o) * inv) +
        ((a - o) * inv - (b - o) * inv)| := by ring_nf
    _ ≤ |A - (a - o) * inv| + |B - (b - o) * inv| + |(a - o) * inv - (b - o) * inv| := by
        refine (abs_add_le _ _).trans ?_
        have := abs_sub (A - (a - o) * inv) (B - (b - o) * inv)
        linarith
    _ ≤ 1 := by linarith

/-- Points within `L` of the origin on every axis. -/
def InBox (o : Vec3) (L : ℝ) (p : Vec3) : Prop :=
  |p.x - o.x| ≤ L ∧ |p.y - o.y| ≤ L ∧ |p.z - o.z| ≤ L

/-- **Float acceptance implies adjacent float cells (general form).** -/
theorem adjacent_of_abs_sub_le (Ri : Rounding) {o p q : Vec3} {inv L D : ℝ} (hinv : 0 ≤ inv)
    (hp : InBox o L p) (hq : InBox o L q)
    (hcond : inv * D + 2 * (inv * (Ri.u * L + Ri.η)) +
      2 * (Ri.u * (inv * ((1 + Ri.u) * L + Ri.η)) + Ri.η) ≤ 1)
    (hd : |p.x - q.x| ≤ D ∧ |p.y - q.y| ≤ D ∧ |p.z - q.z| ≤ D) :
    Adjacent (Ri.cellOf3 o inv p) (Ri.cellOf3 o inv q) :=
  ⟨Ri.cellIndex_adjacent hinv hp.1 hq.1 hd.1 hcond,
    Ri.cellIndex_adjacent hinv hp.2.1 hq.2.1 hd.2.1 hcond,
    Ri.cellIndex_adjacent hinv hp.2.2 hq.2.2 hd.2.2 hcond⟩

end Rounding

end ZpocketProofs
