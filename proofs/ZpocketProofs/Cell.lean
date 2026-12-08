import Mathlib

/-!
# Cell soundness

A cell list with cell edge `c` puts a point `x` in cell `⌊x / c⌋` on each axis
and, for a query, visits the 27 cells whose indices differ from the query's by
at most 1 on every axis. This file proves that the visit never misses a point
within the query distance, in exact real arithmetic:

* `floor_div_sub_le` / `floor_div_adjacent`: on one axis, `|x - y| ≤ k * c`
  implies the floors differ by at most `k` (`k = 1` for 27 cells).
* `int_ediv_adjacent`: the same for integer coordinates with floor division
  (`@divFloor` in Zig, `Int.ediv` in Lean for a positive divisor).
* `cell_adjacent`: squared Euclidean distance at most `r²` with `|r| ≤ c`
  implies the 3D cell indices are adjacent, i.e. their difference lies in the
  27-offset stencil `stencil27` (`mem_stencil27_of_dist2_le`).
* `cell_adjacent_of_radius_le`: the variable-radius form for point-in-sphere
  queries (`isInsidePocket` in `src/descriptors.zig`, the burial test in
  `calcAtomSasa` in `src/sasa.zig`): if every radius is at most `R ≤ c` in
  absolute value, a point inside a sphere is in the 27-neighbourhood of the
  cell of that sphere's centre.

Floating point is handled separately in `ZpocketProofs/Float.lean`.
-/

namespace ZpocketProofs

/-! ## One axis -/

/-- On one axis, points at most `k` cell edges apart have floor indices at most
`k` apart. -/
theorem floor_div_sub_le {c x y : ℝ} (k : ℕ) (hc : 0 < c) (h : |x - y| ≤ k * c) :
    |⌊x / c⌋ - ⌊y / c⌋| ≤ (k : ℤ) := by
  have h' : |x / c - y / c| ≤ k := by
    rw [← sub_div, abs_div, abs_of_pos hc, div_le_iff₀ hc]
    exact h
  rw [abs_le] at h' ⊢
  have ax := Int.floor_le (x / c)
  have ax' := Int.lt_floor_add_one (x / c)
  have ay := Int.floor_le (y / c)
  have ay' := Int.lt_floor_add_one (y / c)
  have hlo : ((⌊x / c⌋ - ⌊y / c⌋ : ℤ) : ℝ) > -((k : ℝ) + 1) := by push_cast; linarith
  have hhi : ((⌊x / c⌋ - ⌊y / c⌋ : ℤ) : ℝ) < (k : ℝ) + 1 := by push_cast; linarith
  have hlo' : (⌊x / c⌋ - ⌊y / c⌋ : ℤ) > -((k : ℤ) + 1) := by exact_mod_cast hlo
  have hhi' : (⌊x / c⌋ - ⌊y / c⌋ : ℤ) < (k : ℤ) + 1 := by exact_mod_cast hhi
  constructor <;> omega

/-- **One-axis cell soundness (ℝ).** Points within one cell edge sit in the same
or adjacent cells. -/
theorem floor_div_adjacent {c x y : ℝ} (hc : 0 < c) (h : |x - y| ≤ c) :
    |⌊x / c⌋ - ⌊y / c⌋| ≤ 1 := by
  have := floor_div_sub_le (x := x) (y := y) 1 hc (by simpa using h)
  simpa using this

/-- **One-axis cell soundness (ℤ).** The same with integer coordinates and
floor division by a positive integer cell edge. -/
theorem int_ediv_adjacent {c x y : ℤ} (hc : 0 < c) (h : |x - y| ≤ c) :
    |x / c - y / c| ≤ 1 := by
  have ex := Int.mul_ediv_add_emod x c
  have ey := Int.mul_ediv_add_emod y c
  have rx0 := Int.emod_nonneg x hc.ne'
  have ry0 := Int.emod_nonneg y hc.ne'
  have rx1 := Int.emod_lt_of_pos x hc
  have ry1 := Int.emod_lt_of_pos y hc
  rw [abs_le] at h ⊢
  constructor
  · by_contra hlt
    push Not at hlt
    have : c * (x / c - y / c) ≤ c * (-2) := by
      apply mul_le_mul_of_nonneg_left _ hc.le; omega
    nlinarith
  · by_contra hlt
    push Not at hlt
    have : c * 2 ≤ c * (x / c - y / c) := by
      apply mul_le_mul_of_nonneg_left _ hc.le; omega
    nlinarith

/-! ## Three dimensions -/

/-- A point in space. -/
structure Vec3 where
  x : ℝ
  y : ℝ
  z : ℝ

/-- Squared Euclidean distance, as the Zig code computes it (in exact arithmetic). -/
def dist2 (a b : Vec3) : ℝ :=
  (a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y) + (a.z - b.z) * (a.z - b.z)

/-- Integer cell coordinates. -/
abbrev Cell := ℤ × ℤ × ℤ

/-- The cell of a point for cell edge `c`: floor of each coordinate over `c`. -/
noncomputable def cellOf (c : ℝ) (p : Vec3) : Cell :=
  (⌊p.x / c⌋, ⌊p.y / c⌋, ⌊p.z / c⌋)

/-- Two cells are adjacent when their indices differ by at most 1 on each axis
(a cell is adjacent to itself). -/
def Adjacent (a b : Cell) : Prop :=
  |a.1 - b.1| ≤ 1 ∧ |a.2.1 - b.2.1| ≤ 1 ∧ |a.2.2 - b.2.2| ≤ 1

instance (a b : Cell) : Decidable (Adjacent a b) := by
  unfold Adjacent; infer_instance

/-- The 27 offsets of the stencil: `{-1, 0, 1}³`. -/
def stencil27 : Finset Cell :=
  Finset.Icc (-1) 1 ×ˢ Finset.Icc (-1) 1 ×ˢ Finset.Icc (-1) 1

theorem card_stencil27 : stencil27.card = 27 := by decide

/-- Adjacency is exactly "the offset lies in the 27-cell stencil". -/
theorem adjacent_iff_mem_stencil27 (a b : Cell) :
    Adjacent a b ↔ b - a ∈ stencil27 := by
  obtain ⟨a1, a2, a3⟩ := a
  obtain ⟨b1, b2, b3⟩ := b
  simp only [Adjacent, stencil27, Finset.mem_product, Finset.mem_Icc, Prod.fst_sub,
    Prod.snd_sub, abs_le]
  constructor <;> rintro ⟨⟨_, _⟩, ⟨_, _⟩, ⟨_, _⟩⟩ <;> refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩⟩ <;> omega

theorem adjacent_symm {a b : Cell} (h : Adjacent a b) : Adjacent b a := by
  obtain ⟨h1, h2, h3⟩ := h
  exact ⟨by rwa [abs_sub_comm], by rwa [abs_sub_comm], by rwa [abs_sub_comm]⟩

/-- A squared distance bound bounds each coordinate difference. -/
theorem abs_sub_le_of_dist2_le {p q : Vec3} {r : ℝ} (h : dist2 p q ≤ r * r) :
    |p.x - q.x| ≤ |r| ∧ |p.y - q.y| ≤ |r| ∧ |p.z - q.z| ≤ |r| := by
  unfold dist2 at h
  have hx := mul_self_nonneg (p.x - q.x)
  have hy := mul_self_nonneg (p.y - q.y)
  have hz := mul_self_nonneg (p.z - q.z)
  refine ⟨?_, ?_, ?_⟩ <;> apply abs_le_abs_of_sq_le_sq <;> nlinarith
where
  abs_le_abs_of_sq_le_sq {a b : ℝ} (h : a ^ 2 ≤ b ^ 2) : |a| ≤ |b| :=
    sq_le_sq.mp h

/-- **3D cell soundness.** If two points are within distance `r` (squared
distance at most `r²`) and `|r| ≤ c`, their cells are adjacent. -/
theorem cell_adjacent {c r : ℝ} {p q : Vec3} (hc : 0 < c) (hrc : |r| ≤ c)
    (h : dist2 p q ≤ r * r) : Adjacent (cellOf c p) (cellOf c q) := by
  obtain ⟨hx, hy, hz⟩ := abs_sub_le_of_dist2_le h
  exact ⟨floor_div_adjacent hc (hx.trans hrc), floor_div_adjacent hc (hy.trans hrc),
    floor_div_adjacent hc (hz.trans hrc)⟩

/-- **3D cell soundness, stencil form.** Every partner within distance `r ≤ c`
lies in one of the 27 cells around the query's cell. -/
theorem mem_stencil27_of_dist2_le {c r : ℝ} {p q : Vec3} (hc : 0 < c) (hrc : |r| ≤ c)
    (h : dist2 p q ≤ r * r) : cellOf c q - cellOf c p ∈ stencil27 :=
  (adjacent_iff_mem_stencil27 _ _).mp (cell_adjacent hc hrc h)

/-- **Variable-radius cell soundness.** If a sphere's radius `ρ` is at most
`R ≤ c` in absolute value (`R` bounds all radii of the list), any point inside
the sphere (strictly or on the boundary) is in the 27-neighbourhood of the cell
of the sphere's centre. -/
theorem cell_adjacent_of_radius_le {c R ρ : ℝ} {p center : Vec3} (hc : 0 < c)
    (hR : R ≤ c) (hρ : |ρ| ≤ R) (h : dist2 p center ≤ ρ * ρ) :
    Adjacent (cellOf c center) (cellOf c p) :=
  adjacent_symm (cell_adjacent hc (hρ.trans hR) h)

end ZpocketProofs
