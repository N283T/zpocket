import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Tactic

/-!
# Mathematical Invariants of `ProbeInflate` (`zpocket inflate`)

Formalizes and proves the core elastic-network, side-chain dihedral geometry,
and thermodynamic cavitation scoring invariants of `ProbeInflate`
(`src/inflate/seeds.zig`, `src/inflate/rotamer_gate.zig`, `src/inflate/engine.zig`):

1. **Variational Minimum-Energy Directed-LRT Inflation Bound & `coop_ratio` Positivity**
   (`chiOpen_nonneg`, `chiOpen_pos_of_nonzero`, `minElasticEnergy_nonneg`,
   `minElasticEnergy_le_variational`, `minElasticEnergy_attained`,
   `coopRatio_nonneg`, `coopRatio_pos`):
   For any modal displacement `q` achieving outward radial expansion
   `dr = ∑_m proj_m q_m`, its harmonic elastic energy satisfies
   `dr² / (2 χ_open) ≤ (1/2) ∑_m λ_m q_m²`, with exact equality attained by the
   Directed-LRT minimum-energy displacement `q*_m = (dr / χ_open) * (proj_m / λ_m)`.

2. **Exact Side-Chain Dihedral Rotation Invariance**
   (`rodrigues_dot_eq`, `rodrigues_sqNorm_eq`, `dihedralRotate_distSq_eq`,
   `dihedralRotate_axis_fixed`, `dihedralRotate_distSq_to_axis_eq`):
   Rodrigues dihedral rotation around any unit bond axis `k` (`CA -> CB` for χ1,
   `CB -> Xγ` for χ2) preserves every dot product, covalent bond length, and
   bond angle identically within the rotating sidechain subtree and to axis atoms.

3. **Thermodynamic Cavitation / Cryptic Score Monotonicity & Antitonicity**
   (`cavitationScore_nonneg`, `cavitationScore_zero_of_no_gain`,
   `cavitationScore_le_gain`, `cavitationScore_mono_hydro`,
   `cavitationScore_antitone_elastic`, `cavitationScore_antitone_rotamer`,
   `cavitationScore_antitone_strain`, `cavitationScore_pos_of_favorable`):
   The coupled cavitation score is non-negative, vanishes when hydrophobic gain
   is non-positive, is monotonically non-decreasing in hydrophobic affinity/exposure
   gain, and is monotonically non-increasing (antitone) in elastic inflation energy,
   side-chain rotamer transition energy, and far-field core strain penalty.

4. **Fast-DPA Perturbation Entropy & Wall Rigidity Seam Contrast Bounds**
   (`fastDpaEntropy_nonneg`, `fastDpaEntropy_zero_of_zero_stiffening`,
   `rigidityCV_nonneg`, `rigidityCV_zero_of_uniform`):
   First-order perturbation entropy is non-negative and zero without stiffening;
   wall rigidity contrast `CV(k_i)` is non-negative and vanishes identically on
   any uniform rigid core.
-/

namespace ZpocketProofs.ProbeInflate

section DirectedLrtVariational

/-- Directed-LRT elastic opening compliance `χ_open = ∑_m (proj_m)² / λ_m`. -/
noncomputable def chiOpen {M : ℕ} (lam proj : Fin M → ℝ) : ℝ :=
  ∑ m : Fin M, (proj m) ^ 2 / lam m

theorem chiOpen_nonneg {M : ℕ} {lam proj : Fin M → ℝ}
    (hlam : ∀ m, 0 < lam m) : 0 ≤ chiOpen lam proj := by
  unfold chiOpen
  apply Finset.sum_nonneg
  intro m _
  exact div_nonneg (sq_nonneg _) (le_of_lt (hlam m))

theorem chiOpen_pos_of_nonzero {M : ℕ} {lam proj : Fin M → ℝ}
    (hlam : ∀ m, 0 < lam m) (hne : ∃ m, proj m ≠ 0) :
    0 < chiOpen lam proj := by
  rcases hne with ⟨m₀, hm₀⟩
  unfold chiOpen
  refine Finset.sum_pos' (fun m _ => div_nonneg (sq_nonneg _) (le_of_lt (hlam m))) ?_
  refine ⟨m₀, Finset.mem_univ m₀, ?_⟩
  exact div_pos (sq_pos_of_ne_zero hm₀) (hlam m₀)

/-- Harmonic elastic energy `E(q) = (1/2) ∑_m λ_m q_m²`. -/
noncomputable def modalEnergy {M : ℕ} (lam q : Fin M → ℝ) : ℝ :=
  (1 / 2 : ℝ) * ∑ m : Fin M, lam m * (q m) ^ 2

/-- Outward radial expansion `Δr(q) = ∑_m proj_m * q_m`. -/
def radialExpansion {M : ℕ} (proj q : Fin M → ℝ) : ℝ :=
  ∑ m : Fin M, proj m * q m

/-- Analytical minimum elastic inflation energy `E_min = (Δr)² / (2 χ_open)`. -/
noncomputable def minElasticEnergy (dr chi : ℝ) : ℝ :=
  dr ^ 2 / (2 * chi)

theorem minElasticEnergy_nonneg (dr : ℝ) {chi : ℝ} (hchi : 0 ≤ chi) :
    0 ≤ minElasticEnergy dr chi := by
  unfold minElasticEnergy
  exact div_nonneg (sq_nonneg dr) (by linarith)

/-- **Variational Minimum-Energy Inflation Bound**:
For ANY modal displacement `q`, the elastic energy required to achieve radial
expansion `Δr(q) = ∑_m proj_m q_m` is at least `Δr(q)² / (2 χ_open)`. -/
theorem minElasticEnergy_le_variational {M : ℕ} {lam proj q : Fin M → ℝ}
    (hlam : ∀ m, 0 < lam m) (hchi : 0 < chiOpen lam proj) :
    minElasticEnergy (radialExpansion proj q) (chiOpen lam proj) ≤ modalEnergy lam q := by
  unfold minElasticEnergy radialExpansion modalEnergy
  rw [div_le_iff₀ (by linarith)]
  -- Prove `(∑ proj_m q_m)² ≤ (∑ lam_m q_m²) * (∑ proj_m² / lam_m)` via weighted Cauchy-Schwarz.
  have hcs :
      (∑ m : Fin M, proj m * q m) ^ 2 ≤
        (∑ m : Fin M, (proj m) ^ 2 / lam m) * (∑ m : Fin M, lam m * (q m) ^ 2) := by
    have h1 := Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset (Fin M))
      (fun m => proj m / Real.sqrt (lam m))
      (fun m => Real.sqrt (lam m) * q m)
    have hlhs :
        (∑ m : Fin M, (proj m / Real.sqrt (lam m)) * (Real.sqrt (lam m) * q m)) =
          ∑ m : Fin M, proj m * q m := by
      apply Finset.sum_congr rfl
      intro m _
      have hsq : Real.sqrt (lam m) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (hlam m))
      field_simp [hsq]
    have hrhs1 :
        (∑ m : Fin M, (proj m / Real.sqrt (lam m)) ^ 2) =
          ∑ m : Fin M, (proj m) ^ 2 / lam m := by
      apply Finset.sum_congr rfl
      intro m _
      rw [div_pow, Real.sq_sqrt (le_of_lt (hlam m))]
    have hrhs2 :
        (∑ m : Fin M, (Real.sqrt (lam m) * q m) ^ 2) =
          ∑ m : Fin M, lam m * (q m) ^ 2 := by
      apply Finset.sum_congr rfl
      intro m _
      rw [mul_pow, Real.sq_sqrt (le_of_lt (hlam m))]
    rw [hlhs, hrhs1, hrhs2] at h1
    exact h1
  unfold chiOpen at *
  nlinarith

/-- Exact Directed-LRT optimal modal displacement `q*_m = (dr / χ_open) * (proj_m / lam_m)`. -/
noncomputable def optimalLrtCoords {M : ℕ} (lam proj : Fin M → ℝ) (dr : ℝ) : Fin M → ℝ :=
  fun m => (dr / chiOpen lam proj) * (proj m / lam m)

/-- Exact attainment: the Directed-LRT solution achieves exact target expansion `dr`
and attains `modalEnergy lam q* = minElasticEnergy dr (chiOpen lam proj)`. -/
theorem minElasticEnergy_attained {M : ℕ} {lam proj : Fin M → ℝ} (dr : ℝ)
    (hlam : ∀ m, 0 < lam m) (hchi : 0 < chiOpen lam proj) :
    radialExpansion proj (optimalLrtCoords lam proj dr) = dr ∧
      modalEnergy lam (optimalLrtCoords lam proj dr) = minElasticEnergy dr (chiOpen lam proj) := by
  have hchi_ne : chiOpen lam proj ≠ 0 := ne_of_gt hchi
  constructor
  · unfold radialExpansion optimalLrtCoords
    have hsum :
        (∑ m : Fin M, proj m * ((dr / chiOpen lam proj) * (proj m / lam m))) =
          (dr / chiOpen lam proj) * chiOpen lam proj := by
      unfold chiOpen
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro m _
      ring
    rw [hsum]
    field_simp [hchi_ne]
  · unfold modalEnergy optimalLrtCoords minElasticEnergy
    have hsum :
        (∑ m : Fin M, lam m * ((dr / chiOpen lam proj) * (proj m / lam m)) ^ 2) =
          (dr / chiOpen lam proj) ^ 2 * chiOpen lam proj := by
      unfold chiOpen
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro m _
      have hlm : lam m ≠ 0 := ne_of_gt (hlam m)
      field_simp [hlm]
    rw [hsum]
    field_simp [hchi_ne]

/-- Cooperative breathing ratio `coop_ratio = χ_open / self_compliance`. -/
noncomputable def coopRatio (chi_open self_comp : ℝ) : ℝ :=
  chi_open / self_comp

theorem coopRatio_nonneg {chi_open self_comp : ℝ}
    (hchi : 0 ≤ chi_open) (hself : 0 ≤ self_comp) :
    0 ≤ coopRatio chi_open self_comp :=
  div_nonneg hchi hself

theorem coopRatio_pos {chi_open self_comp : ℝ}
    (hchi : 0 < chi_open) (hself : 0 < self_comp) :
    0 < coopRatio chi_open self_comp :=
  div_pos hchi hself

end DirectedLrtVariational

section DihedralRotation

/-- Concrete 3D vector `(x, y, z)` for Rodrigues dihedral algebra. -/
structure V3 where
  x : ℝ
  y : ℝ
  z : ℝ

def v3Add (a b : V3) : V3 := ⟨a.x + b.x, a.y + b.y, a.z + b.z⟩
def v3Sub (a b : V3) : V3 := ⟨a.x - b.x, a.y - b.y, a.z - b.z⟩
def v3Scale (s : ℝ) (a : V3) : V3 := ⟨s * a.x, s * a.y, s * a.z⟩
def v3Dot (a b : V3) : ℝ := a.x * b.x + a.y * b.y + a.z * b.z
def v3Cross (a b : V3) : V3 :=
  ⟨a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x⟩
def v3SqNorm (a : V3) : ℝ := v3Dot a a

/-- Exact Rodrigues rotation of vector `v` by angle `θ` around unit axis `k`. -/
noncomputable def rodrigues (k : V3) (θ : ℝ) (v : V3) : V3 :=
  v3Add (v3Add (v3Scale (Real.cos θ) v) (v3Scale (Real.sin θ) (v3Cross k v)))
    (v3Scale ((1 - Real.cos θ) * v3Dot k v) k)

/-- Exact dihedral rotation of atom position `p` by angle `θ` around bond axis through `origin`
with unit direction `k` (directly matching `rotamer_gate.zig::rotateAroundAxis`). -/
noncomputable def dihedralRotate (origin k : V3) (θ : ℝ) (p : V3) : V3 :=
  v3Add origin (rodrigues k θ (v3Sub p origin))

/-- Rodrigues rotation preserves every 3D inner product `⟨R(u), R(v)⟩ = ⟨u, v⟩`
for any unit axis `‖k‖² = 1` (hence preserves BOTH covalent bond lengths and bond angles). -/
theorem rodrigues_dot_eq (k u v : V3) (θ : ℝ) (hk : v3SqNorm k = 1) :
    v3Dot (rodrigues k θ u) (rodrigues k θ v) = v3Dot u v := by
  simp only [rodrigues, v3Add, v3Scale, v3Cross, v3Dot, v3SqNorm] at *
  have hsc : Real.sin θ ^ 2 + Real.cos θ ^ 2 = 1 := Real.sin_sq_add_cos_sq θ
  have h1 :
      (Real.cos θ * u.x + Real.sin θ * (k.y * u.z - k.z * u.y) +
          (1 - Real.cos θ) * (k.x * u.x + k.y * u.y + k.z * u.z) * k.x) *
        (Real.cos θ * v.x + Real.sin θ * (k.y * v.z - k.z * v.y) +
          (1 - Real.cos θ) * (k.x * v.x + k.y * v.y + k.z * v.z) * k.x) +
      (Real.cos θ * u.y + Real.sin θ * (k.z * u.x - k.x * u.z) +
          (1 - Real.cos θ) * (k.x * u.x + k.y * u.y + k.z * u.z) * k.y) *
        (Real.cos θ * v.y + Real.sin θ * (k.z * v.x - k.x * v.z) +
          (1 - Real.cos θ) * (k.x * v.x + k.y * v.y + k.z * v.z) * k.y) +
      (Real.cos θ * u.z + Real.sin θ * (k.x * u.y - k.y * u.x) +
          (1 - Real.cos θ) * (k.x * u.x + k.y * u.y + k.z * u.z) * k.z) *
        (Real.cos θ * v.z + Real.sin θ * (k.x * v.y - k.y * v.x) +
          (1 - Real.cos θ) * (k.x * v.x + k.y * v.y + k.z * v.z) * k.z) -
      (u.x * v.x + u.y * v.y + u.z * v.z) =
      (Real.sin θ ^ 2 + Real.cos θ ^ 2 - 1) * (u.x * v.x + u.y * v.y + u.z * v.z) +
      (k.x * k.x + k.y * k.y + k.z * k.z - 1) *
        (Real.sin θ ^ 2 * (u.x * v.x + u.y * v.y + u.z * v.z) +
          (1 - Real.cos θ) ^ 2 * (k.x * u.x + k.y * u.y + k.z * u.z) *
            (k.x * v.x + k.y * v.y + k.z * v.z)) +
      (1 - (Real.sin θ ^ 2 + Real.cos θ ^ 2)) *
        (k.x * u.x + k.y * u.y + k.z * u.z) * (k.x * v.x + k.y * v.y + k.z * v.z) := by
    ring
  rw [hsc, hk] at h1
  linarith

theorem rodrigues_sqNorm_eq (k v : V3) (θ : ℝ) (hk : v3SqNorm k = 1) :
    v3SqNorm (rodrigues k θ v) = v3SqNorm v :=
  rodrigues_dot_eq k v v θ hk

/-- Exact covalent bond-length preservation between any two sidechain atoms rotated
about bond axis `(origin, k)`. -/
theorem dihedralRotate_distSq_eq (origin k p q : V3) (θ : ℝ) (hk : v3SqNorm k = 1) :
    v3SqNorm (v3Sub (dihedralRotate origin k θ p) (dihedralRotate origin k θ q)) =
      v3SqNorm (v3Sub p q) := by
  have hsub :
      v3Sub (dihedralRotate origin k θ p) (dihedralRotate origin k θ q) =
        rodrigues k θ (v3Sub p q) := by
    unfold dihedralRotate rodrigues v3Add v3Sub v3Scale v3Cross v3Dot
    congr 1 <;> ring
  rw [hsub]
  exact rodrigues_sqNorm_eq k (v3Sub p q) θ hk

/-- Every point on the rotation axis `origin + t * k` (e.g., `CA` and `CB` for χ1,
or `CB` and `Xγ` for χ2) is a fixed point of `dihedralRotate`. -/
theorem dihedralRotate_axis_fixed (origin k : V3) (t θ : ℝ) (hk : v3SqNorm k = 1) :
    dihedralRotate origin k θ (v3Add origin (v3Scale t k)) = v3Add origin (v3Scale t k) := by
  simp only [dihedralRotate, rodrigues, v3Add, v3Sub, v3Scale, v3Cross, v3Dot, v3SqNorm] at *
  congr 1
  · have h :
        origin.x + (Real.cos θ * (origin.x + t * k.x - origin.x) +
          Real.sin θ * (k.y * (origin.z + t * k.z - origin.z) - k.z * (origin.y + t * k.y - origin.y)) +
          (1 - Real.cos θ) * (k.x * (origin.x + t * k.x - origin.x) + k.y * (origin.y + t * k.y - origin.y) +
            k.z * (origin.z + t * k.z - origin.z)) * k.x) -
        (origin.x + t * k.x) =
        (1 - Real.cos θ) * t * k.x * (k.x * k.x + k.y * k.y + k.z * k.z - 1) := by ring
    rw [hk] at h
    linarith
  · have h :
        origin.y + (Real.cos θ * (origin.y + t * k.y - origin.y) +
          Real.sin θ * (k.z * (origin.x + t * k.x - origin.x) - k.x * (origin.z + t * k.z - origin.z)) +
          (1 - Real.cos θ) * (k.x * (origin.x + t * k.x - origin.x) + k.y * (origin.y + t * k.y - origin.y) +
            k.z * (origin.z + t * k.z - origin.z)) * k.y) -
        (origin.y + t * k.y) =
        (1 - Real.cos θ) * t * k.y * (k.x * k.x + k.y * k.y + k.z * k.z - 1) := by ring
    rw [hk] at h
    linarith
  · have h :
        origin.z + (Real.cos θ * (origin.z + t * k.z - origin.z) +
          Real.sin θ * (k.x * (origin.y + t * k.y - origin.y) - k.y * (origin.x + t * k.x - origin.x)) +
          (1 - Real.cos θ) * (k.x * (origin.x + t * k.x - origin.x) + k.y * (origin.y + t * k.y - origin.y) +
            k.z * (origin.z + t * k.z - origin.z)) * k.z) -
        (origin.z + t * k.z) =
        (1 - Real.cos θ) * t * k.z * (k.x * k.x + k.y * k.y + k.z * k.z - 1) := by ring
    rw [hk] at h
    linarith

/-- Covalent bond lengths between any rotating sidechain atom `p` and any fixed axis atom
`origin + t * k` (such as `CB-CG` or `CG-CD1`) are preserved identically. -/
theorem dihedralRotate_distSq_to_axis_eq (origin k p : V3) (t θ : ℝ) (hk : v3SqNorm k = 1) :
    v3SqNorm (v3Sub (dihedralRotate origin k θ p) (v3Add origin (v3Scale t k))) =
      v3SqNorm (v3Sub p (v3Add origin (v3Scale t k))) := by
  have hfix := dihedralRotate_axis_fixed origin k t θ hk
  calc
    v3SqNorm (v3Sub (dihedralRotate origin k θ p) (v3Add origin (v3Scale t k)))
        = v3SqNorm (v3Sub (dihedralRotate origin k θ p)
            (dihedralRotate origin k θ (v3Add origin (v3Scale t k)))) := by rw [hfix]
    _ = v3SqNorm (v3Sub p (v3Add origin (v3Scale t k))) :=
        dihedralRotate_distSq_eq origin k p (v3Add origin (v3Scale t k)) θ hk

end DihedralRotation

section ThermodynamicCavitationScore

/-- Core thermodynamic cavitation score combining post-inflation hydrophobic gain `h_gain`
against Boltzmann barriers for elastic inflation energy `e_elastic`, sidechain rotamer
cost `e_rot`, and far-field core strain penalty `strain_pen`. -/
noncomputable def cavitationScore
    (h_gain e_elastic e_rot strain_pen beta_e beta_r beta_s : ℝ) : ℝ :=
  max 0 h_gain *
    Real.exp (-(beta_e * max 0 e_elastic + beta_r * max 0 e_rot + beta_s * max 0 strain_pen))

theorem cavitationScore_nonneg (h_gain e_el e_rot strain beta_e beta_r beta_s : ℝ) :
    0 ≤ cavitationScore h_gain e_el e_rot strain beta_e beta_r beta_s := by
  unfold cavitationScore
  exact mul_nonneg (le_max_left 0 h_gain) (le_of_lt (Real.exp_pos _))

theorem cavitationScore_zero_of_no_gain {h_gain : ℝ} (hh : h_gain ≤ 0)
    (e_el e_rot strain beta_e beta_r beta_s : ℝ) :
    cavitationScore h_gain e_el e_rot strain beta_e beta_r beta_s = 0 := by
  unfold cavitationScore
  rw [max_eq_left hh, zero_mul]

theorem cavitationScore_le_gain (h_gain e_el e_rot strain : ℝ)
    {beta_e beta_r beta_s : ℝ} (hbe : 0 ≤ beta_e) (hbr : 0 ≤ beta_r) (hbs : 0 ≤ beta_s) :
    cavitationScore h_gain e_el e_rot strain beta_e beta_r beta_s ≤ max 0 h_gain := by
  unfold cavitationScore
  have hexp : Real.exp
      (-(beta_e * max 0 e_el + beta_r * max 0 e_rot + beta_s * max 0 strain)) ≤ 1 := by
    rw [Real.exp_le_one_iff]
    have h1 : 0 ≤ beta_e * max 0 e_el := mul_nonneg hbe (le_max_left 0 e_el)
    have h2 : 0 ≤ beta_r * max 0 e_rot := mul_nonneg hbr (le_max_left 0 e_rot)
    have h3 : 0 ≤ beta_s * max 0 strain := mul_nonneg hbs (le_max_left 0 strain)
    linarith
  have hg : 0 ≤ max 0 h_gain := le_max_left 0 h_gain
  nlinarith

theorem cavitationScore_mono_hydro {h₁ h₂ : ℝ} (hh : h₁ ≤ h₂)
    (e_el e_rot strain beta_e beta_r beta_s : ℝ) :
    cavitationScore h₁ e_el e_rot strain beta_e beta_r beta_s ≤
      cavitationScore h₂ e_el e_rot strain beta_e beta_r beta_s := by
  unfold cavitationScore
  exact mul_le_mul_of_nonneg_right (max_le_max_left 0 hh) (le_of_lt (Real.exp_pos _))

theorem cavitationScore_antitone_elastic (h_gain : ℝ) {e₁ e₂ : ℝ} (he : e₁ ≤ e₂)
    (e_rot strain : ℝ) {beta_e : ℝ} (hbe : 0 ≤ beta_e) (beta_r beta_s : ℝ) :
    cavitationScore h_gain e₂ e_rot strain beta_e beta_r beta_s ≤
      cavitationScore h_gain e₁ e_rot strain beta_e beta_r beta_s := by
  unfold cavitationScore
  apply mul_le_mul_of_nonneg_left _ (le_max_left 0 h_gain)
  apply Real.exp_le_exp.mpr
  have hm : max 0 e₁ ≤ max 0 e₂ := max_le_max_left 0 he
  nlinarith

theorem cavitationScore_antitone_rotamer (h_gain e_el : ℝ) {r₁ r₂ : ℝ} (hr : r₁ ≤ r₂)
    (strain beta_e : ℝ) {beta_r : ℝ} (hbr : 0 ≤ beta_r) (beta_s : ℝ) :
    cavitationScore h_gain e_el r₂ strain beta_e beta_r beta_s ≤
      cavitationScore h_gain e_el r₁ strain beta_e beta_r beta_s := by
  unfold cavitationScore
  apply mul_le_mul_of_nonneg_left _ (le_max_left 0 h_gain)
  apply Real.exp_le_exp.mpr
  have hm : max 0 r₁ ≤ max 0 r₂ := max_le_max_left 0 hr
  nlinarith

theorem cavitationScore_antitone_strain (h_gain e_el e_rot : ℝ) {s₁ s₂ : ℝ} (hs : s₁ ≤ s₂)
    (beta_e beta_r : ℝ) {beta_s : ℝ} (hbs : 0 ≤ beta_s) :
    cavitationScore h_gain e_el e_rot s₂ beta_e beta_r beta_s ≤
      cavitationScore h_gain e_el e_rot s₁ beta_e beta_r beta_s := by
  unfold cavitationScore
  apply mul_le_mul_of_nonneg_left _ (le_max_left 0 h_gain)
  apply Real.exp_le_exp.mpr
  have hm : max 0 s₁ ≤ max 0 s₂ := max_le_max_left 0 hs
  nlinarith

theorem cavitationScore_pos_of_favorable {h_gain : ℝ} (hh : 0 < h_gain)
    (e_el e_rot strain beta_e beta_r beta_s : ℝ) :
    0 < cavitationScore h_gain e_el e_rot strain beta_e beta_r beta_s := by
  unfold cavitationScore
  have hm : 0 < max 0 h_gain := lt_of_lt_of_le hh (le_max_right 0 h_gain)
  exact mul_pos hm (Real.exp_pos _)

end ThermodynamicCavitationScore

section MechanicsObservables

/-- First-order Fast-DPA perturbation entropy `D = (1/2) ∑_m ln(1 + Δλ_m / λ_m)`. -/
noncomputable def fastDpaEntropy {M : ℕ} (lam dlam : Fin M → ℝ) : ℝ :=
  (1 / 2 : ℝ) * ∑ m : Fin M, Real.log (1 + dlam m / lam m)

theorem fastDpaEntropy_nonneg {M : ℕ} {lam dlam : Fin M → ℝ}
    (hlam : ∀ m, 0 < lam m) (hdlam : ∀ m, 0 ≤ dlam m) :
    0 ≤ fastDpaEntropy lam dlam := by
  unfold fastDpaEntropy
  apply mul_nonneg (by norm_num)
  apply Finset.sum_nonneg
  intro m _
  apply Real.log_nonneg
  have hdiv : 0 ≤ dlam m / lam m := div_nonneg (hdlam m) (le_of_lt (hlam m))
  linarith

theorem fastDpaEntropy_zero_of_zero_stiffening {M : ℕ} (lam : Fin M → ℝ) :
    fastDpaEntropy lam (fun _ => 0) = 0 := by
  simp [fastDpaEntropy]

/-- Wall rigidity contrast `CV(k_i) = √((1/n) ∑ (k_i - k̄)²) / k̄`. -/
noncomputable def rigidityCV {n : ℕ} (k : Fin n → ℝ) : ℝ :=
  let mean := (∑ i : Fin n, k i) / (n : ℝ)
  let variance := (∑ i : Fin n, (k i - mean) ^ 2) / (n : ℝ)
  Real.sqrt variance / mean

theorem rigidityCV_nonneg {n : ℕ} {k : Fin n → ℝ} (hk : ∀ i, 0 ≤ k i) :
    0 ≤ rigidityCV k := by
  unfold rigidityCV
  apply div_nonneg (Real.sqrt_nonneg _)
  apply div_nonneg
  · exact Finset.sum_nonneg (fun i _ => hk i)
  · exact Nat.cast_nonneg n

theorem rigidityCV_zero_of_uniform {n : ℕ} [NeZero n] (c : ℝ) :
    rigidityCV (fun _ : Fin n => c) = 0 := by
  unfold rigidityCV
  dsimp only
  have hn : (n : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne n)
  have hmean : (∑ _i : Fin n, c) / (n : ℝ) = c := by
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    field_simp [hn]
  rw [hmean]
  simp only [sub_self, sq, mul_zero, Finset.sum_const_zero, zero_div, Real.sqrt_zero, zero_div]

/-- Calibrated logistic probability `σ(z) = 1 / (1 + exp(-z))` matching `engine.zig::logisticSigmoid`. -/
noncomputable def logisticSigmoid (z : ℝ) : ℝ :=
  1 / (1 + Real.exp (-z))

theorem logisticSigmoid_pos (z : ℝ) : 0 < logisticSigmoid z := by
  unfold logisticSigmoid
  exact div_pos one_pos (by linarith [Real.exp_pos (-z)])

theorem logisticSigmoid_lt_one (z : ℝ) : logisticSigmoid z < 1 := by
  unfold logisticSigmoid
  rw [div_lt_one (by linarith [Real.exp_pos (-z)])]
  linarith [Real.exp_pos (-z)]

theorem logisticSigmoid_mono {z₁ z₂ : ℝ} (hz : z₁ ≤ z₂) :
    logisticSigmoid z₁ ≤ logisticSigmoid z₂ := by
  unfold logisticSigmoid
  have hpos₁ : 0 < 1 + Real.exp (-z₁) := by linarith [Real.exp_pos (-z₁)]
  have hpos₂ : 0 < 1 + Real.exp (-z₂) := by linarith [Real.exp_pos (-z₂)]
  have hexp : Real.exp (-z₂) ≤ Real.exp (-z₁) := Real.exp_le_exp.mpr (by linarith)
  exact one_div_le_one_div_of_le hpos₂ (by linarith)

end MechanicsObservables

end ZpocketProofs.ProbeInflate
