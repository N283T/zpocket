import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Data.Finset.Card
import Mathlib.Data.Matrix.Basic
import Mathlib.Tactic

/-!
# Mathematical Invariants of `DynPocket` (`zpocket dyn`)

Formalizes and proves the core geometric, thermodynamic, allosteric, and
scoring invariants of the NMA-Driven Dynamic, Cryptic & Allosteric Pocket
Engine (`src/dyn/ensemble.zig`, `src/dyn/tracker.zig`, `src/dyn/cryptic.zig`):

1. **Rigid-Residue All-Atom Lifting Bond-Length Invariance**
   (`rigidLift_dist_eq`, `orthMatrix_sqNorm_sub_eq`):
   Applying any orthogonal rotation `R` (`Rᵀ R = I`) and translation `c'` to all
   atoms in a residue preserves every intra-residue inter-atomic distance
   identically.

2. **Harmonic Energy & Boltzmann Weight Invariants**
   (`harmonicEnergy_nonneg`, `harmonicEnergy_zero`, `boltzmannWeight_pos`,
   `boltzmannWeight_le_one`, `boltzmannWeight_antitone`, `partitionZ_pos`,
   `boltzmannOpenProb_nonneg`, `boltzmannOpenProb_le_one`,
   `boltzmannOpenProb_univ_eq_one`, `boltzmannOpenProb_empty_eq_zero`):
   Exact harmonic mode energy is non-negative and zero at apo (`q = 0`);
   Boltzmann weights are strictly positive, at most `1`, and antitone in energy;
   Boltzmann-weighted openness probabilities lie in `[0, 1]` and normalize to `1`.

3. **Linear Response Theory (PRS) Symmetry & Positive Semidefiniteness**
   (`greens_symm`, `greens_psd`, `prsCoupling_nonneg`, `prsCoupling_symm`,
   `pocketCoupling_nonneg`, `pocketCoupling_symm`):
   The truncated modal Green's function `G = ∑ (1/λ_m) u_m u_mᵀ` is symmetric
   and positive semidefinite; the isotropic Frobenius response `R_{ij} = ‖G_{ij}‖_F`
   and pocket-to-pocket coupling `R(A, B)` are non-negative and strictly symmetric.

4. **Crypticity Score Invariants**
   (`volGainFactor_nonneg`, `volGainFactor_le_one`, `crypticScore_nonneg`,
   `crypticScore_zero_of_static_vol`, `crypticScore_zero_of_static_score`,
   `crypticScore_le_bound`, `crypticScore_le_one`, `crypticScore_mono_p_open`,
   `crypticScore_pos_of_opening`):
   The dimensionless `cryptic_score` is non-negative, vanishes identically on any
   static or non-expanding pocket, is bounded by `M²` (and by `1` for calibrated
   `[0, 1]` scores), is monotone in Boltzmann openness, and is strictly positive
   on any thermally accessible de novo opening.
-/

namespace ZpocketProofs.DynPocket

section RigidLifting

variable {E : Type*} [SeminormedAddCommGroup E] [NormedSpace ℝ E]

/-- Rigid-residue atom lift `x ↦ c' + R (x - c)` for an arbitrary linear isometry `R`. -/
def rigidLift (R : E →ₗᵢ[ℝ] E) (c c' x : E) : E :=
  c' + R (x - c)

/-- Exact intra-residue covalent bond-length invariance under rigid-residue lifting. -/
theorem rigidLift_dist_eq (R : E →ₗᵢ[ℝ] E) (c c' x y : E) :
    dist (rigidLift R c c' x) (rigidLift R c c' y) = dist x y := by
  simp only [rigidLift, dist_eq_norm]
  have hsub : c' + R (x - c) - (c' + R (y - c)) = R (x - y) := by
    calc
      c' + R (x - c) - (c' + R (y - c)) = R (x - c) - R (y - c) := by abel
      _ = R ((x - c) - (y - c)) := (map_sub R (x - c) (y - c)).symm
      _ = R (x - y) := by congr 1; abel
  rw [hsub, R.norm_map]

/-- Concrete 3D squared Euclidean norm `∑ i, v i ^ 2`. -/
def sqNorm3 (v : Fin 3 → ℝ) : ℝ :=
  ∑ i : Fin 3, (v i) ^ 2

/-- Concrete 3×3 matrix orthogonal invariance: if `Rᵀ * R = 1`, then
`‖R (x - y)‖² = ‖x - y‖²`, directly matching the `Mat3` Rodrigues lift in Zig. -/
theorem orthMatrix_sqNorm_sub_eq (R : Matrix (Fin 3) (Fin 3) ℝ)
    (hR : R.transpose * R = 1) (c c' x y : Fin 3 → ℝ) :
    sqNorm3 (fun i => (c' i + R.mulVec (x - c) i) - (c' i + R.mulVec (y - c) i)) =
      sqNorm3 (x - y) := by
  have hdiff :
      (fun i => (c' i + R.mulVec (x - c) i) - (c' i + R.mulVec (y - c) i)) =
        R.mulVec (x - y) := by
    ext i
    have h1 : R.mulVec (x - c) i - R.mulVec (y - c) i = R.mulVec ((x - c) - (y - c)) i :=
      (congrFun (Matrix.mulVec_sub R (x - c) (y - c)) i).symm
    have h2 : (x - c) - (y - c) = x - y := by
      ext j
      simp [Pi.sub_apply]
    linarith [h1, congrArg (fun v => R.mulVec v i) h2]
  rw [hdiff]
  unfold sqNorm3
  have hdot : ∑ i : Fin 3, (R.mulVec (x - y) i) ^ 2 =
      dotProduct (R.mulVec (x - y)) (R.mulVec (x - y)) := by
    simp [dotProduct, sq]
  rw [hdot, Matrix.dotProduct_mulVec, Matrix.vecMul_mulVec, hR, Matrix.vecMul_one]
  simp [dotProduct, sq]

end RigidLifting

section Boltzmann

/-- Exact harmonic normal-mode energy `E = (1/2) * ∑_m λ_m q_m²`. -/
noncomputable def harmonicEnergy {K : ℕ} (lam q : Fin K → ℝ) : ℝ :=
  (1 / 2 : ℝ) * ∑ m : Fin K, lam m * (q m) ^ 2

theorem harmonicEnergy_nonneg {K : ℕ} {lam q : Fin K → ℝ}
    (hlam : ∀ m, 0 ≤ lam m) : 0 ≤ harmonicEnergy lam q := by
  unfold harmonicEnergy
  apply mul_nonneg (by norm_num)
  apply Finset.sum_nonneg
  intro m _
  exact mul_nonneg (hlam m) (sq_nonneg (q m))

theorem harmonicEnergy_zero {K : ℕ} (lam : Fin K → ℝ) :
    harmonicEnergy lam (fun _ => 0) = 0 := by
  simp [harmonicEnergy]

/-- Unnormalized Boltzmann weight `w = exp(-β E)`. -/
noncomputable def boltzmannWeight (beta E : ℝ) : ℝ :=
  Real.exp (-beta * E)

theorem boltzmannWeight_pos (beta E : ℝ) : 0 < boltzmannWeight beta E :=
  Real.exp_pos _

theorem boltzmannWeight_le_one {beta E : ℝ} (hbeta : 0 ≤ beta) (hE : 0 ≤ E) :
    boltzmannWeight beta E ≤ 1 := by
  unfold boltzmannWeight
  rw [Real.exp_le_one_iff]
  nlinarith

theorem boltzmannWeight_antitone {beta E₁ E₂ : ℝ} (hbeta : 0 ≤ beta) (hle : E₁ ≤ E₂) :
    boltzmannWeight beta E₂ ≤ boltzmannWeight beta E₁ := by
  unfold boltzmannWeight
  apply Real.exp_le_exp.mpr
  nlinarith

/-- Ensemble partition function `Z = ∑_f w_f`. -/
def partitionZ {F : ℕ} (w : Fin F → ℝ) : ℝ :=
  ∑ f : Fin F, w f

theorem partitionZ_pos {F : ℕ} [NeZero F] {w : Fin F → ℝ} (hw : ∀ f, 0 < w f) :
    0 < partitionZ w := by
  unfold partitionZ
  exact Finset.sum_pos (fun f _ => hw f) Finset.univ_nonempty

/-- Boltzmann-weighted openness probability over a subset of frames. -/
noncomputable def boltzmannOpenProb {F : ℕ} (openFrames : Finset (Fin F)) (w : Fin F → ℝ) : ℝ :=
  (∑ f ∈ openFrames, w f) / partitionZ w

theorem boltzmannOpenProb_nonneg {F : ℕ} [NeZero F] (openFrames : Finset (Fin F))
    {w : Fin F → ℝ} (hw : ∀ f, 0 < w f) :
    0 ≤ boltzmannOpenProb openFrames w := by
  unfold boltzmannOpenProb
  apply div_nonneg
  · exact Finset.sum_nonneg (fun f _ => le_of_lt (hw f))
  · exact le_of_lt (partitionZ_pos hw)

theorem boltzmannOpenProb_le_one {F : ℕ} [NeZero F] (openFrames : Finset (Fin F))
    {w : Fin F → ℝ} (hw : ∀ f, 0 < w f) :
    boltzmannOpenProb openFrames w ≤ 1 := by
  unfold boltzmannOpenProb
  have hZ : 0 < partitionZ w := partitionZ_pos hw
  rw [div_le_one hZ]
  unfold partitionZ
  exact Finset.sum_le_univ_sum_of_nonneg (fun f => le_of_lt (hw f))

theorem boltzmannOpenProb_univ_eq_one {F : ℕ} [NeZero F]
    {w : Fin F → ℝ} (hw : ∀ f, 0 < w f) :
    boltzmannOpenProb Finset.univ w = 1 := by
  unfold boltzmannOpenProb partitionZ
  exact div_self (ne_of_gt (partitionZ_pos hw))

theorem boltzmannOpenProb_empty_eq_zero {F : ℕ} (w : Fin F → ℝ) :
    boltzmannOpenProb ∅ w = 0 := by
  simp [boltzmannOpenProb]

end Boltzmann

section PrsAllostery

/-- Truncated modal Green's function (LRT covariance matrix)
`G((i,a), (j,b)) = ∑_m invLam(m) * u(m,i,a) * u(m,j,b)`. -/
def greensEntry {M N : ℕ} (invLam : Fin M → ℝ) (u : Fin M → Fin N → Fin 3 → ℝ)
    (p q : Fin N × Fin 3) : ℝ :=
  ∑ m : Fin M, invLam m * u m p.1 p.2 * u m q.1 q.2

/-- Exact symmetry of the LRT Green's function: `G(p, q) = G(q, p)`. -/
theorem greens_symm {M N : ℕ} (invLam : Fin M → ℝ) (u : Fin M → Fin N → Fin 3 → ℝ)
    (p q : Fin N × Fin 3) :
    greensEntry invLam u p q = greensEntry invLam u q p := by
  unfold greensEntry
  apply Finset.sum_congr rfl
  intro m _
  ring

/-- Positive semidefiniteness of the LRT Green's function: `fᵀ G f ≥ 0` for all force
vectors `f` whenever mode weights `invLam m ≥ 0`. -/
theorem greens_psd {M N : ℕ} {invLam : Fin M → ℝ} (hinv : ∀ m, 0 ≤ invLam m)
    (u : Fin M → Fin N → Fin 3 → ℝ) (f : Fin N × Fin 3 → ℝ) :
    0 ≤ ∑ p : Fin N × Fin 3, ∑ q : Fin N × Fin 3, f p * greensEntry invLam u p q * f q := by
  have hrewrite :
      ∑ p : Fin N × Fin 3, ∑ q : Fin N × Fin 3, f p * greensEntry invLam u p q * f q =
        ∑ m : Fin M, invLam m * (∑ p : Fin N × Fin 3, f p * u m p.1 p.2) ^ 2 := by
    simp only [greensEntry, Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm]
    have hswap :
        ∀ p : Fin N × Fin 3,
          (∑ q : Fin N × Fin 3, ∑ m : Fin M, f p * (invLam m * u m p.1 p.2 * u m q.1 q.2) * f q) =
            ∑ m : Fin M, ∑ q : Fin N × Fin 3, f p * (invLam m * u m p.1 p.2 * u m q.1 q.2) * f q :=
      fun _ => Finset.sum_comm
    calc
      ∑ q : Fin N × Fin 3, ∑ p : Fin N × Fin 3,
          ∑ m : Fin M, f p * (invLam m * u m p.1 p.2 * u m q.1 q.2) * f q
          = ∑ p : Fin N × Fin 3, ∑ q : Fin N × Fin 3,
              ∑ m : Fin M, f p * (invLam m * u m p.1 p.2 * u m q.1 q.2) * f q := Finset.sum_comm
      _ = ∑ p : Fin N × Fin 3, ∑ m : Fin M, ∑ q : Fin N × Fin 3,
            f p * (invLam m * u m p.1 p.2 * u m q.1 q.2) * f q :=
          Finset.sum_congr rfl (fun p _ => hswap p)
      _ = ∑ m : Fin M, ∑ p : Fin N × Fin 3, ∑ q : Fin N × Fin 3,
            f p * (invLam m * u m p.1 p.2 * u m q.1 q.2) * f q := Finset.sum_comm
      _ = ∑ m : Fin M, invLam m * (∑ p : Fin N × Fin 3, f p * u m p.1 p.2) ^ 2 := by
          apply Finset.sum_congr rfl
          intro m _
          rw [sq, Finset.sum_mul]
          simp only [Finset.mul_sum]
          apply Finset.sum_congr rfl
          intro p _
          apply Finset.sum_congr rfl
          intro q _
          ring
  rw [hrewrite]
  apply Finset.sum_nonneg
  intro m _
  exact mul_nonneg (hinv m) (sq_nonneg _)

/-- Isotropic Frobenius-norm PRS coupling between residues `i` and `j`:
`R_{ij} = ‖G_{ij}‖_F = √(∑_{a,b} G((i,a),(j,b))²)`. -/
noncomputable def prsCoupling {M N : ℕ} (invLam : Fin M → ℝ) (u : Fin M → Fin N → Fin 3 → ℝ)
    (i j : Fin N) : ℝ :=
  Real.sqrt (∑ a : Fin 3, ∑ b : Fin 3, (greensEntry invLam u (i, a) (j, b)) ^ 2)

theorem prsCoupling_nonneg {M N : ℕ} (invLam : Fin M → ℝ) (u : Fin M → Fin N → Fin 3 → ℝ)
    (i j : Fin N) : 0 ≤ prsCoupling invLam u i j :=
  Real.sqrt_nonneg _

theorem prsCoupling_symm {M N : ℕ} (invLam : Fin M → ℝ) (u : Fin M → Fin N → Fin 3 → ℝ)
    (i j : Fin N) : prsCoupling invLam u i j = prsCoupling invLam u j i := by
  unfold prsCoupling
  congr 1
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro b _
  apply Finset.sum_congr rfl
  intro a _
  rw [greens_symm]

/-- Mean LRT allosteric coupling between two pocket lining-residue sets `A` and `B`. -/
noncomputable def pocketCoupling {M N : ℕ} (invLam : Fin M → ℝ) (u : Fin M → Fin N → Fin 3 → ℝ)
    (A B : Finset (Fin N)) : ℝ :=
  (∑ i ∈ A, ∑ j ∈ B, prsCoupling invLam u i j) / ((A.card : ℝ) * (B.card : ℝ))

theorem pocketCoupling_nonneg {M N : ℕ} (invLam : Fin M → ℝ) (u : Fin M → Fin N → Fin 3 → ℝ)
    (A B : Finset (Fin N)) : 0 ≤ pocketCoupling invLam u A B := by
  unfold pocketCoupling
  apply div_nonneg
  · apply Finset.sum_nonneg
    intro i _
    apply Finset.sum_nonneg
    intro j _
    exact prsCoupling_nonneg invLam u i j
  · exact mul_nonneg (Nat.cast_nonneg _) (Nat.cast_nonneg _)

theorem pocketCoupling_symm {M N : ℕ} (invLam : Fin M → ℝ) (u : Fin M → Fin N → Fin 3 → ℝ)
    (A B : Finset (Fin N)) : pocketCoupling invLam u A B = pocketCoupling invLam u B A := by
  unfold pocketCoupling
  rw [mul_comm (A.card : ℝ) (B.card : ℝ)]
  congr 1
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j _
  apply Finset.sum_congr rfl
  intro i _
  exact prsCoupling_symm invLam u i j

end PrsAllostery

section CrypticScore

/-- Dimensionless volume opening gain factor `max(0, v_max⁺ - v_apo⁺) / (v_max⁺ + v_ref)`. -/
noncomputable def volGainFactor (v_apo v_max v_ref : ℝ) : ℝ :=
  max 0 (max 0 v_max - max 0 v_apo) / (max 0 v_max + v_ref)

/-- Principled dimensionless crypticity score matching `src/dyn/cryptic.zig::computeCrypticScore`. -/
noncomputable def crypticScore (p_open s_apo s_max v_apo v_max v_ref : ℝ) : ℝ :=
  p_open * max 0 s_max * max 0 (max 0 s_max - max 0 s_apo) * volGainFactor v_apo v_max v_ref

theorem volGainFactor_nonneg (v_apo v_max : ℝ) {v_ref : ℝ} (href : 0 < v_ref) :
    0 ≤ volGainFactor v_apo v_max v_ref := by
  unfold volGainFactor
  apply div_nonneg (le_max_left 0 _)
  have hv : 0 ≤ max 0 v_max := le_max_left 0 v_max
  linarith

theorem volGainFactor_le_one (v_apo v_max : ℝ) {v_ref : ℝ} (href : 0 < v_ref) :
    volGainFactor v_apo v_max v_ref ≤ 1 := by
  unfold volGainFactor
  have hv : 0 ≤ max 0 v_max := le_max_left 0 v_max
  have hden : 0 < max 0 v_max + v_ref := by linarith
  rw [div_le_one hden]
  have ha : 0 ≤ max 0 v_apo := le_max_left 0 v_apo
  apply max_le
  · linarith
  · linarith

theorem crypticScore_nonneg {p_open : ℝ} (hp : 0 ≤ p_open)
    (s_apo s_max v_apo v_max : ℝ) {v_ref : ℝ} (href : 0 < v_ref) :
    0 ≤ crypticScore p_open s_apo s_max v_apo v_max v_ref := by
  unfold crypticScore
  apply mul_nonneg
  · apply mul_nonneg
    · exact mul_nonneg hp (le_max_left 0 s_max)
    · exact le_max_left 0 _
  · exact volGainFactor_nonneg v_apo v_max href

/-- Zero-on-static (volume): if the pocket does not expand (`v_max ≤ v_apo`),
`crypticScore = 0`. -/
theorem crypticScore_zero_of_static_vol (p_open s_apo s_max : ℝ) {v_apo v_max : ℝ}
    (hle : v_max ≤ v_apo) (v_ref : ℝ) :
    crypticScore p_open s_apo s_max v_apo v_max v_ref = 0 := by
  unfold crypticScore volGainFactor
  have h1 : max 0 v_max ≤ max 0 v_apo := max_le_max_left 0 hle
  have h2 : max 0 (max 0 v_max - max 0 v_apo) = 0 := max_eq_left (by linarith)
  simp [h2]

/-- Zero-on-static (score): if the pocket score does not increase (`s_max ≤ s_apo`),
`crypticScore = 0`. -/
theorem crypticScore_zero_of_static_score (p_open : ℝ) {s_apo s_max : ℝ}
    (hle : s_max ≤ s_apo) (v_apo v_max v_ref : ℝ) :
    crypticScore p_open s_apo s_max v_apo v_max v_ref = 0 := by
  unfold crypticScore
  have h1 : max 0 s_max ≤ max 0 s_apo := max_le_max_left 0 hle
  have h2 : max 0 (max 0 s_max - max 0 s_apo) = 0 := max_eq_left (by linarith)
  simp [h2]

/-- Uniform upper bound: when `p_open ∈ [0, 1]` and `s_max ≤ M` (`M ≥ 0`),
`crypticScore ≤ M²`. -/
theorem crypticScore_le_bound {p_open s_apo s_max M : ℝ}
    (hp0 : 0 ≤ p_open) (hp1 : p_open ≤ 1) (hM : 0 ≤ M) (hs : s_max ≤ M)
    (v_apo v_max : ℝ) {v_ref : ℝ} (href : 0 < v_ref) :
    crypticScore p_open s_apo s_max v_apo v_max v_ref ≤ M ^ 2 := by
  unfold crypticScore
  have hsmax0 : 0 ≤ max 0 s_max := le_max_left 0 s_max
  have hsmaxM : max 0 s_max ≤ M := max_le hM hs
  have hgain0 : 0 ≤ max 0 (max 0 s_max - max 0 s_apo) := le_max_left 0 _
  have hgainM : max 0 (max 0 s_max - max 0 s_apo) ≤ M := by
    have ha : 0 ≤ max 0 s_apo := le_max_left 0 s_apo
    apply max_le hM
    linarith
  have hv0 : 0 ≤ volGainFactor v_apo v_max v_ref := volGainFactor_nonneg v_apo v_max href
  have hv1 : volGainFactor v_apo v_max v_ref ≤ 1 := volGainFactor_le_one v_apo v_max href
  have h1 : p_open * max 0 s_max ≤ 1 * M := mul_le_mul hp1 hsmaxM hsmax0 (by norm_num)
  have h2 : p_open * max 0 s_max * max 0 (max 0 s_max - max 0 s_apo) ≤ M * M := by
    have hleft0 : 0 ≤ p_open * max 0 s_max := mul_nonneg hp0 hsmax0
    calc
      p_open * max 0 s_max * max 0 (max 0 s_max - max 0 s_apo)
          ≤ (1 * M) * M := mul_le_mul h1 hgainM hgain0 (by linarith)
      _ = M * M := by ring
  calc
    p_open * max 0 s_max * max 0 (max 0 s_max - max 0 s_apo) * volGainFactor v_apo v_max v_ref
        ≤ (M * M) * 1 := mul_le_mul h2 hv1 hv0 (mul_nonneg hM hM)
    _ = M ^ 2 := by ring

/-- Boundedness in `[0, 1]` for calibrated `[0, 1]` scorers (`M = 1`). -/
theorem crypticScore_le_one {p_open s_apo s_max : ℝ}
    (hp0 : 0 ≤ p_open) (hp1 : p_open ≤ 1) (hs : s_max ≤ 1)
    (v_apo v_max : ℝ) {v_ref : ℝ} (href : 0 < v_ref) :
    crypticScore p_open s_apo s_max v_apo v_max v_ref ≤ 1 := by
  have h := crypticScore_le_bound (s_apo := s_apo) hp0 hp1 (by norm_num : (0 : ℝ) ≤ 1) hs v_apo v_max href
  simpa using h

/-- Monotonicity in Boltzmann openness probability `p_open`. -/
theorem crypticScore_mono_p_open {p₁ p₂ : ℝ} (hle : p₁ ≤ p₂)
    (s_apo s_max v_apo v_max : ℝ) {v_ref : ℝ} (href : 0 < v_ref) :
    crypticScore p₁ s_apo s_max v_apo v_max v_ref ≤
      crypticScore p₂ s_apo s_max v_apo v_max v_ref := by
  unfold crypticScore
  have hfac : 0 ≤ max 0 s_max * max 0 (max 0 s_max - max 0 s_apo) *
      volGainFactor v_apo v_max v_ref :=
    mul_nonneg (mul_nonneg (le_max_left 0 _) (le_max_left 0 _))
      (volGainFactor_nonneg v_apo v_max href)
  nlinarith

/-- Strict positivity on any thermally accessible cryptic opening. -/
theorem crypticScore_pos_of_opening {p_open s_apo s_max v_apo v_max v_ref : ℝ}
    (hp : 0 < p_open) (hs0 : 0 ≤ s_apo) (hs : s_apo < s_max)
    (hv0 : 0 ≤ v_apo) (hv : v_apo < v_max) (href : 0 < v_ref) :
    0 < crypticScore p_open s_apo s_max v_apo v_max v_ref := by
  unfold crypticScore volGainFactor
  have hsmax : max 0 s_max = s_max := max_eq_right (by linarith)
  have hsapo : max 0 s_apo = s_apo := max_eq_right hs0
  have hvmax : max 0 v_max = v_max := max_eq_right (by linarith)
  have hvapo : max 0 v_apo = v_apo := max_eq_right hv0
  rw [hsmax, hsapo, hvmax, hvapo]
  have hsg : 0 < max 0 (s_max - s_apo) := lt_of_lt_of_le (by linarith) (le_max_right _ _)
  have hvg : 0 < max 0 (v_max - v_apo) := lt_of_lt_of_le (by linarith) (le_max_right _ _)
  have hden : 0 < v_max + v_ref := by linarith
  exact mul_pos (mul_pos (mul_pos hp (by linarith)) hsg) (div_pos hvg hden)

/-- Noise-gated crypticity score matching `src/dyn/cryptic.zig::computeGatedCrypticScore`:
suppresses transient low-score surface flickers below `min_score` or `min_open`. -/
noncomputable def gatedCrypticScore
    (p_open s_apo s_max v_apo v_max v_ref min_score min_open : ℝ) : ℝ :=
  if s_max < min_score ∨ p_open < min_open then 0
  else crypticScore p_open s_apo s_max v_apo v_max v_ref

theorem gatedCrypticScore_nonneg {p_open : ℝ} (hp : 0 ≤ p_open)
    (s_apo s_max v_apo v_max : ℝ) {v_ref : ℝ} (href : 0 < v_ref)
    (min_score min_open : ℝ) :
    0 ≤ gatedCrypticScore p_open s_apo s_max v_apo v_max v_ref min_score min_open := by
  unfold gatedCrypticScore
  split_ifs
  · exact le_rfl
  · exact crypticScore_nonneg hp s_apo s_max v_apo v_max href

theorem gatedCrypticScore_le_crypticScore {p_open : ℝ} (hp : 0 ≤ p_open)
    (s_apo s_max v_apo v_max : ℝ) {v_ref : ℝ} (href : 0 < v_ref)
    (min_score min_open : ℝ) :
    gatedCrypticScore p_open s_apo s_max v_apo v_max v_ref min_score min_open ≤
      crypticScore p_open s_apo s_max v_apo v_max v_ref := by
  unfold gatedCrypticScore
  split_ifs
  · exact crypticScore_nonneg hp s_apo s_max v_apo v_max href
  · exact le_rfl

theorem gatedCrypticScore_zero_of_low_score (p_open s_apo : ℝ) {s_max min_score : ℝ}
    (hlt : s_max < min_score) (v_apo v_max v_ref min_open : ℝ) :
    gatedCrypticScore p_open s_apo s_max v_apo v_max v_ref min_score min_open = 0 := by
  unfold gatedCrypticScore
  exact if_pos (Or.inl hlt)

theorem gatedCrypticScore_zero_of_low_open {p_open min_open : ℝ}
    (hlt : p_open < min_open) (s_apo s_max v_apo v_max v_ref min_score : ℝ) :
    gatedCrypticScore p_open s_apo s_max v_apo v_max v_ref min_score min_open = 0 := by
  unfold gatedCrypticScore
  exact if_pos (Or.inr hlt)

theorem gatedCrypticScore_zero_of_static_vol (p_open s_apo s_max : ℝ) {v_apo v_max : ℝ}
    (hle : v_max ≤ v_apo) (v_ref min_score min_open : ℝ) :
    gatedCrypticScore p_open s_apo s_max v_apo v_max v_ref min_score min_open = 0 := by
  unfold gatedCrypticScore
  split_ifs
  · rfl
  · exact crypticScore_zero_of_static_vol p_open s_apo s_max hle v_ref

theorem gatedCrypticScore_le_one {p_open s_apo s_max : ℝ}
    (hp0 : 0 ≤ p_open) (hp1 : p_open ≤ 1) (hs : s_max ≤ 1)
    (v_apo v_max : ℝ) {v_ref : ℝ} (href : 0 < v_ref) (min_score min_open : ℝ) :
    gatedCrypticScore p_open s_apo s_max v_apo v_max v_ref min_score min_open ≤ 1 :=
  le_trans
    (gatedCrypticScore_le_crypticScore hp0 s_apo s_max v_apo v_max href min_score min_open)
    (crypticScore_le_one hp0 hp1 hs v_apo v_max href)

/-- Hybrid track ranking score `max(0, s_apo) + gatedCrypticScore`. -/
noncomputable def hybridScore
    (p_open s_apo s_max v_apo v_max v_ref min_score min_open : ℝ) : ℝ :=
  max 0 s_apo + gatedCrypticScore p_open s_apo s_max v_apo v_max v_ref min_score min_open

theorem hybridScore_nonneg {p_open : ℝ} (hp : 0 ≤ p_open)
    (s_apo s_max v_apo v_max : ℝ) {v_ref : ℝ} (href : 0 < v_ref)
    (min_score min_open : ℝ) :
    0 ≤ hybridScore p_open s_apo s_max v_apo v_max v_ref min_score min_open :=
  add_nonneg (le_max_left 0 s_apo)
    (gatedCrypticScore_nonneg hp s_apo s_max v_apo v_max href min_score min_open)

theorem hybridScore_ge_apo {p_open : ℝ} (hp : 0 ≤ p_open)
    (s_apo s_max v_apo v_max : ℝ) {v_ref : ℝ} (href : 0 < v_ref)
    (min_score min_open : ℝ) :
    max 0 s_apo ≤ hybridScore p_open s_apo s_max v_apo v_max v_ref min_score min_open := by
  unfold hybridScore
  linarith [gatedCrypticScore_nonneg hp s_apo s_max v_apo v_max href min_score min_open]

/-- Allosteric track ranking score `0.8 * max(0, s_max) + 0.2 * norm_eff`. -/
noncomputable def allostericScore (s_max norm_eff : ℝ) : ℝ :=
  (4 / 5 : ℝ) * max 0 s_max + (1 / 5 : ℝ) * norm_eff

theorem allostericScore_nonneg (s_max : ℝ) {norm_eff : ℝ} (heff : 0 ≤ norm_eff) :
    0 ≤ allostericScore s_max norm_eff := by
  unfold allostericScore
  have hs : 0 ≤ max 0 s_max := le_max_left 0 s_max
  linarith

theorem allostericScore_le_one {s_max norm_eff : ℝ} (hs : s_max ≤ 1) (heff : norm_eff ≤ 1) :
    allostericScore s_max norm_eff ≤ 1 := by
  unfold allostericScore
  have hsm : max 0 s_max ≤ 1 := max_le (by norm_num) hs
  linarith

end CrypticScore

end ZpocketProofs.DynPocket
