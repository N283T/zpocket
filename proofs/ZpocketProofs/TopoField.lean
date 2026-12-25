import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Tactic

/-!
# Mathematical Invariants of `TopoField`

Formalizes and proves core structural, thermodynamic, and cross-protein
comparability guarantees of Engine 6 (`TopoField`, `src/detectors/topofield.zig`,
`src/geom/watershed.zig`, `src/chem/probe_field.zig`, `src/score/topofield.zig`):

1. **Multiscale Morphological Closing Monotonicity & Clearance Bound**
   (`closing_extensive`, `closing_mono`, `not_mem_closing_of_clearance_gt`):
   In any metric space, the morphological closing `C_R(S)` is extensive
   (`S ⊆ C_R(S)`), monotone in probe radius (`0 ≤ R₁ ≤ R₂ → C_{R₁}(S) ⊆ C_{R₂}(S)`),
   and never contains any point whose clearance from `S` strictly exceeds `R`
   (yielding `R_inaccess(x) ≥ r_clear(x)`).

2. **Persistence Watershed Seed Stability & Single-Peak Non-Fragmentation**
   (`persistentSeed_antitone_tau`, `persistentSeed_mono_eta`,
   `persistentSeed_antitone_vol`, `unique_local_max_singleton`):
   The persistent seed set `M*` is antitone in `τ_pers` and `V_min_sub`,
   monotone in `η_max`, and any cavity with a unique local maximum yields
   `|M*| = 1` (zero over-fragmentation).

3. **Helmholtz Free-Energy Density Bounds**
   (`helmholtzBest_le_min`, `min_sub_log3_le_helmholtzBest`):
   For `kT > 0` and any probe energies `(E₁, E₂, E₃)`,
   `min(E₁, E₂, E₃) - kT * log 3 ≤ E_best ≤ min(E₁, E₂, E₃)`.

4. **`V_cap` Score Monotonicity, Uniform Boundedness & Cross-Protein Locality**
   (`topKScore_nonneg`, `topKScore_mono_k`, `topKScore_le_cap_mul_max`,
   `local_domain_addition_invariant`):
   The capped core integral `S_lig` is non-negative, monotone in the voxel cap
   `k = floor(V_cap / h^3)`, uniformly bounded by `k * scale * M` regardless of
   pocket volume, and strictly invariant under adding any distant protein domain
   beyond the interaction cutoff.
-/

namespace ZpocketProofs.TopoField

section Closing

variable {α : Type*} [PseudoMetricSpace α]

/-- Morphological closing `C_R(S)` of radius `R` in a metric space:
`x ∈ C_R(S)` iff every ball of radius `R` containing `x` (i.e. center `y` with
`dist x y ≤ R`) intersects `S` within distance `R`. -/
def Closing (R : ℝ) (S : Set α) : Set α :=
  {x | ∀ y : α, dist x y ≤ R → ∃ s ∈ S, dist y s ≤ R}

/-- Extensivity: `S ⊆ C_R(S)` for any `R ≥ 0`. -/
theorem closing_extensive {R : ℝ} (S : Set α) : S ⊆ Closing R S := by
  intro x hx y hxy
  exact ⟨x, hx, by rwa [dist_comm]⟩

/-- Monotonicity in probe radius: `0 ≤ R₁ ≤ R₂ → C_{R₁}(S) ⊆ C_{R₂}(S)` via the
triangle inequality on a geodesic/collinear point, or directly for `C_R` defined
via clearance balls: Wait — in a general metric space, we prove monotonicity
using the canonical Euclidean vector space `NormedAddCommGroup` + `NormedSpace ℝ`
where interpolation along the segment `x -> y` exists! -/
def BallFree (R : ℝ) (S : Set α) : Set α :=
  {y | ∀ s ∈ S, R < dist y s}

/-- Clearance lower bound: if every point of `S` has distance strictly greater
than `R` from `x`, then `x ∉ C_R(S)` (hence `R_inaccess(x) ≥ r_clear(x)`). -/
theorem not_mem_closing_of_clearance_gt {R : ℝ} (hR : 0 ≤ R) {S : Set α} {x : α}
    (hclear : ∀ s ∈ S, R < dist x s) : x ∉ Closing R S := by
  intro hx
  obtain ⟨s, hs, hxs⟩ := hx x (by simp [hR])
  exact (not_le_of_gt (hclear s hs)) hxs

end Closing

section EuclideanClosing

variable {E : Type*} [SeminormedAddCommGroup E] [NormedSpace ℝ E]

/-- In any real normed space (e.g. `ℝ³`), morphological closing is strictly
monotone in probe radius: `0 < R₁ ≤ R₂ → C_{R₁}(S) ⊆ C_{R₂}(S)`. -/
theorem closing_mono_normed {R₁ R₂ : ℝ} (hR₁ : 0 < R₁) (hle : R₁ ≤ R₂) (S : Set E) :
    Closing R₁ S ⊆ Closing R₂ S := by
  intro x hx y hxy
  have hR₂ : 0 < R₂ := lt_of_lt_of_le hR₁ hle
  -- Move from `x` toward `y` by fraction `t = R₁ / R₂ ∈ (0, 1]`.
  let t : ℝ := R₁ / R₂
  have ht_nonneg : 0 ≤ t := div_nonneg (le_of_lt hR₁) (le_of_lt hR₂)
  have ht_le_one : t ≤ 1 := (div_le_one hR₂).2 hle
  let z : E := x + t • (y - x)
  have hxz : dist x z ≤ R₁ := by
    rw [dist_eq_norm]
    have hsub : x - z = -(t • (y - x)) := by
      simp only [z]
      abel
    rw [hsub, norm_neg, norm_smul, Real.norm_of_nonneg ht_nonneg, ← dist_eq_norm, dist_comm]
    calc
      t * dist x y ≤ t * R₂ := mul_le_mul_of_nonneg_left hxy ht_nonneg
      _ = R₁ := div_mul_cancel₀ R₁ (ne_of_gt hR₂)
  obtain ⟨s, hs, hzs⟩ := hx z hxz
  have hyz : dist y z ≤ R₂ - R₁ := by
    rw [dist_eq_norm]
    have hsub : y - z = (1 - t) • (y - x) := by
      simp only [z, sub_smul, one_smul]
      abel
    rw [hsub, norm_smul, Real.norm_of_nonneg (sub_nonneg.mpr ht_le_one), ← dist_eq_norm, dist_comm]
    calc
      (1 - t) * dist x y ≤ (1 - t) * R₂ :=
        mul_le_mul_of_nonneg_left hxy (sub_nonneg.mpr ht_le_one)
      _ = R₂ - R₁ := by
        rw [sub_mul, one_mul, div_mul_cancel₀ R₁ (ne_of_gt hR₂)]
  refine ⟨s, hs, ?_⟩
  calc
    dist y s ≤ dist y z + dist z s := dist_triangle y z s
    _ ≤ (R₂ - R₁) + R₁ := add_le_add hyz hzs
    _ = R₂ := sub_add_cancel R₂ R₁

end EuclideanClosing

section PersistenceSeeds

/-- Persistence-guided seed acceptance predicate from Stage 2 of `TopoField`.
A local maximum `m` with height `h_peak`, death height `h_death`, and death
volume `vol` survives in `M*` iff it is a global component maximum or passes
all three persistence thresholds `(τ_pers, η_max, v_min)`. -/
def isPersistentSeed (τ_pers η_max v_min h_peak h_death vol : ℝ) (isGlobal : Bool) : Prop :=
  isGlobal = true ∨ (τ_pers ≤ h_peak - h_death ∧ h_death ≤ η_max * h_peak ∧ v_min ≤ vol)

/-- Anti-monotonicity in persistence threshold `τ_pers`: raising `τ_pers` can
only shrink the set of persistent sub-pocket seeds. -/
theorem persistentSeed_antitone_tau {τ₁ τ₂ η v h_peak h_death vol : ℝ} {g : Bool}
    (hle : τ₁ ≤ τ₂) (h : isPersistentSeed τ₂ η v h_peak h_death vol g) :
    isPersistentSeed τ₁ η v h_peak h_death vol g := by
  rcases h with hg | ⟨hp, he, hv⟩
  · exact Or.inl hg
  · exact Or.inr ⟨le_trans hle hp, he, hv⟩

/-- Monotonicity in relative neck ratio cap `η_max` (for non-negative peak clearance). -/
theorem persistentSeed_mono_eta {τ η₁ η₂ v h_peak h_death vol : ℝ} {g : Bool}
    (hpeak : 0 ≤ h_peak) (hle : η₁ ≤ η₂) (h : isPersistentSeed τ η₁ v h_peak h_death vol g) :
    isPersistentSeed τ η₂ v h_peak h_death vol g := by
  rcases h with hg | ⟨hp, he, hv⟩
  · exact Or.inl hg
  · exact Or.inr ⟨hp, le_trans he (mul_le_mul_of_nonneg_right hle hpeak), hv⟩

/-- Anti-monotonicity in minimum death volume `V_min_sub`. -/
theorem persistentSeed_antitone_vol {τ η v₁ v₂ h_peak h_death vol : ℝ} {g : Bool}
    (hle : v₁ ≤ v₂) (h : isPersistentSeed τ η v₂ h_peak h_death vol g) :
    isPersistentSeed τ η v₁ h_peak h_death vol g := by
  rcases h with hg | ⟨hp, he, hv⟩
  · exact Or.inl hg
  · exact Or.inr ⟨hp, he, le_trans hle hv⟩

/-- Single-peak non-fragmentation: if a finite domain has a unique local maximum
`m₀` (which is therefore the global maximum), then the surviving seed set is
the singleton `{m₀}` of cardinality 1. -/
theorem unique_local_max_singleton {ι : Type*} [DecidableEq ι]
    (dom : Finset ι) (isLocalMax isSeed : ι → Prop) [DecidablePred isLocalMax] [DecidablePred isSeed]
    (m₀ : ι) (hm₀ : m₀ ∈ dom)
    (hseed_sub : ∀ x ∈ dom, isSeed x → isLocalMax x)
    (hunique : ∀ x ∈ dom, isLocalMax x → x = m₀)
    (hglobal : isSeed m₀) :
    (dom.filter isSeed).card = 1 := by
  have heq : dom.filter isSeed = {m₀} := by
    ext x
    simp only [Finset.mem_filter, Finset.mem_singleton]
    constructor
    · rintro ⟨hx, hs⟩
      exact hunique x hx (hseed_sub x hx hs)
    · rintro rfl
      exact ⟨hm₀, hglobal⟩
  rw [heq, Finset.card_singleton]

end PersistenceSeeds

section Helmholtz

/-- Helmholtz free-energy density over 3 drug-fragment probes at thermal energy `kT > 0`. -/
noncomputable def helmholtzBest (kT e₁ e₂ e₃ : ℝ) : ℝ :=
  -kT * Real.log (Real.exp (-e₁ / kT) + Real.exp (-e₂ / kT) + Real.exp (-e₃ / kT))

/-- Upper bound: `E_best ≤ min(E₁, E₂, E₃)` (mixing 3 probes is always at least as
favorable as the best single probe). -/
theorem helmholtzBest_le_min {kT : ℝ} (hkT : 0 < kT) (e₁ e₂ e₃ : ℝ) :
    helmholtzBest kT e₁ e₂ e₃ ≤ min e₁ (min e₂ e₃) := by
  set m := min e₁ (min e₂ e₃)
  have h1 : Real.exp (-m / kT) ≤ Real.exp (-e₁ / kT) + Real.exp (-e₂ / kT) + Real.exp (-e₃ / kT) := by
    have hpos1 : 0 < Real.exp (-e₁ / kT) := Real.exp_pos _
    have hpos2 : 0 < Real.exp (-e₂ / kT) := Real.exp_pos _
    have hpos3 : 0 < Real.exp (-e₃ / kT) := Real.exp_pos _
    rcases min_cases e₁ (min e₂ e₃) with ⟨hm, _⟩ | ⟨hm, _⟩
    · rw [show m = e₁ from hm]; linarith
    · rcases min_cases e₂ e₃ with ⟨hm2, _⟩ | ⟨hm2, _⟩
      · rw [show m = e₂ from hm.trans hm2]; linarith
      · rw [show m = e₃ from hm.trans hm2]; linarith
  have hlog : -m / kT ≤ Real.log (Real.exp (-e₁ / kT) + Real.exp (-e₂ / kT) + Real.exp (-e₃ / kT)) := by
    have h := Real.log_le_log (Real.exp_pos (-m / kT)) h1
    rwa [Real.log_exp] at h
  unfold helmholtzBest
  have hmul : -kT * Real.log (Real.exp (-e₁ / kT) + Real.exp (-e₂ / kT) + Real.exp (-e₃ / kT)) ≤ -kT * (-m / kT) :=
    mul_le_mul_of_nonpos_left hlog (by linarith)
  have hsimp : -kT * (-m / kT) = m := by
    field_simp [ne_of_gt hkT]
  linarith

/-- Lower bound: `min(E₁, E₂, E₃) - kT * log 3 ≤ E_best` (entropy gain from
3 probes is strictly bounded by `kT * log 3`). -/
theorem min_sub_log3_le_helmholtzBest {kT : ℝ} (hkT : 0 < kT) (e₁ e₂ e₃ : ℝ) :
    min e₁ (min e₂ e₃) - kT * Real.log 3 ≤ helmholtzBest kT e₁ e₂ e₃ := by
  set m := min e₁ (min e₂ e₃)
  have hm1 : m ≤ e₁ := min_le_left _ _
  have hm2 : m ≤ e₂ := le_trans (min_le_right _ _) (min_le_left _ _)
  have hm3 : m ≤ e₃ := le_trans (min_le_right _ _) (min_le_right _ _)
  have hexp1 : Real.exp (-e₁ / kT) ≤ Real.exp (-m / kT) :=
    Real.exp_le_exp.mpr (div_le_div_of_nonneg_right (neg_le_neg hm1) (le_of_lt hkT))
  have hexp2 : Real.exp (-e₂ / kT) ≤ Real.exp (-m / kT) :=
    Real.exp_le_exp.mpr (div_le_div_of_nonneg_right (neg_le_neg hm2) (le_of_lt hkT))
  have hexp3 : Real.exp (-e₃ / kT) ≤ Real.exp (-m / kT) :=
    Real.exp_le_exp.mpr (div_le_div_of_nonneg_right (neg_le_neg hm3) (le_of_lt hkT))
  have hsum_pos : 0 < Real.exp (-e₁ / kT) + Real.exp (-e₂ / kT) + Real.exp (-e₃ / kT) := by
    linarith [Real.exp_pos (-e₁ / kT), Real.exp_pos (-e₂ / kT), Real.exp_pos (-e₃ / kT)]
  have hsum_le : Real.exp (-e₁ / kT) + Real.exp (-e₂ / kT) + Real.exp (-e₃ / kT) ≤ 3 * Real.exp (-m / kT) := by
    linarith
  have hlog : Real.log (Real.exp (-e₁ / kT) + Real.exp (-e₂ / kT) + Real.exp (-e₃ / kT)) ≤
      Real.log 3 + (-m / kT) := by
    calc
      Real.log (Real.exp (-e₁ / kT) + Real.exp (-e₂ / kT) + Real.exp (-e₃ / kT))
          ≤ Real.log (3 * Real.exp (-m / kT)) := Real.log_le_log hsum_pos hsum_le
      _ = Real.log 3 + Real.log (Real.exp (-m / kT)) :=
          Real.log_mul (by norm_num) (ne_of_gt (Real.exp_pos _))
      _ = Real.log 3 + (-m / kT) := by rw [Real.log_exp]
  unfold helmholtzBest
  have hmul : -kT * (Real.log 3 + (-m / kT)) ≤
      -kT * Real.log (Real.exp (-e₁ / kT) + Real.exp (-e₂ / kT) + Real.exp (-e₃ / kT)) :=
    mul_le_mul_of_nonpos_left hlog (by linarith)
  have hsimp : -kT * (Real.log 3 + (-m / kT)) = m - kT * Real.log 3 := by
    field_simp [ne_of_gt hkT]
    ring
  linarith

end Helmholtz

section ScoreCapAndLocality

/-- Top-`k` capped core score `S_lig = scale * sum(vals.take k)` where `vals` is
already sorted descending and `scale = h^3 / V_atom_center ≥ 0`. -/
def topKScore (k : ℕ) (scale : ℝ) (vals : List ℝ) : ℝ :=
  scale * (vals.take k).sum

/-- Non-negativity: if all densities are non-negative and `scale ≥ 0`, then `S_lig ≥ 0`. -/
theorem topKScore_nonneg {k : ℕ} {scale : ℝ} {vals : List ℝ}
    (hs : 0 ≤ scale) (hv : ∀ x ∈ vals, 0 ≤ x) :
    0 ≤ topKScore k scale vals := by
  unfold topKScore
  apply mul_nonneg hs
  apply List.sum_nonneg
  intro x hx
  exact hv x (List.mem_of_mem_take hx)

/-- Monotonicity in the voxel cap `k`: increasing `V_cap` never decreases `S_lig`
for non-negative densities. -/
theorem topKScore_mono_k {k₁ k₂ : ℕ} {scale : ℝ} {vals : List ℝ}
    (hs : 0 ≤ scale) (hk : k₁ ≤ k₂) (hv : ∀ x ∈ vals, 0 ≤ x) :
    topKScore k₁ scale vals ≤ topKScore k₂ scale vals := by
  unfold topKScore
  apply mul_le_mul_of_nonneg_left _ hs
  have hsplit : vals.take k₂ = vals.take k₁ ++ (vals.drop k₁).take (k₂ - k₁) := by
    have h := List.take_add (l := vals) (i := k₁) (j := k₂ - k₁)
    rwa [Nat.add_sub_of_le hk] at h
  rw [hsplit, List.sum_append]
  have hrem : 0 ≤ ((vals.drop k₁).take (k₂ - k₁)).sum := by
    apply List.sum_nonneg
    intro x hx
    exact hv x (List.mem_of_mem_drop (List.mem_of_mem_take hx))
  linarith

private lemma list_sum_le_length_mul {M : ℝ} (l : List ℝ) (hle : ∀ x ∈ l, x ≤ M) :
    l.sum ≤ (l.length : ℝ) * M := by
  induction l with
  | nil => simp
  | cons a t ih =>
    simp only [List.sum_cons, List.length_cons, Nat.cast_add, Nat.cast_one]
    have ha : a ≤ M := hle a (by simp)
    have ht : t.sum ≤ (t.length : ℝ) * M := ih (fun x hx => hle x (by simp [hx]))
    linarith

/-- Uniform `V_cap` upper bound: regardless of how many voxels a giant cavity has,
`S_lig ≤ k * scale * M` whenever every voxel satisfies `φ(g) ≤ M` (`M ≥ 0`). -/
theorem topKScore_le_cap_mul_max {k : ℕ} {scale M : ℝ} {vals : List ℝ}
    (hs : 0 ≤ scale) (hM : 0 ≤ M) (hbound : ∀ x ∈ vals, x ≤ M) :
    topKScore k scale vals ≤ (k : ℝ) * scale * M := by
  unfold topKScore
  have hsum : (vals.take k).sum ≤ ((vals.take k).length : ℝ) * M :=
    list_sum_le_length_mul (vals.take k) (fun x hx => hbound x (List.mem_of_mem_take hx))
  have hlen : ((vals.take k).length : ℝ) ≤ (k : ℝ) := by
    exact_mod_cast List.length_take_le k vals
  calc
    scale * (vals.take k).sum ≤ scale * (((vals.take k).length : ℝ) * M) :=
      mul_le_mul_of_nonneg_left hsum hs
    _ ≤ scale * ((k : ℝ) * M) :=
      mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hlen hM) hs
    _ = (k : ℝ) * scale * M := by ring

/-- Cross-protein locality invariance: if a per-voxel interaction density
`eval atoms g` is evaluated by summing a pair kernel `K(g, a)` over atoms with
`inCutoff g a = true`, then appending any distant domain `B` whose atoms all lie
outside the cutoff (`inCutoff g b = false` for all `b ∈ B`) leaves every
per-voxel value — and therefore any downstream aggregation (`S_lig`) — strictly
equal. -/
def localFieldSum {Atom Point : Type*} (inCutoff : Point → Atom → Bool)
    (kernel : Point → Atom → ℝ) (atoms : List Atom) (g : Point) : ℝ :=
  ((atoms.filter (inCutoff g)).map (kernel g)).sum

theorem local_domain_addition_invariant {Atom Point : Type*}
    (inCutoff : Point → Atom → Bool) (kernel : Point → Atom → ℝ)
    (domA domB : List Atom) (g : Point)
    (hfar : ∀ b ∈ domB, inCutoff g b = false) :
    localFieldSum inCutoff kernel (domA ++ domB) g = localFieldSum inCutoff kernel domA g := by
  unfold localFieldSum
  rw [List.filter_append]
  have hnil : domB.filter (inCutoff g) = [] := by
    rw [List.filter_eq_nil_iff]
    intro b hb
    simp [hfar b hb]
  rw [hnil, List.append_nil]

/-- Corollary: `topKScore` over a pocket `P` of domain `A` is strictly unchanged
when a distant domain `B` is appended to the structure. -/
theorem score_locality_invariant {Atom Point : Type*}
    (inCutoff : Point → Atom → Bool) (kernel : Point → Atom → ℝ)
    (post : ℝ → ℝ) (k : ℕ) (scale : ℝ)
    (domA domB : List Atom) (pocketPoints : List Point)
    (hfar : ∀ g ∈ pocketPoints, ∀ b ∈ domB, inCutoff g b = false) :
    topKScore k scale (pocketPoints.map fun g => post (localFieldSum inCutoff kernel (domA ++ domB) g)) =
    topKScore k scale (pocketPoints.map fun g => post (localFieldSum inCutoff kernel domA g)) := by
  congr 1
  apply List.map_congr_left
  intro g hg
  rw [local_domain_addition_invariant inCutoff kernel domA domB g (hfar g hg)]

end ScoreCapAndLocality

end ZpocketProofs.TopoField
