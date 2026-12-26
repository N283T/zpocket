import ZpocketProofs.Pruned
import ZpocketProofs.Cell
import ZpocketProofs.Labels
import ZpocketProofs.UnionFind
import ZpocketProofs.Clustering
import ZpocketProofs.Float
import ZpocketProofs.FloatConcrete
import ZpocketProofs.Queries
import ZpocketProofs.TopoField
import ZpocketProofs.DynPocket
import ZpocketProofs.ProbeInflate
import ZpocketProofs.SasRank
import ZpocketProofs.ProfileGeometry

/-!
# Axiom audit

Building this file prints the axioms each headline theorem depends on and
fails if any of them is not one of Lean's standard three (`propext`,
`Classical.choice`, `Quot.sound`): no `sorryAx`, no axiom introduced by
`native_decide`, no project axioms. A theorem may use fewer than three.
-/

open Lean Elab Command in
/-- `#audit thm` runs `#print axioms thm` and then raises an error, which
fails `lake build`, if `thm` depends on an axiom other than `propext`,
`Classical.choice` and `Quot.sound`. -/
elab "#audit " id:ident : command => do
  elabCommand (← `(#print axioms $id))
  let name ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo id
  let axs ← collectAxioms name
  let bad := axs.filter fun a => !([``propext, ``Classical.choice, ``Quot.sound].contains a)
  unless bad.isEmpty do
    throwErrorAt id "'{name}' depends on axioms outside Lean's standard three: {bad.toList}"

open ZpocketProofs

-- 1. Pruned scans
#audit filter_filter_of_imp
#audit filter_eq_of_sublist
#audit any_eq_of_filter_eq
#audit any_eq_of_mem
#audit any_filter_of_imp
#audit find?_eq_of_filter_eq
#audit find?_filter_of_imp
#audit find?_eq_of_sublist
#audit foldl_eq_of_filter_eq
#audit foldl_filter_of_imp

-- 2. Cell soundness
#audit floor_div_sub_le
#audit floor_div_adjacent
#audit int_ediv_adjacent
#audit card_stencil27
#audit adjacent_iff_mem_stencil27
#audit cell_adjacent
#audit mem_stencil27_of_dist2_le
#audit cell_adjacent_of_radius_le

-- 3. Clustering
#audit canonicalLabels_congr
#audit canonicalLabels_eq_of_represents
#audit length_canonicalLabels
#audit reaches_iff
#audit reaches_unionAll
#audit eqvGen_edgeRel_iff
#audit reaches_same_partition
#audit bruteLoop_eq_unionAll
#audit clusterLabels_grid_eq
#audit clusterLabels_grid_eq_of_adjacent
#audit clusterLabels_grid_eq_real

-- 4. Floating point
#audit Rounding.fl_mul_self_le
#audit Rounding.abs_sub_le_of_fl_sq_le
#audit Rounding.abs_sub_le_of_accept_plain
#audit Rounding.abs_sub_le_of_accept_fma
#audit Rounding.cellIndex_adjacent
#audit Rounding.adjacent_of_abs_sub_le
#audit Rounding.concrete_dist
#audit Rounding.concrete_index
#audit Rounding.accept_adjacent_concrete_plain
#audit Rounding.accept_adjacent_concrete_fma
#audit clusterLabels_grid_eq_float

-- Point-in-sphere queries (1 + 2 + 4)
#audit any_grid_eq_real
#audit find?_grid_eq_real
#audit any_grid_eq_float
#audit find?_grid_eq_float

-- 5. TopoField invariants (closing, persistence seeds, Helmholtz, V_cap & locality)
#audit TopoField.closing_extensive
#audit TopoField.not_mem_closing_of_clearance_gt
#audit TopoField.closing_mono_normed
#audit TopoField.persistentSeed_antitone_tau
#audit TopoField.persistentSeed_mono_eta
#audit TopoField.persistentSeed_antitone_vol
#audit TopoField.unique_local_max_singleton
#audit TopoField.helmholtzBest_le_min
#audit TopoField.min_sub_log3_le_helmholtzBest
#audit TopoField.topKScore_nonneg
#audit TopoField.topKScore_mono_k
#audit TopoField.topKScore_le_cap_mul_max
#audit TopoField.local_domain_addition_invariant
#audit TopoField.score_locality_invariant

-- 6. DynPocket invariants (rigid lifting, Boltzmann weights, PRS symmetry/PSD, crypticity)
#audit DynPocket.rigidLift_dist_eq
#audit DynPocket.orthMatrix_sqNorm_sub_eq
#audit DynPocket.harmonicEnergy_nonneg
#audit DynPocket.harmonicEnergy_zero
#audit DynPocket.boltzmannWeight_pos
#audit DynPocket.boltzmannWeight_le_one
#audit DynPocket.boltzmannWeight_antitone
#audit DynPocket.partitionZ_pos
#audit DynPocket.boltzmannOpenProb_nonneg
#audit DynPocket.boltzmannOpenProb_le_one
#audit DynPocket.boltzmannOpenProb_univ_eq_one
#audit DynPocket.boltzmannOpenProb_empty_eq_zero
#audit DynPocket.greens_symm
#audit DynPocket.greens_psd
#audit DynPocket.prsCoupling_nonneg
#audit DynPocket.prsCoupling_symm
#audit DynPocket.pocketCoupling_nonneg
#audit DynPocket.pocketCoupling_symm
#audit DynPocket.volGainFactor_nonneg
#audit DynPocket.volGainFactor_le_one
#audit DynPocket.crypticScore_nonneg
#audit DynPocket.crypticScore_zero_of_static_vol
#audit DynPocket.crypticScore_zero_of_static_score
#audit DynPocket.crypticScore_le_bound
#audit DynPocket.crypticScore_le_one
#audit DynPocket.crypticScore_mono_p_open
#audit DynPocket.crypticScore_pos_of_opening
#audit DynPocket.gatedCrypticScore_nonneg
#audit DynPocket.gatedCrypticScore_le_crypticScore
#audit DynPocket.gatedCrypticScore_zero_of_low_score
#audit DynPocket.gatedCrypticScore_zero_of_low_open
#audit DynPocket.gatedCrypticScore_zero_of_static_vol
#audit DynPocket.gatedCrypticScore_le_one
#audit DynPocket.hybridScore_nonneg
#audit DynPocket.hybridScore_ge_apo
#audit DynPocket.allostericScore_nonneg
#audit DynPocket.allostericScore_le_one

-- 7. ProbeInflate invariants (Directed-LRT variational bound, Rodrigues dihedral invariance,
--    thermodynamic cavitation score monotonicity/antitonicity, Fast-DPA & rigidity contrast)
#audit ProbeInflate.chiOpen_nonneg
#audit ProbeInflate.chiOpen_pos_of_nonzero
#audit ProbeInflate.minElasticEnergy_nonneg
#audit ProbeInflate.minElasticEnergy_le_variational
#audit ProbeInflate.minElasticEnergy_attained
#audit ProbeInflate.coopRatio_nonneg
#audit ProbeInflate.coopRatio_pos
#audit ProbeInflate.rodrigues_dot_eq
#audit ProbeInflate.rodrigues_sqNorm_eq
#audit ProbeInflate.dihedralRotate_distSq_eq
#audit ProbeInflate.dihedralRotate_axis_fixed
#audit ProbeInflate.dihedralRotate_distSq_to_axis_eq
#audit ProbeInflate.cavitationScore_nonneg
#audit ProbeInflate.cavitationScore_zero_of_no_gain
#audit ProbeInflate.cavitationScore_le_gain
#audit ProbeInflate.cavitationScore_mono_hydro
#audit ProbeInflate.cavitationScore_antitone_elastic
#audit ProbeInflate.cavitationScore_antitone_rotamer
#audit ProbeInflate.cavitationScore_antitone_strain
#audit ProbeInflate.cavitationScore_pos_of_favorable
#audit ProbeInflate.fastDpaEntropy_nonneg
#audit ProbeInflate.fastDpaEntropy_zero_of_zero_stiffening
#audit ProbeInflate.rigidityCV_nonneg
#audit ProbeInflate.rigidityCV_zero_of_uniform
#audit ProbeInflate.logisticSigmoid_pos
#audit ProbeInflate.logisticSigmoid_lt_one
#audit ProbeInflate.logisticSigmoid_mono

-- 8. SASRank invariants (GBDT bounded traversal & range bounds, sigmoid strict monotonicity,
--    P2Rank squared-probability cluster score monotonicity, linear-decay weight bounds)
#audit SasRank.evalTree_ge_min
#audit SasRank.evalTree_le_max
#audit SasRank.evalFlat_reaches_leaf
#audit SasRank.evalFlat_mem_range
#audit SasRank.evalEnsemble_ge_min
#audit SasRank.evalEnsemble_le_max
#audit SasRank.logisticSigmoid_pos
#audit SasRank.logisticSigmoid_lt_one
#audit SasRank.logisticSigmoid_zero
#audit SasRank.logisticSigmoid_strictMono
#audit SasRank.logisticSigmoid_mono
#audit SasRank.clusterScore_nonneg
#audit SasRank.clusterScore_empty
#audit SasRank.clusterScore_mono_subset
#audit SasRank.clusterScore_insert_gt
#audit SasRank.clusterScore_le_card
#audit SasRank.linearDecayWeight_nonneg
#audit SasRank.linearDecayWeight_le_one
#audit SasRank.linearDecayWeight_one_of_nonpos
#audit SasRank.linearDecayWeight_zero_of_ge
#audit SasRank.linearDecayWeight_antitone

-- 9. Multi-Physics Profile Geometry invariants (Koenderink Shape Index & Curvedness,
--    principal-axes shape-tensor ratio bounds & scale invariance, within-protein Z-score invariance)
#audit ProfileGeometry.shapeIndex_ge_neg_one
#audit ProfileGeometry.shapeIndex_le_one
#audit ProfileGeometry.shapeIndex_scale_invariant
#audit ProfileGeometry.shapeIndex_neg_of_concave
#audit ProfileGeometry.shapeIndex_pos_of_convex
#audit ProfileGeometry.shapeIndex_zero_of_saddle
#audit ProfileGeometry.shapeIndex_cup
#audit ProfileGeometry.shapeIndex_cap
#audit ProfileGeometry.curvedness_nonneg
#audit ProfileGeometry.curvedness_zero_iff
#audit ProfileGeometry.curvedness_homog
#audit ProfileGeometry.curvedness_symm
#audit ProfileGeometry.elongation_nonneg
#audit ProfileGeometry.elongation_le_one
#audit ProfileGeometry.elongation_scale_invariant
#audit ProfileGeometry.flatness_nonneg
#audit ProfileGeometry.flatness_le_one
#audit ProfileGeometry.flatness_scale_invariant
#audit ProfileGeometry.anisotropy_nonneg
#audit ProfileGeometry.anisotropy_le_one
#audit ProfileGeometry.anisotropy_zero_of_isotropic
#audit ProfileGeometry.anisotropy_scale_invariant
#audit ProfileGeometry.finMean_affine
#audit ProfileGeometry.finVar_nonneg
#audit ProfileGeometry.finVar_affine
#audit ProfileGeometry.finStd_affine
#audit ProfileGeometry.zScore_affine_invariant
#audit ProfileGeometry.zScore_shift_invariant
#audit ProfileGeometry.zScore_scale_invariant
#audit ProfileGeometry.zScore_sum_zero
