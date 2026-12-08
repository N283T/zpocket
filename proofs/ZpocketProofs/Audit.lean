import ZpocketProofs.Pruned
import ZpocketProofs.Cell
import ZpocketProofs.Labels
import ZpocketProofs.UnionFind
import ZpocketProofs.Clustering
import ZpocketProofs.Float
import ZpocketProofs.FloatConcrete
import ZpocketProofs.Queries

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
