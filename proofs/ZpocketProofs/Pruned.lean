import Mathlib

/-!
# Pruned scans

A grid query replaces a scan over a whole list by a scan over a shorter list of
candidates. When the elements that the grid drops are elements on which the
scan does nothing, the result is unchanged. This file states that for the
three scan shapes used in zpocket:

* `List.any` (`isInsidePocket` in `src/descriptors.zig`: is the point inside
  any sphere),
* `List.find?` (the burial loop of `calcAtomSasa` in `src/sasa.zig`: the first
  surrounding atom that buries a test point; which one is first matters because
  its polarity is counted),
* `List.foldl` whose step is the identity on irrelevant elements (the merge
  loop of `singleLinkageClustering` in `src/clustering.zig`: pairs that are
  too far apart do not call `merge`).

The pruned list is described by the elements it keeps. `l'.filter p = l.filter p`
says: `l'` holds the relevant elements of `l`, each as often as `l` and in the
same order, plus any number of irrelevant elements anywhere. The usual pruned
lists satisfy it: `l.filter q` with `p → q` (`filter_filter_of_imp`), and any
sublist of a duplicate-free `l` that keeps every relevant element
(`filter_eq_of_sublist`).
-/

namespace ZpocketProofs

variable {α β : Type*}

/-- Filtering by a weaker predicate first loses nothing: `(l.filter q).filter p = l.filter p`
when every `p`-element satisfies `q`. -/
theorem filter_filter_of_imp {p q : α → Bool} (l : List α) (h : ∀ x ∈ l, p x → q x) :
    (l.filter q).filter p = l.filter p := by
  rw [List.filter_filter]
  apply List.filter_congr
  intro x hx
  by_cases hp : p x <;> simp [hp, h x hx]

/-- An order-preserving sublist of a duplicate-free list that keeps every
`p`-element has the same `p`-elements in the same order. -/
theorem filter_eq_of_sublist {p : α → Bool} {l l' : List α} (hsub : l'.Sublist l)
    (hnd : l.Nodup) (hkeep : ∀ x ∈ l, p x → x ∈ l') :
    l'.filter p = l.filter p := by
  have h1 : (l'.filter p).Sublist (l.filter p) := hsub.filter p
  have h2 : (l.filter p).Subperm (l'.filter p) := by
    apply List.subperm_of_subset (hnd.filter p)
    intro x hx
    rw [List.mem_filter] at hx ⊢
    exact ⟨hkeep x hx.1 hx.2, hx.2⟩
  exact h1.eq_of_length (le_antisymm h1.length_le h2.length_le)

/-! ## `any` -/

/-- **Pruned `any`.** An `any` scan returns the same answer on any list with the
same `p`-elements. -/
theorem any_eq_of_filter_eq {p : α → Bool} {l l' : List α}
    (h : l'.filter p = l.filter p) : l'.any p = l.any p := by
  have key : ∀ m : List α, m.any p = (m.filter p).any p := by
    intro m
    rw [List.any_filter]
    simp
  rw [key l', key l, h]

/-- `any` does not even need the order: membership of the `p`-elements is enough. -/
theorem any_eq_of_mem {p : α → Bool} {l l' : List α} (hsub : ∀ x ∈ l', x ∈ l)
    (hkeep : ∀ x ∈ l, p x → x ∈ l') : l'.any p = l.any p := by
  apply Bool.eq_iff_iff.mpr
  simp only [List.any_eq_true]
  constructor
  · rintro ⟨x, hx, hpx⟩
    exact ⟨x, hsub x hx, hpx⟩
  · rintro ⟨x, hx, hpx⟩
    exact ⟨x, hkeep x hx hpx, hpx⟩

/-- **Pruned `any`, grid form.** Filtering a list by any predicate `q` implied by
`p` (for a grid: "lies in one of the 27 neighbouring cells") does not change an
`any p` scan. -/
theorem any_filter_of_imp {p q : α → Bool} (l : List α) (h : ∀ x ∈ l, p x → q x) :
    (l.filter q).any p = l.any p :=
  any_eq_of_filter_eq (filter_filter_of_imp l h)

/-! ## `find?` -/

/-- **Pruned `find?`.** The first `p`-element is the same in any list with the
same `p`-elements in the same order. -/
theorem find?_eq_of_filter_eq {p : α → Bool} {l l' : List α}
    (h : l'.filter p = l.filter p) : l'.find? p = l.find? p := by
  rw [← List.head?_filter, ← List.head?_filter, h]

/-- **Pruned `find?`, grid form.** -/
theorem find?_filter_of_imp {p q : α → Bool} (l : List α) (h : ∀ x ∈ l, p x → q x) :
    (l.filter q).find? p = l.find? p :=
  find?_eq_of_filter_eq (filter_filter_of_imp l h)

/-- **Pruned `find?`, sublist form.** For an index list without repeats, any
order-preserving sublist that keeps every `p`-element finds the same first
element. Order matters here, unlike for `any`: candidates gathered cell by cell
must be put back in the original order (for example by sorting indices) before
the scan. -/
theorem find?_eq_of_sublist {p : α → Bool} {l l' : List α} (hsub : l'.Sublist l)
    (hnd : l.Nodup) (hkeep : ∀ x ∈ l, p x → x ∈ l') : l'.find? p = l.find? p :=
  find?_eq_of_filter_eq (filter_eq_of_sublist hsub hnd hkeep)

/-! ## `foldl` -/

/-- A `foldl` whose step ignores non-`p` elements only sees the `p`-elements. -/
theorem foldl_eq_foldl_filter {p : α → Bool} {f : β → α → β}
    (hf : ∀ b x, p x = false → f b x = b) (l : List α) (b : β) :
    l.foldl f b = (l.filter p).foldl f b := by
  rw [List.foldl_filter]
  apply List.foldl_ext
  intro b x _
  by_cases hp : p x
  · simp [hp]
  · simp [hp, hf b x (by simpa using hp)]

/-- **Pruned `foldl`.** A `foldl` whose step is the identity on non-`p` elements
returns the same state on any list with the same `p`-elements in the same order. -/
theorem foldl_eq_of_filter_eq {p : α → Bool} {f : β → α → β}
    (hf : ∀ b x, p x = false → f b x = b) {l l' : List α}
    (h : l'.filter p = l.filter p) (b : β) : l'.foldl f b = l.foldl f b := by
  rw [foldl_eq_foldl_filter hf l', foldl_eq_foldl_filter hf l, h]

/-- **Pruned `foldl`, grid form.** -/
theorem foldl_filter_of_imp {p q : α → Bool} {f : β → α → β}
    (hf : ∀ b x, p x = false → f b x = b) (l : List α) (h : ∀ x ∈ l, p x → q x) (b : β) :
    (l.filter q).foldl f b = l.foldl f b :=
  foldl_eq_of_filter_eq hf (filter_filter_of_imp l h) b

end ZpocketProofs
