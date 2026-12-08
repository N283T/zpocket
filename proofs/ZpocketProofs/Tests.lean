import ZpocketProofs.UnionFind
import ZpocketProofs.Labels

/-!
# Sanity checks

`#guard` checks that the models compute what the Zig code computes on small
inputs. They are evaluated on every build.
-/

namespace ZpocketProofs

-- Roots 5, 3, 5, 7, 3: clusters numbered by first appearance.
#guard canonicalLabels (fun i => [5, 3, 5, 7, 3].getD i 0) 5 == [0, 1, 0, 2, 1]

-- Union-find over edges 0-2 and 3-4 on five points (`clustering.zig` test style).
#guard canonicalLabels (unionAll (fun _ _ => true) [(0, 2), (3, 4)]) 5 == [0, 1, 0, 2, 2]

-- Same edges, other order, other orientation, repeats, other winner choice.
#guard canonicalLabels (unionAll (fun _ _ => false) [(4, 3), (2, 0), (3, 4)]) 5 ==
  [0, 1, 0, 2, 2]

-- A chain merges transitively.
#guard canonicalLabels (unionAll (fun _ e => e.1 < e.2) [(2, 3), (0, 1), (1, 2)]) 4 ==
  [0, 0, 0, 0]

end ZpocketProofs
