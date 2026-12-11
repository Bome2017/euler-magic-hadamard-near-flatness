import Curve12
import Lean.Data.Json

open HadamardEuler.Paley12 HadamardEuler.Curve12

#print axioms orders_are_permutations
#print axioms flat_gram
#print axioms all_tiles_rank_one
#print axioms tile_sign_factorization
#print axioms frequency_values
#print axioms diagonal_edge_orientation
#print axioms jets_match
#print axioms jets_separate
#print axioms jets_in_order
#print axioms tied_pair_statistics
#print axioms linear_pair_statistics
#print axioms linear_profile

/-- Public certificate fields evaluated from the Lean definitions for the cross-check. -/
def main : IO Unit := do
  let asPairs := fun (v : Vector (Index × Index) 6) =>
    v.toList.map fun (i,j) => [i.val,j.val]
  let js := List.ofFn jet
  let linear := js.map Prod.fst
  let (ties, least) := gapStatistics true js
  let (untied, _) := gapStatistics false js
  let cells := (List.finRange 144).map fun c =>
    let (x,y) := signedFrequencies (cellRow c) (cellCol c)
    let (l,q) := jet c
    [x,y,l,q]
  let data := Lean.Json.mkObj [
    ("row_pairs", Lean.toJson (asPairs rowPairs)), ("column_pairs", Lean.toJson (asPairs colPairs)),
    ("paley_row_order", Lean.toJson (List.ofFn fun i => (rowOrder i).val)),
    ("paley_column_order", Lean.toJson (List.ofFn fun i => (colOrder i).val)),
    ("flat_point", Lean.toJson (List.ofFn fun i => List.ofFn (flat i))),
    ("vertices", Lean.toJson vertices.toList), ("row_frequencies", Lean.toJson (List.ofFn rowFreq)),
    ("signed_column_frequencies", Lean.toJson (List.ofFn colFreq)), ("cell_jets", Lean.toJson cells),
    ("comparisons", Lean.toJson (ties+untied)), ("linear_ties", Lean.toJson ties),
    ("distinct_linear_coefficients", Lean.toJson linear.eraseDups.length),
    ("least_quadratic_gap_among_linear_ties", Lean.toJson least),
    ("extreme_slopes", Lean.toJson [linear.min?,linear.max?])]
  IO.println data.compress
