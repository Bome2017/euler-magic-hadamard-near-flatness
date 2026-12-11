import Paley12
import Lean.Data.Json

open HadamardEuler.Paley12

/-- Emit the computed quantities for comparison with the independent JSON certificate. -/
def main : IO Unit := do
  let planes := ((List.finRange 12).flatMap fun a =>
    (List.finRange 12).filterMap fun b => if a < b then some (a, b) else none)
  let rawMatrix := fun (f : Matrix) => (List.finRange 12).map fun i => (List.finRange 12).map fun j => f i j
  let forms := (List.finRange 144).map fun p =>
    planes.map fun (a, b) => slope (generator a b) (cellRow p) (cellCol p)
  let values := Lean.Json.mkObj [
    ("generators", Lean.toJson (planes.map fun (a, b) => [a.val, b.val])),
    ("hadamard", Lean.toJson (rawMatrix H)),
    ("tangent_skew_matrix", Lean.toJson (rawMatrix tangent)),
    ("entry_square_jacobian", Lean.toJson forms),
    ("energy_jacobian", Lean.toJson ([mainSlope, antiSlope].map fun f =>
      planes.map fun (a, b) => f (generator a b))),
    ("entry_square_derivative_vector", Lean.toJson ((List.finRange 144).map cellSlope))]
  IO.println values.compress
