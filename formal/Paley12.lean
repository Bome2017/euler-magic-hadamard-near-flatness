import Std

/-!
The integer Paley matrix, an explicit skew tangent, and exact separation of
the 144 first-order squared-entry coefficients in the left Cayley chart.
-/
namespace HadamardEuler.Paley12

set_option maxRecDepth 16384
set_option maxHeartbeats 4000000

abbrev Index := Fin 12
abbrev Matrix := Index → Index → Int

/-- The five nonzero quadratic residues modulo eleven. -/
def isSquare11 (k : Nat) : Bool := [1, 3, 4, 5, 9].contains (k % 11)

theorem square11_spec : ∀ k : Fin 11,
    isSquare11 k.val = true ↔ ∃ s : Fin 11, s ≠ 0 ∧ s.val * s.val % 11 = k.val := by
  decide

/-- Zero denotes infinity; finite index i denotes residue i−1. -/
def H (i j : Index) : Int :=
  if i = 0 ∨ i = j then 1 else if j = 0 then -1
  else if isSquare11 (j.val + 11 - i.val) then 1 else -1

def sum12 (f : Index → Int) : Int := (List.ofFn f).sum

def gram (i j : Index) : Int := sum12 (fun k => H i k * H j k)

theorem hadamard_signs : ∀ i j : Index, H i j = 1 ∨ H i j = -1 := by decide

theorem hadamard_gram : ∀ i j : Index, gram i j = if i = j then 12 else 0 := by decide

theorem hadamard_skew_form : ∀ i j : Index, H i j + H j i = if i = j then 2 else 0 := by
  decide

/-- E_ab has its positive entry in row a, column b. -/
def generator (a b : Index) : Matrix := fun i j =>
  (if i = a ∧ j = b then 1 else 0) - (if i = b ∧ j = a then 1 else 0)

/-- Squared-entry coefficient for (I+tB)(I−tB)⁻¹H; the chart velocity is 2BH. -/
def slope (B : Matrix) (i j : Index) : Int := 4 * H i j * sum12 (fun k => B i k * H k j)

def reversal (i : Index) : Index := ⟨11 - i.val, by omega⟩

def mainSlope (B : Matrix) : Int := sum12 (fun i => slope B i i)

def antiSlope (B : Matrix) : Int := sum12 (fun i => slope B i (reversal i))

theorem base_energies : sum12 (fun i => H i i ^ 2) = 12 ∧
    sum12 (fun i => H i (reversal i) ^ 2) = 12 := by decide

theorem jacobian_pivots :
    mainSlope (generator 0 1) = -8 ∧ antiSlope (generator 0 1) = -8 ∧
    mainSlope (generator 0 2) = -8 ∧ antiSlope (generator 0 2) = 8 := by decide

theorem jacobian_minor :
    mainSlope (generator 0 1) * antiSlope (generator 0 2) -
    mainSlope (generator 0 2) * antiSlope (generator 0 1) = -128 := by decide

/-- Rational linear independence of the two rows on the generator columns a<b. -/
theorem energy_rows_independent (x y : Rat)
    (h : ∀ a b : Index, a < b →
      x * (mainSlope (generator a b) : Rat) + y * (antiSlope (generator a b) : Rat) = 0) :
    x = 0 ∧ y = 0 := by
  have h₁ := h 0 1 (by decide)
  have h₂ := h 0 2 (by decide)
  obtain ⟨hm₁, ha₁, hm₂, ha₂⟩ := jacobian_pivots
  rw [hm₁, ha₁] at h₁
  rw [hm₂, ha₂] at h₂
  change x * (-8) + y * (-8) = 0 at h₁
  change x * (-8) + y * 8 = 0 at h₂
  grind

/-- The certified direction, in the index order fixed above. -/
def tangentRows : Vector (Vector Int 12) 12 := #v[
  #v[0, -207, -82, 0, 0, 0, 0, 0, 0, 1, 2, -3],
  #v[207, 0, 0, 0, 0, 0, 0, 0, 1, 2, -3, 5],
  #v[82, 0, 0, 0, 0, 0, 0, 2, 0, 1, 4, 7],
  #v[0, 0, 0, 0, 0, 0, 0, 1, 2, 4, 5, 8],
  #v[0, 0, 0, 0, 0, 0, 0, 1, 2, 4, 7, 13],
  #v[0, 0, 0, 0, 0, 0, 1, 0, 2, 4, -5, -26],
  #v[0, 0, 0, 0, 0, -1, 0, 0, 2, 3, 6, 37],
  #v[0, 0, -2, -1, -1, 0, 0, 0, 0, 4, 8, 48],
  #v[0, -1, 0, -2, -2, -2, -2, 0, 0, 0, -6, -58],
  #v[-1, -2, -1, -4, -4, -4, -3, -4, 0, 0, -5, -81],
  #v[-2, 3, -4, -5, -7, 5, -6, -8, 6, 5, 0, 175],
  #v[3, -5, -7, -8, -13, 26, -37, -48, 58, 81, -175, 0]]

def tangent (i j : Index) : Int := (tangentRows.get i).get j

/-- Row-major record of the slopes, independently checked from H and the tangent below. -/
def slopeTable : Vector Int 144 := #v[
  1156, -516, -1132, 500, -508, -1180, -1156, 508, 1172, 1140, -476, 492,
  -808, 872, 808, -840, 824, 848, 816, -824, -792, -872, 800, -832,
  -272, -352, 312, 368, -360, 344, 272, 296, -320, -336, -328, 376,
  80, 40, -8, 56, 24, 8, -64, -40, -16, -32, 0, -48,
  108, -52, -4, -84, 52, 4, 92, -68, -28, 44, 12, -76,
  -96, 64, -104, -120, 144, -112, 120, -136, 72, -56, 96, 128,
  188, -148, 100, -172, 156, -100, -180, -164, 132, 140, -124, 172,
  224, 184, 152, -232, -208, 136, 248, -224, -176, -184, -128, 208,
  -292, -196, 220, 252, 276, 212, 236, -244, 196, -220, -204, -236,
  -428, -300, 332, -332, 364, 340, -316, 300, -260, -308, 284, 324,
  664, -744, -640, 744, 616, -648, 672, 864, -736, -760, -672, 640,
  -524, 1148, -36, -140, -1380, 148, -740, -268, 756, 1444, 740, -1148]

theorem tangent_skew : ∀ i j : Index, tangent i j = -tangent j i := by decide

theorem tangent_in_kernel : mainSlope tangent = 0 ∧ antiSlope tangent = 0 := by decide

def cellRow (p : Fin 144) : Index := ⟨p.val / 12, by omega⟩

def cellCol (p : Fin 144) : Index := ⟨p.val % 12, by omega⟩

def cellSlope (p : Fin 144) : Int := slope tangent (cellRow p) (cellCol p)

theorem slopes_match_table : ∀ p : Fin 144, cellSlope p = slopeTable.get p := by decide

private theorem decode_table : ∀ p : Fin 144, slopeTable.toList.idxOf (slopeTable.get p) = p.val := by
  decide

/-- Distinct row-major cells have distinct squared-entry slopes along the explicit tangent. -/
theorem slopes_separate {p q : Fin 144} (h : p ≠ q) : cellSlope p ≠ cellSlope q := by
  intro he
  rw [slopes_match_table p, slopes_match_table q] at he
  have hi := congrArg (fun s => slopeTable.toList.idxOf s) he
  change slopeTable.toList.idxOf (slopeTable.get p) = slopeTable.toList.idxOf (slopeTable.get q) at hi
  rw [decode_table p, decode_table q] at hi
  exact h (Fin.ext hi)

/-- No squared-entry comparison equals a rational combination of the energy slopes
on every integer skew direction: evaluation at the explicit tangent already separates it. -/
theorem comparison_outside_energy_span {p q : Fin 144} (hpq : p ≠ q) (x y : Rat) :
    ¬ ∀ B : Matrix, (∀ i j : Index, B i j = -B j i) →
        (slope B (cellRow p) (cellCol p) : Rat) - (slope B (cellRow q) (cellCol q) : Rat) =
          x * (mainSlope B : Rat) + y * (antiSlope B : Rat) := by
  intro h
  have hv := h tangent tangent_skew
  rw [tangent_in_kernel.1, tangent_in_kernel.2] at hv
  change (cellSlope p : Rat) - (cellSlope q : Rat) = x * 0 + y * 0 at hv
  have he : (cellSlope p : Rat) = (cellSlope q : Rat) := by grind
  exact slopes_separate hpq (Rat.intCast_inj.mp he)

end HadamardEuler.Paley12
