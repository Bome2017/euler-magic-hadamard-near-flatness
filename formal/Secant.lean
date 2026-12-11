import Std

namespace HadamardEuler.Secant

/-- The signed coefficient in the secant X + l Z. -/
def correction (D B : Rat) : Rat := (-D) / (2 * B)

theorem correction_cancel (D B : Rat) (hB : B ≠ 0) :
    D + 2 * correction D B * B = 0 := by
  have h₂ : 2 * B ≠ 0 := by grind
  have h := Rat.div_mul_cancel (a := -D) h₂
  unfold correction
  grind

/-- Sum of products over a finite list of coordinates. -/
def dot {ι : Type} (cells : List ι) (x y : ι → Rat) : Rat :=
  match cells with
  | [] => 0
  | i :: tail => x i * y i + dot tail x y

theorem dot_comm {ι : Type} (cells : List ι) (x y : ι → Rat) :
    dot cells x y = dot cells y x := by
  induction cells with
  | nil => rfl
  | cons i tail ih => simp only [dot, ih]; grind

theorem dot_secant {ι : Type} (cells : List ι) (x z y w : ι → Rat) (l : Rat) :
    dot cells (fun i => x i + l * z i) (fun i => y i + l * w i) =
      dot cells x y + l * (dot cells x w + dot cells z y) + l*l * dot cells z w := by
  induction cells with
  | nil => simp only [dot]; grind
  | cons i tail ih => simp only [dot, ih]; grind

/-- With common Gram entry g and cancelling cross terms, the secant Gram
entry is (1+l²)g. This includes g=0 for off-diagonal entries. -/
theorem gram_entry {ι : Type} (cells : List ι) (x z y w : ι → Rat) (l g : Rat)
    (hx : dot cells x y = g) (hz : dot cells z w = g)
    (hcross : dot cells x w + dot cells z y = 0) :
    dot cells (fun i => x i + l*z i) (fun i => y i + l*w i) = g * (1+l*l) := by
  rw [dot_secant, hx, hz, hcross]
  grind

theorem energy_secant {ι : Type} (cells : List ι) (x z : ι → Rat) (l : Rat) :
    dot cells (fun i => x i + l*z i) (fun i => x i + l*z i) =
      dot cells x x + 2*l*dot cells x z + l*l*dot cells z z := by
  rw [dot_secant, dot_comm cells z x]
  grind

/-- If the two diagonals together have square sum 2n in X and their cross
terms cancel, correcting the main diagonal corrects the reverse one as well. -/
theorem diagonal_energies {ι : Type} (main rev : List ι) (x z : ι → Rat) (n D B : Rat)
    (hB : B ≠ 0) (hc : dot main x z = B)
    (hx : dot main x x = n + D) (hSum : dot main x x + dot rev x x = 2*n)
    (hCross : dot main x z + dot rev x z = 0)
    (hz₁ : dot main z z = n) (hz₂ : dot rev z z = n) :
    let l := correction D B
    let y := fun i => x i + l*z i
    dot main y y = n * (1+l*l) ∧ dot rev y y = n * (1+l*l) := by
  dsimp only
  have hc' : dot rev x z = -B := by grind
  have hx' : dot rev x x = n-D := by grind
  have h := correction_cancel D B hB
  constructor
  · rw [energy_secant, hx, hc, hz₁]
    grind
  · rw [energy_secant, hx', hc', hz₂]
    grind

/-- The Frobenius cross term of two rank-one 2-by-2 tiles vanishes when their
right factors have zero inner product. -/
theorem tile_cross (a b c d u v w z : Rat) (h : u*w + v*z = 0) :
    (a*u)*(c*w) + (a*v)*(c*z) + (b*u)*(d*w) + (b*v)*(d*z) = 0 := by
  calc
    _ = (a*c+b*d)*(u*w+v*z) := by grind
    _ = 0 := by rw [h]; simp

/-- Vanishing constant and linear defect coefficients force the two corresponding
correction coefficients to vanish, by comparing coefficients in D + 2 l B = 0. -/
theorem correction_jet (B₀ B₁ l₀ l₁ : Rat) (hb : B₀ ≠ 0)
    (h₀ : 2*l₀*B₀ = 0) (h₁ : 2*(l₁*B₀+l₀*B₁) = 0) :
    l₀ = 0 ∧ l₁ = 0 := by grind

/-- Coefficient of degree one of a square after a correction with zero first jet. -/
theorem square_jet (x₀ x₁ z₀ z₁ l₀ l₁ : Rat) (h₀ : l₀ = 0) (h₁ : l₁ = 0) :
    2*(x₀+l₀*z₀)*(x₁+l₀*z₁+l₁*z₀) = 2*x₀*x₁ := by
  rw [h₀, h₁]
  grind

end HadamardEuler.Secant
