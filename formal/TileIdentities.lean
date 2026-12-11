import Std

namespace HadamardEuler.Tiles

/-- The square of each signed rotated coordinate of a flat pair. -/
theorem rotatedPlus (c s : Rat) (h : c*c + s*s = 1) :
    (c+s)*(c+s) = 1+2*c*s := by grind

theorem rotatedMinus (c s : Rat) (h : c*c + s*s = 1) :
    (c-s)*(c-s) = 1-2*c*s := by grind

/-- Main and reverse tile energies for a rank-one sign block. -/
theorem mainTile (x y : Rat) :
    (1+x)*(1+y) + (1-x)*(1-y) = 2+2*x*y := by grind

theorem reverseTile (x y : Rat) :
    (1+x)*(1-y) + (1-x)*(1+y) = 2-2*x*y := by grind

/-- Sum-angle sine times difference-angle sine on two rational unit circles. -/
theorem orientedEdge (c s d t : Rat) (h₁ : c*c+s*s=1) (h₂ : d*d+t*t=1) :
    (s*d+c*t)*(c*t-s*d) = t*t-s*s := by
  have hc : c*c = 1-s*s := by grind
  have hd : d*d = 1-t*t := by grind
  calc
    (s*d+c*t)*(c*t-s*d) = (c*c)*(t*t) - (s*s)*(d*d) := by grind
    _ = t*t-s*s := by rw [hc, hd]; grind

/-- Telescoping the six edge contributions in either orientation. -/
theorem diagonalCycle (a b c d e f k : Rat) :
    (2+k*(b-a)) + (2+k*(c-b)) + (2+k*(d-c)) +
    (2+k*(e-d)) + (2+k*(f-e)) + (2+k*(a-f)) = 12 := by grind

structure Circle where
  c : Rat
  s : Rat
  unit : c*c + s*s = 1

def Circle.mul (u v : Circle) : Circle where
  c := u.c*v.c-u.s*v.s
  s := u.s*v.c+u.c*v.s
  unit := by
    have hu := u.unit
    have hv := v.unit
    calc
      _ = (u.c*u.c+u.s*u.s)*(v.c*v.c+v.s*v.s) := by grind
      _ = 1 := by rw [hu,hv]; simp

def Circle.conj (u : Circle) : Circle where
  c := u.c
  s := -u.s
  unit := by have hu := u.unit; grind

def Circle.twice (u : Circle) : Circle := u.mul u

/-- With endpoint rotations u,v, the edge uses u*v and conj(u)*v. -/
theorem edgeRotationProduct (u v : Circle) :
    (u.mul v).twice.s * (u.conj.mul v).twice.s =
    v.twice.s*v.twice.s - u.twice.s*u.twice.s := by
  have h := orientedEdge u.twice.c u.twice.s v.twice.c v.twice.s
            u.twice.unit v.twice.unit
  simp only [Circle.twice, Circle.mul, Circle.conj] at h ⊢
  grind

def mainEdge (u v : Circle) : Rat :=
  let l := (u.mul v).twice.s
  let r := (u.conj.mul v).twice.s
  (1+l)*(1+r) + (1-l)*(1-r)

def antiEdge (u v : Circle) : Rat :=
  let l := (u.mul v).twice.s
  let r := (u.conj.mul v).twice.s
  (1+l)*(1-r) + (1-l)*(1+r)

theorem mainEdgeValue (u v : Circle) :
    mainEdge u v = 2+2*(v.twice.s*v.twice.s-u.twice.s*u.twice.s) := by
  unfold mainEdge
  rw [mainTile]
  grind [edgeRotationProduct]

theorem antiEdgeValue (u v : Circle) :
    antiEdge u v = 2+(-2)*(v.twice.s*v.twice.s-u.twice.s*u.twice.s) := by
  unfold antiEdge
  rw [reverseTile]
  grind [edgeRotationProduct]

theorem sixMain (a b c d e f : Circle) :
    mainEdge a b + mainEdge b c + mainEdge c d + mainEdge d e +
    mainEdge e f + mainEdge f a = 12 := by
  simp only [mainEdgeValue]
  apply diagonalCycle

theorem sixAnti (a b c d e f : Circle) :
    antiEdge a b + antiEdge b c + antiEdge c d + antiEdge d e +
    antiEdge e f + antiEdge f a = 12 := by
  simp only [antiEdgeValue]
  apply diagonalCycle

end HadamardEuler.Tiles
