import Paley12

/-! Finite sign and jet certificates for the paired-rotation curve at a permuted Paley matrix. -/
namespace HadamardEuler.Curve12

open HadamardEuler.Paley12

set_option maxRecDepth 32768
set_option maxHeartbeats 6000000

abbrev PairIndex := Fin 6
abbrev Jet := Int × Int

def rowPairs : Vector (Index × Index) 6 := #v[(0,1), (2,3), (4,5), (6,11), (7,10), (8,9)]
def colPairs : Vector (Index × Index) 6 := #v[(0,9), (1,5), (2,4), (3,7), (6,10), (8,11)]

def top (p : PairIndex) : Index := ⟨p.val, by omega⟩
def bottom (p : PairIndex) : Index := reversal (top p)
def pairIndex (i : Index) : PairIndex :=
  if h : i.val < 6 then ⟨i.val, h⟩ else ⟨11 - i.val, by omega⟩

def reorder (pairs : Vector (Index × Index) 6) (i : Index) : Index :=
  let pair := pairs.get (pairIndex i)
  if i.val < 6 then pair.1 else pair.2

def rowOrder := reorder rowPairs
def colOrder := reorder colPairs

def IsPermutation12 (f : Index → Index) : Prop :=
  (∀ i j, f i = f j → i = j) ∧ (∀ j, ∃ i, f i = j)

theorem orders_are_permutations : IsPermutation12 rowOrder ∧ IsPermutation12 colOrder := by
  unfold IsPermutation12
  decide

/-- The flat point uses the very same H as the first-order transversality proof. -/
def flat (i j : Index) : Int := H (rowOrder i) (colOrder j)

theorem flat_gram : ∀ i j : Index,
    sum12 (fun k => flat i k * flat j k) = if i = j then 12 else 0 := by decide

def rowSign (p q : PairIndex) : Int := flat (top p) (top q) * flat (bottom p) (top q)
def colSign (p q : PairIndex) : Int := flat (top p) (top q) * flat (top p) (bottom q)

/-- A nonzero pivot and a zero determinant certify rank exactly one in every signed tile. -/
theorem all_tiles_rank_one : ∀ p q : PairIndex,
    flat (top p) (top q) ≠ 0 ∧
    flat (top p) (top q) * flat (bottom p) (bottom q) =
      flat (top p) (bottom q) * flat (bottom p) (top q) := by decide

/-- The tile is h times the outer product (1,u)ᵀ(1,v) of its reconstructed signs. -/
theorem tile_sign_factorization : ∀ p q : PairIndex,
    let h := flat (top p) (top q)
    let u := rowSign p q
    let v := colSign p q
    h*h = 1 ∧ u*u = 1 ∧ v*v = 1 ∧
    flat (bottom p) (top q) = h*u ∧ flat (top p) (bottom q) = h*v ∧
    flat (bottom p) (bottom q) = h*u*v := by decide

def vertices : Vector Int 6 := #v[1, 5, 8, 7, 2, 9]
def next (p : PairIndex) : PairIndex := ⟨(p.val + 1) % 6, by omega⟩
def rowFreq (p : PairIndex) : Int := vertices.get p + vertices.get (next p)

def colFreq (p : PairIndex) : Int :=
  (vertices.get (next p) - vertices.get p) * flat (bottom p) (top p) * flat (top p) (bottom p)

theorem frequency_values :
    (List.ofFn rowFreq) = [6,13,15,9,11,10] ∧ (List.ofFn colFreq) = [-4,3,1,-5,-7,8] := by
  decide

/-- Multiplying the oriented column frequency by the diagonal tile signs recovers the edge difference. -/
theorem diagonal_edge_orientation : ∀ p : PairIndex,
    rowSign p p * colSign p p * colFreq p = vertices.get (next p) - vertices.get p := by
  decide

def signedFrequencies (i j : Index) : Int × Int :=
  let p := pairIndex i
  let q := pairIndex j
  let u := rowSign p q
  let v := colSign p q
  ((if i.val < 6 then u else -u) * rowFreq p, (if j.val < 6 then v else -v) * colFreq q)

/-- The coefficients of t and t² in the squared-entry expansion. -/
def jet (c : Fin 144) : Jet :=
  let (x, y) := signedFrequencies (cellRow c) (cellCol c)
  (4*(x+y), 16*x*y)

/-- A row-major lookup table. Every entry is checked from H, signs and frequencies. -/
def jetTable : Vector Jet 144 := #v[
  (-40,384), (36,288), (28,96), (-44,480), (-4,-672), (8,-768),
  (-56,768), (52,672), (-4,-480), (20,-96), (12,-288), (-8,-384),
  (36,-832), (-64,624), (-56,208), (32,-1040), (80,1456), (-84,1664),
  (-20,-1664), (24,-1456), (72,1040), (-48,-208), (-40,-624), (68,832),
  (76,960), (48,-720), (-56,-240), (-40,-1200), (-88,1680), (28,-1920),
  (92,1920), (-32,-1680), (-80,1200), (-64,240), (72,720), (44,-960),
  (52,576), (-24,-432), (32,-144), (-16,-720), (-64,1008), (4,-1152),
  (68,1152), (-8,-1008), (-56,720), (40,144), (-48,432), (20,-576),
  (28,-704), (-32,-528), (-40,-176), (-24,-880), (72,1232), (76,1408),
  (12,-1408), (16,-1232), (-64,880), (-48,176), (-56,528), (60,704),
  (56,640), (28,-480), (36,-160), (-60,800), (-12,-1120), (-8,-1280),
  (-72,1280), (-68,1120), (-20,-800), (44,160), (52,480), (24,-640),
  (-24,-640), (-52,480), (-44,160), (20,-800), (68,1120), (72,1280),
  (8,-1280), (12,-1120), (60,800), (-36,-160), (-28,-480), (-56,640),
  (-60,704), (56,528), (48,176), (64,880), (-16,-1232), (-12,-1408),
  (-76,1408), (-72,1232), (24,-880), (40,-176), (32,-528), (-28,-704),
  (-20,-576), (48,432), (-40,144), (56,720), (8,-1008), (-68,1152),
  (-4,-1152), (64,1008), (16,-720), (-32,-144), (24,-432), (-52,576),
  (-44,-960), (-72,720), (64,240), (80,1200), (32,-1680), (-92,1920),
  (-28,-1920), (88,1680), (40,-1200), (56,-240), (-48,-720), (-76,960),
  (-68,832), (40,-624), (48,-208), (-72,1040), (-24,-1456), (20,-1664),
  (84,1664), (-80,1456), (-32,-1040), (56,208), (64,624), (-36,-832),
  (8,-384), (-12,-288), (-20,-96), (4,-480), (-52,672), (56,768),
  (-8,-768), (4,-672), (44,480), (-28,96), (-36,288), (40,384)]

theorem jets_match : ∀ c : Fin 144, jet c = jetTable.get c := by decide

private theorem recover : ∀ c : Fin 144, jetTable.toList.idxOf (jetTable.get c) = c.val := by
  decide

theorem jets_separate {p q : Fin 144} (h : p ≠ q) : jet p ≠ jet q := by
  intro he
  rw [jets_match p, jets_match q] at he
  have hi := congrArg (fun s => jetTable.toList.idxOf s) he
  change jetTable.toList.idxOf (jetTable.get p) = jetTable.toList.idxOf (jetTable.get q) at hi
  rw [recover p, recover q] at hi
  exact h (Fin.ext hi)

theorem jets_in_order : List.ofFn jet = jetTable.toList := by
  calc
    List.ofFn jet = List.ofFn (fun c => jetTable.get c) := congrArg List.ofFn (funext jets_match)
    _ = jetTable.toList := by decide

/-- Row k contains the gaps against later cells only. Thus every unordered pair is visited once.
On a linear tie record the quadratic gap; otherwise record the linear gap. -/
def gapRows (ties : Bool) : List Jet → List (List Nat)
  | [] => []
  | a :: rest =>
    (rest.filterMap (fun b =>
      if a.1 == b.1 then
        if ties then some (a.2 - b.2).natAbs else none
      else if ties then none else some (a.1 - b.1).natAbs)) :: gapRows ties rest

def gapStatistics (ties : Bool) (xs : List Jet) : Nat × Option Nat :=
  let rows := gapRows ties xs
  ((rows.map List.length).sum, (rows.filterMap List.min?).min?)

theorem tied_pair_statistics : gapStatistics true (List.ofFn jet) = (190, some 32) := by
  rw [jets_in_order]
  decide

theorem linear_pair_statistics : gapStatistics false (List.ofFn jet) = (10106, some 4) := by
  rw [jets_in_order]
  decide

theorem linear_profile :
    let xs := (List.ofFn jet).map Prod.fst
    xs.eraseDups.length = 46 ∧ xs.min? = some (-92) ∧ xs.max? = some 92 := by
  rw [jets_in_order]
  decide

end HadamardEuler.Curve12
