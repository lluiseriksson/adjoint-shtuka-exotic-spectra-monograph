/-
Adjoint isospectrality: elementary definitions (Lean 4 core only, no Mathlib).

A point of order dividing `n` of a maximal torus is recorded by integers modulo `n`; a root is an
integer vector and its value at the point is a dot product modulo `n`.  By the signed-matching lemma of the paper (Lemma 2.1) two
torus points have the same characteristic polynomial in the adjoint representation if and only if the
sorted lists of the classes `±β(x)`, `β` a positive root, coincide.
-/
namespace AdjointShadow

/-- Insertion into a sorted list. -/
def ins (a : Nat) : List Nat → List Nat
  | [] => [a]
  | b :: l => if a ≤ b then a :: b :: l else b :: ins a l

/-- Insertion sort. -/
def sortN (l : List Nat) : List Nat := l.foldr ins []

/-- The class of `k` modulo `n` up to sign, with representative in `[0, n/2]`. -/
def fold (n k : Nat) : Nat := min (k % n) ((n - k % n) % n)

/-- All pairs `(a, b)` with `a, b < n`. -/
def pairsUpTo (n : Nat) : List (Nat × Nat) :=
  (List.range n).flatMap (fun a => (List.range n).map (fun b => (a, b)))

/-- Dot product of integer vectors. -/
def dotI : List Int → List Int → Int
  | a :: as, b :: bs => a * b + dotI as bs
  | _, _ => 0

/-- Quadratic form `b ↦ (b, b)` for a Gram matrix. -/
def normI (G : List (List Int)) (b : List Int) : Int := dotI b (G.map (fun row => dotI row b))

/-- Componentwise sum and negation. -/
def addV : List Int → List Int → List Int
  | a :: as, b :: bs => (a + b) :: addV as bs
  | _, _ => []

def negV (b : List Int) : List Int := b.map (fun c => -c)

/-- The full root system from a list of positive roots. -/
def allRoots (pos : List (List Int)) : List (List Int) := pos ++ pos.map negV

/-- Value of a root at the point `s / n`, as a residue in `[0, n)`. -/
def val (n : Int) (s b : List Int) : Int := (dotI b s) % n

/-- Multiplicity of the eigenvalue `exp(2πi j / n)` among the root values (both signs). -/
def mult (pos : List (List Int)) (n : Int) (s : List Int) (j : Int) : Nat :=
  ((allRoots pos).filter (fun b => val n s b == j)).length

/-- The adjoint spectrum of the point `s / n`: multiplicities of all `n`-th roots of unity. -/
def spec (pos : List (List Int)) (n : Int) (s : List Int) : List Nat :=
  (List.range n.toNat).map (fun j => mult pos n s (Int.ofNat j))

/-- The roots vanishing at the point: the root system of its centraliser. -/
def zeroRoots (pos : List (List Int)) (n : Int) (s : List Int) : List (List Int) :=
  (allRoots pos).filter (fun b => val n s b == 0)

/-- Number of pairs `(b, c)`, `b ∈ Z`, `c ∈ Y`, with `b + c` a root. -/
def sumPairs (pos : List (List Int)) (Z Y : List (List Int)) : Nat :=
  (Z.map (fun b => (Y.filter (fun c => (allRoots pos).contains (addV b c))).length)).foldl (· + ·) 0

/-- `I₂(x) = #{(β, γ) ∈ Φ_x × Φ_x : β + γ ∈ Φ}`; invariant under `Aut(Φ)` and under `x ↦ x^k`. -/
def inv2 (pos : List (List Int)) (n : Int) (s : List Int) : Nat :=
  sumPairs pos (zeroRoots pos n s) (zeroRoots pos n s)

/-- `I₃(x) = #{(β, γ) ∈ Φ_x × Φ : β + γ ∈ Φ}`; invariant under `Aut(Φ)` and under `x ↦ x^k`. -/
def inv3 (pos : List (List Int)) (n : Int) (s : List Int) : Nat :=
  sumPairs pos (zeroRoots pos n s) (allRoots pos)

/-- Validity of a list of positive roots: vectors of the right length with nonnegative coordinates,
prescribed norms, no repetition. -/
def validRoots (G : List (List Int)) (norms : List Int) (pos : List (List Int)) : Bool :=
  pos.all (fun b => b.length == G.length && b.all (fun c => decide (0 ≤ c)) && norms.contains (normI G b)) &&
  pos.all (fun b => (pos.filter (fun c => c == b)).length == 1)

end AdjointShadow

namespace AdjointShadow

/-- Encoding of a pair `(c, k)` with `0 ≤ c`, `-500 ≤ k` as a natural number. -/
def enc (c k : Int) : Nat := c.toNat * 1000 + (k + 500).toNat

/-- Affine key of the line `a ↦ p/d + a v`: for every positive root `b` the pair
`(b(p) mod d, b(v))` up to simultaneous sign, sorted.  Equal keys give equal adjoint spectra
for every value of the parameter (the line lemma of the paper). -/
def affKey (pos : List (List Int)) (d : Int) (p v : List Int) : List Nat :=
  sortN (pos.map (fun b =>
    let c := (dotI b p) % d
    let k := dotI b v
    min (enc c k) (enc ((-c) % d) (-k))))

/-- The point `q p + v` (simple-root coordinates, to be read modulo `d q`). -/
def famPoint (q : Int) (p v : List Int) : List Int := addV (p.map (fun c => q * c)) v

end AdjointShadow

namespace AdjointShadow

/-- The reflection `s ↦ s - f(s) c` on simple-root coordinates of torus points. -/
def refl (fc : List Int × List Int) (s : List Int) : List Int :=
  addV s (fc.2.map (fun u => -(dotI fc.1 s) * u))

/-- Apply a word of reflections (indices into `R`), first letter first. -/
def applyWord (R : List (List Int × List Int)) (w : List Nat) (s : List Int) : List Int :=
  w.foldl (fun s i => match R[i]? with
    | some fc => refl fc s
    | none => s) s

/-- Reduce all coordinates modulo `n`. -/
def modV (n : Int) (s : List Int) : List Int := s.map (fun c => c % n)

/-- `a x + b v` coordinatewise. -/
def comb (a b : Int) (x v : List Int) : List Int := addV (x.map (fun c => a * c)) (v.map (fun c => b * c))

end AdjointShadow
