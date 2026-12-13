import AdjointMonograph.RootData
/-
Character identities in the representation rings of F4 and G2 (Theorem E of the paper).

A character is a finite multiset of weights, here a list of integer vectors in fundamental-weight
coordinates.  Let `A_μ = Σ_w det(w) e^{wμ}`, so that `χ_λ = A_{λ+ρ} / A_ρ` (Weyl).  For a
`W`-invariant multiset `X` one has `X · A_ρ = Σ_{a ∈ X} A_{a+ρ}` (Brauer, Klimyk), and
`A_{a+ρ} = det(w) A_{w(a+ρ)}`, which vanishes if `a + ρ` lies on a wall.  Hence

    X = Σ_{a ∈ X} ε(a) χ_{dom(a+ρ) - ρ},

where `dom(a+ρ)` is the dominant conjugate of `a + ρ` and `ε(a)` is the sign of the Weyl group
element used, or `0` on a wall.  The function `domReduce` computes `(dom(a+ρ), ε(a))` with simple
reflections only, and `decomposes C X E` states that the resulting signed sum is `Σ_{(μ,m) ∈ E} m e^μ`.
All data are derived inside Lean from the validated root lists of `RootData`:

  * the weights of the 26 of F4 are `0, 0` and the short roots, those of the 52 are `0, 0, 0, 0` and
    all roots (`f4_char_26`, `f4_char_52` check that these multisets are the irreducible characters
    of highest weights `ω₁` and `ω₄`);
  * `Λ²(26) = 52 + 273`, `26 ⊗ 52 = 26 + 273 + 1053`, `Λ³(26) = 273 + 1053 + 1274`, where
    `273 = V(ω₂)`, `1274 = V(ω₃)`, `1053 = V(ω₁ + ω₄)` (numbering with `α₁, α₂` short);
  * `Λ²(52) = 52 + 1274`;
  * for G2: `Λ²(7) = 7 + 14`.

Lean does not formalise the Weyl character formula; it certifies the finite identities to which the
formula reduces the decompositions.  Independently, `cert/part4.py` checks the same decompositions
by multiplying with the full alternating sum `A_ρ` (1152 terms for F4) and comparing all terms.
-/
namespace AdjointShadow.PartIV

/-- Cartan matrix `C[j][i] = ⟨α_i, α_j^∨⟩ = 2 (α_i, α_j) / (α_j, α_j)` from a Gram matrix. -/
def cartanOf (G : List (List Int)) : List (List Int) :=
  (List.range G.length).map (fun j => (G.getD j []).map (fun g => 2 * g / ((G.getD j []).getD j 1)))

/-- A root (simple-root coordinates) in fundamental-weight coordinates. -/
def toWeight (C : List (List Int)) (b : List Int) : List Int := C.map (fun row => dotI row b)

/-- The `i`-th unit vector of length `r`. -/
def unit (r i : Nat) : List Int := (List.range r).map (fun j => if j == i then 1 else 0)

/-- The simple reflection `s_i(λ) = λ - ⟨λ, α_i^∨⟩ α_i` on weights. -/
def reflectW (C : List (List Int)) (i : Nat) (lam : List Int) : List Int :=
  addV lam ((toWeight C (unit C.length i)).map (fun c => -(lam.getD i 0) * c))

/-- Weights of the roots of norm 2 (the short roots in the non-simply-laced cases). -/
def shortW (G pos : List (List Int)) : List (List Int) :=
  ((allRoots pos).filter (fun b => normI G b == 2)).map (toWeight (cartanOf G))

/-- Weights of all roots. -/
def rootW (G pos : List (List Int)) : List (List Int) := (allRoots pos).map (toWeight (cartanOf G))

/-- Weights of the second exterior power. -/
def wedge2 : List (List Int) → List (List Int)
  | [] => []
  | a :: t => t.map (addV a) ++ wedge2 t

/-- Weights of the third exterior power. -/
def wedge3 : List (List Int) → List (List Int)
  | [] => []
  | a :: t => (wedge2 t).map (addV a) ++ wedge3 t

/-- Weights of a tensor product. -/
def tensor (l m : List (List Int)) : List (List Int) := l.flatMap (fun a => m.map (addV a))

/-- Index of the first negative coordinate. -/
def firstNeg : List Int → Nat → Option Nat
  | [], _ => none
  | c :: t, i => if c < 0 then some i else firstNeg t (i + 1)

/-- Move a weight into the dominant chamber by simple reflections, keeping track of the sign.
Returns `(μ, ε)` with `ε = 0` if the weight lies on a reflection hyperplane (a coordinate vanishes
at some stage), and `ε = 2` if the fuel is exhausted (this never happens in the theorems below:
`decomposes` requires every sign to be `0` or `±1`). -/
def domReduce (C : List (List Int)) : Nat → List Int → Int → List Int × Int
  | 0, lam, _ => (lam, 2)
  | fuel + 1, lam, sg =>
    if lam.any (fun c => c == 0) then (lam, 0)
    else match firstNeg lam 0 with
      | none => (lam, sg)
      | some i => domReduce C fuel (reflectW C i lam) (-sg)

/-- The signed dominant terms `(dom(a + ρ), ε(a))`, `a ∈ X`. -/
def domTerms (C : List (List Int)) (X : List (List Int)) : List (List Int × Int) :=
  X.map (fun a => domReduce C 200 (a.map (fun c => c + 1)) 1)

/-- The coefficient of `e^μ` in a list of signed terms. -/
def net (T : List (List Int × Int)) (mu : List Int) : Int :=
  (T.filter (fun t => t.1 == mu)).foldl (fun s t => s + t.2) 0

/-- `Σ_{a ∈ X} ε(a) e^{dom(a+ρ)} = Σ_{(μ, m) ∈ E} m e^μ`: every sign is `0` or `±1`, the coefficient
at every `μ` listed in `E` is the stated one, and the coefficient at every other weight that occurs
with a nonzero sign is `0`.  By the Brauer–Klimyk formula this says `X = Σ m χ_{μ-ρ}`. -/
def decomposes (C : List (List Int)) (X : List (List Int)) (E : List (List Int × Int)) : Bool :=
  let T := (domTerms C X).filter (fun t => t.2 != 0)
  T.all (fun t => t.2 == 1 || t.2 == -1) &&
  E.all (fun e => net T e.1 == e.2) && T.all (fun t => E.any (fun e => e.1 == t.1) || net T t.1 == 0)

/-! ### F4 (simple roots `α₁, α₂` short, `α₃, α₄` long; `ρ = (1,1,1,1)`) -/

def w26 : List (List Int) := [[0, 0, 0, 0], [0, 0, 0, 0]] ++ shortW gramF4 posF4
def w52 : List (List Int) :=
  [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]] ++ rootW gramF4 posF4

def cF4 : List (List Int) := cartanOf gramF4

set_option maxRecDepth 1000000 in
/-- `{0, 0} ∪ {short roots}` is the character of `V(ω₁)`, of dimension 26. -/
theorem f4_char_26 : w26.length = 26 ∧ decomposes cF4 w26 [([2, 1, 1, 1], 1)] = true := by
  decide +kernel

set_option maxRecDepth 1000000 in
/-- `{0, 0, 0, 0} ∪ {roots}` is the character of `V(ω₄)`, the adjoint representation. -/
theorem f4_char_52 : w52.length = 52 ∧ decomposes cF4 w52 [([1, 1, 1, 2], 1)] = true := by
  decide +kernel

set_option maxRecDepth 1000000 in
/-- `Λ²(26) = 52 + 273`, with `273 = V(ω₂)`. -/
theorem f4_wedge2_26 :
    (wedge2 w26).length = 325 ∧
    decomposes cF4 (wedge2 w26) [([1, 1, 1, 2], 1), ([1, 2, 1, 1], 1)] = true := by
  decide +kernel

set_option maxRecDepth 1000000 in
/-- `26 ⊗ 52 = 26 + 273 + 1053`, with `1053 = V(ω₁ + ω₄)`. -/
theorem f4_tensor_26_52 :
    decomposes cF4 (tensor w26 w52) [([2, 1, 1, 1], 1), ([1, 2, 1, 1], 1), ([2, 1, 1, 2], 1)] = true := by
  decide +kernel

set_option maxRecDepth 1000000 in
/-- `Λ³(26) = 273 + 1053 + 1274`, with `1274 = V(ω₃)`. -/
theorem f4_wedge3_26 :
    (wedge3 w26).length = 2600 ∧
    decomposes cF4 (wedge3 w26) [([1, 2, 1, 1], 1), ([2, 1, 1, 2], 1), ([1, 1, 2, 1], 1)] = true := by
  decide +kernel

set_option maxRecDepth 1000000 in
/-- `Λ²(52) = 52 + 1274`. -/
theorem f4_wedge2_52 :
    (wedge2 w52).length = 1326 ∧
    decomposes cF4 (wedge2 w52) [([1, 1, 1, 2], 1), ([1, 1, 2, 1], 1)] = true := by
  decide +kernel

/-! ### G2 (`α₁` long, `α₂` short; `ρ = (1,1)`) -/

def w7 : List (List Int) := [[0, 0]] ++ shortW gramG2 posG2
def w14 : List (List Int) := [[0, 0], [0, 0]] ++ rootW gramG2 posG2

def cG2 : List (List Int) := cartanOf gramG2

/-- `{0} ∪ {short roots}` is the character of the 7-dimensional representation `V(ω₂)`. -/
theorem g2_char_7 : w7.length = 7 ∧ decomposes cG2 w7 [([1, 2], 1)] = true := by
  decide +kernel

/-- `{0, 0} ∪ {roots}` is the character of the adjoint representation `V(ω₁)`. -/
theorem g2_char_14 : w14.length = 14 ∧ decomposes cG2 w14 [([2, 1], 1)] = true := by
  decide +kernel

/-- `Λ²(7) = 7 + 14`. -/
theorem g2_wedge2_7 :
    (wedge2 w7).length = 21 ∧ decomposes cG2 (wedge2 w7) [([1, 2], 1), ([2, 1], 1)] = true := by
  decide +kernel

end AdjointShadow.PartIV
