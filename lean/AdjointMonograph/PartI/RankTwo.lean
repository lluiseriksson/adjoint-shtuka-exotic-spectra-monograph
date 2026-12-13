import AdjointMonograph.Basic
/-
Rank two: the isospectral families of G2 and B2 (for every modulus), the short/long duality of G2,
the sporadic pairs of G2, and the complete classification restricted to n-torsion points for small n.

G2.  The maximal torus is that of SU(3) ⊂ G2: triples `(z₁, z₂, z₃)` with `z₁ + z₂ + z₃ = 0` in ℝ/ℤ.
Positive roots: `z₁, z₂, z₃` (short, up to sign) and `z₁ - z₂, z₁ - z₃, z₂ - z₃` (long).  The Weyl
group is `S₃ × {±1}`.

B2.  The maximal torus of SO(5): rotation angles `(θ₁, θ₂)` in ℝ/ℤ.  Positive roots `θ₁, θ₂` (short)
and `θ₁ + θ₂, θ₁ - θ₂` (long).  The Weyl group consists of the signed permutations.
-/
namespace AdjointShadow.PartI

/-! ### The families, for all moduli -/

/-- Positive roots of G2 at the triple `(z₁, z₂, z₃)`. -/
def g2Roots (z₁ z₂ z₃ : Int) : List Int := [z₁, z₂, z₃, z₁ - z₂, z₁ - z₃, z₂ - z₃]

/-- **G2 family.**  Work modulo `N = 4q`, so that `q` represents `1/4`.  For every `a` the triples
`x = (q, a, 3q - a)` and `y = (q, a + 2q, q - a)` (both of sum `≡ 0`) have the same positive-root
values modulo `N`: the list for `x` is a rearrangement of the list for `y`, up to multiples of `N`. -/
theorem g2_family (q a : Int) :
    g2Roots q a (3 * q - a) =
      [q, q - (q - a), (q - (a + 2 * q)) + 4 * q, q - a, (a + 2 * q) - 4 * q,
       ((a + 2 * q) - (q - a)) - 4 * q] := by
  simp only [g2Roots, List.cons.injEq, and_true]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> first | trivial | omega

/-- The right-hand side of `g2_family` lists the roots `w₁, w₁ - w₃, w₁ - w₂, w₃, w₂, w₂ - w₃` of
`y = (w₁, w₂, w₃) = (q, a + 2q, q - a)`, i.e. the entries of `g2Roots y` in the order `0,4,3,2,1,5`. -/
theorem g2_family_is_rearrangement (q a : Int) :
    [q, q - (q - a), q - (a + 2 * q), q - a, a + 2 * q, (a + 2 * q) - (q - a)] =
      [0, 4, 3, 2, 1, 5].map (fun i => (g2Roots q (a + 2 * q) (q - a)).getD i 0) := by
  simp [g2Roots]

/-- Positive roots of B2 at the angles `(θ₁, θ₂)`. -/
def b2Roots (t₁ t₂ : Int) : List Int := [t₁, t₂, t₁ + t₂, t₁ - t₂]

/-- **B2 family.**  Work modulo `N = 3q`.  The points `x = (q, t)` and `y = (q, t + q)` have the same
positive-root values up to sign and multiples of `N`. -/
theorem b2_family (q t : Int) :
    b2Roots q t = [q, -(q - (t + q)), t + q, -(q + (t + q)) + 3 * q] := by
  simp only [b2Roots, List.cons.injEq, and_true]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> first | trivial | omega

theorem b2_family_is_rearrangement (q t : Int) :
    [q, q - (t + q), t + q, q + (t + q)] =
      [0, 3, 1, 2].map (fun i => (b2Roots q (t + q)).getD i 0) := by
  simp [b2Roots]

/-! ### Short/long duality of G2 -/

/-- **Duality.**  For the triple `z` of sum zero put `z' = (z₂ - z₃, z₃ - z₁, z₁ - z₂)` (again of sum
zero).  The short roots of `z'` are the long roots of `z`, and the long roots of `z'` are `-3` times
the short roots of `z`. -/
theorem g2_duality (z₁ z₂ z₃ : Int) (h : z₁ + z₂ + z₃ = 0) :
    (z₂ - z₃) + (z₃ - z₁) + (z₁ - z₂) = 0 ∧
    (z₂ - z₃) - (z₃ - z₁) = -3 * z₃ ∧ (z₃ - z₁) - (z₁ - z₂) = -3 * z₁ ∧
    (z₁ - z₂) - (z₂ - z₃) = -3 * z₂ := by
  omega

/-! ### Finite level: G2 -/

/-- The triple attached to `(z₁, z₂)` modulo `n`. -/
def tripleOf (n : Nat) (z : Nat × Nat) : List Nat :=
  let z1 := z.1 % n; let z2 := z.2 % n; [z1, z2, (2 * n - z1 - z2) % n]

/-- Adjoint spectrum of G2 at a triple: sorted classes `±β` over the six positive roots. -/
def g2spec (n : Nat) (z : Nat × Nat) : List Nat :=
  let z1 := z.1 % n; let z2 := z.2 % n; let z3 := (2 * n - z1 - z2) % n
  sortN [fold n z1, fold n z2, fold n z3, fold n (z1 + n - z2), fold n (z1 + n - z3), fold n (z2 + n - z3)]

def negT (n : Nat) (t : List Nat) : List Nat := t.map (fun k => (n - k) % n)

/-- `t` and `u` are the same triple up to the Weyl group `S₃ × {±1}`. -/
def sameUpToW (n : Nat) (t u : List Nat) : Bool :=
  sortN t == sortN u || sortN (negT n t) == sortN u

/-- Conjugacy in G2 of two torus points. -/
def g2conj (n : Nat) (z w : Nat × Nat) : Bool := sameUpToW n (tripleOf n z) (tripleOf n w)

/-- The family of Theorem A: `z ∼ (q, a, 3q - a)` and `w ∼ (q, a + 2q, q - a)` with `n = 4q`. -/
def g2family (n : Nat) (z w : Nat × Nat) : Bool :=
  n % 4 == 0 &&
  (List.range n).any (fun a =>
    let q := n / 4
    sameUpToW n (tripleOf n z) [q, a, (3 * q + n - a) % n] &&
    sameUpToW n (tripleOf n w) [q, (a + 2 * q) % n, (q + n - a) % n])

/-- The two sporadic pairs of Theorem A: `(1,2,5)/8 ↔ (3,4,1)/8` and `(1,3,9)/13 ↔ (2,6,5)/13`
(written with denominator `n` when `8 ∣ n`, resp. `13 ∣ n`). -/
def g2sporadic (n : Nat) (z w : Nat × Nat) : Bool :=
  let m := fun (a b : List Nat) =>
    (sameUpToW n (tripleOf n z) a && sameUpToW n (tripleOf n w) b) ||
    (sameUpToW n (tripleOf n z) b && sameUpToW n (tripleOf n w) a)
  (n % 8 == 0 && (let k := n / 8; m [k, 2 * k, 5 * k] [3 * k, 4 * k, k])) ||
  (n % 13 == 0 && (let k := n / 13; m [k, 3 * k, 9 * k] [2 * k, 6 * k, 5 * k]))

/-- Theorem A restricted to the `n`-torsion of the torus: any two isospectral points are conjugate,
or form a pair of the family, or form a sporadic pair. -/
def g2classified (n : Nat) : Bool :=
  (pairsUpTo n).all (fun z => (pairsUpTo n).all (fun w =>
    !(g2spec n z == g2spec n w) || g2conj n z w || g2family n z w || g2sporadic n z w))

/-- The sporadic pair of order 8 is isospectral and not conjugate. -/
theorem g2_sporadic_8 : g2spec 8 (1, 2) = g2spec 8 (3, 4) ∧ g2conj 8 (1, 2) (3, 4) = false := by
  decide +kernel

/-- The sporadic pair of order 13 is isospectral and not conjugate; the second point is the square of
the first.  The spectrum consists of every nonzero residue exactly once (up to sign: 1..6). -/
theorem g2_sporadic_13 :
    g2spec 13 (1, 3) = [1, 2, 3, 4, 5, 6] ∧ g2spec 13 (2, 6) = [1, 2, 3, 4, 5, 6] ∧
    g2conj 13 (1, 3) (2, 6) = false := by
  decide +kernel

/-- The smallest pair: order 4, triples `(1,1,2)/4` and `(0,1,3)/4`. -/
theorem g2_order_4 : g2spec 4 (1, 1) = g2spec 4 (0, 1) ∧ g2conj 4 (1, 1) (0, 1) = false := by
  decide +kernel

/-- No non-conjugate isospectral pairs among points of order dividing 2 or 3. -/
theorem g2_rigid_2_3 :
    (pairsUpTo 2).all (fun z => (pairsUpTo 2).all (fun w => !(g2spec 2 z == g2spec 2 w) || g2conj 2 z w)) = true ∧
    (pairsUpTo 3).all (fun z => (pairsUpTo 3).all (fun w => !(g2spec 3 z == g2spec 3 w) || g2conj 3 z w)) = true := by
  decide +kernel

/-! ### Finite level: B2 -/

def b2spec (n : Nat) (z : Nat × Nat) : List Nat :=
  let t1 := z.1 % n; let t2 := z.2 % n
  sortN [fold n t1, fold n t2, fold n (t1 + t2), fold n (t1 + n - t2)]

/-- Conjugacy in SO(5): equality of the angles up to signed permutations. -/
def b2conj (n : Nat) (z w : Nat × Nat) : Bool :=
  sortN [fold n z.1, fold n z.2] == sortN [fold n w.1, fold n w.2]

/-- The family of Theorem B: `z ∼ (q, t)` and `w ∼ (q, t + q)` with `n = 3q`. -/
def b2family (n : Nat) (z w : Nat × Nat) : Bool :=
  n % 3 == 0 &&
  (List.range n).any (fun t =>
    let q := n / 3
    b2conj n z (q, t) && b2conj n w (q, t + q))

def b2classified (n : Nat) : Bool :=
  (pairsUpTo n).all (fun z => (pairsUpTo n).all (fun w =>
    !(b2spec n z == b2spec n w) || b2conj n z w || b2family n z w))

/-- The smallest pair in SO(5): order 3, angles `(1,0)/3` and `(1,1)/3`. -/
theorem b2_order_3 : b2spec 3 (1, 0) = b2spec 3 (1, 1) ∧ b2conj 3 (1, 0) (1, 1) = false := by
  decide +kernel

end AdjointShadow.PartI
