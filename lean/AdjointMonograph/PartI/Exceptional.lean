import AdjointMonograph.Basic
import AdjointMonograph.RootData
import AdjointMonograph.PartI.Data
/-
Exotic isospectral pairs in the exceptional groups.  For each type the file checks, by kernel
evaluation:
  * (in `AdjointMonograph.RootData`) the root data: the listed vectors have nonnegative coordinates,
    the right norms for the Gram matrix of the type, and are pairwise distinct;
  * both points have the stated order `n` (Kac coordinates: `θ(x) ≤ 1` is checked in the paper's
    certificate; here only the root values modulo `n` matter);
  * the adjoint spectra of the two points coincide;
  * the invariants `I₂`, `I₃` of the root systems of the centralisers differ, so that `y` is not
    conjugate, even under outer automorphisms, to any power `x^k` with `gcd(k, n) = 1`.
-/
namespace AdjointShadow.PartI

/-! ### G2, order 4 -/

theorem g2_pair_isospectral : spec posG2 ordG2 xG2 = spec posG2 ordG2 yG2 := by decide +kernel
theorem g2_pair_spectrum : spec posG2 ordG2 xG2 = [2, 4, 2, 4] := by decide +kernel
theorem g2_pair_invariants :
    inv3 posG2 ordG2 xG2 = 8 ∧ inv3 posG2 ordG2 yG2 = 12 := by decide +kernel

/-! ### F4, order 3 -/

theorem f4_pair_isospectral : spec posF4 ordF4 xF4 = spec posF4 ordF4 yF4 := by decide +kernel
theorem f4_pair_spectrum : spec posF4 ordF4 xF4 = [18, 15, 15] := by decide +kernel
set_option maxRecDepth 100000 in
theorem f4_pair_invariants :
    inv3 posF4 ordF4 xF4 = 324 ∧ inv3 posF4 ordF4 yF4 = 288 := by decide +kernel

/-! ### E6, order 4 -/

theorem e6_pair_isospectral : spec posE6 ordE6 xE6 = spec posE6 ordE6 yE6 := by decide +kernel
theorem e6_pair_spectrum : spec posE6 ordE6 xE6 = [14, 20, 18, 20] := by decide +kernel
set_option maxRecDepth 100000 in
theorem e6_pair_invariants :
    inv2 posE6 ordE6 xE6 = 24 ∧ inv2 posE6 ordE6 yE6 = 48 := by decide +kernel

/-! ### E7, order 3 -/

set_option maxRecDepth 100000 in
theorem e7_pair_isospectral : spec posE7 ordE7 xE7 = spec posE7 ordE7 yE7 := by decide +kernel
set_option maxRecDepth 100000 in
theorem e7_pair_spectrum : spec posE7 ordE7 xE7 = [42, 42, 42] := by decide +kernel
set_option maxRecDepth 100000 in
theorem e7_pair_invariants :
    inv2 posE7 ordE7 xE7 = 480 ∧ inv2 posE7 ordE7 yE7 = 420 := by decide +kernel

/-! ### E8, order 24 -/

set_option maxRecDepth 100000 in
/-- The two elements of order 24 of E8 have the same adjoint spectrum. -/
theorem e8_pair_isospectral : spec posE8 ordE8 xE8 = spec posE8 ordE8 yE8 := by decide +kernel

set_option maxRecDepth 100000 in
/-- Multiplicities of `exp(2πi j/24)`, `j = 0..23`, among the 240 root values: the characteristic
polynomial of `Ad(x)` is `Φ₁²² Φ₂¹⁶ Φ₃¹⁵ Φ₄⁸ Φ₆¹² Φ₈⁸ Φ₁₂³ Φ₂₄¹²` (14 + 8 = 22 for `j = 0`). -/
theorem e8_pair_spectrum :
    spec posE8 ordE8 xE8 =
      [14, 12, 3, 8, 12, 12, 8, 12, 15, 8, 3, 12, 16, 12, 3, 8, 15, 12, 8, 12, 12, 8, 3, 12] := by
  decide +kernel

set_option maxRecDepth 100000 in
/-- The centralisers have root systems with 14 roots each, of types `A₂ + 4A₁` and `A₃ + A₁`:
the invariant `I₂` takes the values 12 and 48. -/
theorem e8_pair_invariants :
    (zeroRoots posE8 ordE8 xE8).length = 14 ∧ (zeroRoots posE8 ordE8 yE8).length = 14 ∧
    inv2 posE8 ordE8 xE8 = 12 ∧ inv2 posE8 ordE8 yE8 = 48 := by decide +kernel

/-- Both points have order exactly 24 and lie in the fundamental alcove: the coordinates are
nonnegative, `θ(x) ≤ 1` for the highest root `θ = (2,3,4,6,5,4,3,2)`, and each point has a Kac label
equal to `1` (so the gcd of its Kac labels is 1). -/
theorem e8_pair_alcove :
    dotI [2, 3, 4, 6, 5, 4, 3, 2] xE8 = 24 ∧ dotI [2, 3, 4, 6, 5, 4, 3, 2] yE8 = 20 ∧
    xE8.all (fun c => decide (0 ≤ c)) = true ∧ yE8.all (fun c => decide (0 ≤ c)) = true ∧
    xE8.contains 1 = true ∧ yE8.contains 1 = true := by
  decide +kernel

end AdjointShadow.PartI
