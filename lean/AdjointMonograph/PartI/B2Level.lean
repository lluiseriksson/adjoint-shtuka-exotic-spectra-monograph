import AdjointMonograph.PartI.RankTwo
namespace AdjointShadow.PartI

set_option maxRecDepth 1000000 in
/-- **Theorem B at finite level.**  On the `n`-torsion of the maximal torus of SO(5), for every
`n ≤ 18`: two isospectral points are conjugate or form a pair of the family. -/
theorem b2_classified_le_18 : (List.range 19).all b2classified = true := by decide +kernel

end AdjointShadow.PartI
