import AdjointMonograph.PartI.RankTwo
namespace AdjointShadow.PartI

set_option maxRecDepth 1000000 in
/-- **Theorem A at finite level.**  On the `n`-torsion of the maximal torus of G2, for every
`n ≤ 16`: two isospectral points are conjugate, or form a pair of the family, or a sporadic pair. -/
theorem g2_classified_le_16 : (List.range 17).all g2classified = true := by decide +kernel

end AdjointShadow.PartI
