import AdjointMonograph.PartI.RankTwo
namespace AdjointShadow.PartI

set_option maxRecDepth 1000000 in
/-- Theorem A on the 26-torsion (this level contains the sporadic pair of order 13). -/
theorem g2_classified_26 : g2classified 26 = true := by decide +kernel

end AdjointShadow.PartI
