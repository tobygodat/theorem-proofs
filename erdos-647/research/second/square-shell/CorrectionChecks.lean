import SquareShell

/-! Explicit failing predecessors for the two square-correction candidates through D = 10^30. -/

open Erdos647SquareShell

theorem correction_survivors_fail :
    ¬passes 614629903318959953010873115959645719961640777587974280 ∧
    ¬passes 4562697658663309024757752183195622924523872222900474280 := by
  constructor
  · exact not_passes_of_factor (d := 829)
      (q := 614629903318959953010873115959645719961640777587974279 / 829)
      (by decide) (by decide) (by decide)
  · exact not_passes_of_factor (d := 37)
      (q := 4562697658663309024757752183195622924523872222900474279 / 37)
      (by decide) (by decide) (by decide)

#print axioms correction_survivors_fail
