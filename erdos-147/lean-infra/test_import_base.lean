import JanzerBase

/-!
Smoke test verifying fast incremental compilation against precompiled `JanzerBase.olean`
and demonstrating the drop-in API for odd `r ≥ 5` proofs.
-/

open SimpleGraph Finset Filter Asymptotics Matrix JanzerToolkit JanzerBase
open scoped Classical

namespace DropInSmokeTest

theorem smoke_check_dropin
    (h_odd : ∀ r : ℕ, 5 ≤ r → Odd r → ∀ ε : ℝ, 0 < ε →
      ε ≤ 2 / ((r : ℝ) * ((r : ℝ) + 1)) → ∀ K : ℝ, 0 < K →
      ∃ (W : Type) (_ : Fintype W) (_ : Nonempty W) (H : SimpleGraph W),
        H.IsRegularOfDegree r ∧
        ∀ᶠ m : ℕ in atTop, ∀ G : SimpleGraph (Fin m), G.IsBipartite →
          (m : ℝ) ^ (2 - 2 / (r : ℝ) + ε) / 6 ≤ #G.edgeFinset →
          (∀ v, (G.degree v : ℝ) ≤ K * (m : ℝ) ^ (1 - 2 / (r : ℝ) + ε)) → H ⊑ G) :
    type_of% @Erdos147.erdos_147.variants.janzer_conjecture :=
  main_from_odd_ge_five_regularized h_odd

end DropInSmokeTest
