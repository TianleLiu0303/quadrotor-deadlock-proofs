import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Algebra.Ring.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

namespace PortalTerminalCut

open Set

/-- A settled terminal can block an entire crossing cut. -/
theorem noCrossing
    (x y : ℝ → ℝ) {T cut gx gy M separation : ℝ}
    (duration : 0 ≤ T) (continuousX : Continuous x)
    (initial : x 0 ≤ cut) (final : cut ≤ x T)
    (cover : ∀ t ∈ Icc 0 T, x t = cut → -M ≤ y t - gy ∧ y t - gy ≤ M)
    (blocked : (cut - gx) ^ 2 + M ^ 2 < separation ^ 2)
    (clearance : ∀ t ∈ Icc 0 T, separation ^ 2 ≤ (x t - gx) ^ 2 + (y t - gy) ^ 2) :
    False := by
  obtain ⟨t, ht, atCut⟩ := intermediate_value_Icc duration continuousX.continuousOn
    (show cut ∈ Icc (x 0) (x T) from ⟨initial, final⟩)
  obtain ⟨lo, hi⟩ := cover t ht atCut
  have transverse : (y t - gy) ^ 2 ≤ M ^ 2 := sq_le_sq' lo hi
  have h := clearance t ht
  rw [atCut] at h
  linarith

/-- The 0.4 m passage with a centerline terminal at x = 2 m. -/
example : ((1.795 : ℝ) - 2)^2 + (0.10 : ℝ)^2 < (0.27 : ℝ)^2 := by norm_num

#print axioms noCrossing

end PortalTerminalCut
