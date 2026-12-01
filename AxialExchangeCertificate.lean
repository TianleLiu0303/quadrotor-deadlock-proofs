import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Algebra.Ring.Real
import Mathlib.Tactic.Linarith

namespace AxialExchangeCertificate

open Set

/-- A fixed slab that is too narrow for equality of the axial coordinates
forces one member of a required exchange to exceed its retreat allowance. -/
theorem forcedRetreat
    (left right yLeft yRight : ℝ → ℝ) (free : ℝ → ℝ → Prop)
    {T allowance low high separation : ℝ}
    (duration : 0 ≤ T)
    (leftContinuous : Continuous left) (rightContinuous : Continuous right)
    (initial : left 0 < right 0) (final : right T < left T)
    (width : high - low < separation)
    (cover : ∀ x y, free x y → left 0 - allowance ≤ x → x ≤ right 0 + allowance →
      low ≤ y ∧ y ≤ high)
    (feasible : ∀ t ∈ Icc 0 T, free (left t) (yLeft t) ∧ free (right t) (yRight t) ∧
      separation ^ 2 ≤ (left t - right t) ^ 2 + (yLeft t - yRight t) ^ 2) :
    ∃ t ∈ Icc 0 T, left t < left 0 - allowance ∨ right 0 + allowance < right t := by
  let difference : ℝ → ℝ := fun t => left t - right t
  have direction : Continuous difference := leftContinuous.sub rightContinuous
  have between : 0 ∈ Icc (difference 0) (difference T) :=
    ⟨sub_nonpos.mpr initial.le, sub_nonneg.mpr final.le⟩
  obtain ⟨t, time, crossing⟩ := intermediate_value_Icc duration direction.continuousOn between
  change left t - right t = 0 at crossing
  have same : left t = right t := sub_eq_zero.mp crossing
  by_contra! noRetreat
  obtain ⟨leftBound, rightBound⟩ := noRetreat t time
  obtain ⟨leftFree, rightFree, clearance⟩ := feasible t time
  obtain ⟨leftLow, leftHigh⟩ := cover (left t) (yLeft t) leftFree leftBound
    (same.symm ▸ rightBound)
  obtain ⟨rightLow, rightHigh⟩ := cover (right t) (yRight t) rightFree
    (same ▸ leftBound) rightBound
  have lowDiff : -separation < yLeft t - yRight t := by linarith
  have highDiff : yLeft t - yRight t < separation := by linarith
  have tooClose := sq_lt_sq' lowDiff highDiff
  rw [crossing, zero_pow (by decide : (2 : ℕ) ≠ 0), zero_add] at clearance
  exact (not_lt_of_ge clearance) tooClose

#print axioms forcedRetreat

end AxialExchangeCertificate
