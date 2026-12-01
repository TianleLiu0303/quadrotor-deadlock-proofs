import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Algebra.Ring.Real
import Mathlib.Topology.MetricSpace.Pseudo.Defs

namespace RouteExchangeCertificate

open Set

theorem forcedRetreat {P : Type*} [PseudoMetricSpace P]
    (p q : ℝ → P) (s : P → ℝ)
    {T δ d : ℝ} (duration : 0 ≤ T)
    (pContinuous : Continuous (s ∘ p)) (qContinuous : Continuous (s ∘ q))
    (initial : s (p 0) < s (q 0)) (final : s (q T) < s (p T))
    (cover : ∀ t ∈ Icc 0 T, s (p t) = s (q t) →
      s (p 0) - δ ≤ s (p t) → s (q t) ≤ s (q 0) + δ →
      dist (p t) (q t) < d)
    (safe : ∀ t ∈ Icc 0 T, d ≤ dist (p t) (q t)) :
    ∃ t ∈ Icc 0 T, s (p t) < s (p 0) - δ ∨ s (q 0) + δ < s (q t) := by
  let diff : ℝ → ℝ := fun t => s (p t) - s (q t)
  have hdiff : Continuous diff := pContinuous.sub qContinuous
  have inRange : (0 : ℝ) ∈ Icc (diff 0) (diff T) :=
    ⟨sub_nonpos.mpr initial.le, sub_nonneg.mpr final.le⟩
  obtain ⟨t, time, zero⟩ := intermediate_value_Icc duration hdiff.continuousOn inRange
  have same : s (p t) = s (q t) := sub_eq_zero.mp zero
  by_cases hp : s (p t) < s (p 0) - δ
  · exact ⟨t, time, Or.inl hp⟩
  by_cases hq : s (q 0) + δ < s (q t)
  · exact ⟨t, time, Or.inr hq⟩
  exact ((not_lt_of_ge (safe t time)) (cover t time same (le_of_not_gt hp) (le_of_not_gt hq))).elim

#print axioms forcedRetreat

end RouteExchangeCertificate
