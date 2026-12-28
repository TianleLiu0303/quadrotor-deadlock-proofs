import Mathlib.Basic.Real.Basic
import Mathlib.Data.Finset.Max
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/-!
Time required for a certified setback in a scalar progress coordinate.
For finite constant-jerk pieces the displacement inequalities follow from
exact updates. The post-turn speed envelope and the combination of the
time bounds are then proved algebraically.
-/
namespace TurnTime

/-- Local post-turn progress as a function of time since the turning point.
The speed cap bounds every increment. The acceleration cap and zero end
speeds give the quadratic bounds from each endpoint. -/
structure Suffix (x : ℝ → ℝ) (S V A : ℝ) : Prop where
  time : 0 ≤ S
  start : ∀ t, 0 ≤ t → t ≤ S → x t - x 0 ≤ A * t ^ 2 / 2
  finish : ∀ t, 0 ≤ t → t ≤ S → x S - x t ≤ A * (S - t) ^ 2 / 2
  speed : ∀ u v, 0 ≤ u → u ≤ v → v ≤ S → x v - x u ≤ V * (v-u)

/-- The long-distance branch of the rest-to-rest travel envelope. -/
theorem envelope {x : ℝ → ℝ} {S V A : ℝ}
    (v : 0 < V) (a : 0 < A) (q : Suffix x S V A)
    (long : V^2 / A ≤ x S - x 0) :
    x S - x 0 ≤ V*S - V^2/A := by
  have cap : 0 < V / A := div_pos v a
  have area : A * (V / A)^2 = V^2 / A := by field_simp
  have ramp : V * (V / A) = V^2 / A := by field_simp
  have half : 0 ≤ S/2 := by linarith [q.time]
  have short : S/2 ≤ S := by linarith [q.time]
  have enough : V/A ≤ S/2 := by
    by_contra! h
    have small := mul_lt_mul_of_pos_left
      (pow_lt_pow_left₀ h half (by decide : 2 ≠ 0)) a
    linarith [q.start _ half short, q.finish _ half short]
  have bound : V/A ≤ S := by linarith
  have middle : V/A ≤ S-V/A := by linarith
  have upper : S-V/A ≤ S := by linarith
  have lower : 0 ≤ S-V/A := by linarith
  linarith [q.start _ cap.le bound, q.finish _ lower upper, q.speed _ _ cap.le middle upper]

/-- The turn-time contribution. The equation for r avoids any dependence
on how real cube roots are implemented. -/
theorem turn {J τ δ r : ℝ} (j : 0 < J) (hτ : 0 ≤ τ)
    (root : J*r^3 = 6*δ) (cubic : δ ≤ J*τ^3/6) : r ≤ τ := by
  by_contra! h
  have small := mul_lt_mul_of_pos_left
    (pow_lt_pow_left₀ h hτ (by decide : 3 ≠ 0)) j
  linarith

/-- Algebraic time bound for a named aircraft. Time is measured from
the start of the spline, with L the displacement to the fixed endpoint. -/
theorem duration {J V A τ δ r L T : ℝ}
    (j : 0 < J) (v : 0 < V) (a : 0 < A) (hτ : 0 ≤ τ)
    (root : J*r^3 = 6*δ) (cubic : δ ≤ J*τ^3/6)
    (reach : L+δ ≤ V*(T-τ)-V^2/A) :
    r + (L+δ)/V + V/A ≤ T := by
  have turn_le := turn j hτ root cubic
  have ramp : V * (V / A) = V^2 / A := by field_simp
  have suffix : (L+δ)/V ≤ T-τ-V/A := by
    apply (div_le_iff₀ v).2
    linarith
  linarith

/-- Derive the algebraic reach premise from the suffix inequalities.
The actual retreat can be larger than the certified allowance. -/
theorem certified {x : ℝ → ℝ} {J V A τ δ r L T : ℝ}
    (j : 0 < J) (v : 0 < V) (a : 0 < A) (hτ : 0 ≤ τ)
    (d : 0 ≤ δ) (root : J*r^3 = 6*δ) (cubic : δ ≤ J*τ^3/6)
    (long : V^2/A ≤ L) (progress : L+δ ≤ x (T-τ) - x 0)
    (q : Suffix x (T-τ) V A) :
    r + (L+δ)/V + V/A ≤ T := by
  exact duration j v a hτ root cubic
    (progress.trans (envelope v a q (by linarith)))

/-- With only an existential certificate, minimize the branch lower bound
over the possible retreaters, even if no specific aircraft is identified. -/
theorem group {ι : Type*} (W : Finset ι) (ne : W.Nonempty)
    (b : ι → ℝ) {T : ℝ} (retreat : ι → Prop)
    (witness : ∃ i ∈ W, retreat i)
    (each : ∀ i ∈ W, retreat i → b i ≤ T) :
    (W.image b).min' (ne.image b) ≤ T := by
  obtain ⟨i, hi, hr⟩ := witness
  exact (Finset.min'_le _ (b i) (Finset.mem_image_of_mem b hi)).trans (each i hi hr)

/-- Finite exact pieces of scalar constant-jerk motion starting at
displacement zero. The upper bounds on the component use only jerk,
acceleration at endpoints, and speed at endpoints and midpoints. -/
inductive Pieces (J A V v₀ a₀ : ℝ) : ℝ → ℝ → ℝ → ℝ → Prop
  | init : Pieces J A V v₀ a₀ 0 0 v₀ a₀
  | step {t x v a h j : ℝ} (past : Pieces J A V v₀ a₀ t x v a)
      (h0 : 0 ≤ h) (jh : j ≤ J)
      (a1 : a ≤ A) (a2 : a+j*h ≤ A)
      (v1 : v ≤ V) (vm : v+a*h/2+j*h^2/8 ≤ V) (v2 : v+a*h+j*h^2/2 ≤ V) :
      Pieces J A V v₀ a₀ (t+h) (x+v*h+a*h^2/2+j*h^3/6)
        (v+a*h+j*h^2/2) (a+j*h)

theorem from_zero {J A V t x v a : ℝ} (p : Pieces J A V 0 0 t x v a) :
    a ≤ J*t ∧ v ≤ J*t^2/2 ∧ x ≤ J*t^3/6 := by
  induction p with
  | init => simp
  | @step t x v a h j past h0 jh _ _ _ _ _ ih =>
    obtain ⟨ha,hv,hx⟩ := ih
    have ha1 := mul_le_mul_of_nonneg_right ha h0
    have ha2 := mul_le_mul_of_nonneg_right ha (sq_nonneg h)
    have hv1 := mul_le_mul_of_nonneg_right hv h0
    have hj1 := mul_le_mul_of_nonneg_right jh h0
    have hj2 := mul_le_mul_of_nonneg_right jh (sq_nonneg h)
    have hj3 := mul_le_mul_of_nonneg_right jh (pow_nonneg h0 3)
    exact ⟨by linarith, by linarith, by linarith⟩

theorem from_rest {J A V a₀ t x v a : ℝ} (p : Pieces J A V 0 a₀ t x v a) :
    v ≤ A*t ∧ x ≤ A*t^2/2 := by
  induction p with
  | init => simp
  | @step t x v a h j past h0 _ a1 a2 _ _ _ ih =>
    obtain ⟨hv,hx⟩ := ih
    have ha1 := mul_le_mul_of_nonneg_right a1 h0
    have hb1 := mul_le_mul_of_nonneg_right a2 h0
    have ha2 := mul_le_mul_of_nonneg_right a1 (sq_nonneg h)
    have hb2 := mul_le_mul_of_nonneg_right a2 (sq_nonneg h)
    have hv1 := mul_le_mul_of_nonneg_right hv h0
    exact ⟨by linarith, by linarith⟩

/-- Simpson weights integrate quadratic velocity exactly. -/
theorem cruise {J A V v₀ a₀ t x v a : ℝ} (p : Pieces J A V v₀ a₀ t x v a) :
    x ≤ V*t := by
  induction p with
  | init => simp
  | @step t x v a h j past h0 _ _ _ v1 vm v2 ih =>
    have h1 := mul_le_mul_of_nonneg_right v1 h0
    have hm := mul_le_mul_of_nonneg_right vm h0
    have h2 := mul_le_mul_of_nonneg_right v2 h0
    linarith

/-- The retreat prefix uses the reversed progress coordinate. The
post-turn increments are represented in forward time, and terminal
increments also in reverse time with sign reversal. -/
theorem piecewise {x : ℝ → ℝ} {J V A τ δ r L T R vτ aτ : ℝ}
    (j : 0 < J) (v : 0 < V) (a : 0 < A) (hτ : 0 ≤ τ) (hT : τ ≤ T)
    (d : 0 ≤ δ) (root : J*r^3 = 6*δ) (long : V^2/A ≤ L)
    (ret : δ ≤ R) (prefixMotion : Pieces J A V 0 0 τ R vτ aτ)
    (endpt : x (T-τ) - x 0 = L+R)
    (outward : ∀ t, 0 ≤ t → t ≤ T-τ →
      ∃ b w c, Pieces J A V 0 b t (x t-x 0) w c)
    (inward : ∀ t, 0 ≤ t → t ≤ T-τ →
      ∃ b w c, Pieces J A V 0 b (T-τ-t) (x (T-τ)-x t) w c)
    (travel : ∀ u s, 0 ≤ u → u ≤ s → s ≤ T-τ →
      ∃ w₀ b w c, Pieces J A V w₀ b (s-u) (x s-x u) w c) :
    r + (L+δ)/V + V/A ≤ T := by
  apply certified j v a hτ d root (ret.trans (from_zero prefixMotion).2.2)
    long (by linarith : L+δ ≤ x (T-τ)-x 0)
  refine ⟨sub_nonneg.mpr hT, ?_, ?_, ?_⟩
  · intro t ht hs
    obtain ⟨_, _, _, p⟩ := outward t ht hs
    exact (from_rest p).2
  · intro t ht hs
    obtain ⟨_, _, _, p⟩ := inward t ht hs
    exact (from_rest p).2
  · intro u s hu hs h
    obtain ⟨_, _, _, _, p⟩ := travel u s hu hs h
    exact cruise p

end TurnTime

#print axioms TurnTime.envelope
#print axioms TurnTime.turn
#print axioms TurnTime.duration
#print axioms TurnTime.certified
#print axioms TurnTime.group

#print axioms TurnTime.piecewise
