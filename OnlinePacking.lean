import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Order.Compact
import Mathlib.Topology.Algebra.Ring.Real
import Mathlib.Tactic.Linarith

namespace OnlinePacking

open Set

/-- A continuous advance must reach the boundary for the first time. -/
theorem firstBoundary (progress : ℝ → ℝ) (continuous : Continuous progress)
    {H step : ℝ} (duration : 0 ≤ H) (initial : progress 0 < step)
    (reaches : step ≤ progress H) :
    ∃ t ∈ Icc 0 H, progress t = step ∧ ∀ s ∈ Icc 0 t, progress s ≤ step := by
  let blocked := Icc 0 H ∩ {t | step ≤ progress t}
  have compact : IsCompact blocked :=
    isCompact_Icc.inter_right (isClosed_le continuous_const continuous)
  obtain ⟨t, ht, least⟩ := compact.exists_isLeast ⟨H, ⟨⟨duration, le_rfl⟩, reaches⟩⟩
  have htRange : t ∈ Icc 0 H := ht.1
  have htHit : step ≤ progress t := ht.2
  obtain ⟨r, hr, value⟩ :=
    intermediate_value_Icc htRange.1 continuous.continuousOn ⟨initial.le, htHit⟩
  have hrBlocked : r ∈ blocked := ⟨⟨hr.1, hr.2.trans htRange.2⟩, value.ge⟩
  have eq : t = r := le_antisymm (least hrBlocked) hr.2
  have hit : progress t = step := eq ▸ value
  refine ⟨t, htRange, hit, ?_⟩
  intro s hs
  rcases lt_or_eq_of_le hs.2 with earlier | same
  · by_contra! exceeds
    have inside : s ∈ blocked := ⟨⟨hs.1, hs.2.trans htRange.2⟩, exceeds.le⟩
    exact (not_lt_of_ge (least inside)) earlier
  · exact same ▸ hit.le

/-- The sign of the lateral order is preserved up to the first contact. -/
theorem rankRemains (gap : ℝ → ℝ) (continuous : Continuous gap) {t : ℝ}
    (elapsed : 0 ≤ t) (initial : 0 < gap 0)
    (noContact : ∀ s ∈ Icc 0 t, gap s ≠ 0) : 0 < gap t := by
  by_contra! negative
  obtain ⟨r, hr, hit⟩ :=
    intermediate_value_Icc' elapsed continuous.continuousOn ⟨negative, initial.le⟩
  exact noContact r hr hit

/-- Separation and a bound on axial spread force a lateral gap. -/
theorem orderedSideGap {d axial lateral spread gap : ℝ} (positive : 0 ≤ lateral)
    (limit : |axial| ≤ spread) (separated : d ^ 2 ≤ axial ^ 2 + lateral ^ 2)
    (gapSquared : gap ^ 2 = d ^ 2 - spread ^ 2) : gap ≤ lateral := by
  by_contra! small
  have x := sq_le_sq' (abs_le.mp limit).1 (abs_le.mp limit).2
  have y := sq_lt_sq' (show -gap < lateral by linarith) small
  linarith

/-- Opposing lower ranks and opposing upper ranks share the same bound. -/
theorem rankedEnvelope {lo hi a₀ a₁ b₀ b₁ gap : ℝ}
    (al : lo ≤ a₀) (au : a₁ ≤ hi) (bl : lo ≤ b₀) (bu : b₁ ≤ hi)
    (ag : gap ≤ a₁ - a₀) (bg : gap ≤ b₁ - b₀) :
    |a₀ - b₀| ≤ hi - lo - gap ∧ |a₁ - b₁| ≤ hi - lo - gap := by
  constructor <;> apply abs_le.mpr <;> constructor <;> linarith

/-- A finite-time exit is impossible once the boundary pair is too close. -/
theorem noExit (progress : ℝ → ℝ) (continuous : Continuous progress)
    {H step d axialBound lateralBound : ℝ} (duration : 0 ≤ H)
    (initial : progress 0 < step)
    (strict : axialBound ^ 2 + lateralBound ^ 2 < d ^ 2)
    (boundary : ∀ t ∈ Icc 0 H, progress t = step → (∀ s ∈ Icc 0 t, progress s ≤ step) →
      ∃ axial lateral : ℝ, |axial| ≤ axialBound ∧ |lateral| ≤ lateralBound ∧
        d ^ 2 ≤ axial ^ 2 + lateral ^ 2) : progress H < step := by
  by_contra! reaches
  obtain ⟨t, ht, hit, before⟩ := firstBoundary progress continuous duration initial reaches
  obtain ⟨x, y, xb, yb, sep⟩ := boundary t ht hit before
  have xSq := sq_le_sq' (abs_le.mp xb).1 (abs_le.mp xb).2
  have ySq := sq_le_sq' (abs_le.mp yb).1 (abs_le.mp yb).2
  linarith

#print axioms firstBoundary
#print axioms rankRemains
#print axioms orderedSideGap
#print axioms rankedEnvelope
#print axioms noExit

end OnlinePacking


namespace OnlinePacking

open Set

def advance (x : Fin 4 → ℝ → ℝ) (i : Fin 4) (t : ℝ) : ℝ :=
  if i.val < 2 then x i t - x i 0 else x i 0 - x i t

private theorem rowGap (xₗ xᵤ yₗ yᵤ : ℝ → ℝ)
    (cl : Continuous yₗ) (cu : Continuous yᵤ) {t S d β : ℝ}
    (elapsed : 0 ≤ t) (initial : yₗ 0 < yᵤ 0)
    (nonneg : 0 ≤ S) (spread : S < d) (gap : β ^ 2 = d ^ 2 - S ^ 2)
    (axial : ∀ r ∈ Icc 0 t, |xᵤ r - xₗ r| ≤ S)
    (safe : ∀ r ∈ Icc 0 t, d ^ 2 ≤ (xᵤ r - xₗ r) ^ 2 + (yᵤ r - yₗ r) ^ 2) :
    β ≤ yᵤ t - yₗ t := by
  have strict : S ^ 2 < d ^ 2 := sq_lt_sq' (by linarith) spread
  have ordered : 0 < yᵤ t - yₗ t :=
    rankRemains (fun r => yᵤ r - yₗ r) (cu.sub cl) elapsed (sub_pos.mpr initial) (by
      intro r hr eq
      have sep := safe r hr
      have x := sq_le_sq' (abs_le.mp (axial r hr)).1 (abs_le.mp (axial r hr)).2
      change yᵤ r - yₗ r = 0 at eq
      rw [eq] at sep
      norm_num at sep
      linarith)
  exact orderedSideGap ordered.le (axial t ⟨elapsed, le_rfl⟩) (safe t ⟨elapsed, le_rfl⟩) gap

private theorem tooClose {initialGap a b δ h G d W β dy : ℝ}
    (lo : 2 * h ≤ initialGap) (hi : initialGap ≤ G)
    (pa : -δ ≤ a ∧ a ≤ h) (pb : -δ ≤ b ∧ b ≤ h) (hit : a = h ∨ b = h)
    (dyBound : |dy| ≤ W - β)
    (strict : (G + δ - h) ^ 2 + (W - β) ^ 2 < d ^ 2) :
    ¬d ^ 2 ≤ (initialGap - a - b) ^ 2 + dy ^ 2 := by
  have dxLo : 0 ≤ initialGap - a - b := by linarith [pa.2, pb.2]
  have dxHi : initialGap - a - b ≤ G + δ - h := by
    rcases hit with hit | hit <;> linarith [pa.1, pb.1]
  have xq := sq_le_sq' (show -(G + δ - h) ≤ initialGap - a - b by linarith) dxHi
  have yq := sq_le_sq' (abs_le.mp dyBound).1 (abs_le.mp dyBound).2
  linarith

/-- An axial first-advance packing certificate for two rows meeting in a corridor.
The four agents are indexed west low, west high, east low, and east high. -/
theorem fourAircraftBlocked (x y : Fin 4 → ℝ → ℝ)
    (cx : ∀ i, Continuous (x i)) (cy : ∀ i, Continuous (y i))
    {T δ h S d β G W lower : ℝ} (duration : 0 ≤ T) (step : 0 < h)
    (nonneg : 0 ≤ S) (spread : S < d) (gap : β ^ 2 = d ^ 2 - S ^ 2)
    (strict : (G + δ - h) ^ 2 + (W - β) ^ 2 < d ^ 2)
    (orderW : y 0 0 < y 1 0) (orderE : y 2 0 < y 3 0)
    (axialW : |x 1 0 - x 0 0| + h + δ ≤ S)
    (axialE : |x 3 0 - x 2 0| + h + δ ≤ S)
    (gapLow : 2 * h ≤ x 2 0 - x 0 0 ∧ x 2 0 - x 0 0 ≤ G)
    (gapHigh : 2 * h ≤ x 3 0 - x 1 0 ∧ x 3 0 - x 1 0 ≤ G)
    (cap : ∀ t ∈ Icc 0 T, ∀ i, -δ ≤ advance x i t)
    (strip : ∀ t ∈ Icc 0 T, (∀ i, advance x i t ≤ h) →
      ∀ i, lower ≤ y i t ∧ y i t ≤ lower + W)
    (safe : ∀ t ∈ Icc 0 T, ∀ i j : Fin 4, i ≠ j →
      d ^ 2 ≤ (x j t - x i t) ^ 2 + (y j t - y i t) ^ 2) :
    ∀ i, advance x i T < h := by
  let top := fun t => max (max (advance x 0 t) (advance x 1 t))
                            (max (advance x 2 t) (advance x 3 t))
  have s₀ (t : ℝ) : advance x 0 t = x 0 t - x 0 0 := rfl
  have s₁ (t : ℝ) : advance x 1 t = x 1 t - x 1 0 := rfl
  have s₂ (t : ℝ) : advance x 2 t = x 2 0 - x 2 t := rfl
  have s₃ (t : ℝ) : advance x 3 t = x 3 0 - x 3 t := rfl
  have ctop : Continuous top := by
    simp only [top, s₀, s₁, s₂, s₃]
    exact ((cx 0).sub continuous_const).max ((cx 1).sub continuous_const) |>.max
      ((continuous_const.sub (cx 2)).max (continuous_const.sub (cx 3)))
  have start : top 0 < h := by simpa [top, s₀, s₁, s₂, s₃] using step
  have leTop (i : Fin 4) (r : ℝ) : advance x i r ≤ top r := by
    have cases : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 := by omega
    rcases cases with rfl | rfl | rfl | rfl
    · exact (le_max_left _ _).trans (le_max_left _ _)
    · exact (le_max_right _ _).trans (le_max_left _ _)
    · exact (le_max_left _ _).trans (le_max_right _ _)
    · exact (le_max_right _ _).trans (le_max_right _ _)
  intro i
  by_contra! atEnd
  obtain ⟨t, ht, first, prior⟩ :=
    firstBoundary top ctop duration start (atEnd.trans (leTop i T))
  have inFull (r : ℝ) (hr : r ∈ Icc 0 t) : r ∈ Icc 0 T :=
    ⟨hr.1, hr.2.trans ht.2⟩
  have band (r : ℝ) (hr : r ∈ Icc 0 t) (j : Fin 4) :
      -δ ≤ advance x j r ∧ advance x j r ≤ h :=
    ⟨cap r (inFull r hr) j, (leTop j r).trans (prior r hr)⟩
  have here : t ∈ Icc 0 t := ⟨ht.1, le_rfl⟩
  have hit : ∃ j, advance x j t = h := by
    by_contra! none
    have each (j : Fin 4) : advance x j t < h :=
      lt_of_le_of_ne (band t here j).2 (none j)
    have lt : top t < h :=
      max_lt_iff.mpr ⟨max_lt_iff.mpr ⟨each 0, each 1⟩, max_lt_iff.mpr ⟨each 2, each 3⟩⟩
    linarith
  have axial₁ (r : ℝ) (hr : r ∈ Icc 0 t) : |x 1 r - x 0 r| ≤ S := by
    obtain ⟨p, q⟩ := band r hr 0
    obtain ⟨u, v⟩ := band r hr 1
    rw [s₀] at p q
    rw [s₁] at u v
    have bare := abs_le.mp (le_rfl : |x 1 0 - x 0 0| ≤ |x 1 0 - x 0 0|)
    exact abs_le.mpr ⟨by linarith [bare.1], by linarith [bare.2]⟩
  have axial₂ (r : ℝ) (hr : r ∈ Icc 0 t) : |x 3 r - x 2 r| ≤ S := by
    obtain ⟨p, q⟩ := band r hr 2
    obtain ⟨u, v⟩ := band r hr 3
    rw [s₂] at p q
    rw [s₃] at u v
    have bare := abs_le.mp (le_rfl : |x 3 0 - x 2 0| ≤ |x 3 0 - x 2 0|)
    exact abs_le.mpr ⟨by linarith [bare.1], by linarith [bare.2]⟩
  have gapW := rowGap (x 0) (x 1) (y 0) (y 1) (cy 0) (cy 1) ht.1 orderW
    nonneg spread gap axial₁ (fun r hr => safe r (inFull r hr) 0 1 (by decide))
  have gapE := rowGap (x 2) (x 3) (y 2) (y 3) (cy 2) (cy 3) ht.1 orderE
    nonneg spread gap axial₂ (fun r hr => safe r (inFull r hr) 2 3 (by decide))
  have bounds := strip t ht (fun j => (band t here j).2)
  obtain ⟨low, high⟩ := rankedEnvelope (bounds 0).1 (bounds 1).2 (bounds 2).1 (bounds 3).2 gapW gapE
  have pairLow (face : advance x 0 t = h ∨ advance x 2 t = h) : False := by
    have u : |y 2 t - y 0 t| ≤ W - β := by
      rw [abs_sub_comm]
      linarith
    have agree : x 2 t - x 0 t = (x 2 0 - x 0 0) - advance x 0 t - advance x 2 t := by
      rw [s₀, s₂]
      linarith
    have violation := tooClose gapLow.1 gapLow.2 (band t here 0) (band t here 2) face u strict
    exact violation (agree ▸ safe t ht 0 2 (by decide))
  have pairHigh (face : advance x 1 t = h ∨ advance x 3 t = h) : False := by
    have u : |y 3 t - y 1 t| ≤ W - β := by
      rw [abs_sub_comm]
      linarith
    have agree : x 3 t - x 1 t = (x 3 0 - x 1 0) - advance x 1 t - advance x 3 t := by
      rw [s₁, s₃]
      linarith
    have violation := tooClose gapHigh.1 gapHigh.2 (band t here 1) (band t here 3) face u strict
    exact violation (agree ▸ safe t ht 1 3 (by decide))
  obtain ⟨j, reaches⟩ := hit
  have cases : j = 0 ∨ j = 1 ∨ j = 2 ∨ j = 3 := by omega
  rcases cases with rfl | rfl | rfl | rfl
  · exact pairLow (Or.inl reaches)
  · exact pairHigh (Or.inl reaches)
  · exact pairLow (Or.inr reaches)
  · exact pairHigh (Or.inr reaches)

#print axioms fourAircraftBlocked

end OnlinePacking
