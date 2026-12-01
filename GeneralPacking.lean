import OnlinePacking
import Mathlib.Order.Fin.Basic

namespace GeneralPacking

open Set

/-- Subtracting the rank-dependent minimum spacing from each ordinate
leaves a nondecreasing sequence. The first and last ranks bound that
sequence at both ends. -/
theorem rankedBounds {n : ℕ} (y : Fin (n + 1) → ℝ) {ℓ W β : ℝ}
    (lo : ℓ ≤ y 0) (hi : y (Fin.last n) ≤ ℓ + W)
    (gap : ∀ i : Fin n, β ≤ y i.succ - y i.castSucc) :
    ∀ r, ℓ + (r.val : ℝ) * β ≤ y r ∧
      y r ≤ ℓ + W - ((n : ℝ) - (r.val : ℝ)) * β := by
  let z := fun i : Fin (n + 1) => y i - (i.val : ℝ) * β
  have ordered : Monotone z := by
    apply Fin.monotone_iff_le_succ.mpr
    intro i
    dsimp [z]
    simp only [Nat.cast_add, Nat.cast_one]
    linarith [gap i]
  intro r
  have lr := ordered (Fin.zero_le r)
  have ru := ordered (Fin.le_last r)
  dsimp [z] at lr ru
  simp only [Nat.cast_zero, zero_mul, sub_zero] at lr
  constructor <;> linarith

/-- Two rows with `n+1` ranks each. `false` is the forward row and `true`
is the reverse row. Ranks refer to the strict initial lateral order. -/
abbrev Rows (n : ℕ) := Bool × Fin (n + 1)

def advance {n : ℕ} (x : Rows n → ℝ → ℝ) (i : Rows n) (t : ℝ) : ℝ :=
  if i.1 then x i 0 - x i t else x i t - x i 0

private theorem gapAtStop (xₗ xᵤ yₗ yᵤ : ℝ → ℝ)
    (cl : Continuous yₗ) (cu : Continuous yᵤ) {t S d β : ℝ}
    (elapsed : 0 ≤ t) (initial : yₗ 0 < yᵤ 0)
    (nonneg : 0 ≤ S) (spread : S < d) (gap : β ^ 2 = d ^ 2 - S ^ 2)
    (axial : ∀ r ∈ Icc 0 t, |xᵤ r - xₗ r| ≤ S)
    (safe : ∀ r ∈ Icc 0 t, d ^ 2 ≤ (xᵤ r - xₗ r) ^ 2 + (yᵤ r - yₗ r) ^ 2) :
    β ≤ yᵤ t - yₗ t := by
  have strict : S ^ 2 < d ^ 2 := sq_lt_sq' (by linarith) spread
  have ordered : 0 < yᵤ t - yₗ t :=
    OnlinePacking.rankRemains (fun r => yᵤ r - yₗ r) (cu.sub cl) elapsed
      (sub_pos.mpr initial) (by
        intro r hr eq
        have sep := safe r hr
        have x := sq_le_sq' (abs_le.mp (axial r hr)).1 (abs_le.mp (axial r hr)).2
        change yᵤ r - yₗ r = 0 at eq
        rw [eq] at sep
        norm_num at sep
        linarith)
  exact OnlinePacking.orderedSideGap ordered.le (axial t ⟨elapsed, le_rfl⟩)
    (safe t ⟨elapsed, le_rfl⟩) gap

/-- No rank in either row can reach `h` under the retreat cap. A goal set
with progress above `h` for these aircraft therefore requires retreat.
The paper's `k` is `n + 1`. A bound on the largest initial axial spread
implies `rowSpread` for every adjacent pair. -/
theorem firstAdvanceBlocked {n : ℕ} (x y : Rows n → ℝ → ℝ)
    (cx : ∀ i, Continuous (x i)) (cy : ∀ i, Continuous (y i))
    {T δ h S d β G W ℓ : ℝ} (duration : 0 ≤ T) (step : 0 < h)
    (nonneg : 0 ≤ S) (spread : S < d) (gap : β ^ 2 = d ^ 2 - S ^ 2)
    (strict : (G + δ - h) ^ 2 + (W - (n : ℝ) * β) ^ 2 < d ^ 2)
    (order : ∀ (c : Bool) (i : Fin n), y (c, i.castSucc) 0 < y (c, i.succ) 0)
    (rowSpread : ∀ (c : Bool) (i : Fin n),
      |x (c, i.succ) 0 - x (c, i.castSucc) 0| + h + δ ≤ S)
    (crossGap : ∀ i : Fin (n + 1), 2 * h ≤ x (true, i) 0 - x (false, i) 0 ∧
      x (true, i) 0 - x (false, i) 0 ≤ G)
    (cap : ∀ t ∈ Icc 0 T, ∀ i, -δ ≤ advance x i t)
    (strip : ∀ t ∈ Icc 0 T, (∀ i, advance x i t ≤ h) →
      ∀ i, ℓ ≤ y i t ∧ y i t ≤ ℓ + W)
    (safe : ∀ t ∈ Icc 0 T, ∀ i j : Rows n, i ≠ j →
      d ^ 2 ≤ (x j t - x i t) ^ 2 + (y j t - y i t) ^ 2) :
    ∀ i, advance x i T < h := by
  let agents : Finset (Rows n) := Finset.univ
  have ne : agents.Nonempty := ⟨(false, 0), Finset.mem_univ _⟩
  let top : ℝ → ℝ := fun t => agents.sup' ne (advance x · t)
  have cprogress (i : Rows n) : Continuous (advance x i) := by
    rcases i with ⟨c, r⟩
    cases c
    · exact (cx (false, r)).sub continuous_const
    · exact continuous_const.sub (cx (true, r))
  have csup (s : Finset (Rows n)) (hs : s.Nonempty) :
      Continuous (fun t => s.sup' hs (advance x · t)) := by
    induction hs using Finset.Nonempty.cons_induction with
    | singleton i => simpa only [Finset.sup'_singleton] using cprogress i
    | cons i s hi hs ih =>
      simpa only [Finset.sup'_cons hs] using (cprogress i).max ih
  have ctop : Continuous top := csup agents ne
  have start : top 0 < h := by
    apply (Finset.sup'_lt_iff ne).mpr
    intro i _
    simpa [advance] using step
  have leTop (i : Rows n) (r : ℝ) : advance x i r ≤ top r :=
    Finset.le_sup' (advance x · r) (Finset.mem_univ i)
  have final : top T < h := by
    apply OnlinePacking.noExit top ctop duration start strict
    intro t ht first prior
    have inFull (r : ℝ) (hr : r ∈ Icc 0 t) : r ∈ Icc 0 T :=
      ⟨hr.1, hr.2.trans ht.2⟩
    have band (r : ℝ) (hr : r ∈ Icc 0 t) (j : Rows n) :
        -δ ≤ advance x j r ∧ advance x j r ≤ h :=
      ⟨cap r (inFull r hr) j, (leTop j r).trans (prior r hr)⟩
    have axial (c : Bool) (i : Fin n) (r : ℝ) (hr : r ∈ Icc 0 t) :
        |x (c, i.succ) r - x (c, i.castSucc) r| ≤ S := by
      obtain ⟨pl, pu⟩ := band r hr (c, i.succ)
      obtain ⟨ql, qu⟩ := band r hr (c, i.castSucc)
      have available := rowSpread c i
      have initial := abs_le.mp
        (le_rfl : |x (c, i.succ) 0 - x (c, i.castSucc) 0| ≤ _)
      cases c <;> simp [advance] at pl pu ql qu <;>
        exact abs_le.mpr ⟨by linarith [initial.1], by linarith [initial.2]⟩
    have adj (c : Bool) (i : Fin n) : (c, i.castSucc) ≠ (c, i.succ) := by
      intro eq
      have same := congrArg (fun j : Rows n => j.2.val) eq
      simp at same
    have lateral (c : Bool) (i : Fin n) : β ≤ y (c, i.succ) t - y (c, i.castSucc) t :=
      gapAtStop (x (c, i.castSucc)) (x (c, i.succ)) (y (c, i.castSucc)) (y (c, i.succ))
        (cy (c, i.castSucc)) (cy (c, i.succ)) ht.1 (order c i) nonneg spread gap
        (axial c i) (fun r hr => safe r (inFull r hr) _ _ (adj c i))
    have here : t ∈ Icc 0 t := ⟨ht.1, le_rfl⟩
    have bounds := strip t ht (fun i => (band t here i).2)
    have envelope (c : Bool) := rankedBounds (fun i => y (c, i) t)
      (bounds (c, 0)).1 (bounds (c, Fin.last n)).2 (lateral c)
    obtain ⟨⟨c, i⟩, _, largest⟩ := Finset.exists_mem_eq_sup' ne (advance x · t)
    have reaches : advance x (c, i) t = h := largest.symm.trans first
    have hit : advance x (false, i) t = h ∨ advance x (true, i) t = h := by
      cases c
      · exact Or.inl reaches
      · exact Or.inr reaches
    obtain ⟨f0, f1⟩ := band t here (false, i)
    obtain ⟨r0, r1⟩ := band t here (true, i)
    have agree : x (true, i) t - x (false, i) t =
        x (true, i) 0 - x (false, i) 0 - advance x (false, i) t - advance x (true, i) t := by
      simp [advance]
    have dx0 : 0 ≤ x (true, i) t - x (false, i) t := by
      linarith [(crossGap i).1]
    have dxBound : |x (true, i) t - x (false, i) t| ≤ G + δ - h := by
      rw [abs_of_nonneg dx0]
      rcases hit with hit | hit <;> linarith [(crossGap i).2]
    have dyBound : |y (true, i) t - y (false, i) t| ≤ W - (n : ℝ) * β := by
      obtain ⟨fl, fu⟩ := envelope false i
      obtain ⟨rl, ru⟩ := envelope true i
      exact abs_le.mpr ⟨by linarith, by linarith⟩
    exact ⟨_, _, dxBound, dyBound, safe t ht (false, i) (true, i) (by simp)⟩
  intro i
  exact (leTop i T).trans_lt final

#print axioms rankedBounds
#print axioms firstAdvanceBlocked

-- Constants of a six-aircraft witness in a strip of width 2.1d.
example : (24 / 25 : ℝ) ^ 2 = 1 - (7 / 25) ^ 2 ∧
    2 * (7 / 25 : ℝ) ≤ 11 / 10 ∧
    (11 / 10 - 7 / 25 : ℝ) ^ 2 + (21 / 10 - 2 * (24 / 25)) ^ 2 < 1 := by
  norm_num

end GeneralPacking
