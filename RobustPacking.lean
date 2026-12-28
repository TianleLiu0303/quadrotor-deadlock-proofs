import OnlinePacking
import Mathlib.Order.Fin.Basic

/- A rank-dependent obstruction with bounded position errors.
   For a six-aircraft group use n = 2, P = [0, β₀, β₀ + β₁].
   The two row labels come from the task. Each row is sorted by estimated y.
   The time origin denotes the measured stop, not the release. -/
namespace RobustPacking

open Set

abbrev Rows (n : ℕ) := Bool × Fin (n + 1)

/-- Signed distance beyond the inner face, nonpositive inside. -/
def face {n : ℕ} (a b : Fin (n+1) → ℝ) (c : ℝ)
    (x : Rows n → ℝ → ℝ) (i : Rows n) (t : ℝ) : ℝ :=
  if i.1 then a i.2 + c - x i t else x i t - (b i.2 - c)

def advance {n : ℕ} (x : Rows n → ℝ → ℝ) (i : Rows n) (t : ℝ) : ℝ :=
  if i.1 then x i 0 - x i t else x i t - x i 0

def bands {n : ℕ} (a b : Fin (n+1) → ℝ) (c : ℝ)
    (x : Rows n → ℝ → ℝ) (t : ℝ) : Prop :=
  ∀ i, (a i ≤ x (false, i) t ∧ x (false, i) t ≤ b i - c) ∧
       (a i + c ≤ x (true, i) t ∧ x (true, i) t ≤ b i)

/-- Subtract cumulative rank spacing. Every transformed ordinate lies
    between the same two constants, even with unequal rank spacings. -/
theorem ranked {n : ℕ} (P y : Fin (n+1) → ℝ) {ℓ W : ℝ}
    (lo : ℓ ≤ y 0) (hi : y (Fin.last n) ≤ ℓ + W)
    (gap : ∀ i : Fin n, P i.succ - P i.castSucc ≤ y i.succ - y i.castSucc) :
    ∀ r, ℓ - P 0 ≤ y r - P r ∧ y r - P r ≤ ℓ + W - P (Fin.last n) := by
  let z := fun i => y i - P i
  have monotone : Monotone z := by
    apply Fin.monotone_iff_le_succ.mpr
    intro i
    dsimp [z]
    linarith [gap i]
  intro r
  have l := monotone (Fin.zero_le r)
  have u := monotone (Fin.le_last r)
  dsimp [z] at l u
  constructor <;> linarith

/-- A downward-rounded lower bound β is sufficient. -/
private theorem adjacent (xₗ xᵤ yₗ yᵤ : ℝ → ℝ)
    (cl : Continuous yₗ) (cu : Continuous yᵤ) {t S d β : ℝ}
    (elapsed : 0 ≤ t) (initial : yₗ 0 < yᵤ 0)
    (nonneg : 0 ≤ S) (spread : S < d) (gap : β ^ 2 ≤ d ^ 2 - S ^ 2)
    (axial : ∀ r ∈ Icc 0 t, |xᵤ r - xₗ r| ≤ S)
    (safe : ∀ r ∈ Icc 0 t, d ^ 2 ≤ (xᵤ r - xₗ r) ^ 2 + (yᵤ r - yₗ r) ^ 2) :
    β ≤ yᵤ t - yₗ t := by
  have strict : S ^ 2 < d ^ 2 := sq_lt_sq' (by linarith) spread
  have thin (r) (hr : r ∈ Icc 0 t) : (xᵤ r - xₗ r) ^ 2 ≤ S ^ 2 :=
    sq_le_sq' (abs_le.mp (axial r hr)).1 (abs_le.mp (axial r hr)).2
  have ordered : 0 < yᵤ t - yₗ t :=
    OnlinePacking.rankRemains (fun r => yᵤ r - yₗ r) (cu.sub cl) elapsed
      (sub_pos.mpr initial) (by
        intro r hr eq
        have sep := safe r hr
        change yᵤ r - yₗ r = 0 at eq
        rw [eq] at sep
        norm_num at sep
        linarith [thin r hr])
  by_contra! small
  have y := sq_lt_sq' (show -β < yᵤ t - yₗ t by linarith) small
  linarith [thin t ⟨elapsed, le_rfl⟩, safe t ⟨elapsed, le_rfl⟩]

/-- The boxes may be wider than the coordinate error intervals.
    In particular, one can use aᵣ = x̂_Fᵣ - e - δ and bᵣ = x̂_Rᵣ + e + δ.
    No inference uses the measured state as the true initial state. -/
structure Guard {n : ℕ} (xh yh : Rows n → ℝ) (a b P : Fin (n+1) → ℝ)
    (S : Fin n → ℝ) (e δ c W d : ℝ) : Prop where
  err : 0 ≤ e
  allowance : 0 ≤ δ
  clearance : 0 < c
  outerF : ∀ r, a r ≤ xh (false, r) - e - δ
  outerR : ∀ r, xh (true, r) + e + δ ≤ b r
  innerF : ∀ r, xh (false, r) + e < b r - c
  innerR : ∀ r, a r + c < xh (true, r) - e
  disjoint : ∀ r, b r - a r ≤ 2 * c
  sorted : ∀ (s : Bool) (i : Fin n), yh (s, i.castSucc) + e < yh (s, i.succ) - e
  adj₁ : ∀ i : Fin n, b i.castSucc - a i.succ - c ≤ S i
  adj₂ : ∀ i : Fin n, b i.succ - a i.castSucc - c ≤ S i
  spread : ∀ i, 0 ≤ S i ∧ S i < d
  lateral : ∀ i : Fin n, (P i.succ - P i.castSucc) ^ 2 ≤ d ^ 2 - (S i) ^ 2
  strict : c ^ 2 + (W - (P (Fin.last n) - P 0)) ^ 2 < d ^ 2

/-- Every continuous safe path from any compatible true snapshot stays
    strictly behind every inner face, if it respects the true retreat cap. -/
theorem robustBlocked {n : ℕ} {xh yh : Rows n → ℝ} {a b P : Fin (n+1) → ℝ}
    {S : Fin n → ℝ} {e δ c W d ℓ T : ℝ}
    (test : Guard xh yh a b P S e δ c W d)
    (x y : Rows n → ℝ → ℝ)
    (cx : ∀ i, Continuous (x i)) (cy : ∀ i, Continuous (y i))
    (estimateX : ∀ i, |x i 0 - xh i| ≤ e)
    (estimateY : ∀ i, |y i 0 - yh i| ≤ e)
    (duration : 0 ≤ T)
    (cap : ∀ t ∈ Icc 0 T, ∀ i, -δ ≤ advance x i t)
    (strip : ∀ t ∈ Icc 0 T, bands a b c x t → ∀ i, ℓ ≤ y i t ∧ y i t ≤ ℓ + W)
    (safe : ∀ t ∈ Icc 0 T, ∀ i j : Rows n, i ≠ j →
      d ^ 2 ≤ (x j t - x i t) ^ 2 + (y j t - y i t) ^ 2) :
    ∀ i, face a b c x i T < 0 := by
  let agents : Finset (Rows n) := Finset.univ
  have ne : agents.Nonempty := ⟨(false, 0), Finset.mem_univ _⟩
  let f := face a b c x
  let top : ℝ → ℝ := fun t => agents.sup' ne (f · t)
  have cf (i : Rows n) : Continuous (f i) := by
    rcases i with ⟨s, r⟩
    cases s
    · exact (cx (false, r)).sub continuous_const
    · exact continuous_const.sub (cx (true, r))
  have csup (s : Finset (Rows n)) (hs : s.Nonempty) :
      Continuous (fun t => s.sup' hs (f · t)) := by
    induction hs using Finset.Nonempty.cons_induction with
    | singleton i => simpa only [Finset.sup'_singleton] using cf i
    | cons i s hi hs ih =>
      simpa only [Finset.sup'_cons hs] using (cf i).max ih
  have ctop : Continuous top := csup agents ne
  have start : top 0 < 0 := by
    apply (Finset.sup'_lt_iff ne).mpr
    rintro ⟨s,r⟩ _
    cases s <;> simp only [f, face, Bool.false_eq_true, ite_false, ite_true]
    · linarith [test.innerF r, (abs_le.mp (estimateX (false,r))).2]
    · linarith [test.innerR r, (abs_le.mp (estimateX (true,r))).1]
  have leTop (i : Rows n) (r : ℝ) : f i r ≤ top r :=
    Finset.le_sup' (f · r) (Finset.mem_univ i)
  have final : top T < 0 := by
    apply OnlinePacking.noExit top ctop duration start test.strict
    intro t ht first prior
    have inFull (r : ℝ) (hr : r ∈ Icc 0 t) : r ∈ Icc 0 T :=
      ⟨hr.1, hr.2.trans ht.2⟩
    have box (r : ℝ) (hr : r ∈ Icc 0 t) : bands a b c x r := by
      intro j
      have fl := cap r (inFull r hr) (false,j)
      have ru := cap r (inFull r hr) (true,j)
      have fu := (leTop (false,j) r).trans (prior r hr)
      have rl := (leTop (true,j) r).trans (prior r hr)
      simp [f, face, advance] at fl ru fu rl
      exact ⟨⟨by linarith [test.outerF j, (abs_le.mp (estimateX (false,j))).1],
              by linarith⟩,
             ⟨by linarith, by linarith [test.outerR j, (abs_le.mp (estimateX (true,j))).2]⟩⟩
    have axial (s : Bool) (i : Fin n) (r : ℝ) (hr : r ∈ Icc 0 t) :
        |x (s, i.succ) r - x (s, i.castSucc) r| ≤ S i := by
      obtain ⟨⟨fl,fu⟩,⟨rl,ru⟩⟩ := box r hr i.castSucc
      obtain ⟨⟨fl',fu'⟩,⟨rl',ru'⟩⟩ := box r hr i.succ
      cases s <;> exact abs_le.mpr ⟨by linarith [test.adj₁ i], by linarith [test.adj₂ i]⟩
    have ordered (s : Bool) (i : Fin n) : y (s,i.castSucc) 0 < y (s,i.succ) 0 := by
      linarith [test.sorted s i, (abs_le.mp (estimateY (s,i.castSucc))).2,
        (abs_le.mp (estimateY (s,i.succ))).1]
    have distinct (s : Bool) (i : Fin n) : (s,i.castSucc) ≠ (s,i.succ) := by
      exact fun eq => (ne_of_lt (ordered s i)) (congrArg (fun z : Rows n => y z 0) eq)
    have gaps (s : Bool) (i : Fin n) : P i.succ - P i.castSucc ≤ y (s,i.succ) t - y (s,i.castSucc) t :=
      adjacent (x (s,i.castSucc)) (x (s,i.succ)) (y (s,i.castSucc)) (y (s,i.succ))
        (cy (s,i.castSucc)) (cy (s,i.succ)) ht.1 (ordered s i) (test.spread i).1
        (test.spread i).2 (test.lateral i) (axial s i)
        (fun r hr => safe r (inFull r hr) _ _ (distinct s i))
    have here : t ∈ Icc 0 t := ⟨ht.1, le_rfl⟩
    have bounds := strip t ht (box t here)
    have envelope (s : Bool) := ranked P (fun i => y (s,i) t)
      (bounds (s,0)).1 (bounds (s,Fin.last n)).2 (gaps s)
    obtain ⟨⟨s,i⟩, _, largest⟩ := Finset.exists_mem_eq_sup' ne (f · t)
    have reaches : f (s,i) t = 0 := largest.symm.trans first
    obtain ⟨⟨fl,fu⟩,⟨rl,ru⟩⟩ := box t here i
    have dxBound : |x (true,i) t - x (false,i) t| ≤ c := by
      rw [abs_of_nonneg (by linarith [test.disjoint i] : 0 ≤ x (true,i) t - x (false,i) t)]
      cases s <;> simp [f, face] at reaches <;> linarith
    have dyBound : |y (true,i) t - y (false,i) t| ≤ W - (P (Fin.last n) - P 0) := by
      obtain ⟨fl',fu'⟩ := envelope false i
      obtain ⟨rl',ru'⟩ := envelope true i
      exact abs_le.mpr ⟨by linarith, by linarith⟩
    exact ⟨_, _, dxBound, dyBound, safe t ht (false,i) (true,i) (by simp)⟩
  intro i
  exact (leTop i T).trans_lt final

/-- A goal-reaching trajectory must violate the true cap at some time.
    Even one rank reaching its inner face suffices for this implication. -/
theorem necessaryRetreat {n : ℕ} {xh yh : Rows n → ℝ} {a b P : Fin (n+1) → ℝ}
    {S : Fin n → ℝ} {e δ c W d ℓ T : ℝ}
    (test : Guard xh yh a b P S e δ c W d)
    (x y : Rows n → ℝ → ℝ)
    (cx : ∀ i, Continuous (x i)) (cy : ∀ i, Continuous (y i))
    (estimateX : ∀ i, |x i 0 - xh i| ≤ e)
    (estimateY : ∀ i, |y i 0 - yh i| ≤ e)
    (duration : 0 ≤ T)
    (strip : ∀ t ∈ Icc 0 T, bands a b c x t → ∀ i, ℓ ≤ y i t ∧ y i t ≤ ℓ + W)
    (safe : ∀ t ∈ Icc 0 T, ∀ i j : Rows n, i ≠ j →
      d ^ 2 ≤ (x j t - x i t) ^ 2 + (y j t - y i t) ^ 2)
    (goal : ∃ i, 0 ≤ face a b c x i T) :
    ∃ t ∈ Icc 0 T, ∃ i, δ < -advance x i t := by
  by_contra! bounded
  have cap : ∀ t ∈ Icc 0 T, ∀ i, -δ ≤ advance x i t := by
    intro t ht i
    linarith [bounded t ht i]
  obtain ⟨i, reached⟩ := goal
  exact not_lt_of_ge reached
    (robustBlocked test x y cx cy estimateX estimateY duration cap strip safe i)

#print axioms ranked
#print axioms robustBlocked
#print axioms necessaryRetreat
end RobustPacking
