import RobustPacking
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

/- Multiple measurements at different times refer to one common stop.
   Knowing only the command sequence does not bound model or tracking
   error. Each transported displacement must have its stated bound. -/
namespace HistoryPacking
open Set RobustPacking

/-- A scalar displacement from a sample tick. For constant jerk, use
    u(k) = Δ v(k) + Δ² a(k)/2 + Δ³ j(k)/6 with nominal v, a, j. -/
theorem transportSum (p u r : ℕ → ℝ) (N : ℕ)
    (step : ∀ k < N, |p (k+1) - p k - u k| ≤ r k) :
    |p N - p 0 - ∑ k ∈ Finset.range N, u k| ≤ ∑ k ∈ Finset.range N, r k := by
  induction N with
  | zero => simp
  | succ t ih =>
    obtain ⟨lo,hi⟩ := abs_le.mp (ih (fun k hk => step k (Nat.lt_succ_of_lt hk)))
    obtain ⟨lo',hi'⟩ := abs_le.mp (step t (Nat.lt_succ_self t))
    rw [Finset.sum_range_succ, Finset.sum_range_succ]
    exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- Finite, possibly sparse observations of a single coordinate. -/
structure History where
  times : Finset ℕ
  present : times.Nonempty
  reading : ℕ → ℝ
  shift : ℕ → ℝ
  rho : ℕ → ℝ

namespace History

def lower (h : History) (e : ℝ) (i : ℕ) : ℝ :=
  h.reading i + h.shift i - (e + h.rho i)

def upper (h : History) (e : ℝ) (i : ℕ) : ℝ :=
  h.reading i + h.shift i + (e + h.rho i)

def left (h : History) (e : ℝ) := h.times.sup' h.present (h.lower e)
def right (h : History) (e : ℝ) := h.times.inf' h.present (h.upper e)
noncomputable def mid (h : History) (e : ℝ) := (h.left e + h.right e) / 2
noncomputable def radius (h : History) (e : ℝ) := (h.right e - h.left e) / 2

/-- p lists the unknown true sampled positions. z is the true stop. -/
def Compatible (h : History) (e z : ℝ) : Prop :=
  ∃ p : ℕ → ℝ, ∀ i ∈ h.times,
    |p i - h.reading i| ≤ e ∧ |z - p i - h.shift i| ≤ h.rho i

/-- The assertion is deterministic and requires no independence. -/
theorem contains {h : History} {e z : ℝ} (valid : h.Compatible e z) :
    h.left e ≤ z ∧ z ≤ h.right e := by
  obtain ⟨p, bound⟩ := valid
  have each (i) (hi : i ∈ h.times) : h.lower e i ≤ z ∧ z ≤ h.upper e i := by
    obtain ⟨obs, move⟩ := bound i hi
    obtain ⟨a,b⟩ := abs_le.mp obs
    obtain ⟨c,d⟩ := abs_le.mp move
    unfold lower upper
    constructor <;> linarith
  exact ⟨Finset.sup'_le h.present _ (fun i hi => (each i hi).1),
         Finset.le_inf' h.present _ (fun i hi => (each i hi).2)⟩

theorem latest {h : History} {e z : ℝ} (valid : h.Compatible e z)
    (current : ∃ i ∈ h.times, h.rho i = 0) :
    0 ≤ h.right e - h.left e ∧ h.right e - h.left e ≤ 2 * e := by
  obtain ⟨i,hi,zero⟩ := current
  have l : h.lower e i ≤ h.left e := Finset.le_sup' _ hi
  have u : h.right e ≤ h.upper e i := Finset.inf'_le _ hi
  unfold lower at l
  unfold upper at u
  obtain ⟨a,b⟩ := contains valid
  constructor <;> linarith

/-- More observations transported to the same reference can only narrow
    the intersection, provided the previous intervals are retained. -/
theorem narrows {h h' : History} {e : ℝ} (incl : h.times ⊆ h'.times)
    (keep : ∀ i ∈ h.times, h.lower e i ≤ h'.lower e i ∧ h'.upper e i ≤ h.upper e i) :
    h.left e ≤ h'.left e ∧ h'.right e ≤ h.right e ∧ h'.radius e ≤ h.radius e := by
  have l : h.left e ≤ h'.left e :=
    Finset.sup'_le h.present _ (fun i hi => (keep i hi).1.trans (Finset.le_sup' _ (incl hi)))
  have u : h'.right e ≤ h.right e :=
    Finset.le_inf' h.present _ (fun i hi => (Finset.inf'_le _ (incl hi)).trans (keep i hi).2)
  exact ⟨l, u, by unfold radius; linarith⟩

theorem midpointBound {h : History} {e z : ℝ} (valid : h.Compatible e z) :
    |z - h.mid e| ≤ h.radius e := by
  obtain ⟨l,u⟩ := contains valid
  unfold mid radius
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- If transport uncertainty already covers every difference from the
    latest reading, the intersection retains the entire latest interval. -/
theorem fixedInterval {h : History} {k : ℕ} (e : ℝ) (hk : k ∈ h.times)
    (atStop : h.shift k = 0) (exactStop : h.rho k = 0)
    (aligned : ∀ j ∈ h.times, |h.reading j + h.shift j - h.reading k| ≤ h.rho j) :
    h.left e = h.reading k - e ∧ h.right e = h.reading k + e ∧
    h.right e - h.left e = 2 * e := by
  have l : h.left e = h.reading k - e := by
    apply le_antisymm
    · apply Finset.sup'_le
      intro j hj
      unfold lower
      linarith [(abs_le.mp (aligned j hj)).2]
    · have b : h.lower e k ≤ h.left e := Finset.le_sup' _ hk
      simpa [lower, atStop, exactStop] using b
  have u : h.right e = h.reading k + e := by
    apply le_antisymm
    · have b : h.right e ≤ h.upper e k := Finset.inf'_le _ hk
      simpa [upper, atStop, exactStop] using b
    · apply Finset.le_inf'
      intro j hj
      unfold upper
      linarith [(abs_le.mp (aligned j hj)).1]
  exact ⟨l, u, by linarith⟩

/-- A constant additive bias cancels in every transported difference. -/
theorem constantBiasAligned {h : History} {k : ℕ} (hk : k ∈ h.times)
    (p : ℕ → ℝ) (b : ℝ)
    (bias : ∀ j ∈ h.times, h.reading j = p j + b)
    (move : ∀ j ∈ h.times, |p k - p j - h.shift j| ≤ h.rho j) :
    ∀ j ∈ h.times, |h.reading j + h.shift j - h.reading k| ≤ h.rho j := by
  intro j hj
  obtain ⟨lo,hi⟩ := abs_le.mp (move j hj)
  rw [bias j hj, bias k hk]
  exact abs_le.mpr ⟨by linarith, by linarith⟩

/-- Repeated observations with the same unknown bias cannot reduce the
    interval radius, even with a bound on every displacement residual. -/
theorem constantBiasWidth {h : History} {k : ℕ} (hk : k ∈ h.times)
    (prior : ∀ j ∈ h.times, j ≤ k) (exactStop : h.rho k = 0)
    (p u r : ℕ → ℝ) (b e : ℝ) (bounded : |b| ≤ e)
    (bias : ∀ j ∈ h.times, h.reading j = p j + b)
    (step : ∀ i < k, |p (i+1) - p i - u i| ≤ r i)
    (shiftSum : ∀ j ∈ h.times, h.shift j = ∑ i ∈ Finset.range (k-j), u (j+i))
    (rhoSum : ∀ j ∈ h.times, (∑ i ∈ Finset.range (k-j), r (j+i)) ≤ h.rho j) :
    h.left e ≤ p k ∧ p k ≤ h.right e ∧ h.mid e = h.reading k ∧ h.radius e = e := by
  have move : ∀ j ∈ h.times, |p k - p j - h.shift j| ≤ h.rho j := by
    intro j hj
    have total := transportSum (fun i => p (j+i)) (fun i => u (j+i)) (fun i => r (j+i)) (k-j)
      (by
        intro i hi
        have earlier : j+i < k := by omega
        simpa only [Nat.add_assoc] using step (j+i) earlier)
    rw [shiftSum j hj]
    simpa only [Nat.add_sub_of_le (prior j hj), Nat.add_zero] using total.trans (rhoSum j hj)
  have atStop : h.shift k = 0 := by simp [shiftSum k hk]
  obtain ⟨l,u',w⟩ := fixedInterval e hk atStop exactStop (constantBiasAligned hk p b bias move)
  obtain ⟨lo,hi⟩ := abs_le.mp bounded
  have current := bias k hk
  unfold mid radius
  exact ⟨by linarith, by linarith, by linarith, by linarith⟩

end History

noncomputable def jointRadius {n : ℕ} (hx hy : Rows n → History) (e : ℝ) :=
  (Finset.univ : Finset (Rows n)).sup' ⟨(false,0), Finset.mem_univ _⟩
    (fun i => max ((hx i).radius e) ((hy i).radius e))

theorem jointCovers {n : ℕ} (hx hy : Rows n → History) (e : ℝ) (i : Rows n) :
    (hx i).radius e ≤ jointRadius hx hy e ∧ (hy i).radius e ≤ jointRadius hx hy e :=
  max_le_iff.mp (Finset.le_sup'
    (fun j => max ((hx j).radius e) ((hy j).radius e)) (Finset.mem_univ i))

theorem jointBound {n : ℕ} (hx hy : Rows n → History) {e : ℝ}
    (obs : ∀ i, ∃ x y, (hx i).Compatible e x ∧ (hy i).Compatible e y)
    (cur : ∀ i, (∃ j ∈ (hx i).times, (hx i).rho j = 0) ∧
               (∃ j ∈ (hy i).times, (hy i).rho j = 0)) :
    jointRadius hx hy e ≤ e := by
  apply Finset.sup'_le
  intro i _
  obtain ⟨x,y,ox,oy⟩ := obs i
  have wx := (History.latest ox (cur i).1).2
  have wy := (History.latest oy (cur i).2).2
  apply max_le <;> unfold History.radius <;> linarith

/-- The global coordinate radius may safely upper-bound all interval
    radii, for instance by taking their maximum. It is an infinity-norm
    bound, not a claim about the Euclidean norm of the error vector. -/
theorem necessaryFromHistory {n : ℕ} (hx hy : Rows n → History)
    {a b P : Fin (n+1) → ℝ} {S : Fin n → ℝ} {e E δ c W d ℓ T : ℝ}
    (common : ∀ i, (hx i).radius e ≤ E ∧ (hy i).radius e ≤ E)
    (test : Guard (fun i => (hx i).mid e) (fun i => (hy i).mid e) a b P S E δ c W d)
    (x y : Rows n → ℝ → ℝ)
    (cx : ∀ i, Continuous (x i)) (cy : ∀ i, Continuous (y i))
    (obsX : ∀ i, (hx i).Compatible e (x i 0))
    (obsY : ∀ i, (hy i).Compatible e (y i 0))
    (duration : 0 ≤ T)
    (strip : ∀ t ∈ Icc 0 T, bands a b c x t → ∀ i, ℓ ≤ y i t ∧ y i t ≤ ℓ + W)
    (safe : ∀ t ∈ Icc 0 T, ∀ i j : Rows n, i ≠ j →
      d ^ 2 ≤ (x j t - x i t) ^ 2 + (y j t - y i t) ^ 2)
    (goal : ∃ i, 0 ≤ face a b c x i T) :
    ∃ t ∈ Icc 0 T, ∃ i, δ < -advance x i t :=
  necessaryRetreat test x y cx cy
    (fun i => (History.midpointBound (obsX i)).trans (common i).1)
    (fun i => (History.midpointBound (obsY i)).trans (common i).2)
    duration strip safe goal

#print axioms transportSum
#print axioms History.contains
#print axioms History.latest
#print axioms History.narrows
#print axioms History.midpointBound
#print axioms History.fixedInterval
#print axioms History.constantBiasAligned
#print axioms History.constantBiasWidth
#print axioms jointCovers
#print axioms jointBound
#print axioms necessaryFromHistory
end HistoryPacking
