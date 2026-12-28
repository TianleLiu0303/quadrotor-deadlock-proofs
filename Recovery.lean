import Mathlib.Basic.Real.Basic
import Mathlib.Order.Fin.Basic
import Mathlib.Tactic.Linarith

/- Geometric lemmas for CertDAR. All progress readings use the same route
   coordinate. Timing, compilation to jerk and inference from maps are external. -/
namespace CertDAR

/-- A witness on a prefix followed by a suffix cannot have all its members
    stay above their old floors when the new local floors imply the old ones.
    P and T can be subtypes of times on the two closed execution intervals. -/
theorem residualWitness {I P T : Type} (w : I → Prop)
    (pre : I → P → ℝ) (post : I → T → ℝ)
    (ref stop : I → ℝ) (δ tol : ℝ)
    (forced : ∃ i, w i ∧ ((∃ t, pre i t < ref i - δ) ∨
                              (∃ t, post i t < ref i - δ)))
    (unspent : ∀ i, w i → ∀ t, ref i - δ ≤ pre i t)
    (slack : ∀ i, w i → ref i - δ ≤ stop i - tol) :
    ∃ i, w i ∧ ∃ t, post i t < stop i - tol := by
  obtain ⟨i, hi, hp | ht⟩ := forced
  · obtain ⟨t,h⟩ := hp
    exact False.elim ((not_lt_of_ge (unspent i hi t)) h)
  · obtain ⟨t,h⟩ := ht
    exact ⟨i,hi,t,lt_of_lt_of_le h (slack i hi)⟩

/-- Nonnegative signed displacements in both halves of the exact brake
    with zero incoming acceleration. r is local time divided by τ.
    The final signed displacement at r=1 in the second half is v*τ. -/
theorem brakeForward {v τ r : ℝ} (hv : 0 ≤ v) (ht : 0 ≤ τ)
    (h0 : 0 ≤ r) (h1 : r ≤ 1) :
    0 ≤ v*τ*(r-r^3/6) ∧ 0 ≤ v*τ*(1-(1-r)^3/6) := by
  have cube : ∀ x : ℝ, 0 ≤ x → x ≤ 1 → x^3 ≤ x := by
    intro x a b
    have hx : x^2 ≤ 1 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_left hx a]
  constructor
  · apply mul_nonneg (mul_nonneg hv ht)
    linarith [cube r h0 h1]
  · apply mul_nonneg (mul_nonneg hv ht)
    linarith [cube (1-r) (by linarith) (by linarith)]

def mix (a b u : ℝ) : ℝ := (1-u)*a + u*b

theorem corridor {lo hi a b u : ℝ} (a0 : lo ≤ a) (a1 : a ≤ hi)
    (b0 : lo ≤ b) (b1 : b ≤ hi) (u0 : 0 ≤ u) (u1 : u ≤ 1) :
    lo ≤ mix a b u ∧ mix a b u ≤ hi := by
  unfold mix
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr u1) (sub_nonneg.mpr a0),
      mul_nonneg u0 (sub_nonneg.mpr b0)]
  · nlinarith [mul_nonneg (sub_nonneg.mpr u1) (sub_nonneg.mpr a1),
      mul_nonneg u0 (sub_nonneg.mpr b1)]

/-- x is a signed difference of axial coordinates. -/
def expands (x X ρ : ℝ) : Prop :=
  (0 ≤ x ∧ x ≤ X ∧ ρ ≤ X) ∨ (x ≤ 0 ∧ X ≤ x ∧ X ≤ -ρ)

theorem grow {d ρ x X y u : ℝ} (safe : d^2 ≤ x^2+y^2)
    (step : expands x X ρ) (u0 : 0 ≤ u) :
    d^2 ≤ (mix x X u)^2+y^2 := by
  unfold mix
  rcases step with ⟨hx,hX,_⟩|⟨hx,hX,_⟩
  · have a : x ≤ (1-u)*x + u*X := by nlinarith [mul_nonneg u0 (sub_nonneg.mpr hX)]
    nlinarith
  · have a : (1-u)*x + u*X ≤ x := by nlinarith [mul_nonneg u0 (sub_nonneg.mpr hX)]
    nlinarith

theorem oneGap {d ρ x : ℝ} (hd : 0 ≤ d) (g : d ≤ ρ) (h : ρ ≤ x ∨ x ≤ -ρ) :
    d^2 ≤ x^2 := by
  rcases h with h|h <;> nlinarith

theorem gapMix {d ρ a b u : ℝ} (hd : 0 ≤ d) (g : d ≤ ρ)
    (s : (ρ ≤ a ∧ ρ ≤ b) ∨ (a ≤ -ρ ∧ b ≤ -ρ))
    (u0 : 0 ≤ u) (u1 : u ≤ 1) :
    d^2 ≤ (mix a b u)^2 := by
  apply oneGap hd g
  unfold mix
  rcases s with ⟨ha,hb⟩|⟨ha,hb⟩
  · left
    nlinarith [mul_nonneg (sub_nonneg.mpr u1) (sub_nonneg.mpr ha),
      mul_nonneg u0 (sub_nonneg.mpr hb)]
  · right
    nlinarith [mul_nonneg (sub_nonneg.mpr u1) (sub_nonneg.mpr ha),
      mul_nonneg u0 (sub_nonneg.mpr hb)]

/-- Five simultaneous stages for any pair. x,y are differences at the
    start, t,z at the goal. X,T are expanded axial differences and f is
    the difference of assigned file ordinates. The last two stages use
    the reverse parameter. 'files' is either different files or preserved
    axial rank within a file. -/
theorem fiveStages {d ρ x y t z X T f u : ℝ}
    (hd : 0 ≤ d) (g : d ≤ ρ)
    (start : d^2 ≤ x^2+y^2) (goal : d^2 ≤ t^2+z^2)
    (first : expands x X ρ) (last : expands t T ρ)
    (files : (ρ ≤ f ∨ f ≤ -ρ) ∨ ((ρ ≤ X ∧ ρ ≤ T) ∨ (X ≤ -ρ ∧ T ≤ -ρ)))
    (u0 : 0 ≤ u) (u1 : u ≤ 1) :
    d^2 ≤ (mix x X u)^2+y^2 ∧
    d^2 ≤ X^2+(mix y f u)^2 ∧
    d^2 ≤ (mix X T u)^2+f^2 ∧
    d^2 ≤ T^2+(mix z f u)^2 ∧
    d^2 ≤ (mix t T u)^2+z^2 := by
  refine ⟨grow start first u0, ?_, ?_, ?_, grow goal last u0⟩
  · have h : ρ ≤ X ∨ X ≤ -ρ := first.imp (fun s => s.2.2) (fun s => s.2.2)
    exact le_trans (oneGap hd g h) (le_add_of_nonneg_right (sq_nonneg _))
  · rcases files with cross | same
    · exact le_trans (oneGap hd g cross) (le_add_of_nonneg_left (sq_nonneg _))
    · exact le_trans (gapMix hd g same u0 u1) (le_add_of_nonneg_right (sq_nonneg _))
  · have h : ρ ≤ T ∨ T ≤ -ρ := last.imp (fun s => s.2.2) (fun s => s.2.2)
    exact le_trans (oneGap hd g h) (le_add_of_nonneg_right (sq_nonneg _))

/-- Adjacent max-gap expansion implies all ordered pair gaps grow,
    including ties in the initial sorted coordinates. -/
theorem expandedPairs {n : ℕ} (x X : Fin (n+1) → ℝ) (ρ : ℝ)
    (sorted : Monotone x) (gap : ∀ i : Fin n,
      X i.succ - X i.castSucc = max ρ (x i.succ - x i.castSucc))
    (a b : Fin (n+1)) (hab : a < b) :
    expands (x b - x a) (X b - X a) ρ := by
  have add : Monotone (fun j => X j - x j) := by
    apply Fin.monotone_iff_le_succ.mpr
    intro i
    linarith [gap i, le_max_right ρ (x i.succ - x i.castSucc)]
  have mono : Monotone X := by
    intro i j h
    have u := add h
    dsimp at u
    linarith [sorted h]
  have h := add hab.le
  dsimp at h
  let k : Fin n := ⟨a.val, by omega⟩
  have hka : k.castSucc = a := Fin.ext rfl
  have hkb : k.succ ≤ b := by
    change k.val + 1 ≤ b.val
    exact hab
  have bnd := mono hkb
  have step := gap k
  have low := le_max_left ρ (x k.succ - x k.castSucc)
  rw [hka] at step low
  left
  exact ⟨sub_nonneg.mpr (sorted hab.le), by linarith, by linarith⟩

/-- A common lower estimate m of the signed progress gained by the witness
members suffices. D is any upper bound on each aircraft's local loss, e.g.
its maximum positive part. The conclusion retains the individual bound. -/
theorem retreatDistance {I P T : Type} (w : I → Prop)
    (pre : I → P → ℝ) (post : I → T → ℝ)
    (ref stop D : I → ℝ) (δ m : ℝ)
    (forced : ∃ i, w i ∧ ((∃ t, pre i t < ref i - δ) ∨
                             (∃ t, post i t < ref i - δ)))
    (unspent : ∀ i, w i → ∀ t, ref i - δ ≤ pre i t)
    (gain : ∀ i, w i → m ≤ stop i - ref i)
    (bound : ∀ i, w i → ∀ t, stop i - post i t ≤ D i) :
    ∃ i, w i ∧ δ + (stop i - ref i) < D i ∧ δ + m < D i := by
  obtain ⟨i, hi, hp | ht⟩ := forced
  · obtain ⟨t, h⟩ := hp
    exact False.elim ((not_lt_of_ge (unspent i hi t)) h)
  · obtain ⟨t, h⟩ := ht
    have loss : δ + (stop i - ref i) < D i := by
      linarith [bound i hi t]
    exact ⟨i,hi,loss,lt_of_le_of_lt (add_le_add_right (gain i hi) δ) loss⟩

/-- For a pair i,j, x and t denote coordinates of j minus i. The third
key is the same unique aircraft identifier at both endpoints. -/
def earlier (x t : ℝ) (i j : ℕ) : Prop :=
  0 < x ∨ (x = 0 ∧ (0 < t ∨ (t = 0 ∧ i < j)))

theorem commonTieOrder {x t : ℝ} {i j : ℕ} (h : 0 ≤ x * t) :
    earlier x t i j ↔ earlier t x i j := by
  unfold earlier
  rcases lt_trichotomy x 0 with hx|hx|hx <;>
    rcases lt_trichotomy t 0 with ht|ht|ht
  all_goals first | (exfalso; nlinarith) | grind

/-- The two global sorts use keys (start,goal,id) and (goal,start,id).
An expanded row respects its sort, including ties. -/
def sortedExpansion (x t X ρ : ℝ) (i j : ℕ) : Prop :=
  (earlier x t i j → x ≤ X ∧ ρ ≤ X) ∧
  (¬earlier x t i j → X ≤ x ∧ X ≤ -ρ)

theorem orderedGap {x t X ρ : ℝ} {i j : ℕ}
    (h : sortedExpansion x t X ρ i j) : expands x X ρ := by
  by_cases k : earlier x t i j
  · exact Or.inl ⟨by rcases k with a|a; exact a.le; exact le_of_eq a.1.symm, h.1 k⟩
  · exact Or.inr ⟨le_of_not_gt (fun a => k (Or.inl a)), h.2 k⟩

/-- Pair separation at every phase from the relaxed no-strict-reversal
condition. Cross-file pairs are protected by the ordinate gap. -/
theorem relaxedStages {d ρ x y t z X T f u : ℝ} {i j : ℕ}
    (hd : 0 ≤ d) (g : d ≤ ρ)
    (start : d^2 ≤ x^2+y^2) (goal : d^2 ≤ t^2+z^2)
    (first : sortedExpansion x t X ρ i j) (last : sortedExpansion t x T ρ i j)
    (files : (ρ ≤ f ∨ f ≤ -ρ) ∨ 0 ≤ x*t)
    (u0 : 0 ≤ u) (u1 : u ≤ 1) :
    d^2 ≤ (mix x X u)^2+y^2 ∧
    d^2 ≤ X^2+(mix y f u)^2 ∧
    d^2 ≤ (mix X T u)^2+f^2 ∧
    d^2 ≤ T^2+(mix z f u)^2 ∧
    d^2 ≤ (mix t T u)^2+z^2 := by
  apply fiveStages hd g start goal (orderedGap first) (orderedGap last) _ u0 u1
  rcases files with cross | same
  · exact .inl cross
  · right
    have h := commonTieOrder (i := i) (j := j) same
    by_cases k : earlier x t i j
    · exact .inl ⟨(first.1 k).2,(last.1 (h.mp k)).2⟩
    · exact .inr ⟨(first.2 k).2,(last.2 (fun a => k (h.mpr a))).2⟩

/-- The endpoint row is placed relative to the left wall. The value
at rank n is the expanded span of n+1 aircraft. Only ranks up to n
are used. The sorted coordinate array can be extended constantly. -/
def stretch (x : ℕ → ℝ) (ρ : ℝ) : ℕ → ℝ
  | 0 => 0
  | i+1 => stretch x ρ i + max ρ (x (i+1) - x i)

theorem stretchGap (x : ℕ → ℝ) (ρ : ℝ) (hp : 0 < ρ) {a b : ℕ} (ab : a < b) :
    x b - x a ≤ stretch x ρ b - stretch x ρ a ∧
    ρ ≤ stretch x ρ b - stretch x ρ a := by
  induction b with
  | zero => omega
  | succ b ih =>
    rw [stretch]
    have m := le_max_left ρ (x (b+1) - x b)
    have k := le_max_right ρ (x (b+1) - x b)
    by_cases e : a = b
    · subst a
      constructor <;> linarith
    · obtain ⟨old, lower⟩ := ih (by omega)
      constructor <;> linarith

theorem stretchFits {x : ℕ → ℝ} {ρ L : ℝ} {n : ℕ}
    (hp : 0 < ρ) (span : stretch x ρ n ≤ L) (a : ℕ) (ha : a ≤ n) :
    0 ≤ stretch x ρ a ∧ stretch x ρ a ≤ L := by
  constructor
  · by_cases e : a = 0
    · simp [e, stretch]
    · have b := (stretchGap x ρ hp (show 0 < a by omega)).2
      rw [stretch] at b
      linarith
  · rcases ha.eq_or_lt with e|l
    · rwa [e]
    · linarith [(stretchGap x ρ hp l).2]

/-- Aircraft with ranks a,b have the required oriented expansion in
the actual stretched row. Use once for each of the two endpoint sorts. -/
theorem sortedStretch (x : ℕ → ℝ) (ρ t : ℝ) (hp : 0 < ρ) (a b i j : ℕ)
    (order : earlier (x b - x a) t i j ↔ a < b) (ne : a ≠ b) :
    sortedExpansion (x b - x a) t (stretch x ρ b - stretch x ρ a) ρ i j := by
  constructor
  · intro k
    exact stretchGap x ρ hp (order.mp k)
  · intro k
    have e : ¬a < b := fun h => k (order.mpr h)
    obtain ⟨h,g⟩ := stretchGap x ρ hp (show b < a by omega)
    constructor <;> linarith

#print axioms stretchGap
#print axioms stretchFits
#print axioms sortedStretch
#print axioms retreatDistance
#print axioms commonTieOrder
#print axioms orderedGap
#print axioms relaxedStages
#print axioms expandedPairs
#print axioms residualWitness
#print axioms brakeForward
#print axioms corridor
#print axioms grow
#print axioms oneGap
#print axioms gapMix
#print axioms fiveStages
end CertDAR
