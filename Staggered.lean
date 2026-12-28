import OnlinePacking

/- Uncertain positions and progress-box certificates.
   Measurements enter only the lower progress origin, the initial order test,
   and initial membership. The physical distance is unchanged. -/
namespace Staggered
open Set
variable {I : Type}

def coord (s m : I → ℝ) (e δ : ℝ) (x : I → ℝ) (i : I) :=
  s i * (x i - m i) + e + δ

def Inside (s m h : I → ℝ) (e δ : ℝ) (x : I → ℝ) :=
  ∀ i, 0 ≤ coord s m e δ x i ∧ coord s m e δ x i ≤ h i

def Locked (s m n h : I → ℝ) (e δ d : ℝ) (i j : I) :=
  i ≠ j ∧ n i + e < n j - e ∧
  ∀ p, Inside s m h e δ p → |p i - p j| < d

/-- A chain on a face cell. Each edge is a rounded-down gap. -/
inductive Chain (p y : I → ℝ) (d : ℝ) : I → I → ℝ → Prop
| base (i : I) : Chain p y d i i 0
| step {i j k : I} {L b : ℝ} :
    Chain p y d i j L → j ≠ k → y j ≤ y k →
    (b = 0 ∨ (p j - p k)^2 + b^2 ≤ d^2) → Chain p y d i k (L+b)

theorem chain_height {p y : I → ℝ} {d : ℝ} {i j : I} {L : ℝ}
    (safe : ∀ u v, u ≠ v → d^2 ≤ (p u - p v)^2 + (y u - y v)^2)
    (chain : Chain p y d i j L) : L ≤ y j - y i := by
  induction chain with
  | base => simp
  | @step j k L b _ h ord sep ih =>
    rcases sep with hz | sep
    · linarith
    have c := safe j k h
    have g : b ≤ y k - y j := by
      by_contra! f
      have bad := sq_lt_sq' (show -b < y j - y k by linarith)
        (show y j - y k < b by linarith)
      linarith
    linarith

/-- A predecessor attaining the finite maximum at each positive index
    certifies the dynamic-programming value at the terminal index. Sorted
    ties are allowed and a zero edge carries no axial premise. -/
theorem chain_from_order {p y : I → ℝ} {d : ℝ}
    (π : ℕ → I) (v : ℕ → ℝ) (N : ℕ)
    (zero : v 0 = 0)
    (pred : ∀ r, 0 < r → r ≤ N →
      ∃ a b, a < r ∧ π a ≠ π r ∧ y (π a) ≤ y (π r) ∧
        (b = 0 ∨ (p (π a) - p (π r))^2 + b^2 ≤ d^2) ∧ v r = v a + b) :
    Chain p y d (π 0) (π N) (v N) := by
  suffices ∀ k, k ≤ N → Chain p y d (π 0) (π k) (v k) from this N le_rfl
  intro k
  induction k using Nat.strong_induction_on with
  | ind k ih =>
    intro hk
    by_cases e : k = 0
    · rw [e, zero]
      exact Chain.base _
    obtain ⟨a,b,ha,diff,sorted,sep,val⟩ := pred k (Nat.pos_of_ne_zero e) hk
    rw [val]
    exact Chain.step (ih a ha (ha.le.trans hk)) diff sorted sep

/-- One subbox with axial limits guarantees the chain-edge inequality. -/
theorem segment {a b d I₁ I₂ J₁ J₂ x y : ℝ} (p : I₁ ≤ x) (q : x ≤ I₂)
    (r : J₁ ≤ y) (s : y ≤ J₂) (l : J₂ - I₁ ≤ a) (u : I₂ - J₁ ≤ a)
    (rounded : a^2 + b^2 ≤ d^2) :
    (x-y)^2 + b^2 ≤ d^2 := by
  have h := sq_le_sq' (show -a ≤ x-y by linarith) (show x-y ≤ a by linarith)
  linarith

/-- Proof obligation discharged by enumerating lateral orders extending the
    locks and furnishing a chain on each covering subbox of every upper face. -/
def Cover (s m n h : I → ℝ) (e δ d W : ℝ) :=
  ∀ p, Inside s m h e δ p → (∃ i, coord s m e δ p i = h i) →
    ∀ y : I → ℝ, (∀ i j, Locked s m n h e δ d i j → y i < y j) →
      ∃ i j L, Chain p y d i j L ∧ W < L

theorem necessary [Fintype I] [Nonempty I] {s m n h : I → ℝ} {e δ d W T l : ℝ}
    (cap : ∀ i, 2*e + δ < h i)
    (certificate : Cover s m n h e δ d W)
    (x y : ℝ → I → ℝ)
    (cx : ∀ i, Continuous (fun t => x t i)) (cy : ∀ i, Continuous (fun t => y t i))
    (obs : ∀ i, |s i * (x 0 i - m i)| ≤ e)
    (side : ∀ i, |y 0 i - n i| ≤ e) (duration : 0 ≤ T)
    (strip : ∀ t ∈ Icc 0 T, Inside s m h e δ (x t) → ∀ i, l ≤ y t i ∧ y t i ≤ l + W)
    (safe : ∀ t ∈ Icc 0 T, ∀ i j, i ≠ j →
      d^2 ≤ (x t i - x t j)^2 + (y t i - y t j)^2)
    (goal : ∃ i, h i ≤ coord s m e δ (x T) i) :
    ∃ t ∈ Icc 0 T, ∃ i, s i * (x t i - x 0 i) < -δ := by
  classical
  by_contra! bounded
  let agents : Finset I := Finset.univ
  have ne : agents.Nonempty := Finset.univ_nonempty
  let f (i : I) (t : ℝ) := coord s m e δ (x t) i - h i
  let top (t : ℝ) := agents.sup' ne (f · t)
  have cf (i : I) : Continuous (f i) := by
    exact (((continuous_const.mul ((cx i).sub continuous_const)).add
      continuous_const).add continuous_const).sub continuous_const
  have csup (a : Finset I) (ha : a.Nonempty) :
      Continuous (fun t => a.sup' ha (f · t)) := by
    induction ha using Finset.Nonempty.cons_induction with
    | singleton i => simpa only [Finset.sup'_singleton] using cf i
    | cons i a hi ha ih => simpa only [Finset.sup'_cons ha] using (cf i).max ih
  have init : top 0 < 0 := by
    apply (Finset.sup'_lt_iff ne).mpr
    intro i _
    dsimp [f, coord]
    linarith [cap i, (abs_le.mp (obs i)).2]
  have leTop (i : I) (t : ℝ) : f i t ≤ top t :=
    Finset.le_sup' (f · t) (Finset.mem_univ i)
  obtain ⟨u,hu⟩ := goal
  obtain ⟨t,ht,hit,before⟩ := OnlinePacking.firstBoundary top (csup agents ne)
    duration init (le_trans (sub_nonneg.mpr hu) (leTop u T))
  have sub (a : ℝ) (ha : a ∈ Icc 0 t) : a ∈ Icc 0 T :=
    ⟨ha.1,ha.2.trans ht.2⟩
  have inside (a : ℝ) (ha : a ∈ Icc 0 t) : Inside s m h e δ (x a) := by
    intro i
    have up := (leTop i a).trans (before a ha)
    refine ⟨?_,sub_nonpos.mp up⟩
    unfold coord
    linarith [(abs_le.mp (obs i)).1, bounded a (sub a ha) i]
  have face : ∃ i, coord s m e δ (x t) i = h i := by
    obtain ⟨i,_,hi⟩ := Finset.exists_mem_eq_sup' ne (f · t)
    exact ⟨i, sub_eq_zero.mp (hi.symm.trans hit)⟩
  have order (i j : I) (lock : Locked s m n h e δ d i j) : y t i < y t j := by
    rcases lock with ⟨diff,initial,thin⟩
    apply sub_pos.mp
    apply OnlinePacking.rankRemains (fun a => y a j - y a i) ((cy j).sub (cy i)) ht.1
    · linarith [(abs_le.mp (side i)).2,(abs_le.mp (side j)).1]
    · intro a ha eq
      have small := abs_lt.mp (thin (x a) (inside a ha))
      have gap := sq_lt_sq' small.1 small.2
      have atA := safe a (sub a ha) i j diff
      change y a j - y a i = 0 at eq
      rw [show y a i - y a j = 0 by linarith] at atA
      linarith
  have inner := inside t ⟨ht.1,le_rfl⟩
  obtain ⟨i,j,L,chain,long⟩ := certificate (x t) inner face (y t) order
  have lower := chain_height (safe t ht) chain
  linarith [(strip t ht inner i).1,(strip t ht inner j).2]

/-- A common binary detector output is unsound if any compatible instance
    admits a certified nonretreating completion. -/
theorem ambiguous {Q : Type} (compatible forced : Q → Prop) (say : Prop)
    (valid : say → ∀ q, compatible q → forced q)
    (exampleState : ∃ q, compatible q ∧ ¬ forced q) : ¬say := by
  rintro h
  obtain ⟨q,hq,pass⟩ := exampleState
  exact pass (valid h q hq)

#print axioms necessary
#print axioms chain_height
#print axioms segment
#print axioms chain_from_order
#print axioms ambiguous
end Staggered
