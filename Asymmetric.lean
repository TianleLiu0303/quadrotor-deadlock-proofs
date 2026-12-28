import Staggered
import Inflation

/- Closed upper faces at two physical sections. An individual lower end
   need not lie at the measured coordinate, nor exactly on a grid. -/
namespace Asymmetric
open Set Staggered

variable {I : Type}

def Box (s a v p : I → ℝ) : Prop :=
  ∀ i, a i ≤ s i * p i ∧ s i * p i ≤ v i

def Lock (s a v n : I → ℝ) (e d : ℝ) (i j : I) : Prop :=
  i ≠ j ∧ n i + e < n j - e ∧
  ∀ p, Box s a v p → |p i - p j| < d

def Block (s a v n : I → ℝ) (e d W : ℝ) : Prop :=
  ∀ p, Box s a v p → (∃ i, s i * p i = v i) →
    ∀ y : I → ℝ, (∀ i j, Lock s a v n e d i j → y i < y j) →
      ∃ i j L, Chain p y d i j L ∧ W < L

/-- The outward-rounded box may add spurious escapes, but an excluded upper
    face of the larger box is also excluded in the exact observation box. -/
theorem transfer {s m n a v : I → ℝ} {e δ d W : ℝ}
    (outward : ∀ i, a i ≤ s i * m i - e - δ)
    (cert : Block s a v n e d W) :
    Cover s m n (fun i => v i - s i * m i + e + δ) e δ d W := by
  have subset (p : I → ℝ)
      (hp : Inside s m (fun i => v i - s i * m i + e + δ) e δ p) : Box s a v p := by
    intro i
    have h := hp i
    unfold coord at h
    constructor <;> linarith [outward i]
  intro p hp hit y hy
  apply cert p (subset p hp)
  · obtain ⟨i,hi⟩ := hit
    use i
    unfold coord at hi
    linarith
  · intro i j h
    exact hy i j ⟨h.1,h.2.1,fun b hb => h.2.2 b (subset b hb)⟩

/-- All uncertain true starts are blocked. For a common nominal path the
    same theorem is applied at e=0 with enlarged separation and inset walls. -/
theorem necessary [Fintype I] [Nonempty I] {s m n a v : I → ℝ} {e δ d W T l : ℝ}
    (outward : ∀ i, a i ≤ s i * m i - e - δ)
    (initial : ∀ i, s i * m i + e < v i)
    (cert : Block s a v n e d W)
    (x y : ℝ → I → ℝ)
    (cx : ∀ i, Continuous (fun t => x t i)) (cy : ∀ i, Continuous (fun t => y t i))
    (obs : ∀ i, |s i * (x 0 i - m i)| ≤ e)
    (side : ∀ i, |y 0 i - n i| ≤ e) (duration : 0 ≤ T)
    (strip : ∀ t ∈ Icc 0 T, Box s a v (x t) → ∀ i, l ≤ y t i ∧ y t i ≤ l + W)
    (safe : ∀ t ∈ Icc 0 T, ∀ i j, i ≠ j →
      d^2 ≤ (x t i - x t j)^2 + (y t i - y t j)^2)
    (goal : ∃ i, v i ≤ s i * x T i) :
    ∃ t ∈ Icc 0 T, ∃ i, s i * (x t i - x 0 i) < -δ := by
  apply Staggered.necessary (l:=l) _ (transfer outward cert) x y cx cy obs side duration _ safe
  · obtain ⟨i,hi⟩ := goal
    use i
    unfold coord
    linarith
  · intro i
    linarith [initial i]
  · intro t ht h
    apply strip t ht
    intro i
    have q := h i
    unfold coord at q
    constructor <;> linarith [outward i]

/-- A feasible completion from one compatible state rules out universal
    physical deadlock. A blocked state with the same observation rules out
    any single forward plan safe on the whole information set. -/
theorem indistinguishable {Q P : Type} (possible : Q → Prop) (works : Q → P → Prop)
    (pass : ∃ q, possible q ∧ ∃ p, works q p)
    (stop : ∃ q, possible q ∧ ∀ p, ¬ works q p) :
    (¬ ∀ q, possible q → ∀ p, ¬ works q p) ∧
    (¬ ∃ p, ∀ q, possible q → works q p) := by
  rcases pass with ⟨a,ha,p,hp⟩
  rcases stop with ⟨b,hb,hq⟩
  exact ⟨fun all => all a ha p hp, fun ⟨u,hu⟩ => hq u (hu b hb)⟩

/-- Projection of a bias-independent measured path through the same box.
    Quantification over all independent constant errors is essential. -/
theorem common [Fintype I] [Nonempty I] {s a v : I → ℝ} {b e δ d W T l : ℝ}
    (hb : 0 < b) (hd : 0 < d) (he : 0 ≤ e) (O : Set (ℝ × ℝ))
    (x y : ℝ → I → ℝ)
    (outward : ∀ i, a i ≤ s i * x 0 i - 0 - δ)
    (initial : ∀ i, s i * x 0 i + 0 < v i)
    (cert : Block s a v (y 0) 0 (d+2*e) (W-2*e))
    (cx : ∀ i, Continuous (fun t => x t i)) (cy : ∀ i, Continuous (fun t => y t i))
    (duration : 0 ≤ T)
    (strip : ∀ t ∈ Icc 0 T, Box s a v (x t) →
       Inflation.Clearance O (b+e) (d+2*e) (x t) (y t) →
       ∀ i, l+e ≤ y t i ∧ y t i ≤ l+e+(W-2*e))
    (safe : ∀ u w : I → ℝ, (∀ i, Inflation.Disk e (u i) (w i)) →
       ∀ t ∈ Icc 0 T, Inflation.Clearance O b d (fun i => x t i + u i) (fun i => y t i + w i))
    (goal : ∃ i, v i ≤ s i * x T i) :
    ∃ t ∈ Icc 0 T, ∃ i, ∀ u : ℝ, s i * ((x t i + u) - (x 0 i + u)) < -δ := by
  have tight := (Inflation.trajectory_iff hb hd he O (Icc 0 T) x y).mp safe
  obtain ⟨t,ht,i,ret⟩ := necessary (l:=l+e) (m:=x 0) outward initial cert x y cx cy
    (by intro i; simp) (by intro i; simp) duration
    (fun t ht h => strip t ht h (tight t ht)) (fun t ht => (tight t ht).2) goal
  refine ⟨t,ht,i,?_⟩
  intro u
  rw [Inflation.axial_progress]
  exact ret

#print axioms common
#print axioms transfer
#print axioms necessary
#print axioms indistinguishable
end Asymmetric
