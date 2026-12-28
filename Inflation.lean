import Mathlib.Topology.Algebra.Ring.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Independent constant position offsets. All distance comparisons below
   are Euclidean and squared. The thresholds b and d must be positive. -/
namespace Inflation

def Disk (e u v : ℝ) : Prop := u^2 + v^2 ≤ e^2

/-- A single uncertainty disk. A violated enlarged clearance gives
    a specific admissible shift which violates physical clearance. -/
theorem one_iff {d e : ℝ} (hd : 0 < d) (he : 0 ≤ e) (x y : ℝ) :
    (∀ u v : ℝ, Disk e u v → d^2 ≤ (x+u)^2 + (y+v)^2) ↔
      (d+e)^2 ≤ x^2 + y^2 := by
  have hde : 0 < d + e := by linarith
  have hsq : 0 < (d + e)^2 := pow_pos hde 2
  constructor
  · intro h
    let u := -e*x/(d+e)
    let v := -e*y/(d+e)
    have hu : (u^2 + v^2)*(d+e)^2 = e^2*(x^2+y^2) := by
      unfold u v
      field_simp
    have ht : ((x+u)^2 + (y+v)^2)*(d+e)^2 = d^2*(x^2+y^2) := by
      unfold u v
      field_simp
      ring
    by_contra! small
    have admissible : Disk e u v := by
      apply (mul_le_mul_iff_left₀ hsq).mp
      rw [hu]
      exact mul_le_mul_of_nonneg_left small.le (sq_nonneg e)
    have safe := mul_le_mul_of_nonneg_right (h u v admissible) hsq.le
    rw [ht] at safe
    exact (not_lt_of_ge safe) (mul_lt_mul_of_pos_left small (pow_pos hd 2))
  · intro h u v ok
    unfold Disk at ok
    rcases he.eq_or_lt with rfl | ep
    · have hz : u = 0 := by nlinarith [sq_nonneg v]
      have hw : v = 0 := by nlinarith [sq_nonneg u]
      simpa [hz,hw] using h
    have ws := mul_le_mul_of_nonneg_left h (mul_pos hd ep).le
    have wc := mul_le_mul_of_nonneg_left ok (mul_pos hd hde).le
    apply (mul_le_mul_iff_right₀ (mul_pos ep hde)).mp
    linarith only [ws, wc, sq_nonneg (e*(x+u)+d*u), sq_nonneg (e*(y+v)+d*v)]

/-- Independent offsets at two agents. Applying the disk lemma twice
    permits both offsets to vary in the full planar disk. -/
theorem pair_iff {d e : ℝ} (hd : 0 < d) (he : 0 ≤ e) (x y X Y : ℝ) :
    (∀ u v a b : ℝ, Disk e u v → Disk e a b →
       d^2 ≤ ((x+u)-(X+a))^2 + ((y+v)-(Y+b))^2) ↔
      (d+2*e)^2 ≤ (x-X)^2 + (y-Y)^2 := by
  have hde : 0 < d+e := by linarith
  rw [show d+2*e=d+e+e by ring, ← one_iff hde he]
  have step (u v : ℝ) :
      (d+e)^2 ≤ (x-X+u)^2 + (y-Y+v)^2 ↔
      ∀ a b : ℝ, Disk e a b →
        d^2 ≤ ((x+u)-(X+a))^2 + ((y+v)-(Y+b))^2 := by
    rw [show (x-X+u)^2+(y-Y+v)^2 =
       (X-(x+u))^2+(Y-(y+v))^2 by ring, ← one_iff hd he]
    apply forall_congr'
    intro a
    apply forall_congr'
    intro b
    rw [show (X-(x+u)+a)^2 + (Y-(y+v)+b)^2 =
       ((x+u)-(X+a))^2 + ((y+v)-(Y+b))^2 by ring]
  exact ⟨fun h u v huv => (step u v).mpr fun a b hab => h u v a b huv hab,
         fun h u v a b huv hab => (step u v).mp (h u v huv) a b hab⟩

/-- Obstacles are arbitrary fixed points, including points on a wall. -/
theorem wall_iff {b e : ℝ} (hb : 0 < b) (he : 0 ≤ e) (x y X Y : ℝ) :
    (∀ u v : ℝ, Disk e u v → b^2 ≤ (x+u-X)^2+(y+v-Y)^2) ↔
      (b+e)^2 ≤ (x-X)^2 + (y-Y)^2 := by
  rw [← one_iff hb he]
  apply forall_congr'
  intro u
  apply forall_congr'
  intro v
  rw [show x+u-X=x-X+u by ring, show y+v-Y=y-Y+v by ring]

variable {I : Type}

/-- Pointwise physical constraints in a planar environment. -/
def Clearance (O : Set (ℝ × ℝ)) (b d : ℝ) (x y : I → ℝ) : Prop :=
  (∀ i, ∀ w ∈ O, b^2 ≤ (x i - w.1)^2 + (y i - w.2)^2) ∧
  (∀ i j, i ≠ j → d^2 ≤ (x i - x j)^2 + (y i - y j)^2)

/-- One measured path must work for every fixed bias vector. In particular
    the biases are quantified before time. They need not change in flight. -/
theorem trajectory_iff {b d e : ℝ} (hb : 0 < b) (hd : 0 < d) (he : 0 ≤ e)
    (O : Set (ℝ × ℝ)) (times : Set ℝ) (x y : ℝ → I → ℝ) :
    (∀ u v : I → ℝ, (∀ i, Disk e (u i) (v i)) →
      ∀ t ∈ times, Clearance O b d (fun i => x t i + u i) (fun i => y t i + v i)) ↔
    ∀ t ∈ times, Clearance O (b+e) (d+2*e) (x t) (y t) := by
  classical
  constructor
  · intro h t ht
    constructor
    · intro i w hw
      apply (wall_iff hb he _ _ _ _).mp
      intro u v huv
      exact (h (fun _ => u) (fun _ => v) (fun _ => huv) t ht).1 i w hw
    · intro i j hij
      apply (pair_iff hd he _ _ _ _).mp
      intro u v a c huv hac
      let f : I → ℝ := fun k => if k = i then u else a
      let g : I → ℝ := fun k => if k = i then v else c
      have admissible : ∀ k, Disk e (f k) (g k) := by
        intro k
        by_cases hk : k = i
        · simpa [f,g,hk] using huv
        · simpa [f,g,hk] using hac
      simpa [f,g,Ne.symm hij] using (h f g admissible t ht).2 i j hij
  · intro h u v ok t ht
    constructor
    · intro i w hw
      exact (wall_iff hb he _ _ _ _).mpr ((h t ht).1 i w hw) (u i) (v i) (ok i)
    · intro i j hij
      exact (pair_iff hd he _ _ _ _).mpr ((h t ht).2 i j hij)
        (u i) (v i) (u j) (v j) (ok i) (ok j)

/-- Fixed additive position error cancels in the signed axial increment. -/
theorem axial_progress (s x x₀ u : ℝ) :
    s * ((x+u)-(x₀+u)) = s * (x-x₀) := by ring

#print axioms one_iff
#print axioms pair_iff
#print axioms wall_iff
#print axioms trajectory_iff
#print axioms axial_progress
end Inflation
