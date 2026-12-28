import RobustPacking
import Mathlib.Topology.MetricSpace.Pseudo.Defs
import Mathlib.Tactic.Abel

/- Raw 5 mm errors, optional surveyed launch calibration, and
   time-uniform tube bounds. The geometric gate uses the physical safety
   distances. Enlargements apply to the execution reference only. -/
namespace FixedBias

open Set RobustPacking

/-- The survey is fixed before the first reading. -/
def correct {E : Type*} [AddCommGroup E] (survey first current : E) : E :=
  current - (first - survey)

section Metric
variable {E : Type*} [MetricSpace E]

/-- A constant translation cancels exactly. This also bounds the error
    of the bias estimate, independently of elapsed time. -/
theorem calibrated [AddCommGroup E]
    (shift : ∀ x y k : E, dist (x + k) (y + k) = dist x y)
    (p₀ p survey bias : E) {a : ℝ} (prior : dist p₀ survey ≤ a) :
    dist p (correct survey (p₀ + bias) (p + bias)) ≤ a := by
  have h : correct survey (p₀ + bias) (p + bias) = survey + (p - p₀) := by
    unfold correct
    abel
  rw [← shift p₀ survey (p - p₀), show p₀ + (p - p₀) = p by abel] at prior
  rw [h]
  exact prior

/-- The measured tracking error and localization error consume separate
    shares of the physical distance reserve. -/
theorem tube {p z q : E} {a t : ℝ} (loc : dist p z ≤ a)
    (track : dist z q ≤ t) : dist p q ≤ a + t :=
  (dist_triangle p z q).trans (add_le_add loc track)

theorem wall {p q w : E} {b r : ℝ} (err : dist p q ≤ r)
    (reserve : b + r ≤ dist q w) : b ≤ dist p w := by
  linarith [dist_triangle q p w, dist_comm q p]

theorem pair {p q p' q' : E} {d r r' : ℝ} (e : dist p q ≤ r)
    (e' : dist p' q' ≤ r') (reserve : d + r + r' ≤ dist q q') :
    d ≤ dist p p' := by
  linarith [dist_triangle q p q', dist_triangle p p' q', dist_comm q p]

variable {I : Type*}

/-- Pointwise execution checks for the actual simultaneous references.
    Per-aircraft budgets may vary at each instant. -/
def Verified (p z q : I → E) (a t : I → ℝ) (obs : Set E) (b d : ℝ) : Prop :=
  (∀ i, dist (p i) (z i) ≤ a i) ∧
  (∀ i, dist (z i) (q i) ≤ t i) ∧
  (∀ i, ∀ w ∈ obs, b + (a i + t i) ≤ dist (q i) w) ∧
  (∀ i j, i ≠ j → d + (a i + t i) + (a j + t j) ≤ dist (q i) (q j))

def Safe (p : I → E) (obs : Set E) (b d : ℝ) : Prop :=
  (∀ i, ∀ w ∈ obs, b ≤ dist (p i) w) ∧
  (∀ i j, i ≠ j → d ≤ dist (p i) (p j))

theorem verifiedSafe {p z q : I → E} {a t : I → ℝ} {obs : Set E} {b d : ℝ}
    (ok : Verified p z q a t obs b d) : Safe p obs b d := by
  obtain ⟨loc, track, walls, pairs⟩ := ok
  have err (i : I) := tube (loc i) (track i)
  exact ⟨fun i w hw => wall (err i) (walls i w hw),
    fun i j hij => pair (err i) (err j) (pairs i j hij)⟩

/-- Covers approach, queued braking, hold, connector and recovery,
    including phase boundaries. Only the jointly executed references are
    admissible. Mixed asynchronous switches require their own joint check. -/
theorem phaseCover {F : Type*} {T b d : ℝ} (obs : Set E)
    (p z : ℝ → I → E) (q : F → ℝ → I → E)
    (a t : F → ℝ → I → ℝ) (phase : F → Set ℝ)
    (cover : ∀ s ∈ Icc 0 T, ∃ f, s ∈ phase f)
    (check : ∀ f, ∀ s ∈ phase f,
      Verified (p s) (z s) (q f s) (a f s) (t f s) obs b d) :
    ∀ s ∈ Icc 0 T, Safe (p s) obs b d := by
  intro s hs
  obtain ⟨f,hf⟩ := cover s hs
  exact verifiedSafe (check f s hf)

/-- Primary execution test with the full 5 mm localization radius.
    No survey, calibration or statistical assumption is used. -/
theorem rawFiveMmCover {F : Type*} {T b d : ℝ} (obs : Set E)
    (p z : ℝ → I → E) (q : F → ℝ → I → E)
    (t : F → ℝ → I → ℝ) (phase : F → Set ℝ)
    (cover : ∀ s ∈ Icc 0 T, ∃ f, s ∈ phase f)
    (loc : ∀ s ∈ Icc 0 T, ∀ i, dist (p s i) (z s i) ≤ 5 / 1000)
    (track : ∀ f, ∀ s ∈ phase f, ∀ i, dist (z s i) (q f s i) ≤ t f s i)
    (walls : ∀ f, ∀ s ∈ phase f, ∀ i, ∀ w ∈ obs,
      b + (5 / 1000 + t f s i) ≤ dist (q f s i) w)
    (pairs : ∀ f, ∀ s ∈ phase f, ∀ i j, i ≠ j →
      d + (5 / 1000 + t f s i) + (5 / 1000 + t f s j) ≤ dist (q f s i) (q f s j)) :
    ∀ s ∈ Icc 0 T, Safe (p s) obs b d := by
  intro s hs
  obtain ⟨f,hf⟩ := cover s hs
  exact verifiedSafe (p := p s) (z := z s) (q := q f s) (t := t f s)
    (a := fun _ => 5 / 1000) ⟨loc s hs, track f s hf, walls f s hf, pairs f s hf⟩

end Metric

/-- The horizontal Euclidean error disk implies both coordinate bounds. -/
theorem disk {u v e : ℝ} (pos : 0 ≤ e) (h : u^2 + v^2 ≤ e^2) :
    |u| ≤ e ∧ |v| ≤ e := by
  constructor
  · rw [abs_le]
    constructor <;> nlinarith [sq_nonneg v]
  · rw [abs_le]
    constructor <;> nlinarith [sq_nonneg u]

/-- A 5 mm horizontal error disk on each raw reading suffices directly.
    Motion before the decision may be arbitrary. -/
theorem necessaryRawFiveMm {n : ℕ} {xh yh : Rows n → ℝ}
    {a b P : Fin (n+1) → ℝ} {S : Fin n → ℝ} {δ c W d ℓ T : ℝ}
    (test : Guard xh yh a b P S (5 / 1000) δ c W d)
    (x y : Rows n → ℝ → ℝ)
    (cx : ∀ i, Continuous (x i)) (cy : ∀ i, Continuous (y i))
    (err : ∀ i, (x i 0 - xh i)^2 + (y i 0 - yh i)^2 ≤ ((5 : ℝ) / 1000)^2)
    (duration : 0 ≤ T)
    (strip : ∀ t ∈ Icc 0 T, bands a b c x t → ∀ i, ℓ ≤ y i t ∧ y i t ≤ ℓ + W)
    (safe : ∀ t ∈ Icc 0 T, ∀ i j : Rows n, i ≠ j →
      d ^ 2 ≤ (x j t - x i t) ^ 2 + (y j t - y i t) ^ 2)
    (goal : ∃ i, 0 ≤ face a b c x i T) :
    ∃ t ∈ Icc 0 T, ∃ i, δ < -advance x i t := by
  have bounds (i : Rows n) := disk (by norm_num : (0 : ℝ) ≤ 5 / 1000) (err i)
  exact necessaryRetreat test x y cx cy (fun i => (bounds i).1) (fun i => (bounds i).2)
    duration strip safe goal

theorem axis {p₀ survey p bias a : ℝ} (prior : |p₀ - survey| ≤ a) :
    |p - correct survey (p₀ + bias) (p + bias)| ≤ a := by
  have h : p - correct survey (p₀ + bias) (p + bias) = p₀ - survey := by
    unfold correct
    abel
  rw [h]
  exact prior

/-- At the decision time use the launch survey error in the geometric
    gate. The guard must still exclude every compatible physical motion. -/
theorem necessaryAfterCalibration {n : ℕ} {a b P : Fin (n+1) → ℝ}
    {S : Fin n → ℝ} {e δ c W d ℓ T : ℝ}
    (x y : Rows n → ℝ → ℝ)
    (x₀ y₀ sx sy bx bys : Rows n → ℝ)
    (priorX : ∀ i, |x₀ i - sx i| ≤ e)
    (priorY : ∀ i, |y₀ i - sy i| ≤ e)
    (test : Guard
      (fun i => correct (sx i) (x₀ i + bx i) (x i 0 + bx i))
      (fun i => correct (sy i) (y₀ i + bys i) (y i 0 + bys i))
      a b P S e δ c W d)
    (cx : ∀ i, Continuous (x i)) (cy : ∀ i, Continuous (y i))
    (duration : 0 ≤ T)
    (strip : ∀ t ∈ Icc 0 T, bands a b c x t → ∀ i, ℓ ≤ y i t ∧ y i t ≤ ℓ + W)
    (safe : ∀ t ∈ Icc 0 T, ∀ i j : Rows n, i ≠ j →
      d ^ 2 ≤ (x j t - x i t) ^ 2 + (y j t - y i t) ^ 2)
    (goal : ∃ i, 0 ≤ face a b c x i T) :
    ∃ t ∈ Icc 0 T, ∃ i, δ < -advance x i t :=
  necessaryRetreat test x y cx cy (fun i => axis (priorX i))
    (fun i => axis (priorY i)) duration strip safe goal

#print axioms rawFiveMmCover
#print axioms disk
#print axioms necessaryRawFiveMm
#print axioms calibrated
#print axioms tube
#print axioms wall
#print axioms pair
#print axioms verifiedSafe
#print axioms phaseCover
#print axioms axis
#print axioms necessaryAfterCalibration
end FixedBias
