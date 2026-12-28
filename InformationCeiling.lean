import Mathlib.Data.Finset.Card

/-!
An information bound for one-sided classification. The hidden object may
encode a continuous state, its clock, history, biases and other constraints.
A record need not be a point measurement. A sample is indexed by distinct
trial identifiers so that repeated observations remain repeated trials.

There is no decidability or search-completeness assumption. The maximal
detector is a mathematical predicate. The equality criterion allows a finite
audit via sound positive certificates and compatible negative witnesses.
-/

namespace InformationCeiling

universe u v w t r
variable {Q : Type u} {Y : Type v} {J : Type w}
variable (R : Y → Q → Prop) (D : Q → Prop)

/-- A report is sound when it is true of every compatible hidden state. -/
def Sound (A : Y → Prop) : Prop :=
  ∀ y q, A y → R y q → D q

def Possible (y : Y) : Prop := ∃ q, R y q
def Alternative (y : Y) : Prop := ∃ q, R y q ∧ ¬ D q

/-- The greatest sound detector on nonempty observation fibers.
Impossible observations receive no report. -/
def MaxAlarm (y : Y) : Prop := Possible R y ∧ ∀ q, R y q → D q

theorem sound_max : Sound R D (MaxAlarm R D) :=
  fun _ q a h => a.2 q h

variable {R D} {A : Y → Prop}

theorem dominated (safe : Sound R D A) {y : Y}
    (hy : Possible R y) (ha : A y) : MaxAlarm R D y :=
  ⟨hy, fun q h => safe y q ha h⟩

theorem sharp_iff {y : Y} (hy : Possible R y) :
    (∃ a : Y → Prop, Sound R D a ∧ a y) ↔ ¬ Alternative R D y := by
  constructor
  · rintro ⟨a, h, ay⟩ ⟨q, hq, hn⟩
    exact hn (h y q ay hq)
  · intro h
    refine ⟨MaxAlarm R D, sound_max R D, hy, ?_⟩
    intro q hq
    by_contra hn
    exact h ⟨q,hq,hn⟩

variable {Z : Type t} {S : Z → Q → Prop}

/-- An additional measurement can shrink the fiber. The old observation
and the new one may belong to different spaces. -/
theorem refinement {z : Z} {y : Y} (hz : Possible S z)
    (subset : ∀ q, S z q → R y q) (a : MaxAlarm R D y) :
    MaxAlarm S D z :=
  ⟨hz, fun q h => a.2 q (subset q h)⟩

open scoped Classical

/-- Use the known-positive trial identifiers as P to measure detection.
The bounds also hold for every finite subcollection of feasible records. -/
noncomputable def hits (P : Finset J) (obs : J → Y) (a : Y → Prop) :=
  P.filter fun j => a (obs j)

variable {obs : J → Y} {P : Finset J}

theorem hit_subset (safe : Sound R D A)
    (valid : ∀ j ∈ P, Possible R (obs j)) :
    hits P obs A ⊆ hits P obs (MaxAlarm R D) := by
  intro j hj
  obtain ⟨hp,ha⟩ := Finset.mem_filter.mp hj
  exact Finset.mem_filter.mpr ⟨hp, dominated safe (valid j hp) ha⟩

theorem partition (D : Q → Prop) (valid : ∀ j ∈ P, Possible R (obs j)) :
    (hits P obs (MaxAlarm R D)).card + (hits P obs (Alternative R D)).card =
    P.card := by
  have split : hits P obs (Alternative R D) =
      P.filter (fun j => ¬ MaxAlarm R D (obs j)) := by
    ext j
    simp only [hits, Finset.mem_filter]
    constructor
    · rintro ⟨p,q,h,n⟩
      exact ⟨p,fun a => n (a.2 q h)⟩
    · rintro ⟨p,n⟩
      refine ⟨p,?_⟩
      by_contra no
      obtain ⟨a,h,ha⟩ := (sharp_iff (valid j p)).mpr no
      exact n (dominated h (valid j p) ha)
  rw [split]
  exact Finset.card_filter_add_card_filter_not (s := P)
    (fun j => MaxAlarm R D (obs j))

theorem ceiling (safe : Sound R D A)
    (valid : ∀ j ∈ P, Possible R (obs j)) :
    (hits P obs A).card ≤ P.card - (hits P obs (Alternative R D)).card := by
  have h := Finset.card_le_card (hit_subset safe valid)
  have hh := partition D valid
  omega

/-- A sound algorithm is optimal on this finite sample exactly when
every omission has a compatible state refuting the label. -/
theorem attainment (safe : Sound R D A)
    (valid : ∀ j ∈ P, Possible R (obs j)) :
    (hits P obs A).card = P.card - (hits P obs (Alternative R D)).card ↔
    (∀ j ∈ P, ¬ A (obs j) → Alternative R D (obs j)) := by
  have hh := partition D valid
  have sub := hit_subset safe valid
  constructor
  · intro eq
    have ext := Finset.eq_of_subset_of_card_le sub (by omega)
    intro j hj hn
    by_contra no
    obtain ⟨a,h,ha⟩ := (sharp_iff (valid j hj)).mpr no
    have good : j ∈ hits P obs (MaxAlarm R D) :=
      Finset.mem_filter.mpr ⟨hj,dominated h (valid j hj) ha⟩
    rw [← ext] at good
    exact hn (Finset.mem_filter.mp good).2
  · intro missed
    have ext : hits P obs (MaxAlarm R D) ⊆ hits P obs A := by
      intro j hj
      obtain ⟨hp,ha⟩ := Finset.mem_filter.mp hj
      refine Finset.mem_filter.mpr ⟨hp,?_⟩
      by_contra hn
      obtain ⟨q,hq,n⟩ := missed j hp hn
      exact n (ha.2 q hq)
    have he := Finset.card_le_card ext
    have hf := Finset.card_le_card sub
    omega

theorem count_refinement (D : Q → Prop) {obs' : J → Z}
    (valid : ∀ j ∈ P, Possible S (obs' j))
    (subset : ∀ j ∈ P, ∀ q, S (obs' j) q → R (obs j) q) :
    (hits P obs (MaxAlarm R D)).card ≤ (hits P obs' (MaxAlarm S D)).card := by
  apply Finset.card_le_card
  intro j hj
  obtain ⟨hp,ha⟩ := Finset.mem_filter.mp hj
  exact Finset.mem_filter.mpr ⟨hp,refinement (valid j hp) (subset j hp) ha⟩

section Recovery

variable {I : Type r} {Path : Type t}
variable (complete : Q → Path → Prop) (retreat : Q → Path → I → Prop)

/-- Every safe completion from this state requires at least one member
of W to retreat beyond its allowance. -/
def MustHit (W : I → Prop) (q : Q) : Prop :=
  ∀ p, complete q p → ∃ i, W i ∧ retreat q p i

/-- A branch permits only members of B to retreat. -/
def HasCompletion (B : I → Prop) (q : Q) : Prop :=
  ∃ p, complete q p ∧ ∀ i, retreat q p i → B i

theorem complement (B : I → Prop) (q : Q) :
    MustHit complete retreat (fun i => ¬ B i) q ↔
    ¬ HasCompletion complete retreat B q := by
  constructor
  · rintro h ⟨p,hp,hs⟩
    obtain ⟨i,n,r⟩ := h p hp
    exact n (hs i r)
  · intro n p hp
    by_contra h
    apply n
    refine ⟨p,hp,?_⟩
    intro i r
    by_contra outside
    exact h ⟨i,outside,r⟩

theorem branch_iff {y : Y} (hy : Possible R y) (B : I → Prop) :
    MaxAlarm R (MustHit complete retreat (fun i => ¬ B i)) y ↔
    ¬ ∃ q, R y q ∧ HasCompletion complete retreat B q := by
  constructor
  · rintro a ⟨q,hq,p⟩
    exact (complement complete retreat B q).mp (a.2 q hq) p
  · intro h
    exact ⟨hy,fun q r => (complement complete retreat B q).mpr (fun t => h ⟨q,r,t⟩)⟩

/-- A certificate family gives necessary hitting constraints on the
permitted retreaters of every branch containing an actual completion. -/
theorem branch_hits {reports : Y → (I → Prop) → Prop}
    (safe : ∀ W, Sound R (MustHit complete retreat W) (fun y => reports y W))
    {y : Y} {q : Q} {B : I → Prop} (hq : R y q)
    (feasible : HasCompletion complete retreat B q) :
    ∀ W, reports y W → ∃ i, W i ∧ B i := by
  obtain ⟨p,hp,b⟩ := feasible
  intro W hw
  obtain ⟨i,hw',r⟩ := safe W y q hw hq p hp
  exact ⟨i,hw',b i r⟩

end Recovery
end InformationCeiling

#print axioms InformationCeiling.sound_max
#print axioms InformationCeiling.dominated
#print axioms InformationCeiling.sharp_iff
#print axioms InformationCeiling.refinement
#print axioms InformationCeiling.partition
#print axioms InformationCeiling.ceiling
#print axioms InformationCeiling.attainment
#print axioms InformationCeiling.count_refinement
#print axioms InformationCeiling.complement
#print axioms InformationCeiling.branch_iff
#print axioms InformationCeiling.branch_hits
