/-
  The linear-algebra core of the agreement of the two-point and four-point verifiers of
  dimension-4 SQIsign (the lemma on the system for the dual theta null point, and the
  step "The codomain" in the proof of the agreement proposition). Core Lean 4 only.

  K is a commutative ring without zero divisors (in the paper, the field F_{p^2}).
  ι is the set of coordinate indices, L the set of index bits, `flip l j` is j with bit l
  flipped, π a permutation of the indices induced by a permutation πb of the bits.
  E is a set of edges (l, j) of the hypercube: the edge of bit l at index j.
-/
open Lean.Grind

variable {K : Type} [CommRing K] {ι L : Type}

/-- Equation (2) of the paper for one index and one bit. -/
def Eq2 (flip : L → ι → ι) (h : L → ι → K) (Y : ι → K) (l : L) (j : ι) : Prop :=
  Y (flip l j) * h l j = Y j * h l (flip l j)

/-- Part (i): if the kernel vectors are paired by π, the system is invariant under π:
    the equation of Y∘π at the edge (l, j) is the equation of Y at (πb l, π j). -/
theorem eq2_permuted
    (flip : L → ι → ι) (π : ι → ι) (πb : L → L) (h : L → ι → K) (c : L → K) (Y : ι → K)
    (hπb : ∀ l, πb (πb l) = l)
    (hflip : ∀ l j, π (flip l j) = flip (πb l) (π j))
    (hpair : ∀ l j, h (πb l) j = c l * h l (π j))
    (l : L) (j : ι) (e : Eq2 flip h Y (πb l) (π j)) :
    Eq2 flip h (fun i => Y (π i)) l j := by
  have f1 := hflip l j
  have p1 := hpair (πb l) j
  have p2 := hpair (πb l) (flip l j)
  have b := hπb l
  unfold Eq2 at *
  simp only [] at *
  rw [b] at p1 p2
  rw [f1, p1, p2, f1]
  grind

/-- Indices joined to the base index `o` by good edges of E: edges at whose two ends the
    kernel vector of the edge's bit does not vanish. -/
inductive Reach (E : L → ι → Prop) (flip : L → ι → ι) (h : L → ι → K) (o : ι) : ι → Prop
  | base : Reach E flip h o o
  | fwd  {j : ι} (l : L) : Reach E flip h o j → E l j → h l j ≠ 0 → h l (flip l j) ≠ 0 →
      Reach E flip h o (flip l j)
  | bwd  {j : ι} (l : L) : Reach E flip h o (flip l j) → E l j → h l j ≠ 0 →
      h l (flip l j) ≠ 0 → Reach E flip h o j

/-- Part (ii), first half: two solutions of the equations of E are proportional on every
    index joined to `o` by good edges of E. -/
theorem proportional
    (hdom : ∀ x y : K, x * y = 0 → x = 0 ∨ y = 0)
    (E : L → ι → Prop) (flip : L → ι → ι) (h : L → ι → K) (o : ι) (Y Y' : ι → K)
    (hY : ∀ l j, E l j → Eq2 flip h Y l j) (hY' : ∀ l j, E l j → Eq2 flip h Y' l j) :
    ∀ j, Reach E flip h o j → Y j * Y' o = Y' j * Y o := by
  intro j hj
  induction hj with
  | base => grind
  | @fwd j l _ hE h1 h2 ih =>
      have e := hY l j hE; have e' := hY' l j hE
      unfold Eq2 at e e'
      have key : (Y (flip l j) * Y' o - Y' (flip l j) * Y o) * h l j = 0 := by grind
      rcases hdom _ _ key with h0 | h0
      · grind
      · exact absurd h0 h1
  | @bwd j l _ hE h1 h2 ih =>
      have e := hY l j hE; have e' := hY' l j hE
      unfold Eq2 at e e'
      have key : (Y j * Y' o - Y' j * Y o) * h l (flip l j) = 0 := by grind
      rcases hdom _ _ key with h0 | h0
      · grind
      · exact absurd h0 h2

/-- Part (ii), second half: a solution that does not vanish at `o` has no zero coordinate
    among the indices joined to `o`. -/
theorem nonzero_propagates
    (hdom : ∀ x y : K, x * y = 0 → x = 0 ∨ y = 0)
    (E : L → ι → Prop) (flip : L → ι → ι) (h : L → ι → K) (o : ι) (Y : ι → K)
    (hY : ∀ l j, E l j → Eq2 flip h Y l j) (ho : Y o ≠ 0) :
    ∀ j, Reach E flip h o j → Y j ≠ 0 := by
  intro j hj
  induction hj with
  | base => exact ho
  | @fwd j l _ hE h1 h2 ih =>
      have e := hY l j hE; unfold Eq2 at e
      intro hz
      have key : Y j * h l (flip l j) = 0 := by grind
      rcases hdom _ _ key with h0 | h0
      · exact ih h0
      · exact h2 h0
  | @bwd j l _ hE h1 h2 ih =>
      have e := hY l j hE; unfold Eq2 at e
      intro hz
      have key : Y (flip l j) * h l j = 0 := by grind
      rcases hdom _ _ key with h0 | h0
      · exact ih h0
      · exact h1 h0

/-- A solution that vanishes at `o` vanishes on every index joined to `o`. -/
theorem zero_propagates
    (hdom : ∀ x y : K, x * y = 0 → x = 0 ∨ y = 0)
    (E : L → ι → Prop) (flip : L → ι → ι) (h : L → ι → K) (o : ι) (Y : ι → K)
    (hY : ∀ l j, E l j → Eq2 flip h Y l j) (ho : Y o = 0) :
    ∀ j, Reach E flip h o j → Y j = 0 := by
  intro j hj
  induction hj with
  | base => exact ho
  | @fwd j l _ hE h1 h2 ih =>
      have e := hY l j hE; unfold Eq2 at e
      have key : Y (flip l j) * h l j = 0 := by grind
      rcases hdom _ _ key with h0 | h0
      · exact h0
      · exact absurd h0 h1
  | @bwd j l _ hE h1 h2 ih =>
      have e := hY l j hE; unfold Eq2 at e
      have key : Y j * h l (flip l j) = 0 := by grind
      rcases hdom _ _ key with h0 | h0
      · exact h0
      · exact absurd h0 h2

/-- Part (iii): if the kernel vectors are paired by π, the edge set E is stable under π,
    good edges of E join every index to `o`, π fixes `o`, and Y solves the equations of E
    with Y o ≠ 0, then Y is fixed by π. -/
theorem solution_fixed
    (hdom : ∀ x y : K, x * y = 0 → x = 0 ∨ y = 0)
    (E : L → ι → Prop) (flip : L → ι → ι) (π : ι → ι) (πb : L → L) (h : L → ι → K)
    (c : L → K) (o : ι) (Y : ι → K)
    (hπb : ∀ l, πb (πb l) = l)
    (hflip : ∀ l j, π (flip l j) = flip (πb l) (π j))
    (hpair : ∀ l j, h (πb l) j = c l * h l (π j))
    (hE : ∀ l j, E l j → E (πb l) (π j))
    (hπo : π o = o)
    (hconn : ∀ j, Reach E flip h o j)
    (hY : ∀ l j, E l j → Eq2 flip h Y l j) (hYo : Y o ≠ 0) :
    ∀ j, Y (π j) = Y j := by
  intro j
  have inv : ∀ l j, E l j → Eq2 flip h (fun i => Y (π i)) l j := fun l j hlj =>
    eq2_permuted flip π πb h c Y hπb hflip hpair l j (hY _ _ (hE l j hlj))
  have p := proportional hdom E flip h o Y (fun i => Y (π i)) hY inv j (hconn j)
  simp only [hπo] at p
  have key : (Y j - Y (π j)) * Y o = 0 := by grind
  rcases hdom _ _ key with h0 | h0
  · grind
  · exact absurd h0 hYo

#print axioms eq2_permuted
#print axioms proportional
#print axioms nonzero_propagates
#print axioms zero_propagates
#print axioms solution_fixed
