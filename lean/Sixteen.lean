import Symmetry
/-
  The sixteen coordinates of the verifier: indices are four bits, π exchanges bits 0 and 2
  and bits 1 and 3, and the two-point step reads its codomain along nine edges.
  Core Lean 4 only.
-/
open Lean.Grind

set_option maxHeartbeats 4000000

variable {K : Type} [CommRing K]

def flip4 (l : Fin 4) (j : BitVec 4) : BitVec 4 := j ^^^ (1#4 <<< l.val)
def πb4 (l : Fin 4) : Fin 4 := l + 2
def π4 (j : BitVec 4) : BitVec 4 := (j <<< 2) ||| (j >>> 2)

theorem πb4_invol : ∀ l, πb4 (πb4 l) = l := by decide
theorem π4_invol : ∀ j, π4 (π4 j) = j := by decide
theorem π4_flip : ∀ l j, π4 (flip4 l j) = flip4 (πb4 l) (π4 j) := by decide
theorem π4_zero : π4 0 = 0 := by decide
/-- π has exactly four fixed indices, 0, 5, 10 and 15, hence ten orbits. -/
theorem π4_fixed : ∀ j, π4 j = j ↔ (j = 0 ∨ j = 5 ∨ j = 10 ∨ j = 15) := by decide
/-- π is the table `PI` of the implementation. -/
theorem π4_table : (List.range 16).map (fun a => (π4 (BitVec.ofNat 4 a)).toNat) =
    [0, 4, 8, 12, 1, 5, 9, 13, 2, 6, 10, 14, 3, 7, 11, 15] := by decide

theorem bv4_forall {P : BitVec 4 → Prop}
    (h0 : P 0#4) (h1 : P 1#4) (h2 : P 2#4) (h3 : P 3#4) (h4 : P 4#4) (h5 : P 5#4)
    (h6 : P 6#4) (h7 : P 7#4) (h8 : P 8#4) (h9 : P 9#4) (h10 : P 10#4) (h11 : P 11#4)
    (h12 : P 12#4) (h13 : P 13#4) (h14 : P 14#4) (h15 : P 15#4) : ∀ j, P j := by
  intro j
  have hj : j = 0#4 ∨ j = 1#4 ∨ j = 2#4 ∨ j = 3#4 ∨ j = 4#4 ∨ j = 5#4 ∨ j = 6#4 ∨ j = 7#4 ∨
      j = 8#4 ∨ j = 9#4 ∨ j = 10#4 ∨ j = 11#4 ∨ j = 12#4 ∨ j = 13#4 ∨ j = 14#4 ∨ j = 15#4 := by
    revert j; decide
  rcases hj with h|h|h|h|h|h|h|h|h|h|h|h|h|h|h|h <;> subst h <;> assumption

theorem fin4_forall {P : Fin 4 → Prop} (h0 : P 0) (h1 : P 1) (h2 : P 2) (h3 : P 3) :
    ∀ l, P l := by
  intro ⟨i, hi⟩
  match i, hi with
  | 0, _ => exact h0 | 1, _ => exact h1 | 2, _ => exact h2 | 3, _ => exact h3

/-! ## The tree of the two-point step -/

/-- The nine edges (bit, index) of the implementation's table `TREE_EDGES`. -/
def treeB (l : Fin 4) (j : BitVec 4) : Bool :=
  [(0,0),(0,4),(1,5),(1,13),(0,15),(0,11),(1,10),(0,2),(0,8)].contains (l.val, j.toNat)

/-- The nine edges and their images under π. -/
def E18 (l : Fin 4) (j : BitVec 4) : Prop := treeB l j = true ∨ treeB (πb4 l) (π4 j) = true

instance : DecidablePred (fun p : Fin 4 × BitVec 4 => E18 p.1 p.2) := fun p => by
  unfold E18; exact inferInstance
instance (l : Fin 4) (j : BitVec 4) : Decidable (E18 l j) := by unfold E18; exact inferInstance

theorem E18_stable : ∀ l j, E18 l j → E18 (πb4 l) (π4 j) := by decide

/-- If the kernel vectors are paired by π, with invertible scalars, and do not vanish at the
    ends of the nine edges, they do not vanish at the ends of the eighteen. -/
theorem good18
    (h : Fin 4 → BitVec 4 → K) (c d : Fin 4 → K)
    (hcd : ∀ l, c l * d l = 1)
    (hpair : ∀ l j, h (πb4 l) j = c l * h l (π4 j))
    (hgood : ∀ l j, treeB l j = true → h l j ≠ 0 ∧ h l (flip4 l j) ≠ 0) :
    ∀ l j, E18 l j → h l j ≠ 0 ∧ h l (flip4 l j) ≠ 0 := by
  intro l j hE
  rcases hE with hE | hE
  · exact hgood l j hE
  · have g := hgood (πb4 l) (π4 j) hE
    have p1 := hpair (πb4 l) j
    have p2 := hpair (πb4 l) (flip4 l j)
    rw [πb4_invol] at p1 p2
    rw [π4_flip] at p2
    have cd := hcd (πb4 l)
    constructor
    · intro hz
      have : h (πb4 l) (π4 j) = 0 := by
        have e : d (πb4 l) * (c (πb4 l) * h (πb4 l) (π4 j)) = 0 := by rw [← p1, hz]; grind
        grind
      exact g.1 this
    · intro hz
      have : h (πb4 l) (flip4 (πb4 l) (π4 j)) = 0 := by
        have e : d (πb4 l) * (c (πb4 l) * h (πb4 l) (flip4 (πb4 l) (π4 j))) = 0 := by
          rw [← p2, hz]; grind
        grind
      exact g.2 this

/-- The eighteen edges join every index to index 0. -/
theorem connected18
    (h : Fin 4 → BitVec 4 → K)
    (g : ∀ l j, E18 l j → h l j ≠ 0 ∧ h l (flip4 l j) ≠ 0) :
    ∀ j, Reach E18 flip4 h 0 j := by
  have r0 : Reach E18 flip4 h 0 0#4 := Reach.base
  have r1 : Reach E18 flip4 h 0 1#4 :=
    (by decide : flip4 0 0#4 = 1#4) ▸ Reach.fwd (0 : Fin 4) r0 (by decide) (g 0 0#4 (by decide)).1 (g 0 0#4 (by decide)).2
  have r4 : Reach E18 flip4 h 0 4#4 :=
    (by decide : flip4 2 0#4 = 4#4) ▸ Reach.fwd (2 : Fin 4) r0 (by decide) (g 2 0#4 (by decide)).1 (g 2 0#4 (by decide)).2
  have r5 : Reach E18 flip4 h 0 5#4 :=
    (by decide : flip4 0 4#4 = 5#4) ▸ Reach.fwd (0 : Fin 4) r4 (by decide) (g 0 4#4 (by decide)).1 (g 0 4#4 (by decide)).2
  have r7 : Reach E18 flip4 h 0 7#4 :=
    (by decide : flip4 1 5#4 = 7#4) ▸ Reach.fwd (1 : Fin 4) r5 (by decide) (g 1 5#4 (by decide)).1 (g 1 5#4 (by decide)).2
  have r13 : Reach E18 flip4 h 0 13#4 :=
    (by decide : flip4 3 5#4 = 13#4) ▸ Reach.fwd (3 : Fin 4) r5 (by decide) (g 3 5#4 (by decide)).1 (g 3 5#4 (by decide)).2
  have r15 : Reach E18 flip4 h 0 15#4 :=
    (by decide : flip4 1 13#4 = 15#4) ▸ Reach.fwd (1 : Fin 4) r13 (by decide) (g 1 13#4 (by decide)).1 (g 1 13#4 (by decide)).2
  have r14 : Reach E18 flip4 h 0 14#4 :=
    (by decide : flip4 0 15#4 = 14#4) ▸ Reach.fwd (0 : Fin 4) r15 (by decide) (g 0 15#4 (by decide)).1 (g 0 15#4 (by decide)).2
  have r11 : Reach E18 flip4 h 0 11#4 :=
    (by decide : flip4 2 15#4 = 11#4) ▸ Reach.fwd (2 : Fin 4) r15 (by decide) (g 2 15#4 (by decide)).1 (g 2 15#4 (by decide)).2
  have r10 : Reach E18 flip4 h 0 10#4 :=
    (by decide : flip4 2 14#4 = 10#4) ▸ Reach.fwd (2 : Fin 4) r14 (by decide) (g 2 14#4 (by decide)).1 (g 2 14#4 (by decide)).2
  have r8 : Reach E18 flip4 h 0 8#4 :=
    (by decide : flip4 1 10#4 = 8#4) ▸ Reach.fwd (1 : Fin 4) r10 (by decide) (g 1 10#4 (by decide)).1 (g 1 10#4 (by decide)).2
  have r2 : Reach E18 flip4 h 0 2#4 :=
    (by decide : flip4 3 10#4 = 2#4) ▸ Reach.fwd (3 : Fin 4) r10 (by decide) (g 3 10#4 (by decide)).1 (g 3 10#4 (by decide)).2
  have r3 : Reach E18 flip4 h 0 3#4 :=
    (by decide : flip4 0 2#4 = 3#4) ▸ Reach.fwd (0 : Fin 4) r2 (by decide) (g 0 2#4 (by decide)).1 (g 0 2#4 (by decide)).2
  have r12 : Reach E18 flip4 h 0 12#4 :=
    (by decide : flip4 2 8#4 = 12#4) ▸ Reach.fwd (2 : Fin 4) r8 (by decide) (g 2 8#4 (by decide)).1 (g 2 8#4 (by decide)).2
  have r9 : Reach E18 flip4 h 0 9#4 :=
    (by decide : flip4 0 8#4 = 9#4) ▸ Reach.fwd (0 : Fin 4) r8 (by decide) (g 0 8#4 (by decide)).1 (g 0 8#4 (by decide)).2
  have r6 : Reach E18 flip4 h 0 6#4 :=
    (by decide : flip4 2 2#4 = 6#4) ▸ Reach.fwd (2 : Fin 4) r2 (by decide) (g 2 2#4 (by decide)).1 (g 2 2#4 (by decide)).2
  exact bv4_forall r0 r1 r2 r3 r4 r5 r6 r7 r8 r9 r10 r11 r12 r13 r14 r15

/-! ## Squaring, the Hadamard transform, and the step formulas -/

def par (b : BitVec 4) : Bool := b.getLsbD 0 ^^ b.getLsbD 1 ^^ b.getLsbD 2 ^^ b.getLsbD 3
def tm (x : BitVec 4 → K) (j i : BitVec 4) : K := if par (i &&& j) then - x i else x i
/-- The Hadamard transform: (H x)_j = sum_i (-1)^(i.j) x_i. -/
def Hd (x : BitVec 4 → K) (j : BitVec 4) : K := tm x j 0#4 + tm x j 1#4 + tm x j 2#4 + tm x j 3#4 + tm x j 4#4 + tm x j 5#4 + tm x j 6#4 + tm x j 7#4 + tm x j 8#4 + tm x j 9#4 + tm x j 10#4 + tm x j 11#4 + tm x j 12#4 + tm x j 13#4 + tm x j 14#4 + tm x j 15#4
def Sq (x : BitVec 4 → K) (i : BitVec 4) : K := x i * x i
def star (x y : BitVec 4 → K) (i : BitVec 4) : K := x i * y i

/-- The Hadamard transform commutes with the permutation of coordinates by π. -/
theorem Hd_perm (x : BitVec 4 → K) : ∀ j, Hd (fun i => x (π4 i)) j = Hd x (π4 j) := by
  apply bv4_forall <;> simp [Hd, tm, par, π4] <;> grind

theorem Hd_perm' (x : BitVec 4 → K) : Hd (fun i => x (π4 i)) = fun j => Hd x (π4 j) :=
  funext (Hd_perm x)

/-- The Hadamard transform is homogeneous. -/
theorem Hd_smul (a : K) (x : BitVec 4 → K) : ∀ j, Hd (fun i => a * x i) j = a * Hd x j := by
  apply bv4_forall <;> simp [Hd, tm, par] <;> grind

/-- Formula (1): the image under a step with inverse dual null point U. -/
def img (U x : BitVec 4 → K) : BitVec 4 → K := Hd (star U (Hd (Sq x)))
/-- Formula (3): doubling, with Ninv and Winv the inverses of the null point and of
    W = H(S(null point)). -/
def dbl (Ninv Winv x : BitVec 4 → K) : BitVec 4 → K :=
  star Ninv (Hd (star Winv (Sq (Hd (Sq x)))))

/-- The inverse of a vector fixed by π is fixed by π. -/
theorem inv_fixed (U Y : BitVec 4 → K) (hinv : ∀ i, U i * Y i = 1)
    (hY : ∀ i, Y (π4 i) = Y i) : ∀ i, U (π4 i) = U i := by
  intro i
  have a := hinv i; have b := hinv (π4 i); have c := hY i
  grind

/-- H(S(N)) is fixed by π when N is. -/
theorem W_fixed (N : BitVec 4 → K) (hN : ∀ i, N (π4 i) = N i) :
    ∀ j, Hd (Sq N) (π4 j) = Hd (Sq N) j := by
  intro j
  have e : (fun i => Sq N (π4 i)) = Sq N := funext (fun i => by simp [Sq, hN i])
  rw [← Hd_perm (Sq N) j, e]

/-- The null point H(Y) is fixed by π when the dual null point Y is. -/
theorem null_fixed (Y : BitVec 4 → K) (hY : ∀ i, Y (π4 i) = Y i) :
    ∀ j, Hd Y (π4 j) = Hd Y j := by
  intro j
  have e : (fun i => Y (π4 i)) = Y := funext hY
  rw [← Hd_perm Y j, e]

/-- Images commute with π when the constants are fixed by π. -/
theorem img_perm (U x : BitVec 4 → K) (hU : ∀ i, U (π4 i) = U i) :
    ∀ j, img U (fun i => x (π4 i)) j = img U x (π4 j) := by
  intro j
  have e1 : Sq (fun i => x (π4 i)) = fun i => Sq x (π4 i) := rfl
  have e2 : star U (fun j => Hd (Sq x) (π4 j)) = fun i => star U (Hd (Sq x)) (π4 i) :=
    funext (fun i => by simp [star, hU i])
  unfold img
  rw [e1, Hd_perm', e2, Hd_perm]

/-- Doubling commutes with π when the constants are fixed by π. -/
theorem dbl_perm (Ninv Winv x : BitVec 4 → K)
    (hN : ∀ i, Ninv (π4 i) = Ninv i) (hW : ∀ i, Winv (π4 i) = Winv i) :
    ∀ j, dbl Ninv Winv (fun i => x (π4 i)) j = dbl Ninv Winv x (π4 j) := by
  intro j
  have e1 : Sq (fun i => x (π4 i)) = fun i => Sq x (π4 i) := rfl
  have e2 : Sq (fun j => Hd (Sq x) (π4 j)) = fun i => Sq (Hd (Sq x)) (π4 i) := rfl
  have e3 : star Winv (fun i => Sq (Hd (Sq x)) (π4 i)) =
      fun i => star Winv (Sq (Hd (Sq x))) (π4 i) := funext (fun i => by simp [star, hW i])
  unfold dbl
  rw [e1, Hd_perm', e2, e3]
  show Ninv j * Hd (fun i => star Winv (Sq (Hd (Sq x))) (π4 i)) j =
    Ninv (π4 j) * Hd (star Winv (Sq (Hd (Sq x)))) (π4 j)
  rw [Hd_perm, hN j]

/-- If T2 = c (T0 ∘ π), then H(S(T2)) = c^2 (H(S(T0)) ∘ π). -/
theorem kernel_vector_paired (c : K) (T0 T2 : BitVec 4 → K)
    (hT : ∀ i, T2 i = c * T0 (π4 i)) : ∀ j, Hd (Sq T2) j = (c * c) * Hd (Sq T0) (π4 j) := by
  intro j
  have e : Sq T2 = fun i => (c * c) * (fun i => Sq T0 (π4 i)) i :=
    funext (fun i => by simp only [Sq, hT i]; grind)
  rw [e, Hd_smul]
  have e1 : (fun i => Sq T0 (π4 i)) = fun i => (Sq T0) (π4 i) := rfl
  rw [Hd_perm (Sq T0) j]

/-! ## The codomain of one step -/

/-- The step "The codomain" in the proof that the two verifiers agree.

    T 0, ..., T 3 are the theta coordinates of the four 8-torsion points of a step, with
    T 2 and T 3 the images under π of T 0 and T 1 up to invertible scalars; h l = H(S(T l)).
    Suppose that these vectors do not vanish at the ends of the nine edges that the
    two-point step reads, and that Y solves the system (2) for all indices and bits, with
    Y 0 ≠ 0 (the dual theta null point of the codomain, by the correctness of the
    four-point algorithm). Then
    (1) Y is fixed by π,
    (2) Y has no zero coordinate,
    (3) every vector fixed by π that satisfies the nine equations is proportional to Y:
        the two-point step returns the dual null point. -/
theorem codomain_step
    (hdom : ∀ x y : K, x * y = 0 → x = 0 ∨ y = 0)
    (T : Fin 4 → BitVec 4 → K) (c0 c1 d0 d1 : K) (h0 : c0 * d0 = 1) (h1 : c1 * d1 = 1)
    (hT2 : ∀ i, T 2 i = c0 * T 0 (π4 i)) (hT3 : ∀ i, T 3 i = c1 * T 1 (π4 i))
    (hgood : ∀ l j, treeB l j = true →
      Hd (Sq (T l)) j ≠ 0 ∧ Hd (Sq (T l)) (flip4 l j) ≠ 0)
    (Y : BitVec 4 → K)
    (hY : ∀ l j, Eq2 flip4 (fun l => Hd (Sq (T l))) Y l j) (hY0 : Y 0 ≠ 0) :
    (∀ j, Y (π4 j) = Y j) ∧ (∀ j, Y j ≠ 0) ∧
    (∀ Y2 : BitVec 4 → K, (∀ j, Y2 (π4 j) = Y2 j) →
      (∀ l j, treeB l j = true → Eq2 flip4 (fun l => Hd (Sq (T l))) Y2 l j) →
      ∀ j, Y2 j * Y 0 = Y j * Y2 0) := by
  let h : Fin 4 → BitVec 4 → K := fun l => Hd (Sq (T l))
  let c : Fin 4 → K := fun l => if l = 0 then c0 * c0 else if l = 1 then c1 * c1
    else if l = 2 then d0 * d0 else d1 * d1
  let d : Fin 4 → K := fun l => if l = 0 then d0 * d0 else if l = 1 then d1 * d1
    else if l = 2 then c0 * c0 else c1 * c1
  have hcd : ∀ l, c l * d l = 1 := by
    apply fin4_forall <;> simp [c, d] <;> grind
  have k0 := kernel_vector_paired c0 (T 0) (T 2) hT2
  have k1 := kernel_vector_paired c1 (T 1) (T 3) hT3
  have hpair : ∀ l j, h (πb4 l) j = c l * h l (π4 j) := by
    apply fin4_forall
    · intro j; exact k0 j
    · intro j; exact k1 j
    · intro j
      have e := k0 (π4 j); rw [π4_invol] at e
      show Hd (Sq (T 0)) j = d0 * d0 * Hd (Sq (T 2)) (π4 j)
      rw [e]; grind
    · intro j
      have e := k1 (π4 j); rw [π4_invol] at e
      show Hd (Sq (T 1)) j = d1 * d1 * Hd (Sq (T 3)) (π4 j)
      rw [e]; grind
  have g := good18 h c d hcd hpair hgood
  have conn := connected18 h g
  have hYE : ∀ l j, E18 l j → Eq2 flip4 h Y l j := fun l j _ => hY l j
  refine ⟨?_, ?_, ?_⟩
  · exact solution_fixed hdom E18 flip4 π4 πb4 h c 0 Y πb4_invol π4_flip hpair E18_stable
      π4_zero conn hYE hY0
  · intro j
    exact nonzero_propagates hdom E18 flip4 h 0 Y hYE hY0 j (conn j)
  · intro Y2 hfix htree j
    have e : (fun i => Y2 (π4 i)) = Y2 := funext hfix
    have hY2 : ∀ l j, E18 l j → Eq2 flip4 h Y2 l j := by
      intro l j hE
      rcases hE with hE | hE
      · exact htree l j hE
      · have p := eq2_permuted flip4 π4 πb4 h c Y2 πb4_invol π4_flip hpair l j
          (htree _ _ hE)
        rw [e] at p; exact p
    exact proportional hdom E18 flip4 h 0 Y2 Y hY2 hYE j (conn j)

/-- A solution of the system that is not zero does not vanish at index 0. -/
theorem nonzero_at_zero
    (hdom : ∀ x y : K, x * y = 0 → x = 0 ∨ y = 0)
    (h : Fin 4 → BitVec 4 → K)
    (g : ∀ l j, E18 l j → h l j ≠ 0 ∧ h l (flip4 l j) ≠ 0)
    (Y : BitVec 4 → K) (hY : ∀ l j, Eq2 flip4 h Y l j) (j : BitVec 4) (hj : Y j ≠ 0) :
    Y 0 ≠ 0 := by
  intro hz
  exact hj (zero_propagates hdom E18 flip4 h 0 Y (fun l j _ => hY l j) hz j
    (connected18 h g j))

#print axioms connected18
#print axioms good18
#print axioms Hd_perm
#print axioms img_perm
#print axioms dbl_perm
#print axioms kernel_vector_paired
#print axioms codomain_step
#print axioms nonzero_at_zero

/-- The hypotheses of `codomain_step` can be met (over the integers, with all four kernel
    vectors equal to the first unit vector and c0 = c1 = 1), so the theorem is not vacuous. -/
example : ∃ (T : Fin 4 → BitVec 4 → Int) (Y : BitVec 4 → Int),
    (∀ i, T 2 i = 1 * T 0 (π4 i)) ∧ (∀ i, T 3 i = 1 * T 1 (π4 i)) ∧
    (∀ l j, treeB l j = true → Hd (Sq (T l)) j ≠ 0 ∧ Hd (Sq (T l)) (flip4 l j) ≠ 0) ∧
    (∀ l j, Eq2 flip4 (fun l => Hd (Sq (T l))) Y l j) ∧ Y 0 ≠ 0 :=
  ⟨fun _ i => if i = 0 then 1 else 0, fun _ => 1, by decide, by decide, by decide,
    by intro l j; unfold Eq2; revert l j; decide, by decide⟩
