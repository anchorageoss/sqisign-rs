import Sixteen
/-
  The plain step of the two-point chain: what the implementation computes on the ten
  orbits of π, and the invariants that a step preserves. Core Lean 4 only.
-/
open Lean.Grind

set_option maxHeartbeats 8000000

variable {K : Type} [CommRing K]

/-! ## The computation on the ten orbits -/

/-- The orbit of each index (the implementation's table `ORBIT_OF`). -/
def orbitOf (j : BitVec 4) : Nat :=
  [0, 4, 5, 6, 4, 1, 7, 8, 5, 7, 2, 9, 6, 8, 9, 3].getD j.toNat 0

theorem orbitOf_π : ∀ j, orbitOf (π4 j) = orbitOf j := by decide
/-- Two indices have the same orbit number exactly when they are equal or exchanged by π. -/
theorem orbitOf_eq : ∀ i j, orbitOf i = orbitOf j ↔ (i = j ∨ i = π4 j) := by decide

/-- The implementation's `along_tree`: a vector on the ten orbits with ratio n e / d e
    along edge e of the tree (prefix products of the n, suffix products of the d). -/
def alongTree (n d : Nat → K) : Nat → K :=
  let s8 := d 8
  let s7 := d 7 * s8
  let s6 := d 6 * s7
  let s5 := d 5 * s6
  let s4 := d 4 * s5
  let s3 := d 3 * s4
  let s2 := d 2 * s3
  let s1 := d 1 * s2
  let s0 := d 0 * s1
  let p1 := n 0
  let p2 := p1 * n 1
  let p3 := p2 * n 2
  let p4 := p3 * n 3
  let p5 := p4 * n 4
  let p6 := p5 * n 5
  let p7 := p6 * n 6
  let p8 := p7 * n 7
  fun o =>
    if o = 0 then s0 else if o = 4 then p1 * s1 else if o = 1 then p2 * s2
    else if o = 8 then p3 * s3 else if o = 3 then p4 * s4 else if o = 9 then p5 * s5
    else if o = 2 then p6 * s6 else if o = 5 then p7 * s7 else if o = 6 then p8 * s8
    else p7 * d 7 * n 8

/-- The bit and the index of the nine edges, in the order of `TREE_EDGES`. -/
def edgeBit (e : Nat) : Fin 4 := [0, 0, 1, 1, 0, 0, 1, 0, 0].getD e 0
def edgeIdx (e : Nat) : BitVec 4 := [0, 4, 5, 13, 15, 11, 10, 2, 8].getD e 0

theorem edges_are_tree : ∀ l j, treeB l j = true ↔
    ∃ e, e < 9 ∧ edgeBit e = l ∧ edgeIdx e = j := by
  intro l j
  constructor
  · revert l j; decide
  · rintro ⟨e, he, rfl, rfl⟩
    match e, he with
    | 0, _ | 1, _ | 2, _ | 3, _ | 4, _ | 5, _ | 6, _ | 7, _ | 8, _ => decide

/-- The value of the kernel vector at the first end of edge e, and at its second end. -/
def edgeFrom (h : Fin 4 → BitVec 4 → K) (e : Nat) : K := h (edgeBit e) (edgeIdx e)
def edgeTo (h : Fin 4 → BitVec 4 → K) (e : Nat) : K :=
  h (edgeBit e) (flip4 (edgeBit e) (edgeIdx e))

/-- The dual null point that the two-point step computes, and its inverse up to a factor
    (`isogeny_from_pair`: `along_tree(to, from)` and `along_tree(from, to)`, expanded). -/
def dual2 (h : Fin 4 → BitVec 4 → K) (j : BitVec 4) : K :=
  alongTree (edgeTo h) (edgeFrom h) (orbitOf j)
def inv2 (h : Fin 4 → BitVec 4 → K) (j : BitVec 4) : K :=
  alongTree (edgeFrom h) (edgeTo h) (orbitOf j)

theorem dual2_fixed (h : Fin 4 → BitVec 4 → K) : ∀ j, dual2 h (π4 j) = dual2 h j := by
  intro j; simp [dual2, orbitOf_π]
theorem inv2_fixed (h : Fin 4 → BitVec 4 → K) : ∀ j, inv2 h (π4 j) = inv2 h j := by
  intro j; simp [inv2, orbitOf_π]

/-- The computed vector satisfies the nine equations of the tree. -/
theorem dual2_tree (h : Fin 4 → BitVec 4 → K) :
    ∀ l j, treeB l j = true → Eq2 flip4 h (dual2 h) l j := by
  apply fin4_forall <;> apply bv4_forall <;>
  first
  | (intro hh; exact absurd hh (by decide))
  | (intro _
     simp [Eq2, dual2, alongTree, orbitOf, flip4, edgeTo, edgeFrom, edgeBit, edgeIdx]
     grind)

/-- The product of the eighteen values read on the tree. -/
def treeProd (h : Fin 4 → BitVec 4 → K) : K :=
  edgeFrom h 0 * edgeFrom h 1 * edgeFrom h 2 * edgeFrom h 3 * edgeFrom h 4 * edgeFrom h 5 *
  edgeFrom h 6 * edgeFrom h 7 * edgeFrom h 8 *
  (edgeTo h 0 * edgeTo h 1 * edgeTo h 2 * edgeTo h 3 * edgeTo h 4 * edgeTo h 5 *
   edgeTo h 6 * edgeTo h 7 * edgeTo h 8)

/-- The second computed vector is the inverse of the first up to the common factor
    `treeProd`. -/
theorem inv2_mul_dual2 (h : Fin 4 → BitVec 4 → K) :
    ∀ j, inv2 h j * dual2 h j = treeProd h := by
  apply bv4_forall <;> simp [inv2, dual2, alongTree, orbitOf, treeProd] <;> grind

theorem dual2_zero (h : Fin 4 → BitVec 4 → K) :
    dual2 h 0 = edgeFrom h 0 * (edgeFrom h 1 * (edgeFrom h 2 * (edgeFrom h 3 *
      (edgeFrom h 4 * (edgeFrom h 5 * (edgeFrom h 6 * (edgeFrom h 7 * edgeFrom h 8))))))) := by
  simp [dual2, alongTree, orbitOf]

/-! ## The Hadamard transform of a vector fixed by π -/

/-- One stage of the implementation's `hadamard_pi_assign`, on the index bits of strides
    s and t: two symmetric blocks at c1 and c2, the computed block at g, its transpose at m. -/
def stage (s t c1 c2 g m : BitVec 4) (a : BitVec 4 → K) : BitVec 4 → K :=
  let symA := fun c : BitVec 4 => a c + a (c + s + t) + (a (c + s) + a (c + s))
  let symD := fun c : BitVec 4 => a c + a (c + s + t) - (a (c + s) + a (c + s))
  let symO := fun c : BitVec 4 => a c - a (c + s + t)
  let p := a g; let q := a (g + s); let r := a (g + t); let w := a (g + s + t)
  let o00 := (p + q) + (r + w)
  let o10 := (p - q) + (r - w)
  let o01 := (p + q) - (r + w)
  let o11 := (p - q) - (r - w)
  fun i =>
    if i = c1 then symA c1 else if i = c1 + s + t then symD c1
    else if i = c1 + t then symO c1 else if i = c1 + s then symO c1
    else if i = c2 then symA c2 else if i = c2 + s + t then symD c2
    else if i = c2 + t then symO c2 else if i = c2 + s then symO c2
    else if i = g then o00 else if i = g + s then o10
    else if i = g + t then o01 else if i = g + s + t then o11
    else if i = m then o00 else if i = m + s then o01
    else if i = m + t then o10 else o11

/-- `hadamard_pi_assign`: bits 0 and 2, then bits 1 and 3. -/
def hadPi (a : BitVec 4 → K) : BitVec 4 → K :=
  stage 2 8 0 5 1 4 (stage 1 4 0 10 2 8 a)

/-- On a vector fixed by π, the shortened transform is the Hadamard transform. -/
theorem hadPi_eq (a : BitVec 4 → K) (ha : ∀ i, a (π4 i) = a i) : ∀ j, hadPi a j = Hd a j := by
  have h4 : a 4#4 = a 1#4 := ha 1#4
  have h8 : a 8#4 = a 2#4 := ha 2#4
  have h12 : a 12#4 = a 3#4 := ha 3#4
  have h9 : a 9#4 = a 6#4 := ha 6#4
  have h13 : a 13#4 = a 7#4 := ha 7#4
  have h14 : a 14#4 = a 11#4 := ha 11#4
  apply bv4_forall <;>
    simp [hadPi, stage, Hd, tm, par, h4, h8, h12, h9, h13, h14] <;> grind

/-! ## Homogeneity of the step formulas -/

theorem img_smul (U x : BitVec 4 → K) (a : K) :
    ∀ j, img U (fun i => a * x i) j = (a * a) * img U x j := by
  intro j
  have e1 : Sq (fun i => a * x i) = fun i => (a * a) * Sq x i :=
    funext (fun i => by simp only [Sq]; grind)
  have e2 : Hd (fun i => (a * a) * Sq x i) = fun j => (a * a) * Hd (Sq x) j :=
    funext (Hd_smul (a * a) (Sq x))
  have e3 : star U (fun j => (a * a) * Hd (Sq x) j) =
      fun i => (a * a) * star U (Hd (Sq x)) i := funext (fun i => by simp only [star]; grind)
  unfold img
  rw [e1, e2, e3, Hd_smul]

/-- The image formula is linear in the constants. -/
theorem img_smul_const (U x : BitVec 4 → K) (a : K) :
    ∀ j, img (fun i => a * U i) x j = a * img U x j := by
  intro j
  have e : star (fun i => a * U i) (Hd (Sq x)) = fun i => a * star U (Hd (Sq x)) i :=
    funext (fun i => by simp only [star]; grind)
  unfold img
  rw [e, Hd_smul]

theorem dbl_smul (Ninv Winv x : BitVec 4 → K) (a : K) :
    ∀ j, dbl Ninv Winv (fun i => a * x i) j = (a * a * (a * a)) * dbl Ninv Winv x j := by
  intro j
  have e1 : Sq (fun i => a * x i) = fun i => (a * a) * Sq x i :=
    funext (fun i => by simp only [Sq]; grind)
  have e2 : Hd (fun i => (a * a) * Sq x i) = fun j => (a * a) * Hd (Sq x) j :=
    funext (Hd_smul (a * a) (Sq x))
  have e3 : Sq (fun j => (a * a) * Hd (Sq x) j) =
      fun i => (a * a * (a * a)) * Sq (Hd (Sq x)) i :=
    funext (fun i => by simp only [Sq]; grind)
  have e4 : star Winv (fun i => (a * a * (a * a)) * Sq (Hd (Sq x)) i) =
      fun i => (a * a * (a * a)) * star Winv (Sq (Hd (Sq x))) i :=
    funext (fun i => by simp only [star]; grind)
  unfold dbl
  rw [e1, e2, e3, e4]
  show Ninv j * Hd (fun i => (a * a * (a * a)) * star Winv (Sq (Hd (Sq x))) i) j =
    (a * a * (a * a)) * (Ninv j * Hd (star Winv (Sq (Hd (Sq x)))) j)
  rw [Hd_smul]; grind

/-! ## What a step preserves -/

/-- Two points are paired by π, up to an invertible scalar. -/
def Paired (x y : BitVec 4 → K) : Prop := ∃ c d : K, c * d = 1 ∧ ∀ i, y i = c * x (π4 i)

/-- A null point with π(N) = sN and N 0 ≠ 0 is fixed by π. -/
theorem fixed_of_projectively_fixed
    (hdom : ∀ x y : K, x * y = 0 → x = 0 ∨ y = 0)
    (N : BitVec 4 → K) (s : K) (h : ∀ j, N (π4 j) = s * N j) (h0 : N 0 ≠ 0) :
    ∀ j, N (π4 j) = N j := by
  have e := h 0
  rw [π4_zero] at e
  have key : (s - 1) * N 0 = 0 := by grind
  rcases hdom _ _ key with hs | hs
  · intro j; have := h j; grind
  · exact absurd hs h0

/-- Doubling preserves the pairing when the doubling constants are fixed by π. -/
theorem dbl_paired (Ninv Winv x y : BitVec 4 → K)
    (hN : ∀ i, Ninv (π4 i) = Ninv i) (hW : ∀ i, Winv (π4 i) = Winv i)
    (h : Paired x y) : Paired (dbl Ninv Winv x) (dbl Ninv Winv y) := by
  obtain ⟨c, d, hcd, hy⟩ := h
  refine ⟨c * c * (c * c), d * d * (d * d), by grind, ?_⟩
  intro i
  have e : y = fun i => c * (fun i => x (π4 i)) i := funext hy
  rw [e, dbl_smul, dbl_perm Ninv Winv x hN hW]

/-- n applications of a map. -/
def iter {α : Type} (f : α → α) : Nat → α → α
  | 0, x => x
  | n + 1, x => iter f n (f x)

/-- Any number of doublings preserves the pairing. -/
theorem dbl_iter_paired (Ninv Winv : BitVec 4 → K)
    (hN : ∀ i, Ninv (π4 i) = Ninv i) (hW : ∀ i, Winv (π4 i) = Winv i) :
    ∀ (n : Nat) (x y : BitVec 4 → K), Paired x y →
      Paired (iter (dbl Ninv Winv) n x) (iter (dbl Ninv Winv) n y) := by
  intro n
  induction n with
  | zero => intro x y h; exact h
  | succ n ih =>
      intro x y h
      exact ih _ _ (dbl_paired Ninv Winv x y hN hW h)

/-- Images preserve the pairing when the image constants are fixed by π. -/
theorem img_paired (U x y : BitVec 4 → K) (hU : ∀ i, U (π4 i) = U i)
    (h : Paired x y) : Paired (img U x) (img U y) := by
  obtain ⟨c, d, hcd, hy⟩ := h
  refine ⟨c * c, d * d, by grind, ?_⟩
  intro i
  have e : y = fun i => c * (fun i => x (π4 i)) i := funext hy
  rw [e, img_smul, img_perm U x hU]

/-- The doubling constants of a null point fixed by π are fixed by π. -/
theorem doubling_constants_fixed (N Ninv Winv : BitVec 4 → K)
    (hN : ∀ i, N (π4 i) = N i)
    (hNinv : ∀ i, Ninv i * N i = 1) (hWinv : ∀ i, Winv i * Hd (Sq N) i = 1) :
    (∀ i, Ninv (π4 i) = Ninv i) ∧ (∀ i, Winv (π4 i) = Winv i) :=
  ⟨inv_fixed Ninv N hNinv hN, inv_fixed Winv (Hd (Sq N)) hWinv (W_fixed N hN)⟩

/-- One plain step of the four-point chain preserves the symmetry.

    On the current fourfold the null point N is fixed by π and the kept multiples x 2, x 3 of
    the generators g2, g3 are paired with x 0, x 1. The step doubles them n times to the
    8-torsion points T l, and its codomain has dual null point Y, a solution of the
    system (2) with Y 0 ≠ 0. If the kernel vectors do not vanish at the ends of the nine
    edges, then: Y, its inverse U and the new null point H(Y) are fixed by π; Y has no zero
    coordinate; and the images of paired points are paired. -/
theorem step_preserves_symmetry
    (hdom : ∀ x y : K, x * y = 0 → x = 0 ∨ y = 0)
    (N Ninv Winv : BitVec 4 → K)
    (hN : ∀ i, N (π4 i) = N i)
    (hNinv : ∀ i, Ninv i * N i = 1) (hWinv : ∀ i, Winv i * Hd (Sq N) i = 1)
    (x : Fin 4 → BitVec 4 → K) (h02 : Paired (x 0) (x 2)) (h13 : Paired (x 1) (x 3))
    (n : Nat)
    (hgood : ∀ l j, treeB l j = true →
      Hd (Sq (iter (dbl Ninv Winv) n (x l))) j ≠ 0 ∧
      Hd (Sq (iter (dbl Ninv Winv) n (x l))) (flip4 l j) ≠ 0)
    (Y U : BitVec 4 → K)
    (hY : ∀ l j, Eq2 flip4 (fun l => Hd (Sq (iter (dbl Ninv Winv) n (x l)))) Y l j)
    (hY0 : Y 0 ≠ 0) (hU : ∀ i, U i * Y i = 1) :
    (∀ j, Y (π4 j) = Y j) ∧ (∀ j, Y j ≠ 0) ∧ (∀ j, U (π4 j) = U j) ∧
    (∀ j, Hd Y (π4 j) = Hd Y j) ∧
    (∀ a b : BitVec 4 → K, Paired a b → Paired (img U a) (img U b)) := by
  obtain ⟨cN, cW⟩ := doubling_constants_fixed N Ninv Winv hN hNinv hWinv
  obtain ⟨c0, d0, e0, p0⟩ := dbl_iter_paired Ninv Winv cN cW n _ _ h02
  obtain ⟨c1, d1, e1, p1⟩ := dbl_iter_paired Ninv Winv cN cW n _ _ h13
  have r := codomain_step hdom (fun l => iter (dbl Ninv Winv) n (x l)) c0 c1 d0 d1 e0 e1 p0 p1
    hgood Y hY hY0
  have hUfix := inv_fixed U Y hU r.1
  exact ⟨r.1, r.2.1, hUfix, null_fixed Y r.1, fun a b hab => img_paired U a b hUfix hab⟩

/-- The two-point step computes the same codomain and the same images, projectively.

    Under the hypotheses of `codomain_step`, the vector `dual2` that the implementation
    computes on the ten orbits is a nonzero multiple of the dual null point Y; its companion
    `inv2` is a multiple of the inverse U of Y; so the null point and the images that the
    two-point chain computes are those of the four-point chain up to scalars. -/
theorem two_point_step_agrees
    (hdom : ∀ x y : K, x * y = 0 → x = 0 ∨ y = 0)
    (T : Fin 4 → BitVec 4 → K) (c0 c1 d0 d1 : K) (h0 : c0 * d0 = 1) (h1 : c1 * d1 = 1)
    (hT2 : ∀ i, T 2 i = c0 * T 0 (π4 i)) (hT3 : ∀ i, T 3 i = c1 * T 1 (π4 i))
    (hgood : ∀ l j, treeB l j = true →
      Hd (Sq (T l)) j ≠ 0 ∧ Hd (Sq (T l)) (flip4 l j) ≠ 0)
    (Y U : BitVec 4 → K)
    (hY : ∀ l j, Eq2 flip4 (fun l => Hd (Sq (T l))) Y l j) (hY0 : Y 0 ≠ 0)
    (hU : ∀ i, U i * Y i = 1) :
    let h : Fin 4 → BitVec 4 → K := fun l => Hd (Sq (T l))
    (∀ j, dual2 h j * Y 0 = Y j * dual2 h 0) ∧
    (∀ j, Hd (dual2 h) j * Y 0 = Hd Y j * dual2 h 0) ∧
    (∀ j, inv2 h j * dual2 h 0 = (treeProd h * Y 0) * U j) ∧
    (∀ (x : BitVec 4 → K) j,
      img (inv2 h) x j * dual2 h 0 = (treeProd h * Y 0) * img U x j) := by
  intro h
  have r := codomain_step hdom T c0 c1 d0 d1 h0 h1 hT2 hT3 hgood Y hY hY0
  have prop := r.2.2 (dual2 h) (dual2_fixed h) (dual2_tree h)
  have hinv : ∀ j, inv2 h j * dual2 h 0 = (treeProd h * Y 0) * U j := by
    intro j
    have a := inv2_mul_dual2 h j
    have b := prop j
    have c := hU j
    grind
  refine ⟨prop, ?_, hinv, ?_⟩
  · intro j
    have e1 : (fun i => Y 0 * dual2 h i) = fun i => dual2 h 0 * Y i :=
      funext (fun i => by have := prop i; grind)
    have a := Hd_smul (Y 0) (dual2 h) j
    have b := Hd_smul (dual2 h 0) Y j
    rw [e1] at a
    grind
  · intro x j
    have e1 : (fun i => dual2 h 0 * inv2 h i) = fun i => (treeProd h * Y 0) * U i :=
      funext (fun i => by have := hinv i; grind)
    have a := img_smul_const (inv2 h) x (dual2 h 0) j
    have b := img_smul_const U x (treeProd h * Y 0) j
    rw [e1] at a
    grind

/-- The factors of `two_point_step_agrees` are not zero when the values read on the tree
    are not. -/
theorem tree_factors_nonzero
    (hdom : ∀ x y : K, x * y = 0 → x = 0 ∨ y = 0)
    (h : Fin 4 → BitVec 4 → K)
    (hgood : ∀ l j, treeB l j = true → h l j ≠ 0 ∧ h l (flip4 l j) ≠ 0) :
    dual2 h 0 ≠ 0 ∧ treeProd h ≠ 0 := by
  have g : ∀ e, e < 9 → edgeFrom h e ≠ 0 ∧ edgeTo h e ≠ 0 := by
    intro e he
    exact hgood (edgeBit e) (edgeIdx e) ((edges_are_tree _ _).mpr ⟨e, he, rfl, rfl⟩)
  have mul_ne : ∀ a b : K, a ≠ 0 → b ≠ 0 → a * b ≠ 0 := by
    intro a b ha hb hab
    rcases hdom a b hab with h | h
    · exact ha h
    · exact hb h
  have f0 := (g 0 (by decide)).1; have f1 := (g 1 (by decide)).1
  have f2 := (g 2 (by decide)).1; have f3 := (g 3 (by decide)).1
  have f4 := (g 4 (by decide)).1; have f5 := (g 5 (by decide)).1
  have f6 := (g 6 (by decide)).1; have f7 := (g 7 (by decide)).1
  have f8 := (g 8 (by decide)).1
  have t0 := (g 0 (by decide)).2; have t1 := (g 1 (by decide)).2
  have t2 := (g 2 (by decide)).2; have t3 := (g 3 (by decide)).2
  have t4 := (g 4 (by decide)).2; have t5 := (g 5 (by decide)).2
  have t6 := (g 6 (by decide)).2; have t7 := (g 7 (by decide)).2
  have t8 := (g 8 (by decide)).2
  constructor
  · rw [dual2_zero]
    exact mul_ne _ _ f0 (mul_ne _ _ f1 (mul_ne _ _ f2 (mul_ne _ _ f3 (mul_ne _ _ f4
      (mul_ne _ _ f5 (mul_ne _ _ f6 (mul_ne _ _ f7 f8)))))))
  · unfold treeProd
    exact mul_ne _ _
      (mul_ne _ _ (mul_ne _ _ (mul_ne _ _ (mul_ne _ _ (mul_ne _ _ (mul_ne _ _ (mul_ne _ _
        (mul_ne _ _ f0 f1) f2) f3) f4) f5) f6) f7) f8)
      (mul_ne _ _ (mul_ne _ _ (mul_ne _ _ (mul_ne _ _ (mul_ne _ _ (mul_ne _ _ (mul_ne _ _
        (mul_ne _ _ t0 t1) t2) t3) t4) t5) t6) t7) t8)

/-- The fallback: whenever good edges of the hypercube join every index to index 0, a
    solution of the whole system with Y 0 ≠ 0 is fixed by π, whichever spanning tree the
    four-point computation follows. -/
theorem fallback_fixed
    (hdom : ∀ x y : K, x * y = 0 → x = 0 ∨ y = 0)
    (h : Fin 4 → BitVec 4 → K) (c : Fin 4 → K)
    (hpair : ∀ l j, h (πb4 l) j = c l * h l (π4 j))
    (hconn : ∀ j, Reach (fun _ _ => True) flip4 h 0 j)
    (Y : BitVec 4 → K) (hY : ∀ l j, Eq2 flip4 h Y l j) (hY0 : Y 0 ≠ 0) :
    ∀ j, Y (π4 j) = Y j :=
  solution_fixed hdom (fun _ _ => True) flip4 π4 πb4 h c 0 Y πb4_invol π4_flip hpair
    (fun _ _ _ => trivial) π4_zero hconn (fun l j _ => hY l j) hY0

#print axioms dual2_tree
#print axioms inv2_mul_dual2
#print axioms hadPi_eq
#print axioms step_preserves_symmetry
#print axioms two_point_step_agrees
#print axioms tree_factors_nonzero
#print axioms fallback_fixed
