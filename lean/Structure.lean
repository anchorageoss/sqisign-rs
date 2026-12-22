import Sixteen
/-
  Finite and algebraic facts used in the proofs on theta structures: the signed permutation
  U and the index maps, the permutation of the one-half-chain verifier, the exponents in the
  change-of-structure formula, and the count in the proof on symmetric null points.
  Core Lean 4 only.
-/
open Lean.Grind

set_option maxHeartbeats 8000000

variable {K : Type} [CommRing K]

/-! ## The signed permutation U of the lemma "The generators are paired" -/

/-- U maps the first kernel column to minus the third, the second to minus the fourth, the
    third to the first and the fourth to the second: column j of U gives D g_j. -/
def Umat : Fin 4 → Fin 4 → Int := fun l j =>
  if l = 2 ∧ j = 0 then -1 else if l = 3 ∧ j = 1 then -1
  else if l = 0 ∧ j = 2 then 1 else if l = 1 ∧ j = 3 then 1 else 0

/-- U^T U = I, so U^(-T) = U. -/
theorem U_orthogonal : ∀ a b : Fin 4,
    Umat 0 a * Umat 0 b + Umat 1 a * Umat 1 b + Umat 2 a * Umat 2 b + Umat 3 a * Umat 3 b =
      if a = b then 1 else 0 := by decide

/-- The bits of an index. -/
def bit (a : BitVec 4) (l : Fin 4) : Int := if a.getLsbD l.val then 1 else 0

/-- Modulo 2, U^(-1) = U^T acts on the index bits as the permutation π:
    (U^T i)_l = sum_k U_{k l} i_k is bit l of π(a). -/
theorem U_index : ∀ (a : BitVec 4) (l : Fin 4),
    (Umat 0 l * bit a 0 + Umat 1 l * bit a 1 + Umat 2 l * bit a 2 + Umat 3 l * bit a 3) % 2 =
      bit (π4 a) l := by decide

/-! ## The permutation of the verifier with one half-chain -/

/-- ϖ exchanges index bits 0 and 1 and index bits 2 and 3. -/
def ϖ4 (j : BitVec 4) : BitVec 4 := ((j &&& 5#4) <<< 1) ||| ((j >>> 1) &&& 5#4)

theorem ϖ4_invol : ∀ j, ϖ4 (ϖ4 j) = j := by decide
theorem ϖ4_bits : ∀ j : BitVec 4, (ϖ4 j).getLsbD 0 = j.getLsbD 1 ∧
    (ϖ4 j).getLsbD 1 = j.getLsbD 0 ∧ (ϖ4 j).getLsbD 2 = j.getLsbD 3 ∧
    (ϖ4 j).getLsbD 3 = j.getLsbD 2 := by decide

/-- The matrix G of the lemma on Gamma, modulo 2 (a1 = qinv = 1, a2 = 0): the permutation
    matrix of (0 1)(2 3); it acts on the index bits as ϖ. -/
def Gmod2 : Fin 4 → Fin 4 → Int := fun i j =>
  if i = 0 ∧ j = 1 then -1 else if i = 1 ∧ j = 0 then 1
  else if i = 2 ∧ j = 3 then 1 else if i = 3 ∧ j = 2 then -1 else 0

theorem G_index : ∀ (a : BitVec 4) (l : Fin 4),
    (Gmod2 l 0 * bit a 0 + Gmod2 l 1 * bit a 1 + Gmod2 l 2 * bit a 2 + Gmod2 l 3 * bit a 3) % 2
      = bit (ϖ4 a) l := by decide

/-- The Hadamard transform commutes with ϖ. -/
theorem Hd_ϖ (x : BitVec 4 → K) : ∀ j, Hd (fun i => x (ϖ4 i)) j = Hd x (ϖ4 j) := by
  apply bv4_forall <;> simp [Hd, tm, par, ϖ4] <;> grind

/-- H^2 = 16. -/
theorem Hd_Hd (x : BitVec 4 → K) : ∀ j, Hd (Hd x) j = 16 * x j := by
  apply bv4_forall <;> simp [Hd, tm, par] <;> grind

/-- H ∘ ϖ is an involution up to the scalar 16. -/
theorem Hϖ_involution (x : BitVec 4 → K) :
    ∀ j, Hd (fun i => Hd (fun i => x (ϖ4 i)) (ϖ4 i)) j = 16 * x j := by
  intro j
  have e : (fun i => Hd (fun i => x (ϖ4 i)) (ϖ4 i)) = fun i => Hd x i := by
    funext i
    rw [Hd_ϖ, ϖ4_invol]
  rw [e]
  exact Hd_Hd x j

/-! ## The change-of-structure formula -/

/-- sum_j (-1)^<v|j> is 16 for v = 0 and 0 otherwise. -/
theorem character_sum : ∀ v : BitVec 4,
    Hd (fun _ => (1 : Int)) v = if v = 0 then 16 else 0 := by decide

def dot (x y : Fin 4 → K) : K := x 0 * y 0 + x 1 * y 1 + x 2 * y 2 + x 3 * y 3
def mv (M : Fin 4 → Fin 4 → K) (x : Fin 4 → K) : Fin 4 → K :=
  fun l => M l 0 * x 0 + M l 1 * x 1 + M l 2 * x 2 + M l 3 * x 3

/-- <M x | y> = <x | M^T y>. -/
theorem dot_transpose (M : Fin 4 → Fin 4 → K) (x y : Fin 4 → K) :
    dot (mv M x) y = dot x (mv (fun a b => M b a) y) := by
  simp [dot, mv]; grind

/-- With V = 0 and i0 = 0, the exponent <i|j> - <U i | W i + U' j> of the formula is
    -<U i | W i> as soon as U^T U' = 1: it no longer depends on j. -/
theorem exponent_V_zero (U U' W : Fin 4 → Fin 4 → K) (i j : Fin 4 → K)
    (h : ∀ y : Fin 4 → K, mv (fun a b => U b a) (mv U' y) = y) :
    dot i j - dot (mv U i) (fun l => mv W i l + mv U' j l) = -(dot (mv U i) (mv W i)) := by
  have e1 : dot (mv U i) (mv U' j) = dot i j := by
    rw [dot_transpose, h]
  have e2 : dot (mv U i) (fun l => mv W i l + mv U' j l) =
      dot (mv U i) (mv W i) + dot (mv U i) (mv U' j) := by
    simp [dot]; grind
  rw [e2, e1]; grind

/-- For a symmetric matrix Y modulo 2 with diagonal d and a vector j of bits,
    <Y j | j> = <d | j> modulo 2. -/
theorem symmetric_form_mod2 (h2 : (2 : K) = 0) (Y : Fin 4 → Fin 4 → K) (j : Fin 4 → K)
    (hsym : ∀ a b, Y a b = Y b a) (hbit : ∀ l, j l * j l = j l) :
    dot (mv Y j) j = dot (fun l => Y l l) j := by
  have s01 := hsym 0 1; have s02 := hsym 0 2; have s03 := hsym 0 3
  have s12 := hsym 1 2; have s13 := hsym 1 3; have s23 := hsym 2 3
  have b0 := hbit 0; have b1 := hbit 1; have b2 := hbit 2; have b3 := hbit 3
  simp [dot, mv]
  have key : ∀ x : K, x + x = 0 := by
    intro x
    have e : x + x = 2 * x := by grind
    rw [e, h2]; grind
  have k01 := key (Y 0 1 * j 0 * j 1); have k02 := key (Y 0 2 * j 0 * j 2)
  have k03 := key (Y 0 3 * j 0 * j 3); have k12 := key (Y 1 2 * j 1 * j 2)
  have k13 := key (Y 1 3 * j 1 * j 3); have k23 := key (Y 2 3 * j 2 * j 3)
  grind

/-- The exponent in the proof of the lemma on bases with the same coordinates: modulo 4,
    with U = 1 + 2 XU, V = 2 XV, W = 2 XW, U' = 1 + 2 XU' and XU' = XU^T modulo 2,
    <i|j> - <U i + V j + 2 i0 | W i + U' j> = 2 (<i | XW i> + <XV j | j> + <i0 | j>). -/
theorem exponent_mod4 (h4 : (4 : K) = 0) (XU Z XW XV : Fin 4 → Fin 4 → K)
    (i j i0 : Fin 4 → K) :
    dot i j - dot (fun l => i l + 2 * mv XU i l + 2 * mv XV j l + 2 * i0 l)
        (fun l => 2 * mv XW i l + j l + 2 * mv (fun a b => XU b a + 2 * Z a b) j l)
      = 2 * (dot i (mv XW i) + dot (mv XV j) j + dot i0 j) := by
  simp [dot, mv]
  grind

/-! ## The algebra of the lemma "The generators are paired"

Matrices are elements of a ring R, not necessarily commutative; `tr` is the transpose, an
anti-automorphism, and omega(A, B) = tr A * Om * B. -/

section
variable {R : Type} [Ring R]

/-- Step (3) of the proof that the generators are paired: D X2 = X2 U for X2 = F Y1. -/
theorem second_block_paired (F D Y1 U X1 S1 : R)
    (hFD : F * D = D * F) (hY : D * Y1 = Y1 * U + X1 * S1) (hFX : F * X1 = 0) :
    D * (F * Y1) = (F * Y1) * U := by
  calc D * (F * Y1) = (D * F) * Y1 := by grind
    _ = (F * D) * Y1 := by rw [hFD]
    _ = F * (D * Y1) := by grind
    _ = F * (Y1 * U + X1 * S1) := by rw [hY]
    _ = F * Y1 * U + (F * X1) * S1 := by grind
    _ = F * Y1 * U := by rw [hFX]; grind

/-- Step (4): D X1 = X1 U for X1 = -Fh Y2, where X2 = F Y1. -/
theorem first_block_paired (F Fh D Y1 Y2 U S2 : R)
    (hFD : Fh * D = D * Fh) (hY : D * Y2 = Y2 * U + (F * Y1) * S2) (hFF : Fh * F = 0) :
    D * (-(Fh * Y2)) = (-(Fh * Y2)) * U := by
  have e : D * (Fh * Y2) = (Fh * Y2) * U := by
    calc D * (Fh * Y2) = (D * Fh) * Y2 := by grind
      _ = (Fh * D) * Y2 := by rw [hFD]
      _ = Fh * (D * Y2) := by grind
      _ = Fh * (Y2 * U + (F * Y1) * S2) := by rw [hY]
      _ = Fh * Y2 * U + (Fh * F) * Y1 * S2 := by grind
      _ = Fh * Y2 * U := by rw [hFF]; grind
  have : D * (-(Fh * Y2)) = -(D * (Fh * Y2)) := by grind
  rw [this, e]; grind

/-- The image of F is isotropic: omega(F Y, F Y) = 0, from omega(F u, v) = omega(u, Fh v)
    and Fh F = 0. -/
theorem image_isotropic (tr : R → R) (htr : ∀ a b, tr (a * b) = tr b * tr a)
    (F Fh Om Y : R) (hadj : tr F * Om = Om * Fh) (hFF : Fh * F = 0) :
    tr (F * Y) * Om * (F * Y) = 0 := by
  calc tr (F * Y) * Om * (F * Y) = tr Y * (tr F * Om) * (F * Y) := by rw [htr]; grind
    _ = tr Y * (Om * Fh) * (F * Y) := by rw [hadj]
    _ = tr Y * Om * (Fh * F) * Y := by grind
    _ = 0 := by rw [hFF]; grind

/-- omega(Y1, -Fh Y2) = -omega(F Y1, Y2): the matrix M1 pairs as M2 does. -/
theorem first_matrix_pairing (tr : R → R) (htr : ∀ a b, tr (a * b) = tr b * tr a)
    (F Fh Om Y1 Y2 : R) (hadj : tr F * Om = Om * Fh) :
    tr Y1 * Om * (-(Fh * Y2)) = -(tr (F * Y1) * Om * Y2) := by
  have e : tr (F * Y1) * Om * Y2 = tr Y1 * Om * (Fh * Y2) := by
    calc tr (F * Y1) * Om * Y2 = tr Y1 * (tr F * Om) * Y2 := by rw [htr]; grind
      _ = tr Y1 * (Om * Fh) * Y2 := by rw [hadj]
      _ = tr Y1 * Om * (Fh * Y2) := by grind
  rw [e]; grind
end

/-! ## The count in the proof on symmetric null points -/

/-- The permutation matrix of π has trace 4: π has four fixed indices. -/
theorem π4_trace : ((List.range 16).filter
    (fun a => π4 (BitVec.ofNat 4 a) = BitVec.ofNat 4 a)).length = 4 := by decide

/-- With iota^2 = -1, every denominator (1 - iota)^2 (1 + iota)^2 is 4. -/
theorem denominator (ι : K) (h : ι * ι = -1) :
    (1 - ι) * (1 - ι) * ((1 + ι) * (1 + ι)) = 4 := by grind

/-- Sixteen signs, one of them +1, cannot sum to -16: if their sum is 16 mu with
    mu = ±1, then mu = 1. -/
theorem sign_sum (s : Fin 16 → Int) (μ : Int)
    (hs : ∀ k, s k = 1 ∨ s k = -1) (h0 : s 0 = 1) (hμ : μ = 1 ∨ μ = -1)
    (hsum : s 0 + s 1 + s 2 + s 3 + s 4 + s 5 + s 6 + s 7 + s 8 + s 9 + s 10 + s 11 + s 12 +
      s 13 + s 14 + s 15 = 16 * μ) : μ = 1 := by
  have lb : ∀ k, s k ≥ -1 := by intro k; have := hs k; omega
  have h1 := lb 1; have h2 := lb 2; have h3 := lb 3; have h4 := lb 4; have h5 := lb 5
  have h6 := lb 6; have h7 := lb 7; have h8 := lb 8; have h9 := lb 9; have h10 := lb 10
  have h11 := lb 11; have h12 := lb 12; have h13 := lb 13; have h14 := lb 14
  have h15 := lb 15
  omega

#print axioms U_index
#print axioms Hd_ϖ
#print axioms Hd_Hd
#print axioms exponent_V_zero
#print axioms symmetric_form_mod2
#print axioms sign_sum
#print axioms exponent_mod4
#print axioms second_block_paired
#print axioms first_block_paired
#print axioms image_isotropic
#print axioms first_matrix_pairing
