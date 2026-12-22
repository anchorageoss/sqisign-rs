/-
  Matrix identities behind the chain symmetry of the dimension-4 SQIsign verifier.
  Core Lean 4 only (no Mathlib). Matrices are 8 x 8 over Int with a1, a2, q arbitrary
  integers; an identity of integer polynomials that holds for all integer values holds
  in every commutative ring.
-/
set_option maxHeartbeats 4000000

abbrev M8 := Nat → Nat → Int
abbrev V8 := Nat → Int

def ofRows (rows : List (List Int)) : M8 := fun i j => (rows.getD i []).getD j 0
def ofList (l : List Int) : V8 := fun i => l.getD i 0

def mul (A B : M8) : M8 := fun i j =>
  A i 0 * B 0 j + A i 1 * B 1 j + A i 2 * B 2 j + A i 3 * B 3 j +
  A i 4 * B 4 j + A i 5 * B 5 j + A i 6 * B 6 j + A i 7 * B 7 j
def app (A : M8) (v : V8) : V8 := fun i =>
  A i 0 * v 0 + A i 1 * v 1 + A i 2 * v 2 + A i 3 * v 3 +
  A i 4 * v 4 + A i 5 * v 5 + A i 6 * v 6 + A i 7 * v 7
def tr (A : M8) : M8 := fun i j => A j i
def smul (c : Int) (A : M8) : M8 := fun i j => c * A i j
def one : M8 := fun i j => if i = j then 1 else 0

/-- The Kani matrix on coefficient vectors, F = diag(F1, F2) (Lemma "The Kani matrices"). -/
def F (a1 a2 q : Int) : M8 := ofRows [
  [ a1,  a2,  q,   0,   0,   0,   0,   0],
  [-a2,  a1,  0,   q,   0,   0,   0,   0],
  [-1,   0,   a1, -a2,  0,   0,   0,   0],
  [ 0,  -1,   a2,  a1,  0,   0,   0,   0],
  [ 0,   0,   0,   0,   a1,  a2,  1,   0],
  [ 0,   0,   0,   0,  -a2,  a1,  0,   1],
  [ 0,   0,   0,   0,  -q,   0,   a1, -a2],
  [ 0,   0,   0,   0,   0,  -q,   a2,  a1]]

/-- Its dual, Fhat = diag(Fhat1, Fhat2). -/
def Fh (a1 a2 q : Int) : M8 := ofRows [
  [ a1, -a2, -q,   0,   0,   0,   0,   0],
  [ a2,  a1,  0,  -q,   0,   0,   0,   0],
  [ 1,   0,   a1,  a2,  0,   0,   0,   0],
  [ 0,   1,  -a2,  a1,  0,   0,   0,   0],
  [ 0,   0,   0,   0,   a1, -a2, -1,   0],
  [ 0,   0,   0,   0,   a2,  a1,  0,  -1],
  [ 0,   0,   0,   0,   q,   0,   a1,  a2],
  [ 0,   0,   0,   0,   0,   q,  -a2,  a1]]

/-- The action of D = diag(J, J) on coefficient vectors: (v0,v1,v2,v3) -> (v1,-v0,v3,-v2) on each half. -/
def Dt : M8 := ofRows [
  [ 0, 1, 0, 0, 0, 0, 0, 0],
  [-1, 0, 0, 0, 0, 0, 0, 0],
  [ 0, 0, 0, 1, 0, 0, 0, 0],
  [ 0, 0,-1, 0, 0, 0, 0, 0],
  [ 0, 0, 0, 0, 0, 1, 0, 0],
  [ 0, 0, 0, 0,-1, 0, 0, 0],
  [ 0, 0, 0, 0, 0, 0, 0, 1],
  [ 0, 0, 0, 0, 0, 0,-1, 0]]

/-- The symplectic form Omega = [[0, I], [-I, 0]]. -/
def Om : M8 := ofRows [
  [ 0, 0, 0, 0, 1, 0, 0, 0],
  [ 0, 0, 0, 0, 0, 1, 0, 0],
  [ 0, 0, 0, 0, 0, 0, 1, 0],
  [ 0, 0, 0, 0, 0, 0, 0, 1],
  [-1, 0, 0, 0, 0, 0, 0, 0],
  [ 0,-1, 0, 0, 0, 0, 0, 0],
  [ 0, 0,-1, 0, 0, 0, 0, 0],
  [ 0, 0, 0,-1, 0, 0, 0, 0]]

/-- The second automorphism Gamma on coefficient vectors: diag(1,-1,-1,1,1,-1,-1,1). -/
def Gm : M8 := ofRows [
  [1, 0, 0, 0, 0, 0, 0, 0],
  [0,-1, 0, 0, 0, 0, 0, 0],
  [0, 0,-1, 0, 0, 0, 0, 0],
  [0, 0, 0, 1, 0, 0, 0, 0],
  [0, 0, 0, 0, 1, 0, 0, 0],
  [0, 0, 0, 0, 0,-1, 0, 0],
  [0, 0, 0, 0, 0, 0,-1, 0],
  [0, 0, 0, 0, 0, 0, 0, 1]]


theorem lt8 {P : Nat → Prop}
    (h0 : P 0) (h1 : P 1) (h2 : P 2) (h3 : P 3) (h4 : P 4) (h5 : P 5) (h6 : P 6) (h7 : P 7) :
    ∀ i, i < 8 → P i := by
  intro i hi
  match i, hi with
  | 0, _ => exact h0 | 1, _ => exact h1 | 2, _ => exact h2 | 3, _ => exact h3
  | 4, _ => exact h4 | 5, _ => exact h5 | 6, _ => exact h6 | 7, _ => exact h7

macro "entry" : tactic => `(tactic|
  first
  | (simp [mul, tr, smul, one, app, ofRows, ofList, F, Fh, Dt, Om, Gm]; done)
  | (simp [mul, tr, smul, one, app, ofRows, ofList, F, Fh, Dt, Om, Gm]; grind)
  | grind)
macro "mat8" : tactic => `(tactic| (apply lt8 <;> apply lt8 <;> entry))
macro "vec8" : tactic => `(tactic| (apply lt8 <;> entry))

/-- F Fhat = (a1^2 + a2^2 + q) I. -/
theorem F_mul_Fh (a1 a2 q : Int) : ∀ i, i < 8 → ∀ j, j < 8 →
    mul (F a1 a2 q) (Fh a1 a2 q) i j = smul (a1*a1 + a2*a2 + q) one i j := by mat8

/-- Fhat F = (a1^2 + a2^2 + q) I. -/
theorem Fh_mul_F (a1 a2 q : Int) : ∀ i, i < 8 → ∀ j, j < 8 →
    mul (Fh a1 a2 q) (F a1 a2 q) i j = smul (a1*a1 + a2*a2 + q) one i j := by mat8

/-- F^T Omega = Omega Fhat, that is, omega(F u, v) = omega(u, Fhat v). -/
theorem F_adjoint (a1 a2 q : Int) : ∀ i, i < 8 → ∀ j, j < 8 →
    mul (tr (F a1 a2 q)) Om i j = mul Om (Fh a1 a2 q) i j := by mat8

/-- F commutes with D. -/
theorem F_comm_D (a1 a2 q : Int) : ∀ i, i < 8 → ∀ j, j < 8 →
    mul (F a1 a2 q) Dt i j = mul Dt (F a1 a2 q) i j := by mat8

/-- Fhat commutes with D. -/
theorem Fh_comm_D (a1 a2 q : Int) : ∀ i, i < 8 → ∀ j, j < 8 →
    mul (Fh a1 a2 q) Dt i j = mul Dt (Fh a1 a2 q) i j := by mat8

/-- D preserves omega. -/
theorem D_symplectic : ∀ i, i < 8 → ∀ j, j < 8 →
    mul (mul (tr Dt) Om) Dt i j = Om i j := by mat8

/-- D^2 = -1. -/
theorem D_sq : ∀ i, i < 8 → ∀ j, j < 8 → mul Dt Dt i j = smul (-1) one i j := by mat8

/-- Gamma F Gamma = Fhat. -/
theorem Gamma_conj (a1 a2 q : Int) : ∀ i, i < 8 → ∀ j, j < 8 →
    mul (mul Gm (F a1 a2 q)) Gm i j = Fh a1 a2 q i j := by mat8

/-- Gamma preserves omega and is an involution. -/
theorem Gamma_symplectic : ∀ i, i < 8 → ∀ j, j < 8 →
    mul (mul (tr Gm) Om) Gm i j = Om i j := by mat8
theorem Gamma_sq : ∀ i, i < 8 → ∀ j, j < 8 → mul Gm Gm i j = one i j := by mat8

/-! The kernel lifts g0..g3 (Lemma "The structured kernel block") and their pairing by D. -/
def g0 (a1 a2 : Int)   : V8 := ofList [ a1, a2, 1, 0, 0, 0, 0, 0]
def g1 (a1 a2 q : Int) : V8 := ofList [ 0, 0, 0, 0,  a1, a2, q, 0]
def g2 (a1 a2 : Int)   : V8 := ofList [-a2, a1, 0, 1, 0, 0, 0, 0]
def g3 (a1 a2 q : Int) : V8 := ofList [ 0, 0, 0, 0, -a2, a1, 0, q]
def e (n : Nat) : V8 := fun i => if i = n then 1 else 0

macro "vec8k" : tactic => `(tactic| (apply lt8 <;>
  first
  | (simp [app, ofRows, ofList, F, Fh, Dt, g0, g1, g2, g3, e]; done)
  | (simp [app, ofRows, ofList, F, Fh, Dt, g0, g1, g2, g3, e]; grind)
  | grind))

/-- The lifts are the images under Fhat of the base vectors e0, e4, e1, e5. -/
theorem g0_eq (a1 a2 q : Int) : ∀ i, i < 8 → app (Fh a1 a2 q) (e 0) i = g0 a1 a2 i := by vec8k
theorem g1_eq (a1 a2 q : Int) : ∀ i, i < 8 → app (Fh a1 a2 q) (e 4) i = g1 a1 a2 q i := by vec8k
theorem g2_eq (a1 a2 q : Int) : ∀ i, i < 8 → app (Fh a1 a2 q) (e 1) i = g2 a1 a2 i := by vec8k
theorem g3_eq (a1 a2 q : Int) : ∀ i, i < 8 → app (Fh a1 a2 q) (e 5) i = g3 a1 a2 q i := by vec8k

/-- D g0 = -g2, D g1 = -g3, D g2 = g0, D g3 = g1: the generators are paired by D. -/
theorem D_g0 (a1 a2 : Int)   : ∀ i, i < 8 → app Dt (g0 a1 a2) i = - g2 a1 a2 i := by vec8k
theorem D_g1 (a1 a2 q : Int) : ∀ i, i < 8 → app Dt (g1 a1 a2 q) i = - g3 a1 a2 q i := by vec8k
theorem D_g2 (a1 a2 : Int)   : ∀ i, i < 8 → app Dt (g2 a1 a2) i = g0 a1 a2 i := by vec8k
theorem D_g3 (a1 a2 q : Int) : ∀ i, i < 8 → app Dt (g3 a1 a2 q) i = g1 a1 a2 q i := by vec8k

/-- F kills the lifts up to the factor a1^2 + a2^2 + q, which vanishes modulo 2^r. -/
theorem F_g0 (a1 a2 q : Int) : ∀ i, i < 8 →
    app (F a1 a2 q) (g0 a1 a2) i = (a1*a1 + a2*a2 + q) * e 0 i := by vec8k
theorem F_g1 (a1 a2 q : Int) : ∀ i, i < 8 →
    app (F a1 a2 q) (g1 a1 a2 q) i = (a1*a1 + a2*a2 + q) * e 4 i := by vec8k

#print axioms F_mul_Fh
#print axioms Gamma_conj
#print axioms D_g0
