import Kani
/-
  The change of basis at the gluing (the matrix M-tilde of the proposition on the change of
  basis at the gluing) and the matrix G of the lemma "Gamma exchanges the two kernels".
  Core Lean 4 only. K is any commutative ring; in the paper it is Z/2^(m+2) for the first
  part and Z/2^r for the second.
-/
open Lean.Grind

set_option maxHeartbeats 4000000

variable {K : Type} [CommRing K]

/-! ## The basis of the dimension-2 chain

Coordinates are taken in the basis ((R', 0), (0, tau R'), (S', 0), (0, qinv tau S')), in
which the pairing is omega2 below. -/

def omega2 (u v : Fin 4 → K) : K := u 0 * v 2 - u 2 * v 0 + u 1 * v 3 - u 3 * v 1

def vec4 (x0 x1 x2 x3 : K) : Fin 4 → K := fun i =>
  if i = 0 then x0 else if i = 1 then x1 else if i = 2 then x2 else x3

/-- The data of the proposition: kappa = 2^(m+1) with kappa^2 = 0 and 2 kappa = 0 modulo
    2^(m+2), a2 even, a1 and q odd and invertible, epsilon = ±1 (odd), and the norm
    equation. -/
structure GluingData (K : Type) [CommRing K] where
  a1 : K
  a2h : K
  q : K
  κ : K
  ε : K
  a1inv : K
  qinv : K
  hε : ε * ε = 1
  ha : a1 * a1inv = 1
  hq : q * qinv = 1
  hκκ : κ * κ = 0
  h2κ : 2 * κ = 0
  hnorm : a1 * a1 + (2 * a2h) * (2 * a2h) + q = 0
  a1h : K
  εh : K
  qh : K
  ha1odd : a1 = 1 + 2 * a1h
  hεodd : ε = 1 + 2 * εh
  hqodd : q = 1 + 2 * qh

/-- A value killed by 2 absorbs odd factors. -/
theorem absorb_odd (k a h : K) (e : a = 1 + 2 * h) (h2 : 2 * k = 0) : k * a = k := by
  subst e; grind

namespace GluingData
variable (d : GluingData K)

def a2 : K := 2 * d.a2h
def η : K := d.κ * d.a2 * d.qinv
def ξ : K := -(d.ε * (1 + d.κ * d.a1))
def μ : K := (1 - d.ε * d.κ * d.q) * d.a1inv

/-- The columns of M-tilde. -/
def s1 : Fin 4 → K := vec4 0 d.η d.κ d.ξ
def s2 : Fin 4 → K := vec4 d.μ d.κ 0 (-(d.μ * d.a2))
def t1 : Fin 4 → K := vec4 d.a1 d.ε (-(d.ε * d.a2)) 0
def t2 : Fin 4 → K := vec4 (d.ε * d.a2) 0 d.a1 (d.ε * d.q)

/-! Consequences of the hypotheses: kappa absorbs odd factors and kills even ones. -/
theorem κ_a1 : d.κ * d.a1 = d.κ := absorb_odd _ _ _ d.ha1odd d.h2κ
theorem κ_ε : d.κ * d.ε = d.κ := absorb_odd _ _ _ d.hεodd d.h2κ
theorem κ_q : d.κ * d.q = d.κ := absorb_odd _ _ _ d.hqodd d.h2κ
theorem κ_a1inv : d.κ * d.a1inv = d.κ := by
  have h1 := d.κ_a1; have h2 := d.ha
  have : d.κ * d.a1 * d.a1inv = d.κ := by grind
  grind
theorem κ_qinv : d.κ * d.qinv = d.κ := by
  have h1 := d.κ_q; have h2 := d.hq
  have : d.κ * d.q * d.qinv = d.κ := by grind
  grind
theorem κ_a2 : d.κ * d.a2 = 0 := by have := d.h2κ; unfold a2; grind
theorem η_eq : d.η = 0 := by have := d.κ_a2; unfold η; grind
theorem ξ_eq : d.ξ = -d.ε - d.κ := by
  have := d.κ_a1; have := d.κ_ε; unfold ξ; grind
theorem μ_eq : d.μ = d.a1inv - d.κ := by
  have h1 := d.κ_q; have h2 := d.κ_ε; have h3 := d.κ_a1inv
  unfold μ
  have : d.ε * d.κ * d.q * d.a1inv = d.κ := by
    have : d.ε * d.κ * d.q = d.κ := by grind
    grind
  grind

theorem pair_s1_t1 : omega2 d.s1 d.t1 = 1 := by
  have := d.hε; have := d.κ_a1; have := d.κ_ε; have := d.ξ_eq; have := d.η_eq
  simp [omega2, s1, t1, vec4]; grind
theorem pair_s2_t2 : omega2 d.s2 d.t2 = 1 := by
  have := d.ha; have := d.κ_q; have := d.κ_ε; have := d.κ_a1; have := d.μ_eq
  simp [omega2, s2, t2, vec4]; grind
theorem pair_s1_t2 : omega2 d.s1 d.t2 = 0 := by
  have := d.κ_a2; have := d.η_eq
  simp [omega2, s1, t2, vec4]; grind
theorem pair_s2_t1 : omega2 d.s2 d.t1 = 0 := by
  simp [omega2, s2, t1, vec4]; grind
theorem pair_t1_t2 : omega2 d.t1 d.t2 = 0 := by
  have := d.hε; have h := d.hnorm
  have e : d.a1 * d.a1 + d.a2 * d.a2 + d.q = 0 := by unfold a2; exact h
  simp [omega2, t1, t2, vec4]; grind
theorem pair_s1_s2 : omega2 d.s1 d.s2 = 0 := by
  have := d.κ_a1inv; have := d.κ_ε; have := d.hκκ
  have := d.ξ_eq; have := d.η_eq; have := d.μ_eq
  simp [omega2, s1, s2, vec4]; grind

/-- The coordinates u = M-tilde^(-1) z of the proposition. -/
def u1 (z : Fin 4 → K) : K := -(d.ε * d.a2 * z 0) - d.a1 * z 2 - d.ε * z 3
def u2 (z : Fin 4 → K) : K := d.a1 * z 0 + d.ε * d.q * z 1 - d.ε * d.a2 * z 2
def u3 (z : Fin 4 → K) : K := -(d.κ * z 0) - d.ξ * z 1 + d.η * z 3
def u4 (z : Fin 4 → K) : K := d.μ * d.a2 * z 1 + d.μ * z 2 + d.κ * z 3

/-- They are the coordinates of z in the basis (s1, s2; t1, t2). -/
theorem inverse_formulas (z : Fin 4 → K) (i : Fin 4) :
    d.u1 z * d.s1 i + d.u2 z * d.s2 i + d.u3 z * d.t1 i + d.u4 z * d.t2 i = z i := by
  have := d.hε; have := d.hκκ; have := d.ha; have := d.hq
  have := d.κ_a1; have := d.κ_ε; have := d.κ_q; have := d.κ_a1inv; have := d.κ_a2
  have hn : d.a1 * d.a1 + d.a2 * d.a2 + d.q = 0 := by unfold a2; exact d.hnorm
  have hξ := d.ξ_eq; have hη := d.η_eq; have hμ := d.μ_eq
  have hi : i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 := by revert i; decide
  rcases hi with h | h | h | h <;> subst h <;>
    simp [u1, u2, u3, u4, s1, s2, t1, t2, vec4, hξ, hη, hμ] <;> grind

end GluingData

/-! ## The matrix G of the lemma "Gamma exchanges the two kernels", part (iii) -/

def vec8 (l : List K) : Nat → K := fun i => l.getD i 0

/-- omega(u, v) = u^T Omega v on coefficient vectors. -/
def omega8 (u v : Nat → K) : K :=
  u 0 * v 4 + u 1 * v 5 + u 2 * v 6 + u 3 * v 7 - u 4 * v 0 - u 5 * v 1 - u 6 * v 2 - u 7 * v 3

/-- The Kani matrix F = diag(F1, F2) applied to a coefficient vector (the matrix of
    `Kani.lean`). -/
def Fapp (a1 a2 q : K) (v : Nat → K) : Nat → K := vec8 [
  a1 * v 0 + a2 * v 1 + q * v 2,
  -(a2 * v 0) + a1 * v 1 + q * v 3,
  -(v 0) + a1 * v 2 - a2 * v 3,
  -(v 1) + a2 * v 2 + a1 * v 3,
  a1 * v 4 + a2 * v 5 + v 6,
  -(a2 * v 4) + a1 * v 5 + v 7,
  -(q * v 4) + a1 * v 6 - a2 * v 7,
  -(q * v 5) + a2 * v 6 + a1 * v 7]

/-- The columns of Y*: -e6, qinv e2, -e7, qinv e3. -/
def Ystar (qinv : K) (j : Nat) : Nat → K :=
  if j = 0 then vec8 [0, 0, 0, 0, 0, 0, -1, 0]
  else if j = 1 then vec8 [0, 0, qinv, 0, 0, 0, 0, 0]
  else if j = 2 then vec8 [0, 0, 0, 0, 0, 0, 0, -1]
  else vec8 [0, 0, 0, qinv, 0, 0, 0, 0]

/-- The columns of Gamma Y*: e6, -qinv e2, -e7, qinv e3. -/
def GYstar (qinv : K) (j : Nat) : Nat → K :=
  if j = 0 then vec8 [0, 0, 0, 0, 0, 0, 1, 0]
  else if j = 1 then vec8 [0, 0, -qinv, 0, 0, 0, 0, 0]
  else if j = 2 then vec8 [0, 0, 0, 0, 0, 0, 0, -1]
  else vec8 [0, 0, 0, qinv, 0, 0, 0, 0]

/-- The columns of F Y* as displayed in the proof. -/
def FYstar (a1 a2 qinv : K) (j : Nat) : Nat → K :=
  if j = 0 then vec8 [0, 0, 0, 0, -1, 0, -a1, -a2]
  else if j = 1 then vec8 [1, 0, qinv * a1, qinv * a2, 0, 0, 0, 0]
  else if j = 2 then vec8 [0, 0, 0, 0, 0, -1, a2, -a1]
  else vec8 [0, 1, -(qinv * a2), qinv * a1, 0, 0, 0, 0]

/-- The columns of E: e0, e4, e1, e5. -/
def Ecol (j : Nat) : Nat → K :=
  if j = 0 then vec8 [1, 0, 0, 0, 0, 0, 0, 0]
  else if j = 1 then vec8 [0, 0, 0, 0, 1, 0, 0, 0]
  else if j = 2 then vec8 [0, 1, 0, 0, 0, 0, 0, 0]
  else vec8 [0, 0, 0, 0, 0, 1, 0, 0]

/-- The matrix G of the statement. -/
def Gmat (a1 a2 qinv : K) (i j : Nat) : K :=
  qinv * ((vec8 (
    if i = 0 then [0, -a1, 0, a2] else if i = 1 then [a1, 0, -a2, 0]
    else if i = 2 then [0, a2, 0, a1] else [-a2, 0, -a1, 0])) j)

theorem lt4 {P : Nat → Prop} (h0 : P 0) (h1 : P 1) (h2 : P 2) (h3 : P 3) :
    ∀ i, i < 4 → P i := by
  intro i hi
  match i, hi with
  | 0, _ => exact h0 | 1, _ => exact h1 | 2, _ => exact h2 | 3, _ => exact h3

theorem lt8' {P : Nat → Prop}
    (h0 : P 0) (h1 : P 1) (h2 : P 2) (h3 : P 3) (h4 : P 4) (h5 : P 5) (h6 : P 6) (h7 : P 7) :
    ∀ i, i < 8 → P i := by
  intro i hi
  match i, hi with
  | 0, _ => exact h0 | 1, _ => exact h1 | 2, _ => exact h2 | 3, _ => exact h3
  | 4, _ => exact h4 | 5, _ => exact h5 | 6, _ => exact h6 | 7, _ => exact h7

/-- F Y* is as displayed, when q qinv = 1. -/
theorem F_Ystar (a1 a2 q qinv : K) (hq : q * qinv = 1) :
    ∀ j, j < 4 → ∀ n, n < 8 → Fapp a1 a2 q (Ystar qinv j) n = FYstar a1 a2 qinv j n := by
  apply lt4 <;> apply lt8' <;> simp [Fapp, Ystar, FYstar, vec8] <;> grind

/-- omega(F Y*, E) = I: Y* pairs with the kernel block as a completion does. -/
theorem Ystar_pairs (a1 a2 qinv : K) :
    ∀ i, i < 4 → ∀ j, j < 4 →
      omega8 (FYstar a1 a2 qinv i) (Ecol j) = if i = j then 1 else 0 := by
  apply lt4 <;> apply lt4 <;> simp [omega8, FYstar, Ecol, vec8] <;> grind

/-- G = omega(Gamma Y*, F Y*) is the matrix of the statement. -/
theorem G_formula (a1 a2 qinv : K) :
    ∀ i, i < 4 → ∀ j, j < 4 →
      omega8 (GYstar qinv i) (FYstar a1 a2 qinv j) = Gmat a1 a2 qinv i j := by
  apply lt4 <;> apply lt4 <;> simp [omega8, GYstar, FYstar, Gmat, vec8] <;> grind

/-- `Fapp` is the matrix F of `Kani.lean` (over the integers). -/
theorem Fapp_is_F (a1 a2 q : Int) (v : Nat → Int) :
    ∀ n, n < 8 → Fapp a1 a2 q v n = app (F a1 a2 q) v n := by
  apply lt8' <;> simp [Fapp, vec8, app, F, ofRows] <;> grind

#print axioms GluingData.pair_s1_s2
#print axioms GluingData.inverse_formulas
#print axioms F_Ystar
#print axioms Ystar_pairs
#print axioms G_formula
#print axioms Fapp_is_F
