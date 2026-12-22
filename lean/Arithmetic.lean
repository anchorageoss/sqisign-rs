/-
  Arithmetic facts used by the formats of dimension-4 SQIsign: the parameters and sizes,
  the canonical scalars, the canonical label of the aggressive format, and the two-squares
  step. Core Lean 4 only.
-/

set_option exponentiation.threshold 4000
set_option maxRecDepth 100000

/-! ## Parameters and sizes (Table "Parameters") -/

def pI : Nat := 3 * 2 ^ 324 - 1
def pIII : Nat := 27 * 2 ^ 500 - 1
def pV : Nat := 17 * 2 ^ 664 - 1

/-- ceil(log2 p) = 326, 505, 669. -/
theorem log_pI : 2 ^ 325 < pI ∧ pI < 2 ^ 326 := by decide
theorem log_pIII : 2 ^ 504 < pIII ∧ pIII < 2 ^ 505 := by decide
theorem log_pV : 2 ^ 668 < pV ∧ pV < 2 ^ 669 := by decide

/-- ceil((log2 p)/2) = 163, 253, 335, so e = ceil((log2 p)/2) + 11 = 174, 264, 346. -/
theorem half_log_pI : 4 ^ 162 < pI ∧ pI < 4 ^ 163 ∧ 163 + 11 = 174 := by decide
theorem half_log_pIII : 4 ^ 252 < pIII ∧ pIII < 4 ^ 253 ∧ 253 + 11 = 264 := by decide
theorem half_log_pV : 4 ^ 334 < pV ∧ pV < 4 ^ 335 ∧ 335 + 11 = 346 := by decide

/-- r = e/2 + 2 with e even, and the 2^f-torsion is large enough: f ≥ e + 2. -/
theorem r_of_e : 174 / 2 + 2 = 89 ∧ 264 / 2 + 2 = 134 ∧ 346 / 2 + 2 = 175 ∧
    174 % 2 = 0 ∧ 264 % 2 = 0 ∧ 346 % 2 = 0 ∧
    174 + 2 ≤ 324 ∧ 264 + 2 ≤ 500 ∧ 346 + 2 ≤ 664 := by decide

/-- The compact signature: 2 ceil(log2 p) + (e - 2) + 3r + 16 bits, in 139, 212, 278 bytes. -/
theorem compact_size :
    (2 * 326 + (174 - 2) + 3 * 89 + 16 + 7) / 8 = 139 ∧
    (2 * 505 + (264 - 2) + 3 * 134 + 16 + 7) / 8 = 212 ∧
    (2 * 669 + (346 - 2) + 3 * 175 + 16 + 7) / 8 = 278 := by decide

/-- The aggressive signature: 2 ceil(log2 p) + (r - 2) + 3r + 16 = 1022, 1560, 2052 bits,
    in 128, 195, 257 bytes; without the hints, 126, 193, 255 bytes. -/
theorem aggressive_size :
    2 * 326 + (89 - 2) + 3 * 89 + 16 = 1022 ∧ 2 * 505 + (134 - 2) + 3 * 134 + 16 = 1560 ∧
    2 * 669 + (175 - 2) + 3 * 175 + 16 = 2052 ∧
    (1022 + 7) / 8 = 128 ∧ (1560 + 7) / 8 = 195 ∧ (2052 + 7) / 8 = 257 ∧
    (1022 - 16 + 7) / 8 = 126 ∧ (1560 - 16 + 7) / 8 = 193 ∧ (2052 - 16 + 7) / 8 = 255 := by
  decide

/-- The extracted endomorphism has degree at most 2^(2e + 2 lambda + 2) = 2^606, 2^914,
    2^1206, within the bound p^4. -/
theorem extraction_bound :
    2 * 174 + 2 * 128 + 2 = 606 ∧ 2 * 264 + 2 * 192 + 2 = 914 ∧ 2 * 346 + 2 * 256 + 2 = 1206 ∧
    2 ^ 606 ≤ pI ^ 4 ∧ 2 ^ 914 ≤ pIII ^ 4 ∧ 2 ^ 1206 ≤ pV ^ 4 := by decide

/-- The integers of a compact signature form a label: 2^e vanishes modulo 2^r, and
    a2 < 2^(e/2) = 2^(r-2). -/
theorem signature_is_label :
    2 ^ 174 % 2 ^ 89 = 0 ∧ 2 ^ 264 % 2 ^ 134 = 0 ∧ 2 ^ 346 % 2 ^ 175 = 0 ∧
    174 / 2 = 89 - 2 ∧ 264 / 2 = 134 - 2 ∧ 346 / 2 = 175 - 2 := by decide

/-- The label of the aggressive format: with a1 = 1, a2 = chi and q = -(1 + chi^2), the
    identity a1^2 + a2^2 + q = 0 holds, and q is odd when chi is even. -/
theorem aggressive_label (chi : Int) :
    1 * 1 + chi * chi + (-(1 + chi * chi)) = 0 := by omega
theorem aggressive_q_odd (chi : Int) (h : chi % 2 = 0) : (-(1 + chi * chi)) % 2 = 1 := by
  obtain ⟨k, hk⟩ : ∃ k, chi = 2 * k := ⟨chi / 2, by omega⟩
  subst hk
  have : 2 * k * (2 * k) = 2 * (2 * (k * k)) := by
    rw [Int.mul_assoc, Int.mul_left_comm k 2 k]
  omega

/-! ## Canonical scalars

Residues modulo 2^r are natural numbers below 2T, where T = 2^(r-1) is a multiple of 4
(r ≥ 3). -/

/-- The four units 1, -1, 1 + 2^(r-1), -1 - 2^(r-1) square to 1 modulo 2^r. -/
theorem units_square :
    (1 + 2 ^ 88) ^ 2 % 2 ^ 89 = 1 ∧ (2 ^ 89 - 1 - 2 ^ 88) ^ 2 % 2 ^ 89 = 1 ∧
    (2 ^ 89 - 1) ^ 2 % 2 ^ 89 = 1 ∧
    (1 + 2 ^ 133) ^ 2 % 2 ^ 134 = 1 ∧ (2 ^ 134 - 1 - 2 ^ 133) ^ 2 % 2 ^ 134 = 1 ∧
    (2 ^ 134 - 1) ^ 2 % 2 ^ 134 = 1 ∧
    (1 + 2 ^ 174) ^ 2 % 2 ^ 175 = 1 ∧ (2 ^ 175 - 1 - 2 ^ 174) ^ 2 % 2 ^ 175 = 1 ∧
    (2 ^ 175 - 1) ^ 2 % 2 ^ 175 = 1 := by decide

/-- x + T modulo 2T, for x < 2T. -/
def addT (T x : Nat) : Nat := if x < T then x + T else x - T

theorem addT_eq (T x : Nat) (hx : x < 2 * T) : (x + T) % (2 * T) = addT T x := by
  unfold addT
  split
  · exact Nat.mod_eq_of_lt (by omega)
  · have e : x + T = (x - T) + 2 * T := by omega
    rw [e, Nat.add_mod_right]
    exact Nat.mod_eq_of_lt (by omega)

/-- Multiplying an odd residue by the unit 1 + T adds T. -/
theorem unit_mul (T x : Nat) (hx : x < 2 * T) (hodd : x % 2 = 1) :
    (x * (1 + T)) % (2 * T) = addT T x := by
  obtain ⟨j, hj⟩ : ∃ j, x = 2 * j + 1 := ⟨x / 2, by omega⟩
  have e : x * (1 + T) = (x + T) + j * (2 * T) := by
    subst hj
    grind
  rw [e, Nat.add_mul_mod_self_right]
  exact addT_eq T x hx

/-- A scalar is canonical when its bits 1 and r - 1 are zero. -/
def canonical (T y : Nat) : Prop := (y / 2) % 2 = 0 ∧ y < T

/-- Exactly one of the four multiples x, x + T, -x, -x + T of an odd residue x modulo 2T
    is canonical, where 4 divides T. -/
theorem canonical_unique (T x : Nat) (hT : T % 4 = 0) (hpos : 0 < T) (hx : x < 2 * T)
    (hodd : x % 2 = 1) :
    (canonical T x ∧ ¬canonical T (addT T x) ∧ ¬canonical T (2 * T - x) ∧
      ¬canonical T (addT T (2 * T - x))) ∨
    (¬canonical T x ∧ canonical T (addT T x) ∧ ¬canonical T (2 * T - x) ∧
      ¬canonical T (addT T (2 * T - x))) ∨
    (¬canonical T x ∧ ¬canonical T (addT T x) ∧ canonical T (2 * T - x) ∧
      ¬canonical T (addT T (2 * T - x))) ∨
    (¬canonical T x ∧ ¬canonical T (addT T x) ∧ ¬canonical T (2 * T - x) ∧
      canonical T (addT T (2 * T - x))) := by
  unfold canonical addT
  obtain ⟨S, hS⟩ : ∃ S, T = 4 * S := ⟨T / 4, by omega⟩
  subst hS
  split <;> split <;> omega

/-- For the scheme: T = 2^(r-1) with r = 89, 134, 175 is a positive multiple of 4. -/
theorem top_bits : 2 ^ 88 % 4 = 0 ∧ 2 ^ 133 % 4 = 0 ∧ 2 ^ 174 % 4 = 0 ∧
    2 * 2 ^ 88 = 2 ^ 89 ∧ 2 * 2 ^ 133 = 2 ^ 134 ∧ 2 * 2 ^ 174 = 2 ^ 175 := by decide

/-! ## The canonical label of the aggressive format (residues modulo 2^w, w = r - 1) -/

/-- Let chi = 2^v m with m odd, 0 < chi < 2^w and v ≤ w - 2. Then -chi = 2^v m' modulo 2^w
    with m' = 2^(w-v) - m odd, so chi and -chi have the same valuation, and exactly one of
    m, m' is congruent to 1 modulo 4: exactly one of chi, -chi is canonical. -/
theorem label_sign (w v m : Nat) (hv : v + 2 ≤ w) (hm : m % 2 = 1)
    (hlt : 2 ^ v * m < 2 ^ w) :
    2 ^ w - 2 ^ v * m = 2 ^ v * (2 ^ (w - v) - m) ∧
    (2 ^ (w - v) - m) % 2 = 1 ∧
    ((m % 4 = 1) ↔ ¬((2 ^ (w - v) - m) % 4 = 1)) := by
  have e1 : 2 ^ w = 2 ^ v * 2 ^ (w - v) := by
    rw [← Nat.pow_add]; congr 1; omega
  have e2 : 2 ^ (w - v) = 4 * 2 ^ (w - v - 2) := by
    have : w - v = 2 + (w - v - 2) := by omega
    rw [this, Nat.pow_add]; simp
  have hpos : 0 < 2 ^ v := Nat.pow_pos (by decide)
  have hm' : m < 2 ^ (w - v) := by
    rw [e1] at hlt
    exact Nat.lt_of_mul_lt_mul_left hlt
  refine ⟨?_, ?_, ?_⟩
  · rw [e1, Nat.mul_sub]
  · omega
  · omega

/-- Recovering |b2|: if 0 ≤ a < k = 2^(w-1) and z = ± a modulo 2k, then the absolute value
    of the residue of least absolute value of z is a. -/
theorem recover (k a z : Nat) (ha : a < k) (hz : z = a ∨ (0 < a ∧ z = 2 * k - a)) :
    (if z ≥ k then 2 * k - z else z) = a := by
  split <;> omega

/-! ## The two-squares step (Definition "Two-squares step") -/

/-- b^e modulo n, by repeated squaring; `fuel` bounds the number of bits of e. -/
def powMod (n : Nat) : Nat → Nat → Nat → Nat
  | 0, _, _ => 1 % n
  | fuel + 1, b, e =>
    if e = 0 then 1 % n
    else
      let h := powMod n fuel (b * b % n) (e / 2)
      if e % 2 = 1 then b * h % n else h

/-- The Jacobi symbol (a / n) for odd n, as 1, -1 or 0. -/
def jacobi : Nat → Nat → Nat → Int
  | 0, _, _ => 0
  | fuel + 1, a, n =>
    if a = 0 then (if n = 1 then 1 else 0)
    else if a % 2 = 0 then
      (if n % 8 = 3 ∨ n % 8 = 5 then -1 else 1) * jacobi fuel (a / 2) n
    else
      (if a % 4 = 3 ∧ n % 4 = 3 then -1 else 1) * jacobi fuel (n % a) a

/-- The least b with 2 ≤ b < 1000 and Jacobi symbol (b / n) = -1. -/
def leastNonResidue (n : Nat) : Nat → Nat → Option Nat
  | 0, _ => none
  | fuel + 1, b =>
    if b ≥ 1000 then none
    else if jacobi 4000 (b % n) n = -1 then some b
    else leastNonResidue n fuel (b + 1)

/-- The Euclidean algorithm on (a, c), run to its first remainder ρ with ρ^2 ≤ n. -/
def euclidTo (n : Nat) : Nat → Nat → Nat → Nat
  | 0, _, c => c
  | fuel + 1, a, c => if c * c ≤ n then c else euclidTo n fuel c (a % c)

/-- An integer square root by Newton's iteration (the step checks its result). -/
def sqrtIter (n : Nat) : Nat → Nat → Nat
  | 0, x => x
  | fuel + 1, x =>
    if x = 0 then 0
    else
      let y := (x + n / x) / 2
      if y ≥ x then x else sqrtIter n fuel y

/-- The two-squares step: the pair (a1, a2), the odd one first, or failure. -/
def twoSq (n : Nat) : Option (Nat × Nat) :=
  match leastNonResidue n 1000 2 with
  | none => none
  | some b =>
    let t := powMod n 4000 (b % n) ((n - 1) / 4)
    if t * t % n ≠ n - 1 then none
    else
      let x0 := min t (n - t)
      let ρ := euclidTo n 4000 n x0
      let s := sqrtIter (n - ρ * ρ) 4000 (n - ρ * ρ)
      if ρ * ρ + s * s ≠ n then none
      else if ρ % 2 = 1 then some (ρ, s) else some (s, ρ)

/-- Whatever the step returns is a representation of n as a sum of two squares. -/
theorem twoSq_sound (n a1 a2 : Nat) (h : twoSq n = some (a1, a2)) : a1 * a1 + a2 * a2 = n := by
  unfold twoSq at h
  split at h
  · exact absurd h (by simp)
  · simp only [] at h
    split at h
    · exact absurd h (by simp)
    · split at h
      · exact absurd h (by simp)
      · rename_i hsum
        split at h
        · simp only [Option.some.injEq, Prod.mk.injEq] at h
          obtain ⟨rfl, rfl⟩ := h
          omega
        · simp only [Option.some.injEq, Prod.mk.injEq] at h
          obtain ⟨rfl, rfl⟩ := h
          omega

/-- The composite n = p(6p - 5), p = 15464198922097852498170941, of Remark "Primality and
    signs": it is congruent to 1 modulo 4, lies below 2^174, has least base b = 2, satisfies
    2^((n-1)/2) = -1 modulo n, and the two-squares step returns a pair on it. -/
def pseudo : Nat := 15464198922097852498170941 * (6 * 15464198922097852498170941 - 5)

theorem pseudo_facts :
    pseudo % 4 = 1 ∧ pseudo < 2 ^ 174 ∧ (2 ^ 174 - pseudo) % 4 = 3 ∧
    leastNonResidue pseudo 1000 2 = some 2 ∧
    powMod pseudo 4000 2 ((pseudo - 1) / 2) = pseudo - 1 := by decide

theorem pseudo_twoSq :
    twoSq pseudo = some (32726600406950986176899759, 19074022009451227547407990) := by decide

/-! ## The transmitted matrix (Section "Format and matrix completion") -/

section
open Lean.Grind
variable {K : Type} [CommRing K]

/-- If a is invertible, d = (kq + bc) a^(-1) gives ad - bc = kq. -/
theorem complete_d (a b c kq ainv : K) (h : a * ainv = 1) :
    a * ((kq + b * c) * ainv) - b * c = kq := by grind

/-- If b is invertible, c = (ad - kq) b^(-1) gives ad - bc = kq. -/
theorem complete_c (a b d kq binv : K) (h : b * binv = 1) :
    a * d - b * ((a * d - kq) * binv) = kq := by grind
end

/-- If a is even and ad - bc is odd, then b and c are odd. -/
theorem even_a_case (a b c d : Int) (ha : a % 2 = 0) (hdet : (a * d - b * c) % 2 = 1) :
    b % 2 = 1 ∧ c % 2 = 1 := by
  have h1 : (a * d) % 2 = 0 := by rw [Int.mul_emod, ha]; simp
  have h2 : (b * c) % 2 = ((b % 2) * (c % 2)) % 2 := Int.mul_emod b c 2
  have hb : b % 2 = 0 ∨ b % 2 = 1 := by omega
  have hc : c % 2 = 0 ∨ c % 2 = 1 := by omega
  rcases hb with hb | hb <;> rcases hc with hc | hc <;> rw [hb, hc] at h2 <;> omega

/-- The compact signature has 1107, 1690, 2223 bits; with each field in whole bytes and q in
    e bits it would take 142, 214, 280 bytes. -/
theorem compact_bits :
    2 * 326 + (174 - 2) + 3 * 89 + 16 = 1107 ∧ 2 * 505 + (264 - 2) + 3 * 134 + 16 = 1690 ∧
    2 * 669 + (346 - 2) + 3 * 175 + 16 = 2223 ∧
    2 * ((326 + 7) / 8) + (174 + 7) / 8 + 3 * ((89 + 7) / 8) + 2 = 142 ∧
    2 * ((505 + 7) / 8) + (264 + 7) / 8 + 3 * ((134 + 7) / 8) + 2 = 214 ∧
    2 * ((669 + 7) / 8) + (346 + 7) / 8 + 3 * ((175 + 7) / 8) + 2 = 280 := by decide

/-! ## The four units and the two rules of the signer -/

/-- The four units 1, -1, 1 + T, -1 - T form a group modulo 2T, for T = 2^(r-1):
    the product of any two is one of the four. -/
def unitsOf (T : Nat) : List Nat := [1, 2 * T - 1, 1 + T, T - 1]

def closedUnder (T : Nat) : Bool :=
  (unitsOf T).all (fun u => (unitsOf T).all (fun v => (unitsOf T).contains (u * v % (2 * T))))

theorem units_group : closedUnder (2 ^ 88) = true ∧ closedUnder (2 ^ 133) = true ∧
    closedUnder (2 ^ 174) = true := by decide

/-- Multiplying an odd residue x by a unit 1 + T w adds T w: in particular
    eps q + T w = eps q (1 + T w) modulo 2T. -/
theorem unit_mul_w (T x w : Nat) (hodd : x % 2 = 1) :
    (x * (1 + T * w)) % (2 * T) = (x + T * w) % (2 * T) := by
  obtain ⟨j, hj⟩ : ∃ j, x = 2 * j + 1 := ⟨x / 2, by omega⟩
  have e : x * (1 + T * w) = (x + T * w) + (j * w) * (2 * T) := by
    subst hj
    grind
  rw [e, Nat.add_mul_mod_self_right]

/-- Rule (ii) of the signer: if psi' = k psi with k odd and k ≠ ±1, its degree k^2 q is at
    least 9q, hence at least 2^e, and the verifier rejects it. -/
theorem multiple_rejected (k q E : Nat) (hk : k % 2 = 1) (hk1 : k ≠ 1) (hq : 9 * q ≥ E) :
    k * k * q ≥ E := by
  have h3 : 3 ≤ k := by omega
  have h9 : 9 ≤ k * k := Nat.mul_le_mul h3 h3
  have : 9 * q ≤ k * k * q := Nat.mul_le_mul_right q h9
  omega

/-! ## The first forty primes (the trial division of the goodness test) -/

def isPrime (n : Nat) : Bool := n ≥ 2 && (List.range n).all (fun d => d < 2 || n % d ≠ 0)

def primesUpTo (n : Nat) : List Nat := (List.range (n + 1)).filter isPrime

/-- There are forty primes up to 173, and 173 is the fortieth; eighteen of them are
    congruent to 1 modulo 4, the least being 5 and the greatest 173. -/
theorem forty_primes :
    (primesUpTo 173).length = 40 ∧ isPrime 173 = true ∧
    ((primesUpTo 173).filter (fun p => p % 4 = 1)).length = 18 ∧
    ((primesUpTo 173).filter (fun p => p % 4 = 1)).head? = some 5 ∧
    ((primesUpTo 173).filter (fun p => p % 4 = 1)).getLast? = some 173 := by decide

#print axioms log_pI
#print axioms extraction_bound
#print axioms canonical_unique
#print axioms unit_mul
#print axioms label_sign
#print axioms recover
#print axioms twoSq_sound
#print axioms pseudo_facts
#print axioms pseudo_twoSq
#print axioms complete_d
#print axioms even_a_case
#print axioms units_group
#print axioms unit_mul_w
#print axioms multiple_rejected
#print axioms forty_primes
