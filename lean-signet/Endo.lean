/-
  SIGNET, Case 3 of the theorem on the unforgeability of ciphertexts (SC-SUF-CMA): two
  walks to one commitment give a non-scalar endomorphism of the commitment curve, and it
  is carried to a non-scalar endomorphism of the signer's curve. Core Lean 4 only.

  The isogenies are those of an abstract structure with the algebra that the proof uses:
  composition, the dual, the degree, and multiplication by integers. Elliptic curves with
  their isogenies and the zero maps excluded satisfy these axioms; that is not proved here.
-/

/-- The algebra of isogenies that the argument uses. `smul c f` is [c] ∘ f. -/
structure IsogAlg where
  Obj : Type
  Hom : Obj → Obj → Type
  one : (A : Obj) → Hom A A
  comp : {A B C : Obj} → Hom B C → Hom A B → Hom A C
  dual : {A B : Obj} → Hom A B → Hom B A
  smul : {A B : Obj} → Int → Hom A B → Hom A B
  deg : {A B : Obj} → Hom A B → Nat
  comp_assoc : ∀ {A B C D : Obj} (f : Hom C D) (g : Hom B C) (h : Hom A B),
    comp (comp f g) h = comp f (comp g h)
  comp_one : ∀ {A B : Obj} (f : Hom A B), comp f (one A) = f
  one_comp : ∀ {A B : Obj} (f : Hom A B), comp (one B) f = f
  smul_comp : ∀ {A B C : Obj} (c : Int) (f : Hom B C) (g : Hom A B),
    comp (smul c f) g = smul c (comp f g)
  comp_smul : ∀ {A B C : Obj} (c : Int) (f : Hom B C) (g : Hom A B),
    comp f (smul c g) = smul c (comp f g)
  smul_smul : ∀ {A B : Obj} (a b : Int) (f : Hom A B), smul a (smul b f) = smul (a * b) f
  /-- f̂ ∘ f = [deg f]. -/
  dual_comp : ∀ {A B : Obj} (f : Hom A B), comp (dual f) f = smul (deg f) (one A)
  /-- f ∘ f̂ = [deg f]. -/
  comp_dual : ∀ {A B : Obj} (f : Hom A B), comp f (dual f) = smul (deg f) (one B)
  deg_smul : ∀ {A B : Obj} (c : Int) (f : Hom A B), deg (smul c f) = c.natAbs * c.natAbs * deg f
  deg_one : ∀ A : Obj, deg (one A) = 1
  deg_comp : ∀ {A B C : Obj} (f : Hom B C) (g : Hom A B), deg (comp f g) = deg f * deg g
  deg_dual : ∀ {A B : Obj} (f : Hom A B), deg (dual f) = deg f
  /-- Multiplication by a nonzero integer can be cancelled. -/
  smul_cancel : ∀ {A B : Obj} (c : Int) (f g : Hom A B), c ≠ 0 → smul c f = smul c g → f = g

namespace IsogAlg
variable (I : IsogAlg)

/-- An endomorphism is a scalar if it is multiplication by an integer. -/
def IsScalar {A : I.Obj} (θ : I.Hom A A) : Prop := ∃ c : Int, θ = I.smul c (I.one A)

theorem natAbs_sq_eq {c : Int} {N : Nat} (h : c.natAbs * c.natAbs = N * N) :
    c = N ∨ c = -N := by
  have : c.natAbs = N := by
    rcases Nat.lt_trichotomy c.natAbs N with h1 | h1 | h1
    · have := Nat.mul_lt_mul'' h1 h1; omega
    · exact h1
    · have := Nat.mul_lt_mul'' h1 h1; omega
  omega

/-- Two isogenies of the same degree N between the same curves that are not equal up to
    sign give a non-scalar endomorphism ψ₂ ∘ ψ̂₁ of the codomain. In the paper ψ₁ and ψ₂
    are the walks of two scalars, of degree 2^k, with different kernels. -/
theorem two_walks_nonscalar {Ee Ec : I.Obj} (ψ₁ ψ₂ : I.Hom Ee Ec) (N : Nat) (hN : 0 < N)
    (d₁ : I.deg ψ₁ = N) (d₂ : I.deg ψ₂ = N)
    (hne : ψ₂ ≠ ψ₁) (hneg : ψ₂ ≠ I.smul (-1) ψ₁) :
    ¬ I.IsScalar (I.comp ψ₂ (I.dual ψ₁)) := by
  rintro ⟨c, hc⟩
  -- compose with ψ₁ on the right: [N] ψ₂ = [c] ψ₁
  have key : I.smul N ψ₂ = I.smul c ψ₁ := by
    have h : I.comp (I.comp ψ₂ (I.dual ψ₁)) ψ₁ = I.comp (I.smul c (I.one Ec)) ψ₁ := by rw [hc]
    rw [I.comp_assoc, I.dual_comp, I.comp_smul, I.comp_one, d₁, I.smul_comp, I.one_comp] at h
    exact h
  -- degrees: c² = N²
  have hd := congrArg I.deg key
  rw [I.deg_smul, I.deg_smul, d₁, d₂] at hd
  have hNN : (N : Int).natAbs = N := Int.natAbs_natCast N
  rw [hNN] at hd
  have hcc : c.natAbs * c.natAbs = N * N := Nat.eq_of_mul_eq_mul_right hN hd.symm
  have hN0 : (N : Int) ≠ 0 := by omega
  rcases natAbs_sq_eq hcc with h | h
  · subst h; exact hne (I.smul_cancel _ _ _ hN0 key)
  · apply hneg
    apply I.smul_cancel _ _ _ hN0
    rw [key, h, I.smul_smul]
    congr 1; omega

theorem dvd_of_sq_eq {d c t : Nat} (h : d * d * t = c * c) : d ∣ c := by
  have h2 : d ^ 2 ∣ c ^ 2 := ⟨t, by rw [Nat.pow_two, Nat.pow_two]; exact h.symm⟩
  exact (Nat.pow_dvd_pow_iff (by omega)).mp h2

/-- If β̂ ∘ θ ∘ β is a scalar on the domain of β, then θ is a scalar. So a non-scalar
    endomorphism of the commitment curve is carried by β = ρ ∘ φ_c to a non-scalar
    endomorphism of the signer's curve. -/
theorem carried_nonscalar {E Ec : I.Obj} (β : I.Hom E Ec) (θ : I.Hom Ec Ec)
    (hβ : 0 < I.deg β)
    (h : I.IsScalar (I.comp (I.dual β) (I.comp θ β))) : I.IsScalar θ := by
  obtain ⟨c, hc⟩ := h
  -- β α β̂ computed in two ways: [d][d] θ = [c][d]
  have e1 : I.comp β (I.comp (I.comp (I.dual β) (I.comp θ β)) (I.dual β))
      = I.smul (I.deg β) (I.smul (I.deg β) θ) := by
    rw [I.comp_assoc, I.comp_assoc, I.comp_dual, I.comp_smul, I.comp_one,
      ← I.comp_assoc, I.comp_dual, I.smul_comp, I.one_comp]
  have e2 : I.comp β (I.comp (I.comp (I.dual β) (I.comp θ β)) (I.dual β))
      = I.smul (I.deg β) (I.smul c (I.one Ec)) := by
    rw [hc, I.smul_comp, I.one_comp, I.comp_smul, I.comp_dual, I.smul_smul, I.smul_smul]
    congr 1; exact Int.mul_comm _ _
  have hd0 : ((I.deg β : Nat) : Int) ≠ 0 := by omega
  have key : I.smul (I.deg β) θ = I.smul c (I.one Ec) :=
    I.smul_cancel _ _ _ hd0 (e1.symm.trans e2)
  -- degrees: d² deg θ = c², so d divides c
  have hd := congrArg I.deg key
  rw [I.deg_smul, I.deg_smul, I.deg_one, Int.natAbs_natCast, Nat.mul_one] at hd
  obtain ⟨r, hr⟩ := dvd_of_sq_eq hd
  have hc' : c = (I.deg β : Int) * r ∨ c = (I.deg β : Int) * (-(r : Int)) := by
    have : (c.natAbs : Int) = (I.deg β : Int) * r := by rw [hr]; exact Int.natCast_mul _ _
    rcases Int.natAbs_eq c with h | h
    · left; omega
    · right; rw [Int.mul_neg]; omega
  rcases hc' with h | h
  · exact ⟨r, I.smul_cancel _ _ _ hd0 (by rw [key, h, I.smul_smul])⟩
  · exact ⟨-(r : Int), I.smul_cancel _ _ _ hd0 (by rw [key, h, I.smul_smul])⟩

/-- Case 3 as a whole: from two walks ψ₁, ψ₂ to the commitment curve and the isogeny
    β = ρ ∘ φ_c of the hint from the signer's curve, the endomorphism
    α = β̂ ∘ ψ₂ ∘ ψ̂₁ ∘ β of the signer's curve is not a scalar, and its degree is
    (deg β)² N². -/
theorem case3 {E Ee Ec : I.Obj} (ψ₁ ψ₂ : I.Hom Ee Ec) (β : I.Hom E Ec) (N : Nat)
    (hN : 0 < N) (d₁ : I.deg ψ₁ = N) (d₂ : I.deg ψ₂ = N) (hβ : 0 < I.deg β)
    (hne : ψ₂ ≠ ψ₁) (hneg : ψ₂ ≠ I.smul (-1) ψ₁) :
    ¬ I.IsScalar (I.comp (I.dual β) (I.comp (I.comp ψ₂ (I.dual ψ₁)) β)) ∧
    I.deg (I.comp (I.dual β) (I.comp (I.comp ψ₂ (I.dual ψ₁)) β))
      = I.deg β * (N * N * I.deg β) :=
  ⟨fun h => I.two_walks_nonscalar ψ₁ ψ₂ N hN d₁ d₂ hne hneg (I.carried_nonscalar β _ hβ h),
   by rw [I.deg_comp, I.deg_comp, I.deg_comp, I.deg_dual, I.deg_dual, d₁, d₂]⟩

end IsogAlg

/-- The degree bound: with deg β = 2^λ q, q < 2^e, and N = 2^k, the degree of α is below
    2^(2λ + 2e + 2k). -/
theorem degree_bound (lam e k q : Nat) (hq : q < 2 ^ e) :
    (2 ^ lam * q) * (2 ^ k * 2 ^ k * (2 ^ lam * q)) < 2 ^ (2 * lam + 2 * e + 2 * k) := by
  have hB : 2 ^ lam * q < 2 ^ lam * 2 ^ e := Nat.mul_lt_mul_of_pos_left hq (Nat.pow_pos (by omega))
  have hM : 0 < 2 ^ k * 2 ^ k * (2 ^ lam * 2 ^ e) :=
    Nat.mul_pos (Nat.mul_pos (Nat.pow_pos (by omega)) (Nat.pow_pos (by omega)))
      (Nat.mul_pos (Nat.pow_pos (by omega)) (Nat.pow_pos (by omega)))
  have h1 : (2 ^ lam * q) * (2 ^ k * 2 ^ k * (2 ^ lam * q))
      ≤ (2 ^ lam * q) * (2 ^ k * 2 ^ k * (2 ^ lam * 2 ^ e)) :=
    Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ (Nat.le_of_lt hB))
  have h2 : (2 ^ lam * q) * (2 ^ k * 2 ^ k * (2 ^ lam * 2 ^ e))
      < (2 ^ lam * 2 ^ e) * (2 ^ k * 2 ^ k * (2 ^ lam * 2 ^ e)) :=
    Nat.mul_lt_mul_of_pos_right hB hM
  have h3 : (2 ^ lam * 2 ^ e) * (2 ^ k * 2 ^ k * (2 ^ lam * 2 ^ e))
      = 2 ^ (2 * lam + 2 * e + 2 * k) := by
    simp only [← Nat.pow_add]
    congr 1; omega
  omega

/-- At level I, λ = 128, e = 174, k = 228: the bound is 2^1060, which is below p^4 for
    p = 3·2^324 - 1, the degree that Assumption (H_M) allows. -/
theorem level_one_exponent : 2 * 128 + 2 * 174 + 2 * 228 = 1060 := by decide

set_option exponentiation.threshold 2000 in
theorem below_p4 : 2 ^ 1060 < (3 * 2 ^ 324 - 1) ^ 4 := by
  have hx : 0 < 2 ^ 324 := Nat.pow_pos (by omega)
  have h1 : 2 ^ 324 ≤ 3 * 2 ^ 324 - 1 := by omega
  calc 2 ^ 1060 < 2 ^ (324 * 4) := Nat.pow_lt_pow_right (by omega) (by omega)
    _ = (2 ^ 324) ^ 4 := Nat.pow_mul 2 324 4
    _ ≤ (3 * 2 ^ 324 - 1) ^ 4 := Nat.pow_le_pow_left h1 4

#print axioms IsogAlg.case3
#print axioms degree_bound
#print axioms below_p4
