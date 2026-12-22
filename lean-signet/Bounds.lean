/-
  SIGNET: the arithmetic that closes the proofs, over the rationals. Core Lean 4 only.

  Each theorem takes as hypotheses the inequalities that a proof of the paper establishes
  between the probabilities of its games, and derives the bound of the theorem. An absolute
  value |x - y| ≤ d is written as the two inequalities x - y ≤ d and y - x ≤ d.
-/

/-- |x - y| ≤ d. -/
def Close (x y d : Rat) : Prop := x - y ≤ d ∧ y - x ≤ d

/-- Theorem ESUF-SC-CMA, the first three games: the two differences
    (16/9) Q_S² + (4/9) Q_S + (4/3) Q_S (Q_H + 1) and (4/3) Q_H Q_S are together at most
    3 Q_S (Q_S + Q_H + 1). -/
theorem esuf_accounting (QS QH : Rat) (hS : 0 ≤ QS) (hH : 0 ≤ QH) :
    (16 / 9 * (QS * QS) + 4 / 9 * QS + 4 / 3 * (QS * (QH + 1))) + 4 / 3 * (QH * QS)
      ≤ 3 * (QS * (QS + QH + 1)) := by
  have h1 : 0 ≤ QS * QS := Rat.mul_nonneg hS hS
  have h2 : 0 ≤ QS * QH := Rat.mul_nonneg hS hH
  grind

/-- Theorem IND-SC-CCA: with W_j = Pr[b' = b] and A_j = Pr[Ask] in Game j, from
    |W₀ - W₁| ≤ A₁, |W₁ - W₂| ≤ ε, |A₁ - A₂| ≤ ε, W₂ = 1/2 and A₂ ≤ G, the advantage
    |2 W₀ - 1| is at most 2 G + 4 ε. -/
theorem ind_bound (W0 W1 W2 A1 A2 G ε : Rat)
    (h01 : Close W0 W1 A1) (h12 : Close W1 W2 ε) (hA : Close A1 A2 ε)
    (hW2 : 2 * W2 = 1) (hG : A2 ≤ G) :
    Close (2 * W0) 1 (2 * G + 4 * ε) := by
  unfold Close at *; grind

/-- Theorem "Key invisibility": with O_j the probability that the adversary outputs 1 in
    Game j, from |O₀ - O₁| ≤ A₁, |O₁ - O₂| ≤ ε, |A₁ - A₂| ≤ ε, |O₂ - O₃| ≤ A₂ and A₂ ≤ G,
    the advantage |O₀ - O₃| is at most 2 G + 2 ε. -/
theorem ki_bound (O0 O1 O2 O3 A1 A2 G ε : Rat)
    (h01 : Close O0 O1 A1) (h12 : Close O1 O2 ε) (hA : Close A1 A2 ε)
    (h23 : Close O2 O3 A2) (hG : A2 ≤ G) :
    Close O0 O3 (2 * G + 2 * ε) := by
  unfold Close at *; grind

/-- Theorem "Ciphertext anonymity". Let p i be the probability that the adversary outputs
    the i-th pair of bits when the challenge is made with that pair, and r i the
    probability that it outputs that pair on a sample of the reference distribution; the
    r i sum to 1. The advantage of the adversary A' against key invisibility is
    (1/4) |Σ (p i - r i)|, and it equals the advantage |(1/4) Σ p i - 1/4| of A. -/
theorem anon_from_ki (p0 p1 p2 p3 r0 r1 r2 r3 : Rat) (hr : r0 + r1 + r2 + r3 = 1) :
    1 / 4 * ((p0 - r0) + (p1 - r1) + (p2 - r2) + (p3 - r3))
      = 1 / 4 * (p0 + p1 + p2 + p3) - 1 / 4 := by
  grind

/-- Theorem "Message privacy, several receivers": from Game 1 to Game 4 the probabilities
    of W and of Ask each change by at most δ = N ε + B + ε, where B = (Q_K + Q_W) / 2^ℓ.
    With |W₀ - W₁| ≤ A₁, W₄ = 1/2 and A₄ ≤ n G, the advantage |2 W₀ - 1| is at most
    2 n G + 4 (N + 1) ε + 4 B. -/
theorem mind_bound (W0 W1 W4 A1 A4 G ε B n N : Rat)
    (h01 : Close W0 W1 A1) (h14 : Close W1 W4 (N * ε + B + ε))
    (hA : Close A1 A4 (N * ε + B + ε)) (hW4 : 2 * W4 = 1) (hG : A4 ≤ n * G) :
    Close (2 * W0) 1 (2 * (n * G) + 4 * ((N + 1) * ε) + 4 * B) := by
  unfold Close at *; grind

/-- Theorem "Key invisibility, several receivers": the steps from Game 1 to Game 6 change
    the output and the probability of Ask by at most
    Δ = (N + 1) ε + B + (Q_D + N) ι. With |O₀ - O₁| ≤ A₁, |O₆ - O₇| ≤ A₆ and A₆ ≤ n G, the
    advantage |O₀ - O₇| is at most 2 n G + 2 (N + 1) ε + 2 (Q_D + N) ι + 2 B. -/
theorem mki_bound (O0 O1 O6 O7 A1 A6 G ε ι B n N QD : Rat)
    (h01 : Close O0 O1 A1) (h16 : Close O1 O6 ((N + 1) * ε + B + (QD + N) * ι))
    (hA : Close A1 A6 ((N + 1) * ε + B + (QD + N) * ι))
    (h67 : Close O6 O7 A6) (hG : A6 ≤ n * G) :
    Close O0 O7 (2 * (n * G) + 2 * ((N + 1) * ε) + 2 * ((QD + N) * ι) + 2 * B) := by
  unfold Close at *; grind

/-- Theorem "Unforgeability for identities": the forger F_U wins when F wins in the second
    case and its sender is the target, which has probability 1/Q_U independently; so
    Pr[second case] ≤ Q_U Adv(F_U), and the two cases add up. -/
theorem eufid_bound (win c1 c2 advA advU QU : Rat) (hQ : 0 < QU)
    (hsplit : win ≤ c1 + c2) (h1 : c1 ≤ advA) (h2 : c2 * (1 / QU) ≤ advU) :
    win ≤ advA + QU * advU := by
  have h3 : QU * (c2 * (1 / QU)) ≤ QU * advU := Rat.mul_le_mul_of_nonneg_left h2 (Rat.le_of_lt hQ)
  have h4 : QU * (c2 * (1 / QU)) = c2 := by
    have : QU * (1 / QU) = 1 := by
      rw [Rat.div_def, Rat.one_mul]; exact Rat.mul_inv_cancel _ (Rat.ne_of_gt hQ)
    calc QU * (c2 * (1 / QU)) = c2 * (QU * (1 / QU)) := by grind
      _ = c2 := by rw [this, Rat.mul_one]
  grind

/-! The sizes at level I, in bytes. -/

theorem generic_composition : 128 + 82 + 16 = 226 := by decide
theorem overhead_unlinkable : 82 + 46 + 29 + 16 = 173 ∧ 226 - 173 = 53 := by decide
theorem walk_bytes : (228 + 7) / 8 = 29 := by decide
theorem detached_binding : 128 + 128 / 8 = 144 := by decide
theorem overhead_compact : 82 + 46 + 1 + 16 = 145 ∧ 173 - 145 = 28 := by decide
/-- Several receivers: a longer code on the body, and a wrap of ℓ/8 + 16 bytes. -/
theorem overhead_several (N : Nat) : 173 + 16 + N * (128 / 8 + 16) = 189 + 32 * N := by omega
theorem two_receivers : 189 + 32 * 2 = 253 ∧ 173 * 2 = 346 := by decide
theorem identities : 128 + 84 + 128 = 340 ∧ 144 + 84 + 128 = 356 ∧ 173 + 84 + 128 = 385 := by
  decide
/-- The walk that fails: f - k steps derived, the others sent. -/
theorem partial_walk : 324 - 228 = 96 ∧ 228 - 96 = 132 := by decide
/-- The slack on η_W: 3 · 2^64 · 2^(-194) < 2^(-128), that is 3 · 2^64 · 2^128 < 2^194. -/
theorem eta_slack : 3 * 2 ^ 64 * 2 ^ 128 < 2 ^ 194 ∧ 228 - 34 = 194 := by decide

#print axioms esuf_accounting
#print axioms ind_bound
#print axioms ki_bound
#print axioms anon_from_ki
#print axioms mind_bound
#print axioms mki_bound
#print axioms eufid_bound
