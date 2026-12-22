/-
  SIGNET: the case analyses of the unforgeability proofs, as statements about
  deterministic functions. Core Lean 4 only.

  Each theorem says: if the forger wins, then one of the events that the paper bounds has
  occurred. The probabilities of these events, the simulation of the oracles and the random
  oracle model are not treated here. The types are abstract; a plaintext is a record of its
  fields, which stands for the encoding with fields of fixed length, and a signed string
  m ‖ τ is the pair (m, τ), the tag having a fixed length.
-/

/-- The plaintext pk ‖ ω ‖ w ‖ m. -/
structure Plain (PK Resp W Msg : Type) where
  pk : PK
  resp : Resp
  walk : W
  msg : Msg

section OneReceiver

variable {Coef RKey RSec SS Com Resp W Msg Tag PK Key Ct : Type}

/-- The functions of the schemes for one receiver. `sh x a` is the shared secret of the
    receiver's secret with the curve of coefficient `a`, or `none` if the curve fails the
    validation; `kdf` and `kdfT` are the derivation functions; `walk` is Walk. -/
structure Scheme (Coef RKey RSec SS Com Resp W Msg Tag PK Key Ct : Type) where
  pkOf : RSec → RKey
  sh : RSec → Coef → Option SS
  kdf : SS × Coef × RKey → Key
  kdfT : (SS × Coef × RKey) × Com → Tag
  walk : Coef → W → Com
  enc : Key → Plain PK Resp W Msg → Ct
  dec : Key → Ct → Option (Plain PK Resp W Msg)
  /-- The cipher has unique ciphertexts. -/
  unique : ∀ K C M, dec K C = some M → C = enc K M

variable (S : Scheme Coef RKey RSec SS Com Resp W Msg Tag PK Key Ct)

/-- A query to the sender's oracle with its answer, in SIGNET-Binding: receiver's key,
    message, ephemeral coefficient, the point P_i of KDF, walk and response. -/
structure Query (Coef RKey SS Resp W Msg : Type) where
  rkey : RKey
  msg : Msg
  a : Coef
  z : SS
  w : W
  resp : Resp

def Query.point (q : Query Coef RKey SS Resp W Msg) : SS × Coef × RKey := (q.z, q.a, q.rkey)

/-- The second component of the answer to a query, for the sender's key `pk`. -/
def answer (pk : PK) (q : Query Coef RKey SS Resp W Msg) : Ct :=
  S.enc (S.kdf q.point) ⟨pk, q.resp, q.w, q.msg⟩

/-- Unsigncryption in SIGNET-Binding accepts (a, C) under the receiver's secret x and
    returns (m, pk, (A, ω, τ)): the point P* is (Z, a, E_R), the plaintext decrypts under
    KDF(P*), A = Walk(a, w), τ = KDF_T(P*, A), and the verifier accepts (A, ω) on m ‖ τ. -/
def UscB (vf : PK → Msg × Tag → Com × Resp → Prop) (x : RSec) (a : Coef) (C : Ct)
    (m : Msg) (pk : PK) (A : Com) (ω : Resp) (τ : Tag) (w : W) (P : SS × Coef × RKey) : Prop :=
  ∃ Z, S.sh x a = some Z ∧ P = (Z, a, S.pkOf x) ∧
    S.dec (S.kdf P) C = some ⟨pk, ω, w, m⟩ ∧ A = S.walk a w ∧ τ = S.kdfT (P, A) ∧
    vf pk (m, τ) (A, ω)

/-- Theorem SC-SUF-CMA, the three cases. If a forger wins against SIGNET-Binding with
    (a, C) and a receiver's secret x, the queries being `qs`, then
    (1) the signed string and signature are those of no query, or
    (2) they are those of a query i and KDF_T has the same value at two different points
        with the same last component A_i, or
    (3) the forgery contains a walk w ≠ w_i from the ephemeral curve of the query i to its
        commitment. -/
theorem suf_cases (vf : PK → Msg × Tag → Com × Resp → Prop) (pk : PK)
    (qs : List (Query Coef RKey SS Resp W Msg))
    (x : RSec) (a : Coef) (C : Ct) (m : Msg) (A : Com) (ω : Resp) (τ : Tag) (w : W)
    (P : SS × Coef × RKey)
    (acc : UscB S vf x a C m pk A ω τ w P)
    -- the forger wins: no query OSC(m, E_R) returned (a, C)
    (win : ∀ q ∈ qs, ¬ (q.msg = m ∧ q.rkey = S.pkOf x ∧ q.a = a ∧ answer S pk q = C)) :
    (∀ q ∈ qs, ¬ (q.msg = m ∧ S.kdfT (q.point, S.walk q.a q.w) = τ ∧
        S.walk q.a q.w = A ∧ q.resp = ω)) ∨
    (∃ q ∈ qs, P ≠ q.point ∧ A = S.walk q.a q.w ∧
        S.kdfT (P, S.walk q.a q.w) = S.kdfT (q.point, S.walk q.a q.w)) ∨
    (∃ q ∈ qs, q.a = a ∧ w ≠ q.w ∧ S.walk q.a w = S.walk q.a q.w) := by
  obtain ⟨Z, hZ, hP, hdec, hA, hτ, _⟩ := acc
  by_cases h1 : ∀ q ∈ qs, ¬ (q.msg = m ∧ S.kdfT (q.point, S.walk q.a q.w) = τ ∧
      S.walk q.a q.w = A ∧ q.resp = ω)
  · exact Or.inl h1
  · right
    have ⟨q, hq, hm, ht, hAq, hω⟩ : ∃ q ∈ qs, q.msg = m ∧
        S.kdfT (q.point, S.walk q.a q.w) = τ ∧ S.walk q.a q.w = A ∧ q.resp = ω := by
      apply Classical.byContradiction
      intro hn
      exact h1 (fun q hq hc => hn ⟨q, hq, hc⟩)
    by_cases h2 : P = q.point
    · right
      -- same point: same ephemeral curve and receiver, hence the same key
      have ha : q.a = a := by rw [hP] at h2; exact (congrArg (fun t => t.2.1) h2).symm
      have hr : q.rkey = S.pkOf x := by rw [hP] at h2; exact (congrArg (fun t => t.2.2) h2).symm
      refine ⟨q, hq, ha, ?_, ?_⟩
      · intro hw
        apply win q hq
        refine ⟨hm, hr, ha, ?_⟩
        have := S.unique _ _ _ hdec
        rw [this, h2, hw, ← hω, ← hm]; rfl
      · rw [hAq, hA, ha]
    · left
      exact ⟨q, hq, h2, hAq.symm, by rw [ht, hτ, hAq]⟩

/-- Unsigncryption in SIGNET-Unlinkable. -/
def UscU (vf : PK → Msg → Com × Resp → Prop) (x : RSec) (a : Coef) (C : Ct)
    (m : Msg) (pk : PK) (A : Com) (ω : Resp) (w : W) : Prop :=
  ∃ Z, S.sh x a = some Z ∧
    S.dec (S.kdf (Z, a, S.pkOf x)) C = some ⟨pk, ω, w, m⟩ ∧ A = S.walk a w ∧ vf pk m (A, ω)

/-- Theorem AUTH-SC-CMA, the cases. If a forger wins against SIGNET-Unlinkable with (a, C)
    for the receiver of secret x, then
    (1) the message and signature are those of no query, or
    (2) the forgery contains a second walk from the ephemeral curve of a query i, made for
        this receiver, to its commitment, or
    (3, 4) the curve of coefficient a is at the start of a walk to the commitment of a
        query i, the receiver has a shared secret Z with it, and C decrypts under
        KDF(Z, a, E_R), which is not the point of the query i. Whether the forger obtained
        that key from KDF separates Case 3 from Case 4. -/
theorem auth_cases (vf : PK → Msg → Com × Resp → Prop) (pk : PK)
    (qs : List (Query Coef RKey SS Resp W Msg))
    (x : RSec) (a : Coef) (C : Ct) (m : Msg) (A : Com) (ω : Resp) (w : W)
    (acc : UscU S vf x a C m pk A ω w)
    -- for a query to this receiver, the sender's point of KDF is the receiver's
    (same : ∀ q ∈ qs, q.rkey = S.pkOf x → S.sh x q.a = some q.z)
    (win : ∀ q ∈ qs, ¬ (q.msg = m ∧ q.rkey = S.pkOf x ∧ q.a = a ∧ answer S pk q = C)) :
    (∀ q ∈ qs, ¬ (q.msg = m ∧ S.walk q.a q.w = A ∧ q.resp = ω)) ∨
    (∃ q ∈ qs, q.a = a ∧ q.rkey = S.pkOf x ∧ w ≠ q.w ∧ S.walk q.a w = S.walk q.a q.w) ∨
    (∃ q ∈ qs, ∃ Z, ¬ (q.a = a ∧ q.rkey = S.pkOf x) ∧ S.sh x a = some Z ∧
        S.walk a w = S.walk q.a q.w ∧ (S.dec (S.kdf (Z, a, S.pkOf x)) C).isSome) := by
  obtain ⟨Z, hZ, hdec, hA, _⟩ := acc
  by_cases h1 : ∀ q ∈ qs, ¬ (q.msg = m ∧ S.walk q.a q.w = A ∧ q.resp = ω)
  · exact Or.inl h1
  · right
    have ⟨q, hq, hm, hAq, hω⟩ : ∃ q ∈ qs, q.msg = m ∧ S.walk q.a q.w = A ∧ q.resp = ω := by
      apply Classical.byContradiction
      intro hn
      exact h1 (fun q hq hc => hn ⟨q, hq, hc⟩)
    by_cases h2 : q.a = a ∧ q.rkey = S.pkOf x
    · left
      obtain ⟨ha, hr⟩ := h2
      refine ⟨q, hq, ha, hr, ?_, by rw [hAq, hA, ha]⟩
      intro hw
      apply win q hq
      refine ⟨hm, hr, ha, ?_⟩
      have hz : q.z = Z := by
        have := same q hq hr
        rw [ha, hZ] at this
        exact (Option.some.inj this).symm
      have := S.unique _ _ _ hdec
      rw [this, hw, ← hω, ← hm]
      unfold answer Query.point
      rw [hz, ha, hr]
    · right
      exact ⟨q, hq, Z, h2, hZ, by rw [← hA, hAq], by rw [hdec]; rfl⟩

end OneReceiver

section SeveralReceivers

variable {Key0 Kap Hdr Ct Triple Pt : Type}

/-- Theorem "Consistency". After a receiver has recovered a content key κ from a wrap,
    what it returns is a function `finish` of κ, the header and the body, in which the
    body is decrypted under KDF_0(κ, h). If two receivers return different triples on one
    ciphertext, the body decrypts under the values of KDF_0 at two different points. -/
theorem consistency_cases
    (kdf0 : Kap × Hdr → Key0) (dec : Key0 → Ct → Option Pt)
    (finish : Kap → Hdr → Pt → Option Triple)
    (h : Hdr) (C₀ : Ct) (κ₁ κ₂ : Kap) (t₁ t₂ : Triple)
    (acc₁ : ∃ M, dec (kdf0 (κ₁, h)) C₀ = some M ∧ finish κ₁ h M = some t₁)
    (acc₂ : ∃ M, dec (kdf0 (κ₂, h)) C₀ = some M ∧ finish κ₂ h M = some t₂)
    (differ : t₁ ≠ t₂) :
    (κ₁, h) ≠ (κ₂, h) ∧ (dec (kdf0 (κ₁, h)) C₀).isSome ∧ (dec (kdf0 (κ₂, h)) C₀).isSome := by
  obtain ⟨M₁, d₁, f₁⟩ := acc₁
  obtain ⟨M₂, d₂, f₂⟩ := acc₂
  refine ⟨?_, by rw [d₁]; rfl, by rw [d₂]; rfl⟩
  intro e
  have hκ : κ₁ = κ₂ := congrArg Prod.fst e
  subst hκ
  rw [d₁] at d₂
  have := Option.some.inj d₂
  subst this
  rw [f₁] at f₂
  exact differ (Option.some.inj f₂)

/-- Theorem "Ciphertext unforgeability, several receivers", Case 3, a receiver who was
    not addressed. Every wrap of the header of the query is the encryption of the content
    key κ under the value of KDF at a point whose last component is a key of the list. If
    a receiver outside the list finds a wrap of that header that decrypts to κ under its
    own key, one string decrypts to κ under the values of KDF at two different points. -/
theorem unaddressed_receiver {SS Coef RKey Key Wrap Kap : Type}
    (kdf : SS × Coef × RKey → Key) (enc : Key → Kap → Wrap) (dec : Key → Wrap → Option Kap)
    (correct : ∀ K κ, dec K (enc K κ) = some κ)
    (a : Coef) (κ : Kap) (list : List (SS × RKey)) (rpk : RKey) (Z : SS)
    (out : ∀ e ∈ list, e.2 ≠ rpk)
    (Wr : Wrap) (hW : ∃ e ∈ list, Wr = enc (kdf (e.1, a, e.2)) κ)
    (hdec : dec (kdf (Z, a, rpk)) Wr = some κ) :
    ∃ P P' : SS × Coef × RKey, P ≠ P' ∧ dec (kdf P) Wr = some κ ∧ dec (kdf P') Wr = some κ := by
  obtain ⟨e, he, hWe⟩ := hW
  refine ⟨(e.1, a, e.2), (Z, a, rpk), ?_, by rw [hWe]; exact correct _ _, hdec⟩
  intro h
  exact out e he (congrArg (fun t => t.2.2) h)

end SeveralReceivers

#print axioms suf_cases
#print axioms auth_cases
#print axioms consistency_cases
#print axioms unaddressed_receiver
