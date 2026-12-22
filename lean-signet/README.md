# Machine-checked statements for "SIGNET: Signed, Sealed, Detached"

Lean 4 (version 4.37.1), core library only: no Mathlib and no other dependency.
Build with `lake build`. Every theorem is proved in full (no `sorry`); the build prints the
axioms used, which are Lean's standard ones (`propext`, `Classical.choice`, `Quot.sound`).

## What is checked

`Walks.lean` -- the paragraph "Walks" and the proof of the proposition on unlinkability, in
the group (Z/n)^2 with n = 2^k:
- distinct scalars in [0, n) give distinct kernels, and no kernel of a walk contains the
  point (0, 0) of the model;
- an odd integer is invertible modulo 2^k;
- a cyclic subgroup of order n that does not contain that point is the kernel of the walk
  of exactly one scalar (what the algorithm Fab uses).

`Endo.lean` -- Case 3 of the theorem on the unforgeability of ciphertexts, in an abstract
algebra of isogenies (composition, dual, degree, multiplication by integers):
- two isogenies of one degree that are not equal up to sign give a non-scalar endomorphism
  psi_2 psi_1^ of their codomain;
- if beta^ theta beta is a scalar then theta is one; hence the endomorphism alpha of the
  signer's curve is not a scalar, and its degree is (deg beta)^2 N^2;
- that degree is below 2^(2 lambda + 2e + 2k), which at level I is 2^1060 < p^4.

`Cases.lean` -- the case analyses of the unforgeability proofs, for deterministic functions:
- SC-SUF-CMA: a winning forgery against SIGNET-Binding is a new signature, or gives two
  different points of KDF_T with the same commitment and the same tag, or contains a second
  walk to the commitment of a query (this uses the unique ciphertexts of the cipher);
- AUTH-SC-CMA: the corresponding cases for SIGNET-Unlinkable;
- consistency: two receivers who return different triples give a body that decrypts under
  the values of KDF_0 at two different points;
- several receivers: a receiver outside the list who accepts gives a wrap that decrypts to
  the same content key under the values of KDF at two different points.

`Bounds.lean` -- the arithmetic that closes the proofs, over the rationals: the accounting
of the first three games of ESUF-SC-CMA, the bounds of the theorems on message privacy and
key invisibility for one receiver and for several from the inequalities between their
games, anonymity from key invisibility, the factor Q_U for identities; and the byte counts
and exponents of the paper at level I.

## What is not checked

- Probability. No game is defined here: that two games are identical until an event, that
  a simulation is exact, the forking lemma, and the reductions to the assumptions and to
  the properties of the cipher are not formalized. `Cases.lean` shows that a win implies
  one of the events that the paper bounds, and `Bounds.lean` that the bounds follow from
  the inequalities between games; the inequalities themselves are hypotheses.
- The geometry. The axioms of `IsogAlg` are not proved for elliptic curves, and
  `two_walks_nonscalar` takes as a hypothesis that the two walks are not equal up to sign,
  which in the paper follows from their different kernels. The statements taken from the
  signature paper (special soundness, a second signature, simulation from a hint) and from
  MIKE are not formalized.
- The theorem on the embedded signature beyond its accounting, the first sub-case of
  Case 3 for several receivers (which repeats `suf_cases`), the proposition on the third
  scheme, and the two claims of the remarks on labels and forms.
- That these definitions agree with the paper.
