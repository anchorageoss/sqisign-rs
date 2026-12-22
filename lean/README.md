# Machine-checked statements for "Improving the Efficiency of 4-Dimensional SQIsign"

Lean 4 (version 4.37.1), core library only: no Mathlib and no other dependency.
Build with `lake build` (about two minutes). Every theorem is proved in full (no `sorry`),
and no theorem uses native evaluation; the axioms are Lean's standard ones (`propext`,
`Classical.choice`, `Quot.sound`), which the build prints for the main theorems.

## What is checked

`Kani.lean` -- the matrix identities on coefficient vectors, for all integers a1, a2, q
(hence in every commutative ring):
- F Fhat = Fhat F = (a1^2 + a2^2 + q) I, and F^T Omega = Omega Fhat;
- F and Fhat commute with D; D preserves Omega; D^2 = -1;
- Gamma F Gamma = Fhat; Gamma preserves Omega; Gamma^2 = 1;
- the four kernel lifts g0, ..., g3 are the images under Fhat of e0, e4, e1, e5, and
  D g0 = -g2, D g1 = -g3, D g2 = g0, D g3 = g1.

`Symmetry.lean` -- the lemma on the system for the dual theta null point, over any
commutative ring without zero divisors and any index set:
- the system is invariant under pi when the kernel vectors are paired by pi;
- two solutions are proportional along good edges; a solution that is nonzero at the base
  index has no zero coordinate;
- hence a solution is fixed by pi.

`Sixteen.lean` -- the verifier's sixteen coordinates:
- pi exchanges index bits 0 and 2 and bits 1 and 3, is the table `PI` of the implementation,
  and has the four fixed indices 0, 5, 10, 15;
- the nine edges of the implementation's `TREE_EDGES`, with their images under pi, join all
  sixteen indices;
- squaring and the Hadamard transform commute with pi, and so do the image formula (1) and
  the doubling formula (3) when their constants are fixed by pi;
- `codomain_step`: at a step whose four 8-torsion points are paired by pi and whose kernel
  vectors do not vanish at the ends of the nine edges, a nonzero solution of the system (2)
  is fixed by pi, has no zero coordinate, and is, up to a scalar, the only pi-fixed vector
  satisfying the nine equations.

`TwoPoint.lean` -- the plain step of the two-point chain, as in the proof that the two
verifiers agree:
- the implementation's `along_tree` and `isogeny_from_pair`, transcribed: the vector they
  compute on the ten orbits is fixed by pi and satisfies the nine equations, and its
  companion is its inverse up to one common factor;
- the implementation's `hadamard_pi_assign`, transcribed: on a vector fixed by pi it is the
  Hadamard transform;
- a null point with pi(N) = sN and N_0 nonzero is fixed by pi;
- doubling and images are homogeneous, and preserve the pairing of points by pi;
- `step_preserves_symmetry`: one plain step of the four-point chain preserves the symmetry
  (the dual null point, its inverse and the new null point are fixed by pi, and images of
  paired points are paired);
- `two_point_step_agrees`: the two-point step computes the same dual null point, null point
  and images as the four-point step, up to scalars that are not zero
  (`tree_factors_nonzero`);
- `fallback_fixed`: when the step falls back to the four-point computation, its solution is
  still fixed by pi.

`Arithmetic.lean` -- arithmetic of the formats:
- the parameters: ceil(log2 p), e = ceil((log2 p)/2) + 11, r = e/2 + 2, f >= e + 2; the sizes
  139, 212, 278 bytes (compact) and 128, 195, 257 bytes (aggressive); the bound
  2^(2e + 2 lambda + 2) <= p^4;
- canonical scalars, for every r >= 3: the unit 1 + 2^(r-1) adds 2^(r-1) to an odd residue,
  and exactly one of the four multiples of an odd residue has bits 1 and r - 1 equal to zero;
- the canonical label, for every width: chi and -chi have the same valuation, and exactly one
  of them has odd part congruent to 1 modulo 4; the recovery of |b2| from +-b2;
- the two-squares step as an executable definition: whatever it returns is a representation
  as a sum of two squares; and the composite n = p(6p - 5) of the remark on primality is
  congruent to 1 modulo 4, has base b = 2, satisfies 2^((n-1)/2) = -1 modulo n, and the step
  returns a pair on it;
- the completion of the transmitted matrix: both recovery formulas give determinant kq, and
  if a is even then b and c are odd; the bit count 1107, 1690, 2223 and the byte counts 142,
  214, 280 of the format with whole bytes;
- the four units form a group; x(1 + 2^(r-1) w) = x + 2^(r-1) w modulo 2^r for odd x; an odd
  multiple k other than +-1 of the response has degree k^2 q >= 9q;
- there are forty primes up to 173, eighteen of them congruent to 1 modulo 4.

`Gluing.lean` -- the change of basis at the gluing (the proposition on the gluing basis and
part (iii) of the lemma on Gamma), over a commutative ring with a1^2 + a2^2 + q = 0, a2 even,
a1, q, epsilon odd, epsilon^2 = 1, and kappa such that 2 kappa = 0 and kappa^2 = 0 (as for
kappa = 0 or 2^(m+1) modulo 2^(m+2)):
- eta = 0, xi = -epsilon - kappa and mu = a1^(-1) - kappa;
- the six pairings of the columns s1, s2, t1, t2: the matrix is symplectic;
- the four inverse formulas u1, ..., u4;
- F Y* for Y* = (-e6, q' e2, -e7, q' e3), the pairings omega(F Y*, e_j), and the matrix G;
- `Fapp_is_F`: the matrix F used here is the one of `Kani.lean`.

`Structure.lean` -- the change of theta structure and the count of symmetric null points:
- the signed permutation U is orthogonal and acts on the index bits as pi;
- G modulo 2 acts on the index bits as the exchange of bits 0, 1 and of bits 2, 3, which
  commutes with the Hadamard transform; H^2 = 16; the character sum;
- the exponent identities of the lemmas on index permutations and on bases with the same
  coordinates (the latter modulo 4);
- the algebra of the lemma that the generators are paired, in any ring: steps (3) and (4),
  the isotropy of the image of F, and omega(Y1, -Fhat Y2) = -omega(F Y1, Y2);
- the count in the proof on symmetric null points: trace 4, denominator 4, and the sum of
  signs.

## What is not checked

- The geometry: that the automorphism D acts on theta coordinates as pi (Theorems 1 and 2 and
  the proposition on symmetric null points), and that the dual theta null point of the
  codomain satisfies the system (2), which is the correctness of the four-point algorithm.
  The latter is a hypothesis of `codomain_step` and of the theorems built on it.
- The induction over the steps of a half-chain. `step_preserves_symmetry` and
  `two_point_step_agrees` are its induction step; the test at the gluing is its base case;
  composing them along a strategy is left to the paper's proof.
- The lemmas on labels, on scaling, on the top bits and on the sign of a2, and the security
  theorem: these are statements about isogenies and theta structures, or reductions between
  games.
- That the two-squares step always succeeds on a prime congruent to 1 modulo 4 (the descent
  of Hermite and Serret), and that the Jacobi symbol and the Euclidean algorithm written
  here are the mathematical ones. They are executable definitions.
- That these definitions agree with the paper and with the code. The matrices of `Kani.lean`
  are transcribed from the lemmas on the structured kernel block and on the Kani matrices;
  the tables and functions of `Sixteen.lean` and `TwoPoint.lean` from the file
  `crates/verify/src/hd/two_point.rs` of the implementation.
- In the gluing: the lemma that any completion gives the same theta structure up to the
  stated action, and the independence arguments modulo 2; `Gluing.lean` checks the formulas,
  not that the objects they describe exist.
