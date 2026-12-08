# Verification scripts for "Shortest isogenies between supersingular elliptic curves with complex multiplication"

Five files. The three `.sage` scripts need SageMath (tested with version 10.10); `check_equations.py`
needs only Python 3.8 or later. `expected_output.txt` is the output of a complete run.

| File | Check in the paper | What it does | Run time |
|---|---|---|---|
| `shortiso.sage` | — | Shared definitions: admissible quadruples, the curve y² = x³ + x with ι and Frobenius, kernels θ(E[δ]), target curves, isogeny-degree sets from modular polynomials | — |
| `check_least_degree.sage` | (N1) | Least degrees computed from classical modular polynomials alone, compared with the proposition on the quadratic form, the single-equation theorem, and the propositions for D = 7 and D = 28 | about 4 min |
| `check_kernels.sage` | (N2) | The explicit kernels θ(E[δ]) on the curve, over extension fields: quotient curve has the expected j-invariant | about 4 min |
| `check_chains.sage` | (N3) | Primes p = Dm² − 1 (up to 764 bits): the kernel (ι + π − m)(E[2m]) is cyclic of order m, the chain ends at the expected curve, no j repeats, every j lies in F_p | about 4 min |
| `check_equations.py` | (N4) | Integer arithmetic only: no admissible quadruple below the stated degree; the two-equation descriptions for D = 7 and D = 28; the descent formulas of the proofs; the table of primes c·2^f − 1 | about 10 s |

    sage check_least_degree.sage
    sage check_kernels.sage
    sage check_chains.sage
    python3 check_equations.py          # add --fast for smaller ranges

Every line of output reports a count of cases and a count of agreements or failures; a correct run
shows full agreement and zero failures, as in `expected_output.txt`. Random points are used, so the
intermediate values differ between runs, but the counts do not.

Notes.
- SageMath relies on PARI and FLINT internally (finite fields, modular polynomials), so the Sage
  scripts are not independent of those libraries. `check_equations.py` uses neither.
- The `.sage` scripts load `shortiso.sage` from the current directory.
