# The verifier with one half-chain, 2026-12-07

`HalfChains::One` came from pbarreto-crypto/sqisign-rs main at 4324b60 as
commits 98c9c73 and 3f68971 on `agent/dim4-two-point`, on top of
`paper-dim4-2026-11-r1`. This directory holds the review counts, the test
logs and the timing session. Harness: `paper-dim4/bench/src/half_chains.rs`
on the inputs of `tamper.rs`, which are the inputs of the session of
2026-11-16.

## Review

- `tampered/level{1,3,5}.txt`: 20, 8 and 4 signatures, the classes and
  seeds of 2026-11-16. 159 258 tampered inputs, 476 277 runs (an input in
  one kernel mode, in both verifiers): the same verdict and the same reason
  in every run. 222 runs accept, the same 222 as on 2026-11-16 (the full
  negation and the top bit of `a` or `b`).
- The relation between the half-chains: in the 50 190 tampered runs whose
  two half-chains are computable, 5 568 711 codomain null points of the
  second half-chain, every one projectively `VARPI` of the first's; on the
  honest signatures 10 266 of 10 266 in 96 runs. No counterexample. The
  middle test on one codomain gives what the comparison of two gives in
  all 50 190 runs (true in 222). The fall-back flags of the two half-chains
  never differ.
- The image: where the middle test holds (74 tampered inputs, 32 honest)
  the image computed with one half-chain has the four components of the
  image computed with two, up to sign. Where the middle test fails, neither
  verifier computes the image; computed anyway, the two are different
  vectors (the same components in 1 112 of 66 624, all in the top-bit
  classes). The image path of the one-half verifier is therefore the
  two-half one only on inputs that pass the middle test, which is where
  both use it.
- The first starting matrix: equal to `M1` of
  `starting_two_symplectic_matrices` on 1 468 triples from good degrees at
  the three levels (`v2(a2)` up to 48), never `None`. On triples that break
  the norm equation, which the verifier cannot form, they differ in 3 of 5
  kinds of change (`tests/half_chains.rs` prints the counts).
- `HalfChains::Two`: the one change on its path is the test of the option
  at the head of `self_derived_check`. `zero_trace` on this code gives the
  three before-and-after records of 2026-11-16 byte for byte.

## Tests

`tests/named.txt` (one_half, two_point, compact_rejections),
`tests/full-suite.txt` (172 passed, 0 failed, 3 ignored over the workspace
with the compact features, the known-answer vectors of the three levels
among them), `tests/sqisignhd-lib.txt` (SQISignHD-lib master 0287566 with
passagemath 10.8.13: the five vectors accepted, the five tampered ones
rejected; the vectors written by the current code are the checked-in ones
byte for byte).

## Timing

`timing/`: `paper_session.sh` at f563aa4, three passes, CPU 13 with its
sibling 29 idle, release, fat LTO, no target-cpu, rustc 1.100.0 (0ef1bc386
2026-11-09), the toolchain of the clean session `2026-11-15-68a0017`. The C
reference is the-sqisign at `nist-v3` (6d01770) rebuilt today; its three
binaries have the hashes of the clean session. Steal 0 in every sample
(`vmstat.log` has the lines of two loggers, the first attempt's and the
resumed session's, 08:51Z to 10:12Z; the passes ran 08:52Z to 09:38Z).
The strict quiet rule was not met in 30 minutes (idle sessions of other
agents hold the load near 0.10); the three passes ran under the averaged
rule (1-minute and 5-minute load under 0.10), as passes 2 and 3 of the
clean session did. The heap binary ran without the wait (`commands.txt`).

Against the clean session: the verification rows of dimension 2 and of the
C reference reproduce within 1.01 percent (the C key generation rows at
levels III and V are lower by 3.9 and 3.0 percent; they moved as much
between that session's own passes). The dimension-4 verification rows are
lower by up to 3.02 percent (level I: 1.83, 2.72, 3.02; level III: 1.31,
2.10, 2.12; level V: 0.35, 0.90, 0.85). That is the movement of the fixes
of 2026-11-16, measured then: against that day's pass the same rows are
within 0.1 percent at level I. More than 1.5 percent, so every number
below is from this session.

Megacycles (milliseconds), and the multiple of the dimension-2 verifier of
the same session (11.15, 29.72, 79.76 megacycles):

| level | four points, two half-chains | two points, two | four points, one half-chain | two points, one |
|---|---:|---:|---:|---:|
| I | 75.14 (26.84), 6.74 | 46.74 (16.69), 4.19 | 43.15 (15.41), 3.87 | 29.01 (10.36), 2.60 |
| III | 192.07 (68.60), 6.46 | 117.54 (41.98), 3.95 | 110.53 (39.48), 3.72 | 73.46 (26.24), 2.47 |
| V | 480.57 (171.63), 6.03 | 288.96 (103.20), 3.62 | 275.13 (98.26), 3.45 | 179.46 (64.09), 2.25 |

| level | one over two half-chains, two points | the same, four points | peak heap in KiB: four, two, four with one, two with one | heap ratio, two points |
|---|---:|---:|---|---:|
| I | 0.621 | 0.574 | 1655, 1631, 902, 878 | 0.539 |
| III | 0.625 | 0.575 | 3443, 3379, 1887, 1823 | 0.540 |
| V | 0.621 | 0.573 | 6160, 6072, 3350, 3262 | 0.537 |

The heap rows of the existing modes are those of the clean session to the
byte.
