# The compact signer's good-degree loop, 2026-12-07 (SECENG-2852)

Branch `agent/dim4-fast-sign`, from `agent/dim4-two-point` at 64599ac.
Machine and protocol as in `../2026-12-07-one-half/timing/`: one pinned
core (CPU 13), `rdtsc`, megacycles (Mc).

## 1. Where the time goes (before any change to the loop)

`profile-before/` is `sign_profile` (feature `instrument`) on the signing
stream of `paper` (same key, messages and randomness, so the same
signatures; the sample counts equal those of the morning's session record
line for line). The signer's code was only bracketed with timers, and
`sample_from_ball` split into the three steps it already performed
(`ball_sampler`, `draw`, `element`), called once per sample as before.

Megacycles per sample, level I / III / V:

| stage | I | III | V |
|---|---|---|---|
| Gram matrix of the response lattice | 0.012 | 0.014 | 0.020 |
| dual lattice reduction and parallelogram | 3.182 | 4.577 | 7.271 |
| drawing the coordinates (about 10 attempts per sample) | 0.024 | 0.026 | 0.027 |
| coefficient vector, norm, ball test (same attempts) | 0.066 | 0.106 | 0.127 |
| building the quaternion | 0.021 | 0.031 | 0.040 |
| parity, mod 4, range | 0.0003 | 0.0004 | 0.0004 |
| goodness test of 2^e - q (half of the samples reach it) | 0.012 | 0.021 | 0.025 |
| norm equation and gluing bound (good degrees only) | 0.0004 | 0.0005 | 0.0004 |
| the loop | 3.322 | 4.782 | 7.516 |

* The ticket's 3.3 Mc per rejected sample at level I is confirmed: 3.322
  from the loop's own timer, 3.320 from the least squares of the signing
  time on the sample count (38.7 Mc at zero samples).
* 95.8, 95.7 and 96.7 percent of it is `bound_parallelogram`: the dual
  lattice reduction of the response lattice, which depends on the
  commitment alone and was redone for every sample.
* Samples per signature: mean 108.94, median 95 at level I (Table 7);
  181.8 and 159 at level III, 282.2 and 196.5 at level V (52 signatures).
  Half of the samples have q odd and 3 mod 4 and reach the goodness test.
* The goodness test is the verifier's `is_good_degree`: trial division by
  the first forty primes, then Miller-Rabin base by base, leaving at the
  first base that fails. It already has the shape "trial division, one
  round, the full test for survivors"; it is 0.4 percent of the loop.

## 2. What changed (512b520)

The response lattice is reduced once per commitment
(`quat::lattice::BallSampler`): the Gram matrix, the dual reduction, the
parallelogram, and the Gram form carried to the parallelogram's
coordinates. A sample is then the same attempts on the same randomness as
before (four `rand_interval` draws each), with the norm read from that
form; the quaternion is built for the accepted sample only. The tests on
q, their order and the verifier's `is_good_degree` are untouched, and so
are the 4096-sample budget, the 64-commitment limit and the verifier.

## 3. The same signer

* `crates/sqisign-rs/tests/response_loop.rs` (features `compact`,
  `reference-loop`): old loop against new on the same key, message and
  randomness. Level I 1000 messages under 10 keys, levels III and V 200
  each under 8 keys: every signature identical in bytes, lattice samples,
  goodness tests and restarts, and verified. With a budget of 8 samples per
  commitment, 100, 40 and 40 more, through 1544, 742 and 972 abandoned
  commitments: identical again.
* Full suite (`cargo test --release --workspace --features
  sqisign-rs/compact,sqisign-verify/compact`): 172 passed, 0 failed, 3
  ignored, as before the change. The level I vectors regenerate byte for
  byte; the SQIsignHD library accepts the accepted set and rejects the
  tampered one (`sqisignhd-harness/round3/ci_check.sh`).
* Sample counts: the session's stream gives mean 108.94 and median 95 at
  level I, line for line those of Table 7. Over the test's 1000 signatures
  the mean is 106.73 and the median 74: the count is close to geometric,
  whose median is 0.69 of its mean, and Table 7's 95 is the median of 100
  draws of it.

## 4. Measurement (`timing/`)

`PAPER_FEATURES=reference-loop`, three passes, each after the averaged
quiet rule, CPU 13, head 512b520. `dim4-<level>-sign-reference` is the old
loop on the messages and randomness of `dim4-<level>-sign`, in the same
binary. Megacycles, session values of `timing/table.md`; min and max over
the runs (100 at level I, 52 at III and V), median of the three passes.

| | I | III | V |
|---|---|---|---|
| compact sign, before: median (min, max) | 356.31 (45.07, 1522.85) | 901.82 (102.83, 3580.10) | 1707.30 (399.09, 10379.87) |
| compact sign, after: median (min, max) | 46.30 (38.64, 71.12) | 142.50 (102.75, 313.87) | 285.24 (252.97, 442.18) |
| dimension-2 sign | 98.90 | 375.32 | 768.98 |
| C reference sign | 91.88 | 308.18 | 676.50 |
| compact over dimension 2, before | 3.60 | 2.40 | 2.22 |
| compact over dimension 2, after | 0.468 | 0.380 | 0.371 |
| compact over the C reference, after | 0.504 | 0.462 | 0.422 |
| per rejected sample, before | 3.34 | 4.87 | 7.44 |
| per rejected sample, after | 0.056 | 0.073 | 0.083 |
| compact keygen (morning session: 35.15, 125.59, 248.72) | 35.10 | 125.65 | 251.13 |

Per rejected sample: before, the least squares of the signing time on the
sample count over the session's rows; after, the sum of the per-sample
stages of `profile-after/` (draws, norm, parity, goodness test). The least
squares after the change gives 0.058 at level I and is not usable at
levels III and V, where 52 signatures leave the slope inside the spread of
the commitment isogeny. `profile-reference/` is the old loop by stage on
the same core (3.31, 4.83, 7.35 per sample).

## 5. The fixed cost (`profile-after/`, level I medians, megacycles)

| compact signer | 46.6 | dimension-2 signer | 99.6 |
|---|---|---|---|
| commitment ideal | 1.5 | commitment (ideal and isogeny) | 26.0 |
| commitment isogeny | 24.7 | challenge | 0.2 |
| hinted basis of E_com, change of basis by Tate pairings | 6.3 | response quaternion | 7.1 |
| challenge | 0.1 | auxiliary ideal, its isogeny, response on the image basis | 41.4 |
| intersection, small equivalent, response lattice | 3.8 | basis doublings, kernel scalars, dimension-2 chain | 10.5 |
| good-degree loop | 8.9 | two canonical bases with hints, change of basis matrices | 10.5 |
| action matrix, scalars, encoding | 0.2 | | |

The compact signer does not compute the auxiliary isogeny (41.4), the
dimension-2 chain (10.5) or the bases and matrices on the challenge and
auxiliary curves (10.5). It computes instead one hinted basis and one
change of basis on the commitment curve (6.3), the action matrix of the
response (0.2), and the loop: 8.9, of which 3.2 is the one lattice
reduction the dimension-2 signer also performs, 2.5 the draws, 2.2 the
norms and 1.3 the goodness tests.

Avoidable, not done here (level I estimates):

* The norm of an attempt in machine words instead of `Ibz` (2000 cycles
  for about twenty products of values under 192 bits; about 350 expected):
  1.8 Mc per signature, 4 percent.
* The arithmetic of `rand_interval` on the same bytes (the reduction
  modulo the interval is a full division): about 1.2 Mc, 2.5 percent.
* The commitment (ideal, isogeny, basis, change of basis: 32.5 Mc, 70
  percent) does not depend on the message and can be computed ahead; the
  message-dependent part is 14 Mc. This moves time, it does not remove it.

Not possible without changing what is sampled or accepted:

* A sample takes about 10.2 attempts because the parallelogram of the
  reduced dual basis is about ten times the ball. A tighter sampler would
  draw the same uniform law with other calls to the randomness, so other
  signatures for the same seed.
* A signer-side trial division deeper than the verifier's forty primes
  would reject a composite 2^e - q that has a prime factor above 173 and
  passes the forty Miller-Rabin rounds; the current signer accepts such a
  value. None is known, but the accepted set would not be the same by
  construction. The whole goodness stage is 1.3 Mc per signature, and the
  verifier's test already leaves at the first failing round.
