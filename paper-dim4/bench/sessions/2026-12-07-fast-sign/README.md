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
