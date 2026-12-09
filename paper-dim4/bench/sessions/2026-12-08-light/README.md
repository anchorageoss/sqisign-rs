# Session of 2026-12-08: the lighter verifier

Review and measurement of two commits by Paulo Barreto, cherry-picked onto
`agent/dim4-light` (from main at 3ec7ce3):

Two things to know before reading the figures. The quiet bound of the timing
sessions was a load average of **0.90, not the 0.10** of the earlier
sessions (section 1). And in the two `machine.txt` files the names in the
list of busiest processes were removed after the capture and **cannot be
restored**: the lists were overwritten in place and no other copy was kept
(section 4).

The commit hashes below are those of the branch as it was measured. On
2026-12-09 the branch was rebased on main at b87aaa5 (the explicit
two-squares entry had been merged), section 5 has the new hashes and what
was run again.

- 372b13b "Lighter dim4 verification": `HdVerifyOptions::light`. The
  computations outside the chain are reorganised (challenge recovery from
  the three-point ladder's final state, kernel generators from two columns,
  orbit products and x-only ladders in the image check). For every path,
  with or without the option: the Weil pairing kept as a fraction and
  normalisations with one inversion (11 inversions fewer).
- 8e2c45d "3-row benchmarks": `HdVerifyOptions::skip_primality`. The forty
  Miller-Rabin rounds on `2^e - q` are left out; the verifier accepts when
  the two-squares routine succeeds.

Both options are off by default. The cargo feature `divstep-inv`
(Bernstein-Yang inversion for every `Fp::inv`) is off by default.

The three verifiers below all take two kernel points with the check at the
gluing and one half-chain: **published** (both options off), **light**, and
**light-noprime** (`light` and `skip_primality`).

## 1. Timing

Two sessions of `paper_session.sh` on the same machine as the earlier
sessions (n2-standard-32, CPU 13 pinned, its sibling 29 and CPU 13 cleared
of every other process, language servers stopped, cron stopped), three
passes each, the same signatures for every row of a level. Megacycles,
median of the three passes. `tables.md` has the passes; `tables.tex` has the
tables ready to paste.

**Load bound: 0.90.** The earlier sessions started a pass only under a
1-minute load average of 0.10; these two did not. With nothing of the
session running, the load average stayed between 0.5 and 0.7 all evening
(short wake-ups of idle processes on the other cores; `vmstat` shows 99 to
100 percent idle), two waits of thirty minutes under 0.10 ended without a
pass, and the passes then started under a bound of 0.90 with the same
averaged rule (`commands.txt`, and the first lines of `timing/session.log`).
The figures are therefore from a machine less quiet than that of the earlier
sessions, and what was running on the other cores is not on record by name
(section 4). The Rust verification rows of the three passes agree
within 0.6 percent, and the binary built at main gives the figures of the
session of the night before (29.06 / 73.48 / 180.01 there).

### 1.1 Session 1: the default build

`timing/`, bench built with `--features uncompressed` at d27a964. The row
"main" is the bench binary built at main (3ec7ce3) before the two commits,
run in every pass after the session's own binary on the same core.

| verification, megacycles | I | III | V |
|---|---:|---:|---:|
| SQIsign C reference with assembly | 11.00 | 28.92 | 74.97 |
| dimension 2, Rust | 11.12 | 29.78 | 79.74 |
| dimension 4, main before the two commits | 29.00 | 73.68 | 179.94 |
| dimension 4, as published | 28.79 | 72.96 | 178.45 |
| dimension 4, light | 26.11 | 66.33 | 161.76 |
| dimension 4, light-noprime | 25.17 | 64.03 | 157.96 |
| as published against main, percent | -0.71 | -0.98 | -0.83 |
| saving of light, percent of as published | 9.3 | 9.1 | 9.3 |
| saving of light-noprime, percent of as published | 12.6 | 12.2 | 11.5 |
| over dimension 2: as published | 2.59 | 2.45 | 2.24 |
| over dimension 2: light | 2.35 | 2.23 | 2.03 |
| over dimension 2: light-noprime | 2.26 | 2.15 | 1.98 |
| over C: as published | 2.62 | 2.52 | 2.38 |
| over C: light | 2.37 | 2.29 | 2.16 |
| over C: light-noprime | 2.29 | 2.21 | 2.11 |

- With both options off the branch is 0.7 to 1.0 percent faster than main,
  the 11 inversions removed for every path. Expected, and inside the 1
  percent of the review.
- Paulo reports 16 / 17 / 16 percent on his machine and a ratio to
  dimension 2 from 2.67 / 2.42 / 2.24 to 2.26 / 2.08 / 1.90. Here the saving
  with both options is 12.6 / 12.2 / 11.5 percent of the verifier as
  published (13.2 / 13.1 / 12.2 percent of main), and the ratio goes from
  2.59 / 2.45 / 2.24 to 2.26 / 2.15 / 1.98. The ratios before agree with
  his; the saving here is about four points smaller. Change by change the
  two machines agree (1.2), so the difference is in the totals and this
  session does not explain it.
- The uncompressed entry takes the two options (`uncompressed_rows.rs`):
  parsed, 26.20 / 66.45 / 162.06 as published, 25.01 / 63.36 / 154.45 with
  `light`, 24.08 / 60.93 / 150.76 with both; a saving of 4.5 / 4.7 / 4.7 and
  8.1 / 8.3 / 7.0 percent, smaller than for the compact format. From bytes:
  26.29 / 66.76 / 162.76, 25.10 / 63.64 / 155.09, 24.16 / 61.23 / 151.22.
- Rows outside this comparison that moved by more than 1.5 percent between
  passes 1 and 2 (the session takes the median of three): the C reference's
  key generation at level I and signing at level III, and compact key
  generation and signing at level I.

### 1.2 Stage profile and each change on its own

From the stage files of the same session
(`dim4-<level>-stages-compact[-light|-light-noprime].csv`), megacycles, as
published / light:

| stage | I | III | V |
|---|---|---|---|
| challenge hash and isogeny | 2.15 / 1.97 | 5.69 / 5.27 | 14.40 / 13.33 |
| basis of `E_com` | 0.97 / 0.97 | 2.52 / 2.52 | 5.96 / 5.97 |
| basis of `E_chl`, hints | 2.17 / 0.87 | 5.52 / 2.33 | 13.57 / 5.56 |
| `R1`, `R2` rebuilt | 1.43 / 1.43 | 3.64 / 3.64 | 8.91 / 8.91 |
| test on `q` | 0.94 / 0.94 | 2.39 / 2.39 | 3.74 / 3.74 |
| two squares | 0.04 / 0.04 | 0.09 / 0.09 | 0.12 / 0.12 |
| kernel setup | 2.29 / 1.76 | 5.82 / 4.47 | 13.76 / 10.44 |
| dimension-4 chain | 15.29 / 15.27 | 38.73 / 38.76 | 97.09 / 97.02 |
| final checks | 3.41 / 2.77 | 8.46 / 6.76 | 20.81 / 16.59 |
| not attributed | 0.09 / 0.09 | 0.20 / 0.20 | 0.42 / 0.41 |
| total of the profiled call | 28.83 / 26.14 | 73.10 / 66.46 | 178.77 / 162.12 |

With `skip_primality` the test on `q` is 0.00 and nothing else moves. The
chain itself is untouched by both options.

Each change by the sub-slots it touches, megacycles saved:

| change | I | III | V |
|---|---:|---:|---:|
| challenge recovery from the ladder's final state (sub-slots 0 to 5) | 1.48 | 3.62 | 9.04 |
| kernel generators from two columns (14) | 0.52 | 1.37 | 3.33 |
| orbit products in the dual steps of the image check (20) | 0.21 | 0.60 | 1.60 |
| x-only ladders for `[a1]P` and `[a2]P` (21) | 0.43 | 1.10 | 2.59 |
| the primality test left out (17) | 0.94 | 2.39 | 3.74 |
| the whole call, as published to light | 2.69 | 6.64 | 16.65 |
| the whole call, as published to light-noprime | 3.60 | 9.15 | 20.65 |

Paulo reports 1.0, 0.66, 0.37 and 0.4 of 20 megacycles at level I: 5.0,
3.3, 1.9 and 2.0 percent of his total, 12.2 percent together. His commits
do not name the four; read as the challenge recovery, the primality test,
the kernel generators and the image check (its two parts together), they
are 5.1, 3.3, 1.8 and 2.2 percent of 28.8 here, 12.4 percent together. The
changes cost the same share on both machines.

### 1.3 Session 2: the bench built with `divstep-inv`

`timing-divstep/`, a separate session, bench built with `--features
"uncompressed divstep-inv"` at the same commit, right after session 1.
Every `Fp::inv` in the binary is the division-step inversion, dimension 2
included; the C reference is the same binary as in session 1. No baseline
binary. The rows of this table are not to be set against those of 1.1.

| verification, megacycles | I | III | V |
|---|---:|---:|---:|
| SQIsign C reference with assembly | 10.95 | 28.89 | 74.66 |
| dimension 2, Rust | 11.13 | 29.62 | 79.33 |
| dimension 4, as published | 28.56 | 71.48 | 174.45 |
| dimension 4, light | 25.92 | 64.70 | 157.77 |
| dimension 4, light-noprime | 24.96 | 62.46 | 154.24 |
| saving of light, percent of as published | 9.2 | 9.5 | 9.6 |
| saving of light-noprime, percent of as published | 12.6 | 12.6 | 11.6 |
| over dimension 2: as published | 2.57 | 2.41 | 2.20 |
| over dimension 2: light | 2.33 | 2.18 | 1.99 |
| over dimension 2: light-noprime | 2.24 | 2.11 | 1.94 |
| over C: as published | 2.61 | 2.47 | 2.34 |
| over C: light | 2.37 | 2.24 | 2.11 |
| over C: light-noprime | 2.28 | 2.16 | 2.07 |

The uncompressed entry in this session, parsed: 25.99 / 65.06 / 158.51,
24.85 / 61.98 / 150.69, 23.88 / 59.59 / 147.26.

## 2. Verdict of the review

Items 1, 2 and 4 pass. Item 3 is answered in 3.3. One finding outside the
three: the division-step inversion behind `divstep-inv` is not constant
time as compiled (3.5). The feature stays off.

## 3. Review

### 3.1 With both options off, nothing moves

- Verdicts: the unchanged harness `zero_trace` (the campaign of 2026-11-16)
  built at main and on the branch, 3 / 2 / 1 signatures at levels I / III /
  V: the records are identical byte for byte (`review/options-off/`,
  `sha256.txt`).
- Known-answer vectors: the compact vectors regenerated on the branch are
  identical to the committed files (`git diff` empty), and the round-3 KAT
  passes on both backends.
- Tests: 103 passed, 0 failed, 3 ignored at main and 104 / 0 / 3 on the branch;
  with `--features compact` 166 / 0 / 3 and 173 / 0 / 3; KAT 3 / 0 / 0 on
  both. The seven more are the three of `tests/light.rs` and four unit
  tests added in 7036dde; every test of main is still there
  (`review/tests.txt`, with the lint, `no_std` and documentation checks).
- Timing: the row "as published" against the binary built at main, in the
  same passes, is in section 1.

### 3.2 The three verifiers agree

`light_equal` gives every input to the three verifiers and compares verdict
and reason (`review/equality.md`, records in `review/equality/records/`):

| | I | III | V |
|---|---:|---:|---:|
| honest signatures, accepted by each of the three | 1000 of 1000 | 200 of 200 | 200 of 200 |
| signatures tampered with | 20 | 20 | 20 |
| tampered inputs | 79,472 | 119,944 | 156,598 |
| of them every single bit of the signature | 22,240 | 33,920 | 44,480 |
| runs (three verifiers; undecodable inputs once) | 237,654 | 358,308 | 469,101 |
| inputs on which two verifiers differ, verdict or reason | 0 | 0 | 0 |
| accepted inputs, per verifier | 47 / 47 / 47 | 47 / 47 / 47 | 44 / 44 / 44 |
| runs with an all-zero vector at a site | 0 | 0 | 0 |

The tampered inputs are those of `tamper.rs`, the campaign of 2026-11-16,
all of it, at 20 signatures per level; the class `sig-bit` is every single
bit of each of the 20 signatures. The accepted inputs are the two
malleabilities the paper states and nothing else: the negation of the three
scalars (20 of 20 per level), and the top bit of `a` or `b`, alone, with
other top bits, or reached as a bit of the signature bytes (bits 912 and
1001, 1405 and 1539, 1856 and 2031). No theta vector, null point, Kummer
point or Jacobian triple was all zero at any of the 28 sites in any run;
the record has the sites' visit counts, so the zero is that of counters
that ran.

Paulo's test list, at the branch head: 26 passed, 0 failed with `--features
compact`; 26 passed, 0 failed with `compact sqisign-verify/divstep-inv`;
`cargo test --release -p sqisign-kat --features sqisign-verify/divstep-inv`:
6 passed, 0 failed.

### 3.3 The primality change (`skip_primality` only)

**The routine.** `sum_of_two_squares(n)` (`crates/verify/src/hd/kani.rs`)
requires `n = 1 mod 4`; takes `b`, the least integer in `2..1000` with
Jacobi symbol `(b/n) = -1`, and rejects when there is none; computes
`t = b^((n-1)/4) mod n` and rejects unless `t^2 = -1 mod n`; sets
`x0 = min(t, n - t)`; runs the Euclidean algorithm on `(n, x0)` to the first
remainder `r <= floor(sqrt(n))`; rejects unless `n - r^2` is a perfect
square `s^2`; returns `(r, s)` with the odd one first.

**The accepted set.** Published: `q < 2^e`, `n = 2^e - q = 1 mod 4`, `n`
passes trial division and Miller-Rabin to the first forty primes, and the
routine succeeds. With `skip_primality`: `q < 2^e`, `n = 1 mod 4`, and the
routine succeeds. Once `t^2 = -1` holds the descent cannot fail (the lattice
of `(x, y)` with `x = x0 y mod n` has determinant `n` and the form
`x^2 + y^2` on it has class number one, so the first remainder below
`sqrt(n)` is one of the two squares), so the routine succeeds exactly when
`b` exists and `b^((n-1)/2) = -1 mod n`. For a prime `n = 1 mod 4` that
always holds. So:

- every `n` accepted before is accepted now, with the same `(a1, a2)`;
- the `n` accepted now and not before are exactly the composite
  `n = 1 mod 4` with `b^((n-1)/2) = -1 mod n` for their own base `b`: the
  Euler-Jacobi pseudoprimes to the least base of Jacobi symbol `-1`, with
  the value `-1`. They are strong pseudoprimes to that base, and every prime
  factor is `1 mod 4`.

The reason of a rejection changes in one more case, never met: a prime `n`
with no base below 1000 is `NormEquation` when published and `DegreeNotGood`
with `skip_primality`; and every composite the routine refuses is
`DegreeNotGood` in both.

**Random composites.** `light_checks primality --count 1000000`, at the
size of each level (`review/primality/random-composites.txt`): of 10^6
random composite `n = 1 mod 4` of 174 / 264 / 346 bits the routine accepts
0 / 0 / 0. All were refused at `t^2 != -1`; none lacked a base, none had a
root of `-1` without two squares. The 16,826 / 11,206 / 8,357 probable
primes met on the way were all accepted.

**A composite built on purpose.** Found in 2.5 seconds
(`review/primality/find_psp.py`, `find_psp-level-I.txt`). Take primes `p`
and `p' = c(p - 1) + 1` with `c` even and `p = 5 mod 8`, and `n = p p'`.
Then `n - 1 = (p - 1)(p' + c)`, `v2(n - 1) = 2`, and
`b^((n-1)/2) = -1 mod n` holds when `b` is a non-residue modulo `p` and
`b^((p-1)/2) = -1 mod p'`. With `c = 2` about one pair of primes in four
qualifies (793 of 1,693 pairs in a 40 second run), but then `2^e - n` is
divisible by 3 for even `e`; with `c = 6` and `p = 2 mod 3` about one pair
in twelve qualifies (42 of 261) and `2^e - n` can be prime. The one kept:

    p  = 15464198922097852498170941
    n  = p (6p - 5) = 1434848689813274298464818246754502377581240250098181   (170 bits)
    b  = 2
    a1 = 32726600406950986176899759
    a2 = 19074022009451227547407990
    q  = 2^174 - n = 22510394136216239113384354052469078616461558534020603   (prime)

In Rust (`chosen-n.txt`): `is_probable_prime(n)` false,
`sum_of_two_squares(n) = (a1, a2)`, `is_good_degree(174, q)` false,
`is_admissible_degree(174, q)` true.

**The chain on that sum.** The explicit entry of pull request 38
(`hd_verify_explicit`, branch `agent/hd-explicit-squares` at 9c579ad) takes
`a1`, `a2` and the image points directly. An isogeny of degree `q` was
built with the ideal-to-isogeny layer and given to it with the squares
above (`composite_sum_test.rs`, appended to `tests/hd_explicit.rs` for one
run and not committed there): accepted in 12 runs over the 6 option sets,
and in the run with the third component compared. The dimension-4 chain
works on a composite sum.

**The paragraph for the paper.**

> The verifier reads `q` from the signature and requires `q < 2^e` and
> `n = 2^e - q = 1 mod 4`. It then computes `a1`, `a2` with
> `a1^2 + a2^2 = n` by a fixed procedure: `b` is the least integer `b >= 2`
> with Jacobi symbol `(b/n) = -1`, and the signature is rejected if there is
> none below 1000; `t = b^((n-1)/4) mod n`, and the signature is rejected
> unless `t^2 = -1 mod n`; `x0 = min(t, n - t)`; the Euclidean algorithm on
> `(n, x0)` is run to the first remainder `r <= floor(sqrt(n))`; `a1` and
> `a2` are `r` and `sqrt(n - r^2)`, the odd one first. The verifier does not
> test `n` for primality, and the chain does not need it: the endomorphism
> `F` built from `a1`, `a2` and the response isogeny `phi` of degree `q`
> satisfies `F~ F = [a1^2 + a2^2 + q] = [2^e]` whatever the factorisation of
> `n`, and `gcd(q, n) = 1` because `q` is odd, so the kernel of `F` is the
> one the verifier writes down from the images of the torsion basis, and the
> final comparisons hold exactly when the points received are images under
> an isogeny of degree `q`. Primality of `n` is a property of the honest
> signer's output: the signer keeps a response only when `2^e - q` is prime,
> where the two squares are unique up to order and sign and any non-residue
> yields them. For a composite `n` the procedure succeeds only when `n` is
> an Euler pseudoprime to its own base `b` with `b^((n-1)/2) = -1`. Such
> `n` exist (for instance `n = p(6p - 5)` with suitable primes `p` and
> `6p - 5`), and they have more than one representation as a sum of two
> squares, one for each pair of square roots of `-1`, so the pair computed
> depends on the base, and with it the kernel and the valuation of `a2` that
> the gluing bound tests. Two verifiers therefore agree on every input only
> if the rule for `b`, the bound 1000, the choice of `x0` and the stopping
> rule are part of the specification, as stated here. None of 10^6 random
> composite `n = 1 mod 4` of each level's size passes the procedure, and a
> signer that follows the specification never emits one.

Not for the paper: an honest signer cannot steer `q` onto such an `n`
either. The response lattice has about `2^22` norms below `2^174` to choose
from, against a density of about `2^-87` for the family above.

### 3.4 Zero denominators and zero coordinates

Read against the hardening of 2026-11-16 and tested (unit tests added on
the branch in 7036dde):

- The pairing as a fraction. `weil` still returns `den^-1 num`.
  `dlog_base_i` returns `None` on a zero denominator and on a zero
  numerator; `ratio_eq` treats a fraction with a zero part as zero and
  never equal to a value; the setup rejects with `CanonicalCom` on a zero
  denominator and on a zero numerator before `e4` is used; the pairing
  order check (`PairingOrder`) follows. Tests:
  `dlog_refuses_a_zero_denominator_and_a_zero_numerator`,
  `ratio_eq_keeps_zero_apart_from_every_value`.
- The ladders. `ladder3pt_state` refuses a zero coordinate in the
  difference point and an unnormalised `A24`; the light challenge recovery
  rejects any image with a zero coordinate before it normalises. Test:
  `ladder_state_refuses_a_zero_coordinate_in_the_difference`. The x-only
  lifts `(X Z : 1 : Z)` with `Z = 0` are refused by `x_eq` (existing test
  `x_eq_rejects_z_zero_on_either_side`). `eval_f2_dual` returns `None` on
  any zero coordinate of the codomain null before the orbit products are
  inverted.
- The campaign of 3.2 is the empirical part: no all-zero vector in
  1,065,063 runs, a third of them with `light` and a third with both
  options.

### 3.5 `divstep-inv`

One line: it is tested for correctness (Paulo's list and the KAT pass with
it, agreement with the exponentiation on 10^6 elements per level, the step
count against Theorem 11.2) and it is not constant time as compiled; before
it could be on it needs the branch below removed, a constant-time review of
the compiled code on every target (the 128-bit products on 32-bit targets
too), the suites and the KAT with the feature in CI, and a decision on its
scope.

- Step count (`review/inversion/inversion-agreement.txt`, unit test
  `steps_reach_the_bound_of_theorem_11_2`). Theorem 11.2 of Bernstein and
  Yang asks for `floor((49 d + 57) / 17)` steps: 943 / 1458 / 1931 for
  primes of 326 / 505 / 669 bits. The code counts `d` in whole bytes (328 /
  512 / 672) and rounds up to batches of 62: 16 / 24 / 32 batches, 992 /
  1488 / 1984 steps. `eta = -delta` starts at `-1` (`delta = 1`). The input
  is `self.encode()`, the canonical integer below `p`, before the loop.
- Agreement: on 10^6 random elements per level the two inversions differ on
  none, and on 0, 1 and `p - 1` they agree. For 0 both return 0.
- dudect: `paper-dim4/ct`, Welch's t between one fixed element and random
  elements, 100,000 samples a bench, CPU 13, three runs
  (`review/inversion/dudect-run<k>.txt`, on the cleared machine;
  `dudect-pieces-run<k>.txt` with the pieces timed apart). `|t|` above
  about 4.5 is a detected difference. The harness detects one in the
  division-step inversion at every level:

  | bench, max t over three runs | I | III | V |
  |---|---|---|---|
  | division steps, fixed generic element | -25.8, -25.4, -23.5 | -13.6, -34.3, -21.2 | +13.4, -20.0, +28.0 |
  | division steps, fixed 1 | -46.3, -45.2, -46.0 | -27.4, -31.4, -29.1 | -17.0, +19.2, +26.1 |
  | division steps, fixed 0 | -46.6, -44.4, -46.2 | -28.7, -10.5, -30.7 | -13.9, -31.0, +25.5 |
  | exponentiation, fixed generic element | +1.7, -1.8, -1.4 | -1.2, -2.9, +3.2 | +2.5, +1.6, +2.4 |

  The positive control (an early-exit comparison) gives t near +590. The
  pieces: `inv_mod` on canonical bytes alone shows the difference (`|t|` 13
  to 47), the encoding and decoding around it do not (`|t|` below 2.5). The
  cause is in the compiled code (rustc 1.100, x86-64): the 62-step loop is
  branch-free, but the last conditional addition of the modulus in the final
  normalisation, written with the mask `d[n - 1] >> 63`, is compiled to a
  branch on that sign (`jns` over the loop). The sign depends on the value
  inverted. With the three masks of the normalisation passed through
  `core::hint::black_box` (`normalisation-masks.patch`, tried on a working
  copy during the session and committed afterwards, section 5) the branch is
  gone and every division-step
  bench gives `|t|` below 2.9 in three runs (`dudect-masked-run<k>.txt`),
  as the exponentiation does. So: as committed, the division-step inversion
  leaks the sign of an intermediate value through a branch; the patch
  removes what this harness sees. A small `|t|` is evidence for this
  machine, this compiler, these input classes and this number of samples.
  It is not a proof, and `black_box` is a hint to the compiler, not a
  guarantee.
- Scope: `Fp::inv` switches on the feature for the whole crate, so it
  changes the inversions of dimension-2 verification, key generation and
  signing as well as those of the dimension-4 verifier, and a cargo feature
  is unified over a build: one dependent that turns it on turns it on for
  every user of the crate. In the verifiers the operands are public and the
  step count is fixed, so the worst case of the finding above is a timing
  that depends on public data. In signing the operands are secret, and
  there the branch is a leak. The feature should not stay crate-wide in
  this form. The inversion can stay as `Fp::inv_divsteps`, called by name
  where the dimension-4 verifier wants it (behind an option or a feature of
  `hd` only), with `Fp::inv` left on the exponentiation everywhere else
  until the division steps have a constant-time review of the compiled
  code on each target and a signing measurement. It stays off.

## 4. Record

- `timing/`, `timing-divstep/`: the two sessions as `paper_session.sh`
  wrote them (`session.log`, `machine.txt`, `binaries.sha256`, the passes'
  raw files, `numbers.json`, `table.md`). `timing/pass<n>/baseline/` is the
  binary built at main. The first lines of `timing/session.log` are the
  two waits under the bound 0.10 that did not end.
- What is missing from the record: in `timing/machine.txt` and
  `timing-divstep/machine.txt`, under "busiest processes", the column
  COMMAND reads `-` on every line. `paper_session.sh` wrote the process
  names there; they were replaced by `-` in place before the folder was
  committed, the files as captured were not kept anywhere (not in git, not
  outside it), and the names cannot be restored. The CPU share and the core
  of each process are as captured. So the record does not say what the
  busiest processes of those two sessions were.
- `commands.txt`: how the machine was quieted and the sessions started.
- `tables.md`, `tables.tex`, `numbers-light.json`: written by
  `light_report.py`; `tables.tex` has the before and after table, the stage
  profile and, apart, the table of the `divstep-inv` session.
- `review/`: `tests.txt`, `equality.md` with the records, `options-off/`,
  `primality/`, `inversion/` (the agreement run, the dudect runs and the
  patch that was tried).
- Harnesses, on the branch: `paper-dim4/bench/src/light_equal.rs` with
  `light_equal_report.py`, `src/light_checks.rs`, `paper-dim4/ct/` (dudect,
  a crate of its own), `light_report.py`.

## 5. After the rebase (2026-12-09)

The branch was rebased on main at b87aaa5, which had gained the explicit
entry `hd_verify_explicit` and with it a refactor of the verifier's setup
and image check. Paulo Barreto is still the author of his two commits. The
hashes, as measured and now:

| as measured | now | |
|---|---|---|
| 372b13b | 028abc1 | "Lighter dim4 verification" |
| 8e2c45d | c8caad8 | "3-row benchmarks" |
| 7036dde | 9191cbe | the tests for the zero cases and the step count |
| 971b6fc | dee0ed9 | the harnesses |
| d27a964 | a52e5af | the reports; the code of the timing sessions |
| fcb8de4 | 1b06c75 | the pieces of the inversion timed apart |
| 6a06ade | 9e734c6 | this folder as first committed |

The rebase had conflicts in the verifier (`hd/self_contained.rs` and
`self_contained/uncompressed.rs`): main had moved the end of the setup into
`assemble_setup` and split the image check into `two_half_image_of`,
`one_half_image_of` and `bound_images_match`, where the first commit adds
`light`. As resolved, the setup carries main's fields and `light`, the two
image functions take `light`, and the explicit entry runs with `light` off
and reads neither option. Its test file names the two new fields.

Run again at the rebased head e316e7e, because verifier code was touched
(`review/rebased/`):

- The tests: `tests.txt`. 104 / 0 / 3, and 179 / 0 / 4 with `compact` (the
  six more and the one more ignored are main's tests of the explicit
  entry), the KAT on both backends, Paulo's list with and without
  `divstep-inv`, the vectors byte for byte, lint, `no_std`, documentation.
- The whole equality campaign of section 3.2, the same 120 processes:
  `equality.md` and `equality-log.txt`. The 120 record files are byte for
  byte those of `review/equality/records` (`equality-records.sha256`), the
  site visits included: 1,400 honest signatures accepted by the three
  verifiers, 356,014 tampered inputs, no input on which two verifiers
  differ, no all-zero vector.
- dudect on the committed inversion: `dudect-committed-run<k>.txt`, three
  runs on CPU 13 with the machine not cleared (load average 3.3 falling to
  2.2, the campaign had just ended). The largest `|t|` of a division-step
  bench is 3.39 (the loop alone at level V, in one run; 2.9 in the
  session's runs on the working copy), of the exponentiation 2.19, and the
  positive control gives 492 to 513.

Not run again: the timing sessions. The tables of section 1 are the code
at d27a964, before the rebase. What the rebase adds to the compact path is
main's refactor (two more fields in the setup, the image check behind one
more call); it was not measured.

Changed after the session: the normalisation masks of the inversion are
behind `core::hint::black_box` (e316e7e, the patch of section 3.5), and the
feature `divstep-inv` is marked lab only, off by default, not for secret
operands. The session `timing-divstep/` was measured without the patch.
