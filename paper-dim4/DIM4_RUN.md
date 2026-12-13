# DIM4SQI: one command to test and measure the dimension-4 scheme

Paper: "Improving the Efficiency of 4-Dimensional SQIsign" (Ray, Barreto;
ePrint 2026/2906). This run is for that paper only: the compact format with
the lighter verifier. It leaves out the uncompressed format and the
explicit entry.

## What to do

1. Take the newest commit of `pbarreto-crypto/sqisign-rs`. Nothing else is
   needed: the tests, the benchmark and the code they measure are all there.
2. On the benchmark machine, with the environment you use for
   `paper_session.sh` (QUIET, QUIET_RULE, QUIET_LOAD, OTHER_CPUS,
   SQISIGN_REF, PASSES, ...), run

       bash paper-dim4/dim4_run.sh 13

   where `13` is the pinned core.
3. Send back the one file named on the last line it prints
   (`paper-dim4/bench/sessions/DIM4SQI-<date>-<commit>.tar.gz`).

It runs unattended. Every line it prints starts with `[DIM4SQI]`.

## What it does

1. Tests: the dimension-4 suites (`light`, `one_half`, `two_point`, `response_loop`,
   `compact_rejections`, `compact_roundtrip`,
   `compact_vectors`) and the known-answer tests.
2. Benchmark: one session of `paper_session.sh`, built with the lab feature
   `light-primes`.
3. Summary: one page with the compact rows only, saved as
   `DIM4SQI-SUMMARY.txt`, and the archive.

## The feature `light-primes`

Where a probable-prime test only guards a sum of two squares that is then
checked (RepresentInteger, Qlapoti), it runs the sieve and the Baillie-PSW
part only; the witnesses of the extra Miller-Rabin rounds are still drawn,
so the random stream and every output are unchanged, and the known-answer
tests still pass. The prime-norm test of `quat/ideal.rs` is not touched.
The compact signer accepts a degree after trial division when the
verifier's norm equation succeeds, without the forty Miller-Rabin rounds;
this pairs with the verifier option `skip_primality`.

## How it ends

- `DONE: CLEAN`: tests passed, all rows present, signing and the three
  verification rows in the expected order.
- `DONE: NOT CLEAN`: the summary lists what to look at.
- `STOP: TESTS FAILED`: the benchmark was not run; send back the log it
  names.
- `STOP: this is not the tree this run is for`: wrong commit; nothing ran.

## The three rows this is about

Per level, two kernel points and one half-chain:

- `dim4-<level>-verify-two-onehalf`: the verifier as published;
- `dim4-<level>-verify-two-onehalf-light`: the lighter fixed part, same
  accepted set;
- `dim4-<level>-verify-two-onehalf-light-noprime`: the same without the
  verifier's primality test.

## Options

- `DIM4_BUILDS`: which builds, one session each. `C` (the default) is
  `light-primes`; `A` is the crate as it is; `B` is the lab feature
  `divstep-inv`. For instance `DIM4_BUILDS="A C"`.
- `DIM4_SKIP_TESTS=1`: benchmark and summary only.
- `DIM4_OUT=<dir>`: where the results go.
