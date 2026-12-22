#!/usr/bin/env bash
# BREAKDOWN: where the cycles of one dimension-4 verification go.
# Paper: "Improving the Efficiency of 4-Dimensional SQIsign" (Ray, Barreto;
# ePrint 2026/2906). Scheme: the COMPACT dimension-4 format with the paper's
# main verifier (two kernel points, one half-chain, lighter setup, no
# primality test). No number of the paper comes from this run: it is a
# search for what is still worth optimizing in the verifier.
#
#   paper-dim4/breakdown_run.sh [core]
#
# 1. build the tools verify_breakdown (twice: as it is timed, and with the
#    counters of field operations) and basis_check;
# 2. basis_check at levels I, III and V: the merged basis-from-hints
#    routine of the lighter setup against the two routines it replaces
#    (the same points; every other pair of hints refused);
# 3. timings at levels I, III and V: 5 keys x 4 signatures x 5 runs each;
# 4. counts of field operations at levels I, III and V (2 keys x 2
#    signatures, one run: the counts do not vary with the machine).
#
# Every line it prints starts with [BREAKDOWN]. It changes no existing file
# and writes one log, named on its last line. About ten minutes.
#
# BREAKDOWN_QUICK=1 is a dry run for checking the script, with small counts.
set -u
CORE="${1:-11}"
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
BENCH="$HERE/bench"
QUICK="${BREAKDOWN_QUICK:-0}"
COMMIT="$(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null || echo nogit)"
mkdir -p "$BENCH/sessions"
LOG="$BENCH/sessions/BREAKDOWN-$(date -u +%Y-%m-%d-%H%M)-$COMMIT.txt"
say() { echo "[BREAKDOWN] $*" | tee -a "$LOG"; }
tagged() { "$@" 2>&1 | sed -u 's/^/[BREAKDOWN]   /' | tee -a "$LOG"; return "${PIPESTATUS[0]}"; }
pin() { if command -v taskset >/dev/null 2>&1 && taskset -c "$CORE" true 2>/dev/null; then taskset -c "$CORE" "$@"; else "$@"; fi; }

say "DIM4 COMPACT verify breakdown (paper: 4-dimensional SQIsign). commit $COMMIT, core $CORE, quick=$QUICK"
if [ ! -f "$BENCH/src/verify_breakdown.rs" ] || ! grep -q "hd_torsion_basis_canonical" "$ROOT/crates/verify/src/hd/basis.rs"; then
  say "STOP: this tree is not the one this script was written for. Take the newest commit of pbarreto-crypto/sqisign-rs."
  exit 2
fi
if [ "$QUICK" = 1 ]; then K=1; S=1; R=1; KC=1; SC=1; KB=1; SB=2; else K=5; S=4; R=5; KC=2; SC=2; KB=5; SB=20; fi
ok=1
say "STEP 1 of 4: build (timed build, then the build with the counters of field operations)"
( cd "$BENCH" && tagged cargo build --release --features light-primes --bin verify_breakdown --bin basis_check ) || ok=0
( cd "$BENCH" && tagged cargo build --release --features light-primes,op-counters --bin verify_breakdown \
    --target-dir "$BENCH/target/opcount" ) || ok=0
if [ $ok = 1 ]; then
  say "STEP 2 of 4: DIM4 COMPACT basis check, $KB keys x $SB signatures per level (each must end with PASS)"
  for level in 1 3 5; do
    tagged "$BENCH/target/release/basis_check" "$level" "$KB" "$SB" || ok=0
  done
  say "STEP 3 of 4: DIM4 COMPACT verify breakdown, TIMINGS, $K keys x $S signatures x $R runs per level"
  for level in 1 3 5; do
    tagged pin "$BENCH/target/release/verify_breakdown" "$level" "$K" "$S" "$R" || ok=0
  done
  say "STEP 4 of 4: DIM4 COMPACT verify breakdown, FIELD OPERATION COUNTS (read section E; the cycles of this build are not to be used)"
  for level in 1 3 5; do
    tagged pin "$BENCH/target/opcount/release/verify_breakdown" "$level" "$KC" "$SC" 1 || ok=0
  done
fi
if [ $ok = 1 ]; then say "DONE"; else say "DONE, WITH FAILURES (see above)"; fi
say "All of the above is also in this one file: $LOG"
