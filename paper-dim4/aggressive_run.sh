#!/usr/bin/env bash
# The aggressive format (a label in place of the degree, no image check):
# its test and its timings, in one command. Not part of the paper
# "Improving the Efficiency of 4-Dimensional SQIsign"; run it after
# dim4_run.sh, on the same machine and core.
#
#   paper-dim4/aggressive_run.sh [core]
#
# 1. the test of the format (crates/sqisign-rs/tests/aggressive.rs);
# 2. round trips at the three levels;
# 3. timings at the three levels: the compact main verifier, the fast and
#    the strict verifier of the aggressive format, with one half-chain and
#    with two.
#
# Every line it prints starts with [AGGRESSIVE]. It changes no file and
# writes one log, named on its last line.
set -u
CORE="${1:-11}"
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
BENCH="$HERE/bench"
COMMIT="$(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null || echo nogit)"
mkdir -p "$BENCH/sessions"
LOG="$BENCH/sessions/AGGRESSIVE-$(date -u +%Y-%m-%d-%H%M)-$COMMIT.txt"
say() { echo "[AGGRESSIVE] $*" | tee -a "$LOG"; }
tagged() { "$@" 2>&1 | sed -u 's/^/[AGGRESSIVE]   /' | tee -a "$LOG"; return "${PIPESTATUS[0]}"; }
pin() { if command -v taskset >/dev/null 2>&1; then taskset -c "$CORE" "$@"; else "$@"; fi; }

say "aggressive format: test, round trips, timings. commit $COMMIT, core $CORE"
if [ ! -f "$ROOT/crates/verify/src/hd/aggressive.rs" ]; then
  say "STOP: this tree has no aggressive format. Take the newest commit of pbarreto-crypto/sqisign-rs."
  exit 2
fi
ok=1
say "STEP 1 of 3: the test"
( cd "$ROOT" && tagged cargo test --release -p sqisign-rs --features compact --test aggressive ) || ok=0
say "STEP 2 of 3: build"
( cd "$BENCH" && tagged cargo build --release --bin aggressive ) || ok=0
if [ $ok = 1 ]; then
  say "STEP 3 of 3: round trips and timings"
  for level in 1 3 5; do
    say "level $level, round trips"
    tagged pin "$BENCH/target/release/aggressive" "$level" roundtrip 10 || ok=0
    say "level $level, timings (medians; percent against the compact main verifier)"
    tagged pin "$BENCH/target/release/aggressive" "$level" time 20 5 || ok=0
  done
fi
if [ $ok = 1 ]; then say "DONE"; else say "DONE, WITH FAILURES (see above)"; fi
say "Send back this one file: $LOG"
