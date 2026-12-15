#!/usr/bin/env bash
# NEXT: every measurement the paper still quotes from an older build, in
# one command. Paper: "Improving the Efficiency of 4-Dimensional SQIsign"
# (Ray, Barreto; ePrint 2026/2906).
#
#   paper-dim4/next_run.sh [core]
#
# 1. the paper's session for two builds, A-default and C-light-primes
#    (dim4_run.sh with DIM4_BUILDS="A C"): signing with and without the
#    lighter primality tests on one machine, now with the same run counts
#    at the three levels (52 key generations, 100 signatures, 200
#    verifications of five signatures; the C reference 300 iterations);
# 2. the aggressive format (aggressive_run.sh), with its new row
#    "aggressive, strict, with test";
# 3. the search loop of the signer: samples per signature at the three
#    levels (the test response_loop) and the share that the two rules
#    leave out (the tool multiples);
# 4. where signing time goes (sign_profile), at the three levels;
# 5. the response lattices and their successive minima, at the three
#    levels and over 50 keys each (gram_keys, gram_minima.py), and the
#    count of second encodings with the hint check off (paper_instrument);
# 6. random composites given to the two-squares routine (light_checks);
# 7. MIKE's step cost (mike-step), if its checkout is there;
# 8. one million honest signatures at level I (honest_campaign), with
#    the cause of each abandoned commitment.
#
# Every line it prints starts with [NEXT]. It changes no existing file and
# writes one directory, named on its last line. Steps 1 and 2 write their
# own files next to it, as they always do. A step that fails is reported
# and the run goes on.
#
# NEXT_QUICK=1 is a dry run for checking the script: it skips step 1 and
# uses small counts everywhere. Its numbers mean nothing.
set -u
CORE="${1:-11}"
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
BENCH="$HERE/bench"
QUICK="${NEXT_QUICK:-0}"
COMMIT="$(git -C "$ROOT" rev-parse --short HEAD 2>/dev/null || echo nogit)"
OUT="$BENCH/sessions/NEXT-$(date -u +%Y-%m-%d-%H%M)-$COMMIT"
mkdir -p "$OUT"
LOG="$OUT/NEXT-RUN.txt"
say() { echo "[NEXT] $*" | tee -a "$LOG"; }
tagged() { "$@" 2>&1 | sed -u 's/^/[NEXT]   /' | tee -a "$LOG"; return "${PIPESTATUS[0]}"; }
pin() { if command -v taskset >/dev/null 2>&1; then taskset -c "$CORE" "$@"; else "$@"; fi; }
FAILED=""
step() { # step <number> <title> <command...>
  local n="$1" title="$2"; shift 2
  say "STEP $n of 8: $title"
  if "$@"; then say "step $n: done"; else say "step $n: FAILED"; FAILED="$FAILED $n"; fi
}

NCPU="$(nproc 2>/dev/null || echo 4)"
THREADS=$(( NCPU > 8 ? NCPU - 4 : (NCPU > 1 ? NCPU - 1 : 1) ))
if [ "$QUICK" = 1 ]; then
  N_MULT_1=20; N_MULT_35=5; N_PROF_1=5; N_PROF_35=3; N_D2=3; N_KEYS=4; N_PER_KEY=6
  N_COMP=2000; N_CAMPAIGN=2000; N_MIKE=5
else
  N_MULT_1=2000; N_MULT_35=300; N_PROF_1=100; N_PROF_35=100; N_D2=52; N_KEYS=50; N_PER_KEY=100
  N_COMP=1000000; N_CAMPAIGN=1000000; N_MIKE=200
fi

say "commit $COMMIT, core $CORE, $NCPU processors, $THREADS threads for the campaign, quick=$QUICK"
if [ ! -f "$BENCH/src/honest_campaign.rs" ] || [ ! -f "$BENCH/src/gram_keys.rs" ] \
   || ! grep -q "restarts_no_basis" "$ROOT/crates/sqisign-rs/src/compact.rs" \
   || ! grep -q '"III", &level3(), 52, 100, 5, 40' "$BENCH/src/paper.rs"; then
  say "STOP: this tree is not the one this script was written for. Take the newest commit of pbarreto-crypto/sqisign-rs."
  exit 2
fi

s1() {
  if [ "$QUICK" = 1 ]; then say "  skipped (NEXT_QUICK=1)"; return 0; fi
  DIM4_BUILDS="A C" tagged "$HERE/dim4_run.sh" "$CORE"
}
s2() {
  if [ "$QUICK" = 1 ]; then say "  skipped (NEXT_QUICK=1)"; return 0; fi
  tagged "$HERE/aggressive_run.sh" "$CORE"
}
s3() {
  local ok=0
  if [ "$QUICK" = 1 ]; then
    say "  the test response_loop is only listed (NEXT_QUICK=1)"
    ( cd "$ROOT" && tagged cargo test --release -p sqisign-rs --features "compact reference-loop light-primes" \
        --test response_loop -- --list ) || ok=1
  else
    ( cd "$ROOT" && tagged cargo test --release -p sqisign-rs --features "compact reference-loop light-primes" \
        --test response_loop -- --nocapture --test-threads 1 \
        level1_1000_messages level3_200_messages level5_200_messages ) || ok=1
  fi
  ( cd "$BENCH" && tagged cargo build --release --features light-primes \
      --bin multiples --bin light_checks --bin honest_campaign ) || return 1
  say "  multiples, level 1, $N_MULT_1 signatures"
  tagged "$BENCH/target/release/multiples" 1 "$N_MULT_1" next-run || ok=1
  say "  multiples, level 3, $N_MULT_35 signatures"
  tagged "$BENCH/target/release/multiples" 3 "$N_MULT_35" next-run || ok=1
  say "  multiples, level 5, $N_MULT_35 signatures"
  tagged "$BENCH/target/release/multiples" 5 "$N_MULT_35" next-run || ok=1
  return $ok
}
s4() {
  local ok=0
  ( cd "$BENCH" && tagged cargo build --release --features instrument,light-primes \
      --bin sign_profile --bin paper_instrument --bin gram_keys ) || return 1
  for lv in 1 3 5; do
    local n="$N_PROF_35"; [ "$lv" = 1 ] && n="$N_PROF_1"
    mkdir -p "$OUT/sign-profile"
    say "  sign_profile, level $lv, $n compact and $N_D2 dimension-2 signatures"
    tagged pin "$BENCH/target/release/sign_profile" --level "$lv" --signs "$n" --dim2 "$N_D2" \
      --out "$OUT/sign-profile" || ok=1
    if [ -f "$OUT/sign-profile/summary-$lv.txt" ]; then tagged cat "$OUT/sign-profile/summary-$lv.txt"; fi
  done
  return $ok
}
s5() {
  local ok=0
  mkdir -p "$OUT/lattices" "$OUT/hints"
  for lv in 1 3 5; do
    local name=I; [ "$lv" = 3 ] && name=III; [ "$lv" = 5 ] && name=V
    say "  response lattices, level $name: $N_KEYS keys, $N_PER_KEY signatures each"
    tagged "$BENCH/target/release/gram_keys" "$lv" "$N_KEYS" "$N_PER_KEY" "$OUT/lattices" || { ok=1; continue; }
    tagged python3 "$BENCH/gram_minima.py" "$OUT/lattices" --level "$name" --file "gram-$name.csv" || ok=1
  done
  say "  second encodings with the hint check off, level I, 100 signatures"
  tagged "$BENCH/target/release/paper_instrument" --out "$OUT/hints" || ok=1
  return $ok
}
s6() {
  tagged "$BENCH/target/release/light_checks" primality --count "$N_COMP"
}
s7() {
  local dep="$ROOT/../prism-rs/vendor/mike_rs"
  if [ ! -d "$dep" ]; then
    say "  skipped: no checkout of mike_rs at $dep"
    return 0
  fi
  ( cd "$BENCH/mike-step" && tagged cargo build --release ) || return 1
  tagged pin "$BENCH/mike-step/target/release/mike-step" "$OUT/mike-step.csv" "$N_MIKE" || return 1
  tagged python3 - "$OUT/mike-step.csv" <<'PY'
import csv, statistics, sys
rows = [r for r in csv.reader(l for l in open(sys.argv[1]) if not l.startswith("#"))][1:]
for op in sorted({r[0] for r in rows}):
    c = [int(r[2]) for r in rows if r[0] == op]
    print(f"MIKE-I {op}: median {statistics.median(c) / 1e6:.2f} megacycles over {len(c)} calls")
PY
}
s8() {
  mkdir -p "$OUT/campaign-level1"
  tagged "$BENCH/target/release/honest_campaign" 1 "$N_CAMPAIGN" "$THREADS" "$OUT/campaign-level1"
}

step 1 "the session, builds A-default and C-light-primes" s1
step 2 "the aggressive format" s2
step 3 "the search loop" s3
step 4 "where signing time goes" s4
step 5 "response lattices at the three levels" s5
step 6 "random composites and the two-squares routine" s6
step 7 "MIKE's step cost" s7
step 8 "honest signatures, level I" s8

if [ -z "$FAILED" ]; then say "DONE"; else say "DONE, WITH FAILURES in step(s):$FAILED (see above)"; fi
say "Commit this directory, and the files that steps 1 and 2 wrote next to it: $OUT"
