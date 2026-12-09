#!/usr/bin/env bash
# The paper's benchmark session (Section "Setup" of main_standalone.tex):
# one session, one build, one pinned core.
#
#   paper_session.sh <out-dir> [core]
#
# Records the machine, builds the two binaries from clean (release, fat
# LTO, no target-cpu flag), then runs passes: the Rust binary (`paper`),
# the C reference's own benchmark (the-sqisign, --iterations=300 at level
# I, 100 at III and V) and, once, the heap binary. Two passes; a third
# when a median of the first two differs by more than PAPER_NOISE (default
# 0.03; paper_report.py decides and reports which). Raw files and the exact
# commands go under <out-dir>.
#
# With QUIET=1 the script waits before the build is used and before every
# pass until the 1-minute load average has stayed under QUIET_LOAD (default
# 0.10) for five minutes, sampled every ten seconds, and stops with exit 3
# when that does not happen within thirty minutes. OTHER_CPUS (a taskset
# list) is where the build and the script's own helpers run, away from the
# measured core and its sibling. Steal time is logged by vmstat throughout.
#
# BASELINE_PAPER=<binary>: a `paper` binary built beforehand from another
# commit (the code before a change). Every pass runs it after the session's
# own binary, on the same core, into pass<n>/baseline, so the two are
# compared inside one session. Its hash goes to binaries.sha256.
set -u
OUT="${1:?out dir}"
CORE="${2:-11}"
REF="${SQISIGN_REF:-$HOME/the-sqisign}"
HERE="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$OUT"
export PAPER_NOISE="${PAPER_NOISE:-0.03}"
OTHER_CPUS="${OTHER_CPUS:-}"
other() { if [ -n "$OTHER_CPUS" ]; then taskset -c "$OTHER_CPUS" "$@"; else "$@"; fi; }
LOG="$OUT/session.log"
say() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" | tee -a "$LOG"; }
run() { say "+ $*"; "$@"; }

# RESUME_FROM=<n>: continue a session in <out-dir> at pass n with the
# binaries already built (their hashes are checked against binaries.sha256).
RESUME_FROM="${RESUME_FROM:-0}"
if [ "$RESUME_FROM" = 0 ]; then
{
  echo "date: $(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo "host kernel: $(uname -srm)"
  echo "rustc: $(rustc --version)"
  echo "cargo: $(cargo --version)"
  echo "RUSTFLAGS: '${RUSTFLAGS:-}' CARGO_BUILD_RUSTFLAGS: '${CARGO_BUILD_RUSTFLAGS:-}'"
  echo "machine type: $(curl -s -m 3 -H 'Metadata-Flavor: Google' http://metadata.google.internal/computeMetadata/v1/instance/machine-type 2>/dev/null | sed 's#.*/##')"
  echo "pinned core: $CORE (siblings: $(cat /sys/devices/system/cpu/cpu"$CORE"/topology/thread_siblings_list 2>/dev/null))"
  echo "governor: $(cat /sys/devices/system/cpu/cpu"$CORE"/cpufreq/scaling_governor 2>/dev/null || echo 'none exposed')"
  echo "load before: $(cat /proc/loadavg)"
  echo "--- lscpu"; lscpu
  echo "--- /proc/meminfo (head)"; head -5 /proc/meminfo
  echo "--- repository"
  git -C "$HERE" rev-parse HEAD
  git -C "$HERE" status --short | head -20
  echo "--- C reference"
  git -C "$REF" describe --tags 2>/dev/null; git -C "$REF" rev-parse HEAD
  grep -E 'CMAKE_BUILD_TYPE|SQISIGN_BUILD_TYPE|CMAKE_C_COMPILER:' "$REF/build/CMakeCache.txt"
  echo "--- busiest processes"; ps -eo pcpu,psr,comm --sort=-pcpu | head -8
} > "$OUT/machine.txt" 2>&1

say "build from clean: release, lto fat, codegen-units 1 (Cargo.toml), no target-cpu"
( cd "$HERE" && run other cargo clean && run other cargo build --release ${PAPER_FEATURES:+--features "$PAPER_FEATURES"} --bin paper --bin paper_heap ) >> "$LOG" 2>&1 || { say "build failed"; exit 1; }
sha256sum "$HERE/target/release/paper" "$HERE/target/release/paper_heap" "$REF"/build/apps/benchmark_p* ${BASELINE_PAPER:+"$BASELINE_PAPER"} | tee -a "$LOG" > "$OUT/binaries.sha256"
else
  say "resume at pass $RESUME_FROM with the binaries of binaries.sha256"
  sha256sum -c "$OUT/binaries.sha256" >> "$LOG" 2>&1 || { say "the binaries changed since the session began"; exit 1; }
fi

# Wait until the 1-minute load average has been under the bound for five
# minutes straight; exit 3 after thirty minutes without that.
wait_quiet() {
  [ "${QUIET:-0}" = 1 ] || return 0
  local bound="${QUIET_LOAD:-0.10}" ok=0 waited=0
  if [ "${QUIET_RULE:-samples}" = avg ]; then
    # the averaged form of the same rule: the 1-minute and the 5-minute
    # load averages both under the bound (thirty consecutive 10-second
    # samples of the 1-minute average is the strict form)
    say "waiting for quiet: 1-minute and 5-minute load averages under $bound"
    while ! awk -v b="$bound" '{exit !($1 < b && $2 < b)}' /proc/loadavg; do
      waited=$((waited + 10))
      if [ $waited -gt 1800 ]; then
        say "not quiet after 30 minutes: load $(cat /proc/loadavg)"
        exit 3
      fi
      sleep 10
    done
    say "quiet: load $(cat /proc/loadavg) after ${waited} s"
    return 0
  fi
  say "waiting for quiet: 1-minute load under $bound for 300 s"
  while [ $ok -lt 30 ]; do
    if awk -v b="$bound" '{exit !($1 < b)}' /proc/loadavg; then ok=$((ok + 1)); else ok=0; fi
    waited=$((waited + 10))
    if [ $waited -gt 1800 ] && [ $ok -lt 30 ]; then
      say "not quiet after 30 minutes: load $(cat /proc/loadavg)"
      { echo "--- not quiet at $(date -u +%FT%TZ): load $(cat /proc/loadavg)"; ps -eo pcpu,psr,pid,etime,comm --sort=-pcpu | head -25; } >> "$OUT/machine.txt"
      exit 3
    fi
    sleep 10
  done
  say "quiet: load $(cat /proc/loadavg) after ${waited} s"
}

pass() {
  local p="$OUT/pass$1"
  mkdir -p "$p"
  wait_quiet
  echo "load before pass $1: $(cat /proc/loadavg)" >> "$OUT/machine.txt"
  say "pass $1: Rust"
  run taskset -c "$CORE" "$HERE/target/release/paper" --out "$p" 2>> "$LOG"
  if [ -n "${BASELINE_PAPER:-}" ]; then
    say "pass $1: Rust, the baseline binary"
    run taskset -c "$CORE" "$BASELINE_PAPER" --out "$p/baseline" 2>> "$LOG"
  fi
  say "pass $1: C reference"
  run taskset -c "$CORE" "$REF/build/apps/benchmark_p324_3" --iterations=300 > "$p/c-ref-I.txt" 2>&1
  run taskset -c "$CORE" "$REF/build/apps/benchmark_p500_27" --iterations=100 > "$p/c-ref-III.txt" 2>&1
  run taskset -c "$CORE" "$REF/build/apps/benchmark_p664_17" --iterations=100 > "$p/c-ref-V.txt" 2>&1
  echo "load after pass $1: $(cat /proc/loadavg)" >> "$OUT/machine.txt"
}

other vmstat -t 5 > "$OUT/vmstat.log" 2>&1 &
VMSTAT=$!
trap 'kill $VMSTAT 2>/dev/null' EXIT
if [ "$RESUME_FROM" -le 1 ]; then
  say "session start"
  pass 1
fi
# PASSES=1: one pass only (a check against an earlier session after a code
# change), then MIKE's step cost if MIKE_STEP names the mike-step binary;
# no second pass, no heap run and no report.
if [ "${PASSES:-0}" = 1 ]; then
  if [ -n "${MIKE_STEP:-}" ]; then
    wait_quiet
    say "MIKE step cost"
    run taskset -c "$CORE" "$MIKE_STEP" "$OUT/mike-step.csv" 200
  fi
  say "one-pass check end"
  exit 0
fi
if [ "$RESUME_FROM" -le 2 ]; then pass 2; fi
# PASSES=3: a third pass whatever the first two say; the session's values
# are then the medians of the three.
if [ "${PASSES:-0}" = 3 ]; then
  say "third pass (PASSES=3)"
  [ -d "$OUT/pass3/raw" ] || pass 3
elif ! other python3 "$HERE/paper_report.py" "$OUT" --check-noise >> "$LOG" 2>&1; then
  say "a median moved by more than $PAPER_NOISE between the two passes: third pass"
  [ -d "$OUT/pass3/raw" ] || pass 3
fi
wait_quiet
say "heap"
run taskset -c "$CORE" "$HERE/target/release/paper_heap" --out "$OUT"
say "session end"
other python3 "$HERE/paper_report.py" "$OUT" | tee -a "$LOG"
