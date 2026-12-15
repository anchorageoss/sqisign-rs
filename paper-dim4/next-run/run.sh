#!/usr/bin/env bash
# NEXT RUN, one command. Puts the files of this folder in their places in
# the tree and starts paper-dim4/next_run.sh.
#
#   bash paper-dim4/next-run/run.sh [core]
#
# Run it on anchorageoss/sqisign-rs main (c04ddcb or later), not on the
# fork: the fork carries this folder but lacks the bench tools.
#
# files/ holds eleven files with their paths from the root of the
# repository. Nine replace a file of main and two are new
# (paper-dim4/next_run.sh and paper-dim4/bench/src/gram_keys.rs). A file of main is replaced only
# if it is the one this folder was made from (ORIGINALS.sha256) or is
# already the new one; otherwise the script stops and names the file, and
# NEXT_FORCE=1 replaces it anyway. NEXT_APPLY_ONLY=1 stops after the files
# are in place, without running anything.
#
# Every line it prints starts with [NEXT].
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
say() { echo "[NEXT] $*"; }
sha() { sha256sum "$1" | cut -d' ' -f1; }
if [ ! -f "$ROOT/paper-dim4/bench/src/light_checks.rs" ] || [ ! -f "$ROOT/paper-dim4/bench/src/sign_profile.rs" ]; then
  say "STOP: this tree has no bench tools (light_checks, sign_profile). Run on anchorageoss/sqisign-rs main."
  exit 2
fi
stop=0
while IFS= read -r rel; do
  src="$HERE/files/$rel"; dst="$ROOT/$rel"
  if [ ! -f "$dst" ]; then
    say "new       $rel"
  elif [ "$(sha "$dst")" = "$(sha "$src")" ]; then
    say "in place  $rel"; continue
  elif [ "$rel" = "paper-dim4/next_run.sh" ]; then
    say "replaced  $rel (an earlier version of this script)"
  else
    want="$(grep "  $rel\$" "$HERE/ORIGINALS.sha256" | cut -d' ' -f1)"
    if [ "$(sha "$dst")" = "$want" ]; then
      say "replaced  $rel"
    elif [ "${NEXT_FORCE:-0}" = 1 ]; then
      say "replaced  $rel (it was not the file this folder was made from; NEXT_FORCE=1)"
    else
      say "STOP: $rel is not the file this folder was made from. Nothing more is replaced."
      say "      Compare it with paper-dim4/next-run/files/$rel, or run again with NEXT_FORCE=1."
      stop=1; break
    fi
  fi
  mkdir -p "$(dirname "$dst")" && cp "$src" "$dst" || { say "STOP: could not write $rel"; stop=1; break; }
done < <(cd "$HERE/files" && find . -type f | sed 's|^\./||' | sort)
[ "$stop" = 0 ] || exit 2
if [ "${NEXT_APPLY_ONLY:-0}" = 1 ]; then say "files in place; nothing run (NEXT_APPLY_ONLY=1)"; exit 0; fi
exec bash "$ROOT/paper-dim4/next_run.sh" "$@"
