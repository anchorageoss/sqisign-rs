#!/usr/bin/env python3
"""The one-page summary of a DIM4SQI run (dim4_run.sh).

    dim4_summary.py <run-dir>

<run-dir> holds one session directory per build (C-light-primes by
default; A-default and B-divsteps when asked for), each with the numbers.json that
paper_report.py wrote. Only the rows of the compact format are read. Prints
the summary and writes it to <run-dir>/DIM4SQI-SUMMARY.txt. Every line
starts with the tag, so a fragment of it still says what it is.
"""
import json
import os
import sys

TAG = "[DIM4SQI]"
PAPER = "Improving the Efficiency of 4-Dimensional SQIsign (Ray, Barreto; ePrint 2026/2906)"
ROWS = [
    ("four points, two half-chains (SQIsignHD)", "verify-four"),
    ("two points, two half-chains", "verify-two"),
    ("four points, one half-chain", "verify-four-onehalf"),
    ("two points, one half-chain (as published)", "verify-two-onehalf"),
    ("  + lighter fixed part", "verify-two-onehalf-light"),
    ("  + lighter, no primality test", "verify-two-onehalf-light-noprime"),
]


def main():
    run = sys.argv[1]
    out = []

    def say(s=""):
        out.append(f"{TAG} {s}".rstrip())

    say("=" * 72)
    say("SUMMARY: " + PAPER)
    say("What was measured: the dimension-4 (compact) scheme with the lighter verifier.")
    say("NOT measured here: the uncompressed format, the explicit entry.")
    ident = os.path.join(run, "IDENT.txt")
    if os.path.exists(ident):
        for line in open(ident).read().strip().split("\n"):
            say(line)
    say("=" * 72)
    problems = []
    sessions = sorted(d for d in os.listdir(run) if os.path.exists(os.path.join(run, d, "numbers.json")))
    if not sessions:
        problems.append("no session with a numbers.json: the benchmark did not finish")
    for d in sessions:
        n = json.load(open(os.path.join(run, d, "numbers.json")))
        r = n["rows"]
        say()
        say(f"BUILD {d}")
        readme = os.path.join(run, d, "DIM4SQI-README.txt")
        if os.path.exists(readme):
            for line in open(readme).read().strip().split("\n")[1:4]:
                say("  " + line)
        else:
            problems.append(f"{d}: no DIM4SQI-README.txt, so not a session started by dim4_run.sh")
        say(f"  passes: {n['passes']}; value: {n['rule']}")
        say("  megacycles; in parentheses, times the dimension-2 verifier of the same build")
        say(f"  {'':44} {'I':>16} {'III':>16} {'V':>16}")

        def line(name, key, ratio=True):
            cells = []
            for lvl in ("I", "III", "V"):
                v = r.get(key.format(lvl), {}).get("mc")
                d2 = r.get(f"dim2-{lvl}-verify", {}).get("mc")
                if v is None:
                    cells.append(f"{'missing':>16}")
                    problems.append(f"{d}: row {key.format(lvl)} is missing")
                elif ratio and d2:
                    cells.append(f"{v:8.1f} ({v / d2:4.2f}x)")
                else:
                    cells.append(f"{v:8.1f}{'':8}")
            say(f"  {name:44} " + " ".join(cells))

        line("C reference, verify", "c-{}-verify", False)
        line("Rust dimension 2, verify", "dim2-{}-verify", False)
        say("  dimension 4, verify:")
        for name, key in ROWS:
            line("  " + name, "dim4-{}-" + key)
        line("dimension 4, sign", "dim4-{}-sign", False)
        line("dimension 2, sign", "dim2-{}-sign", False)
        line("C reference, sign", "c-{}-sign", False)
        # the signer of the paper is the faster one
        for lvl in ("I", "III", "V"):
            try:
                if not r[f"dim4-{lvl}-sign"]["mc"] < r[f"dim2-{lvl}-sign"]["mc"]:
                    problems.append(f"{d}, level {lvl}: dimension-4 signing is not faster than dimension-2 signing (the old signer?)")
            except (KeyError, TypeError):
                pass
        # the order the improvements must come in
        for lvl in ("I", "III", "V"):
            try:
                a, b, c = (r[f"dim4-{lvl}-verify-two-onehalf{s}"]["mc"] for s in ("", "-light", "-light-noprime"))
                if not (c < b < a):
                    problems.append(f"{d}, level {lvl}: expected as published > lighter > lighter without primality, got {a:.1f}, {b:.1f}, {c:.1f}")
            except (KeyError, TypeError):
                pass
        noisy = n.get("noisy_rows_between_pass_1_and_2", [])
        say(f"  rows that moved by more than the noise bound between passes 1 and 2: {len(noisy)}")
    say()
    tests = os.path.join(run, "TESTS.txt")
    if os.path.exists(tests):
        for t in open(tests).read().strip().split("\n"):
            say("tests: " + t)
            if "FAILED" in t:
                problems.append("tests: " + t)
    say()
    if problems:
        say("RESULT: NOT CLEAN. Do not use these numbers before looking at:")
        for p in problems:
            say("  - " + p)
    else:
        say("RESULT: CLEAN. All rows present, all tests passed, signing and verification in the expected order.")
    say("=" * 72)
    text = "\n".join(out) + "\n"
    open(os.path.join(run, "DIM4SQI-SUMMARY.txt"), "w").write(text)
    sys.stdout.write(text)
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
