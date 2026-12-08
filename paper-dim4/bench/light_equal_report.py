#!/usr/bin/env python3
"""Totals of the records of `light_equal` (one .tsv per process).

    light_equal_report.py <directory of .tsv> > equality.md

Per level: the honest signatures and how many each verifier accepted, the
tampered inputs by class, the inputs on which two verifiers differ in
verdict or reason, the accepted inputs, and the runs with an all-zero
vector. Exit status 1 when two verifiers differ, an honest signature is
rejected, a vector was all zero, the sites were never visited, or an input
is accepted that is not one of the two malleabilities the paper states: the
negation of the three scalars, and the top bit of `a` or `b` (alone, with
other top bits, or reached as a single bit of the signature bytes).
"""

import collections
import pathlib
import sys

VERIFIERS = ["published", "light", "light-noprime"]
LEVELS = {"1": "I", "3": "III", "5": "V"}
# The top bits of `a` and of `b` in the signature bytes (R = 89, 134, 175
# bits apart), as the session of 2026-11-16 found them.
TOP_BITS = {"1": {912, 1001}, "3": {1405, 1539}, "5": {1856, 2031}}
MALLEABLE = {"negation", "top-bit", "top-bit, with the third scalar"}


def stated_malleability(level, cls, what):
    if cls in MALLEABLE:
        return True
    if cls == "sig-bit":
        return int(what.split(" bit ")[1]) in TOP_BITS[level]
    return False


def main():
    files = sorted(pathlib.Path(sys.argv[1]).glob("*.tsv"))
    inputs = collections.defaultdict(lambda: collections.Counter())
    undecodable = collections.defaultdict(lambda: collections.Counter())
    signatures = collections.defaultdict(set)
    per_verifier = collections.defaultdict(lambda: collections.Counter())
    verdicts = collections.defaultdict(lambda: collections.Counter())
    accepted = collections.defaultdict(lambda: collections.Counter())
    honest = collections.defaultdict(lambda: [0, 0, 0, 0])
    sites, differs, rejected, strangers = [], [], [], []
    order = []
    for f in files:
        for line in f.read_text().splitlines():
            r = line.split("\t")
            kind, level = r[0], r[1]
            if kind == "class":
                cls = r[3]
                if cls not in order:
                    order.append(cls)
                inputs[level][cls] += int(r[4])
                undecodable[level][cls] += int(r[5])
                if cls != "honest":
                    signatures[level].add(r[2])
            elif kind == "verdict":
                if r[3] != "honest":
                    verdicts[level][r[4]] += int(r[5])
            elif kind == "verifier":
                if r[3] != "honest":
                    v = r[4]
                    per_verifier[level][v, "accepted"] += int(r[5])
                    per_verifier[level][v, "differs"] += int(r[6])
                    per_verifier[level][v, "zero"] += int(r[7])
                    per_verifier[level][v, "visits"] += int(r[8])
            elif kind == "site":
                sites.append(line)
            elif kind == "accepted":
                accepted[level][r[3]] += 1
                if len(set(r[5:8])) != 1 or not stated_malleability(level, r[3], r[4]):
                    strangers.append(line)
            elif kind == "differs":
                differs.append(line)
            elif kind == "honest":
                h = honest[level]
                h[0] += int(r[3])
                for k in range(3):
                    h[k + 1] += int(r[4 + k])
            elif kind == "rejected":
                rejected.append(line)

    print(f"Records: {len(files)} files.\n")
    print("| Level | honest signatures | published | light | light-noprime |")
    print("|---|---:|---:|---:|---:|")
    for level, name in LEVELS.items():
        h = honest[level]
        print(f"| {name} | {h[0]} | {h[1]} | {h[2]} | {h[3]} |")

    print("\n| Level | signatures | tampered inputs | undecodable | runs | "
          "every bit of the signature | differ | accepted | site visits | all-zero vector |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    failed = bool(differs or rejected or strangers)
    for level, name in LEVELS.items():
        total = sum(n for c, n in inputs[level].items() if c != "honest")
        bad = sum(n for c, n in undecodable[level].items() if c != "honest")
        pv = per_verifier[level]
        acc = [pv[v, "accepted"] for v in VERIFIERS]
        dif = sum(pv[v, "differs"] for v in VERIFIERS)
        zero = sum(pv[v, "zero"] for v in VERIFIERS)
        visits = sum(pv[v, "visits"] for v in VERIFIERS)
        failed |= dif > 0 or zero > 0 or visits == 0 or len(set(acc)) != 1
        print(f"| {name} | {len(signatures[level])} | {total} | {bad} | "
              f"{3 * (total - bad)} | {inputs[level]['sig-bit']} | {dif} | "
              f"{acc[0]} / {acc[1]} / {acc[2]} | {visits} | {zero} |")

    print("\nAccepted inputs by class (each accepted by the three verifiers):\n")
    print("| Class | I | III | V |")
    print("|---|---:|---:|---:|")
    for cls in order:
        row = [accepted[level][cls] for level in LEVELS]
        if any(row):
            print(f"| {cls} | {row[0]} | {row[1]} | {row[2]} |")

    print("\nVerdicts of the tampered inputs (first verifier; the other two agree "
          "wherever the column `differ` is 0):\n")
    names = sorted({v for level in LEVELS for v in verdicts[level]})
    print("| Verdict | I | III | V |")
    print("|---|---:|---:|---:|")
    for v in names:
        print(f"| {v} | {verdicts['1'][v]} | {verdicts['3'][v]} | {verdicts['5'][v]} |")

    print("\nInputs by class:\n")
    print("| Class | I | III | V |")
    print("|---|---:|---:|---:|")
    for cls in order:
        if cls != "honest":
            print(f"| {cls} | {inputs['1'][cls]} | {inputs['3'][cls]} | {inputs['5'][cls]} |")

    for title, lines in (
        ("Inputs on which two verifiers differ", differs),
        ("Honest signatures rejected", rejected),
        ("Accepted inputs outside the two malleabilities", strangers),
        ("Sites hit (not all-zero vectors unless counted above)", sites),
    ):
        print(f"\n{title}: {len(lines)}")
        for line in lines[:50]:
            print("    " + line)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
