#!/usr/bin/env python3
"""Print a finished DIM4SQI run as text that can be copied and pasted.

    dim4_paste.py [run-dir] [--raw]

For a machine from which no file can be taken: everything goes to standard
output, nothing is written. [run-dir] is a folder made by dim4_run.sh; by
default the newest paper-dim4/bench/sessions/DIM4SQI-*.

BLOCK 1 (always; a few hundred lines) holds what the paper needs: the
numbers, the tables, the machine description, the session logs, the test
verdicts, the summary, and the newest log of aggressive_run.sh if there is
one. BLOCK 2 (with --raw; about two thousand lines) holds the raw
per-run measurements.

A block is a compressed archive in base64 between a BEGIN and an END line.
Copy each block whole, both lines included. dim4_unpaste.py turns the pasted
text back into the files and checks the SHA-256 printed on the BEGIN line.
"""
import base64
import glob
import hashlib
import io
import lzma
import os
import sys
import tarfile

TAG = "[DIM4SQI-PASTE]"
SKIP_NAMES = {"vmstat.log"}
TAIL = 300  # lines kept of the long run log


def collect(run, raw):
    """(archive name, bytes) for every file of the block."""
    out = []
    for root, dirs, files in os.walk(run):
        dirs.sort()
        in_raw = os.path.basename(root) == "raw"
        for f in sorted(files):
            path = os.path.join(root, f)
            rel = os.path.relpath(path, run)
            if f in SKIP_NAMES or f.endswith(".tar.gz"):
                continue
            if in_raw != raw:
                continue
            data = open(path, "rb").read()
            if f == "DIM4SQI-run.log":
                lines = data.split(b"\n")
                if len(lines) > TAIL:
                    data = b"(last %d lines)\n" % TAIL + b"\n".join(lines[-TAIL:])
            out.append((rel, data))
    if not raw:
        logs = sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(run)), "AGGRESSIVE-*.txt")))
        if logs:
            out.append((os.path.basename(logs[-1]), open(logs[-1], "rb").read()))
    return out


def block(number, total, title, run, files):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w") as tar:
        for name, data in files:
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    packed = lzma.compress(buf.getvalue(), preset=9)
    text = base64.b64encode(packed).decode()
    lines = [text[i:i + 76] for i in range(0, len(text), 76)]
    digest = hashlib.sha256(packed).hexdigest()
    print(f"{TAG} ===== BEGIN BLOCK {number} of {total} ({title}) run={os.path.basename(os.path.abspath(run))} "
          f"files={len(files)} lines={len(lines)} sha256={digest} =====")
    for line in lines:
        print(line)
    print(f"{TAG} ===== END BLOCK {number} of {total} =====")


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    raw = "--raw" in sys.argv
    if args:
        run = args[0]
    else:
        here = os.path.dirname(os.path.abspath(__file__))
        runs = sorted(d for d in glob.glob(os.path.join(here, "sessions", "DIM4SQI-*")) if os.path.isdir(d))
        if not runs:
            print(f"{TAG} no run found under {os.path.join(here, 'sessions')}; give the run folder as argument")
            return 2
        run = runs[-1]
    if not os.path.isdir(run):
        print(f"{TAG} not a folder: {run}")
        return 2
    total = 2 if raw else 1
    print(f"{TAG} DIM4SQI: Improving the Efficiency of 4-Dimensional SQIsign (Ray, Barreto; ePrint 2026/2906)")
    print(f"{TAG} Results of the run {os.path.basename(os.path.abspath(run))}, as text. Nothing is written to disk.")
    print(f"{TAG} Copy everything from each BEGIN line to its END line, both included, and paste it back.")
    block(1, total, "numbers, tables, machine, logs", run, collect(run, False))
    if raw:
        block(2, total, "raw measurements", run, collect(run, True))
    else:
        print(f"{TAG} The raw measurements are not included; add --raw for a second, longer block.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
