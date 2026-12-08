#!/usr/bin/env python3
"""Emit `crates/sqisign-rs/src/mike/params.rs`: MIKE's starting curve and
basis at the set SQIsign shares (the level-I prime `p = 3 * 2^324 - 1`,
`e = 228`), copied verbatim from the vendored mike_rs
(`vendor/mike_rs/src/mike/public_parameters.rs`, module
`mike_p324_3_parameters`, the set added there; `vendor/mike_rs/VENDOR.md`
has its provenance: mike_py commit 4c9bbf3 derived the constants). These
constants define what a MIKE secret means (the kernel is `P_0 + [s] Q_0`),
so the table carries them byte for byte with a SHA3-256 digest the crate's
own tests recompute, and `--check` diffs the table against the vendored
module, as the other generated tables.

Usage: gen_mike_params.py [--check] [<repository root>]
"""
import hashlib
import os
import re
import struct
import subprocess
import sys

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
VENDORED = "vendor/mike_rs/src/mike/public_parameters.rs"
OUT = "crates/sqisign-rs/src/mike/params.rs"
UPSTREAM = "0d79121dad71d1211c68f1f20e4d843fd44faf91"
MIKE_PY = "4c9bbf330ffaad86d5474526c97f5faeaaa18b36"

# (our constant, the vendored module, our prime module)
SETS = [
    ("MIKE_P324_3", "mike_p324_3_parameters", "p324_3"),
]


def module_block(src, name):
    head = f"pub mod {name} {{"
    i = src.index(head)
    j = src.index("\n}\n", i)
    return src[i:j]


def const_int(block, name):
    return int(re.search(rf"const {name}: usize = (\d+);", block).group(1))


def const_bytes(block, name):
    m = re.search(rf"const {name}: \[u8; (\d+)\] = \[(.*?)\];", block, re.S)
    n = int(m.group(1))
    vals = [int(x) for x in re.findall(r"\d+", m.group(2))]
    assert len(vals) == n, (name, len(vals), n)
    return bytes(vals)


def rust_bytes(name, doc, b):
    rows = ["        " + ", ".join(f"0x{x:02x}" for x in b[i : i + 16]) + "," for i in range(0, len(b), 16)]
    return f"    // {doc}\n    {name}: &[\n" + "\n".join(rows) + "\n    ],\n"


def digest(f, c, e, parts):
    """`MikeSet::digest` in the crate: SHA3-256 over a tag, f, c, e and the
    four length-prefixed byte strings."""
    h = hashlib.sha3_256()
    h.update(b"sqisign-rs MIKE set v1")
    h.update(struct.pack("<I", f) + struct.pack("<Q", c) + struct.pack("<I", e))
    for b in parts:
        h.update(struct.pack("<I", len(b)) + b)
    return h.digest()


def generate(root):
    src = open(os.path.join(root, VENDORED)).read()
    out = f"""//! MIKE's starting curve and basis at the shared level-I set, copied
//! verbatim from the vendored mike_rs (`vendor/mike_rs/src/mike/public_parameters.rs`;
//! upstream github.com/tensor-MIKE/mike_rs at commit `{UPSTREAM}`): the
//! set `p = 3 * 2^324 - 1` with `e = 228` (module
//! `mike_p324_3_parameters`, added to the vendored crate, its constants
//! derived by mike_py at commit `{MIKE_PY}`, see `vendor/mike_rs/VENDOR.md`)
//! by `tools/gen-mike-params/gen_mike_params.py`, which `--check` diffs
//! against the vendored module. Field elements are `re || im`,
//! little-endian, in the crate's own encoding (the same as mike_rs's). The
//! digest is `MikeSet::digest` of the table and the crate's tests recompute
//! it. Do not edit.

use super::MikeSet;

"""
    sets = []
    for name, module, prime in SETS:
        block = module_block(src, module)
        f, e, c = const_int(block, "F"), const_int(block, "E"), const_int(block, "C")
        n = (e + 7) // 8
        enc = lambda tag: const_bytes(block, f"{tag}_RE_BYTES") + const_bytes(block, f"{tag}_IM_BYTES")
        parts = [enc("A"), enc("P"), enc("Q"), enc("PQ")]
        out += f"/// MIKE at `p = {c} * 2^{f} - 1` with walks of length `2^{e}`, on SQIsign's `{prime}`.\n"
        out += f"pub const {name}: MikeSet = MikeSet {{\n"
        out += f"    // f, the two-adic exponent of p + 1\n    f: {f},\n"
        out += f"    // c, the odd cofactor\n    c: {c},\n"
        out += f"    // e, the length of the walk\n    e: {e},\n"
        out += f"    // bytes of a MIKE secret, ceil(e / 8)\n    secret_bytes: {n},\n"
        out += rust_bytes("e0_a", "`A` of MIKE's Montgomery model of `E_0`.", parts[0])
        out += rust_bytes("xp0", "`x(P_0)` of MIKE's basis of `E_0[2^(e+2)]`.", parts[1])
        out += rust_bytes("xq0", "`x(Q_0)`.", parts[2])
        out += rust_bytes("xpq0", "`x(P_0 - Q_0)`.", parts[3])
        out += "};\n\n"
        d = digest(f, c, e, parts)
        rows = ["    " + ", ".join(f"0x{x:02x}" for x in d[i : i + 16]) + "," for i in range(0, 32, 16)]
        out += f"/// `MikeSet::digest` of [`{name}`] as generated: `{d.hex()}`.\n"
        out += f"pub const {name}_SHA3_256: [u8; 32] = [\n" + "\n".join(rows) + "\n];\n\n"
        sets.append(name)
    out += "/// Every set the table carries.\n"
    out += "pub const SETS: &[&MikeSet] = &[" + ", ".join(f"&{s}" for s in sets) + "];\n"
    fmt = subprocess.run(
        ["rustfmt", "--edition", "2021", "--emit", "stdout"], input=out, capture_output=True, text=True, check=True
    )
    return fmt.stdout


def main():
    args = sys.argv[1:]
    check = "--check" in args
    args = [a for a in args if a != "--check"]
    root = args[0] if args else ROOT
    out = os.path.join(root, OUT)
    text = generate(root)
    if check:
        have = open(out).read() if os.path.exists(out) else ""
        if have != text:
            sys.exit(f"stale: {out}")
        print(f"{out} up to date")
    else:
        with open(out, "w") as fh:
            fh.write(text)
        print(f"wrote {out}")


if __name__ == "__main__":
    main()
