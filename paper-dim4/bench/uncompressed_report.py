#!/usr/bin/env python3
"""The tables of a session run with PAPER_FEATURES=uncompressed.

    uncompressed_report.py <session-dir> [<signing-profile-dir>]

<session-dir> holds timing/ (the output of paper_session.sh, with
numbers.json written by paper_report.py). Reads the timing rows from
numbers.json, the stage profiles and the field sizes from the passes' raw
files and, when given, the signing profile of sign_profile (compact-I.csv,
compact-III.csv, compact-V.csv). Writes numbers-uncompressed.json,
tables.md and tables.tex into <session-dir>.

A stage's value is the median over the passes of the pass's median over
its runs. The stages group the slots and sub-slots of the verifier's phase
profile (crates/verify/src/hd/profile.rs; on the uncompressed path the
sub-slots mean what UNCOMPRESSED_SUB_NAMES says).
"""
import csv
import glob
import json
import os
import statistics
import sys

LEVELS = ("I", "III", "V")
# round-3 specification, bytes (signature, public key)
SPEC = {"I": (200, 83), "III": (306, 129), "V": (406, 169)}
# ePrint 2026/2983, Table 2, as ratios only: their verifier over SQIsign
# v3.0 on their machine, their uncompressed format
THEIRS = {"broadwell": (2.63, 2.48, 2.37), "plain C": (2.79, 2.58, 2.47)}

STAGES = [
    ("decode", "parsing of the signature and the key"),
    ("challenge", "challenge: the hash, the basis of $E_{pk}$, the kernel, the challenge isogeny"),
    ("basis_com", "basis of $E_{com}$ and its doublings"),
    ("chl_hints", "basis of $E_{chl}$ and hint validation"),
    ("points", "$R_1$, $R_2$: rebuilt (compact), or received and checked (A.1)"),
    ("q_test", "test on $q$"),
    ("two_squares", "two squares"),
    ("kernel", "kernel setup"),
    ("chain", "dimension-4 chain (dimension-2 steps, gluing, plain steps)"),
    ("final", "final checks (middle codomain, image)"),
    ("other", "not attributed"),
]


# the stages' names in the LaTeX table, shorter
TEX_STAGE = {
    "decode": "parsing",
    "challenge": "challenge hash and isogeny",
    "basis_com": r"basis of $E_{com}$",
    "chl_hints": r"basis of $E_{chl}$, hints",
    "points": r"$R_1$, $R_2$: rebuilt (c), checked (u)",
    "q_test": "test on $q$",
    "two_squares": "two squares",
    "kernel": "kernel setup",
    "chain": "dimension-4 chain",
    "final": "final checks",
    "other": "not attributed",
    "total": r"total\tnote{a}",
}


def stage_rows(path):
    with open(path) as f:
        rows = list(csv.DictReader(l for l in f if not l.startswith("#")))
    return [{k: int(v) for k, v in r.items()} for r in rows]


def stages_of(r, kind):
    s = lambda *ks: sum(r[f"slot{k}"] for k in ks)
    u = lambda *ks: sum(r[f"sub{k}"] for k in ks)
    out = {
        "decode": r["decode"],
        "challenge": r["hash"] + u(0, 1, 2),
        "basis_com": u(6, 7),
        "q_test": u(17),
        "two_squares": u(11),
        "kernel": s(1) - u(17, 11),
        "chain": s(2, 3, 4, 5),
        "final": s(6, 7),
    }
    if kind == "compact":
        # the lifts of the image points, the pairing on E_pk, the rescaled
        # basis of E_chl; the canonical hints and the order of e(P, Q)
        out["chl_hints"] = u(3, 4, 5, 16)
        # the pairing at 2^r, the logarithm, the fourth scalar, the images
        out["points"] = u(8, 9)
    else:
        # the hints of the key checked, those of E_com searched
        out["chl_hints"] = u(16)
        # on the curve (or the square roots), the order, the pairing relation
        out["points"] = u(3, 9, 8)
    out["other"] = r["total"] - sum(out.values())
    out["total"] = r["total"]
    return out


def stage_medians(sdir, level, kind):
    name = {"compact": "compact", "uncompressed": "uncompressed", "bytes": "uncompressed-bytes"}[kind]
    per_pass = []
    for p in sorted(glob.glob(os.path.join(sdir, "timing", "pass[0-9]"))):
        path = os.path.join(p, "raw", f"dim4-{level}-stages-{name}.csv")
        rows = [stages_of(r, "compact" if kind == "compact" else "uncompressed") for r in stage_rows(path)]
        per_pass.append({k: statistics.median(r[k] for r in rows) / 1e6 for k in rows[0]})
    return {k: statistics.median(p[k] for p in per_pass) for k in per_pass[0]}


def sizes(sdir, level):
    out = {"compact": {}, "uncompressed": {}}
    path = os.path.join(sdir, "timing", "pass1", "raw", f"dim4-{level}-sizes.csv")
    with open(path) as f:
        for line in f:
            if line.startswith("#") or line.startswith("layout,"):
                continue
            # a field name may hold commas: the layout is before the first
            # comma, the bits after the last
            layout, rest = line.rstrip("\n").split(",", 1)
            field, bits = rest.rsplit(",", 1)
            out[layout][field] = int(bits)
    return out


def signing(pdir, level):
    with open(os.path.join(pdir, f"compact-{level}.csv")) as f:
        rows = list(csv.reader(l for l in f if not l.startswith("#")))[1:]
    col = lambda k: [int(r[5 + 2 * k + 1]) for r in rows]
    total = [int(r[1]) for r in rows]
    basis, enc = col(10), col(14)
    both = [a + b for a, b in zip(basis, enc)]
    m = lambda x: statistics.median(x) / 1e6
    return {
        "signatures": len(rows),
        "sign_mc": m(total),
        "hinted_basis_and_change_of_basis_mc": m(basis),
        "action_matrix_scalars_encoding_mc": m(enc),
        "compression_mc": m(both),
        "compression_share": m(both) / m(total),
    }


def tex_table(comment, caption, label, colspec, body, notes):
    """A table in the paper's layout: threeparttable with table notes."""
    out = [
        f"% {comment}",
        r"\begin{table}[t]",
        r"    \centering",
        r"    \small",
        r"    \begin{threeparttable}",
        f"        \\caption{{{caption}}}",
        f"        \\label{{{label}}}",
        f"        \\begin{{tabular}}{{{colspec}}}",
        r"            \toprule",
    ]
    out += ["            " + line for line in body]
    out += [r"            \bottomrule", r"        \end{tabular}", r"        \begin{tablenotes}\footnotesize"]
    out += [f"            \\item[{k}] {text}" for k, text in notes]
    out += [r"        \end{tablenotes}", r"    \end{threeparttable}", r"\end{table}", ""]
    return out


def main():
    sdir = sys.argv[1]
    with open(os.path.join(sdir, "timing", "numbers.json")) as f:
        rows = json.load(f)["rows"]
    out = {"levels": {}}
    for lvl in LEVELS:
        mc = lambda n: rows[n]["mc"]
        t = {
            "compact": mc(f"dim4-{lvl}-verify-two-onehalf"),
            "uncompressed": mc(f"dim4-{lvl}-verify-uncompressed"),
            "uncompressed_bytes": mc(f"dim4-{lvl}-verify-uncompressed-bytes"),
            "dim2": mc(f"dim2-{lvl}-verify"),
            "c": mc(f"c-{lvl}-verify"),
        }
        t["passes"] = {
            "compact": rows[f"dim4-{lvl}-verify-two-onehalf"]["passes_mc"],
            "uncompressed": rows[f"dim4-{lvl}-verify-uncompressed"]["passes_mc"],
            "uncompressed_bytes": rows[f"dim4-{lvl}-verify-uncompressed-bytes"]["passes_mc"],
            "dim2": rows[f"dim2-{lvl}-verify"]["passes_mc"],
            "c": rows[f"c-{lvl}-verify"]["passes_mc"],
        }
        t["decompression_mc"] = t["compact"] - t["uncompressed"]
        t["decompression_share"] = t["decompression_mc"] / t["compact"]
        t["decompression_vs_bytes_mc"] = t["compact"] - t["uncompressed_bytes"]
        t["decompression_vs_bytes_share"] = t["decompression_vs_bytes_mc"] / t["compact"]
        out["levels"][lvl] = {
            "timing": t,
            "sizes": sizes(sdir, lvl),
            "stages": {k: stage_medians(sdir, lvl, k) for k in ("compact", "uncompressed", "bytes")},
        }
        if len(sys.argv) > 2:
            out["levels"][lvl]["signing"] = signing(sys.argv[2], lvl)
    with open(os.path.join(sdir, "numbers-uncompressed.json"), "w") as f:
        json.dump(out, f, indent=1)

    L = out["levels"]
    three = lambda f: " / ".join(f(L[l]) for l in LEVELS)
    md, tex = [], []

    # sizes
    cs = lambda l, k: L[l]["sizes"]["compact"][k]
    us = lambda l, k: L[l]["sizes"]["uncompressed"][k]
    whole = "total bytes with every field in whole bytes (three F_p^2 elements, q, one byte of signs)"
    md += [
        "## Sizes, bytes, levels I / III / V",
        "",
        "| format | signature | public key |",
        "|---|---|---|",
        f"| SQIsign round 3, specification | {' / '.join(str(SPEC[l][0]) for l in LEVELS)} | {' / '.join(str(SPEC[l][1]) for l in LEVELS)} |",
        f"| (E_com, q, R1, R2) of 2026/2983, bit-packed as assumed here | {' / '.join(str(us(l, 'total bytes')) for l in LEVELS)} | not stated |",
        f"| the same with every field in whole bytes | {' / '.join(str(us(l, whole)) for l in LEVELS)} | not stated |",
        f"| compact (this work) | {' / '.join(str(cs(l, 'total bytes')) for l in LEVELS)} | {' / '.join(str(cs(l, 'public key bytes')) for l in LEVELS)} |",
        "",
        "The compact signature field by field, bits:",
        "",
        "| field | I | III | V |",
        "|---|---|---|---|",
    ]
    fields = ["A_com", "(q - 3)/4", "a", "b", "c_or_d", "hints of E_com", "padding", "total bits", "total bytes"]
    for k in fields:
        md.append(f"| {k} | " + " | ".join(str(cs(l, k)) for l in LEVELS) + " |")
    md += ["", "The uncompressed layout field by field, bits:", "", "| field | I | III | V |", "|---|---|---|---|"]
    ufields = ["A_com", "(q - 3)/4", "x(R1)", "x(R2)", "signs of y(R1) and y(R2)", "padding", "total bits", "total bytes"]
    for k in ufields:
        md.append(f"| {k} | " + " | ".join(str(us(l, k)) for l in LEVELS) + " |")

    texname = {"A_com": r"$A_{com}$", "(q - 3)/4": r"$(q-3)/4$", "a": "$a$", "b": "$b$", "c_or_d": r"$c$ or $d$", "hints of E_com": r"hints of $E_{com}$", "padding": "padding", "total bits": "total, bits", "total bytes": "total, bytes"}
    body = [
        r"& NIST I & NIST III & NIST V \\",
        r"\midrule",
        r"\multicolumn{4}{l}{\emph{Signature, bytes}} \\",
        "SQIsign round 3, specification & " + " & ".join(str(SPEC[l][0]) for l in LEVELS) + r" \\",
        r"$(E_{com}, q, R_1, R_2)$ of~\cite{LZZ26}\tnote{a} & " + " & ".join(str(us(l, "total bytes")) for l in LEVELS) + r" \\",
        "compact (this work) & " + " & ".join(str(cs(l, "total bytes")) for l in LEVELS) + r" \\",
        r"\midrule",
        r"\multicolumn{4}{l}{\emph{Public key, bytes}} \\",
        "SQIsign round 3, specification & " + " & ".join(str(SPEC[l][1]) for l in LEVELS) + r" \\",
        "compact (this work) & " + " & ".join(str(cs(l, "public key bytes")) for l in LEVELS) + r" \\",
        r"\midrule",
        r"\multicolumn{4}{l}{\emph{The compact signature field by field, bits}} \\",
    ]
    for k in fields:
        body.append(f"{texname[k]} & " + " & ".join(str(cs(l, k)) for l in LEVELS) + r" \\")
    tex += tex_table(
        "Table 1: sizes. Generated by paper-dim4/bench/uncompressed_report.py.",
        "Signature and public key sizes at the round-3 primes.",
        "tab:sizes-uncompressed",
        "l r r r",
        body,
        [
            (
                "a",
                r"Not given in bytes in~\cite{LZZ26}; our count for one $\mathbb{F}_{p^2}$ element for $E_{com}$, $q$ at the width of our response bound ($(q-3)/4$ in $e - 2$ bits) and each of $R_1$, $R_2$ as an $x$-coordinate in $\mathbb{F}_{p^2}$ with one sign bit, bit-packed and padded once to a whole byte: "
                + ", ".join(str(us(l, "total bits")) for l in LEVELS)
                + " bits. With every field in whole bytes: "
                + " / ".join(str(us(l, whole)) for l in LEVELS)
                + " bytes.",
            )
        ],
    )

    # verification with and without decompression
    T = lambda l: L[l]["timing"]
    md += [
        "",
        "## Verification with and without decompression, megacycles",
        "",
        "Two kernel points with the check at the gluing, one half-chain; the same signatures and messages in every dimension-4 row; one session, three passes, the median of the three.",
        "",
        "| verifier | I | III | V | over dim 2 (I / III / V) | over C (I / III / V) |",
        "|---|---|---|---|---|---|",
    ]
    names = [
        ("compact", "compact, from bytes (rebuilds R1, R2, checks the hints)"),
        ("uncompressed", "uncompressed, R1 and R2 given as points, checks of 2026/2983 A.1"),
        ("uncompressed_bytes", "uncompressed, from bytes (each point as x and a sign)"),
        ("dim2", "dimension 2, Rust, same crate"),
        ("c", "C reference, assembly build"),
    ]
    for k, label in names:
        md.append(
            f"| {label} | "
            + " | ".join(f"{T(l)[k]:.2f}" for l in LEVELS)
            + " | "
            + " / ".join(f"{T(l)[k] / T(l)['dim2']:.2f}" for l in LEVELS)
            + " | "
            + " / ".join(f"{T(l)[k] / T(l)['c']:.2f}" for l in LEVELS)
            + " |"
        )
    md += [
        "",
        "Decompression (compact minus uncompressed with points given): "
        + three(lambda x: f"{x['timing']['decompression_mc']:.2f} Mc ({100 * x['timing']['decompression_share']:.1f} %)")
        + ". Against the uncompressed verifier from bytes: "
        + three(lambda x: f"{x['timing']['decompression_vs_bytes_mc']:.2f} Mc ({100 * x['timing']['decompression_vs_bytes_share']:.1f} %)")
        + ".",
        "",
        "2026/2983, Table 2, as ratios only, on their machine and for their uncompressed format: verification "
        + " / ".join(f"{x:.2f}" for x in THEIRS["broadwell"])
        + " times SQIsign v3.0 on Broadwell, "
        + " / ".join(f"{x:.2f}" for x in THEIRS["plain C"])
        + " on plain C.",
    ]
    texlabel = {
        "compact": r"compact",
        "uncompressed": r"uncompressed, points\tnote{a}",
        "uncompressed_bytes": r"uncompressed, bytes\tnote{b}",
        "dim2": r"dimension 2, Rust",
        "c": r"C reference",
    }
    body = [
        r"& \multicolumn{3}{c}{megacycles} & \multicolumn{3}{c}{over dimension 2} \\",
        r"verifier & I & III & V & I & III & V \\",
        r"\midrule",
    ]
    for k, _ in names:
        ratios = " & ".join(f"{T(l)[k] / T(l)['dim2']:.2f}" for l in LEVELS)
        body.append(f"{texlabel[k]} & " + " & ".join(f"{T(l)[k]:.2f}" for l in LEVELS) + " & " + ratios + r" \\")
    body += [r"\midrule", r"& & & & \multicolumn{3}{c}{over the C reference} \\"]
    for k, _ in names[:3]:
        body.append(f"{texlabel[k]} & & & & " + " & ".join(f"{T(l)[k] / T(l)['c']:.2f}" for l in LEVELS) + r" \\")
    body += [
        r"\midrule",
        "decompression, megacycles & " + " & ".join(f"{T(l)['decompression_mc']:.2f}" for l in LEVELS) + r" & & & \\",
        "decompression, share of compact & " + " & ".join(f"{100 * T(l)['decompression_share']:.1f}\\,\\%" for l in LEVELS) + r" & & & \\",
        r"\midrule",
        r"& & & & \multicolumn{3}{c}{over SQIsign v3.0} \\",
        r"\cite{LZZ26}, Broadwell\tnote{c} & & & & " + " & ".join(f"{x:.2f}" for x in THEIRS["broadwell"]) + r" \\",
        r"\cite{LZZ26}, plain C\tnote{c} & & & & " + " & ".join(f"{x:.2f}" for x in THEIRS["plain C"]) + r" \\",
    ]
    tex += tex_table(
        "Table 2: verification with and without decompression.",
        "Dimension-4 verification with and without decompression: two kernel points and one half-chain, the same signatures and messages, one session on one pinned core, medians of three passes.",
        "tab:decompression",
        "l r r r r r r",
        body,
        [
            ("a", r"The verifier receives $(E_{com}, q, R_1, R_2)$ with the points as affine points and runs the input checks of~\cite[Appendix A.1]{LZZ26}: $[2^r] R_i = 0$ and $e(R_1, R_2) = e(P_1, P_2)^q$ with $e(P_1, P_2)$ of exact order $2^r$."),
            ("b", r"Each point as an $x$-coordinate and a sign bit: two square roots more."),
            ("c", r"\cite[Table 2]{LZZ26}: their verifier over SQIsign v3.0, on their machine and for their uncompressed format; ratios only."),
        ],
    )

    # stages
    md += ["", "## Stage profile, megacycles (medians; the stages of one run add up to its total)", ""]
    for lvl in LEVELS:
        st = L[lvl]["stages"]
        md += [f"Level {lvl}:", "", "| stage | compact | uncompressed, points | uncompressed, bytes |", "|---|---|---|---|"]
        for k, label in STAGES + [("total", "total of the profiled run")]:
            plain = label.replace("$", "").replace("_{", "_").replace("}", "")
            md.append(f"| {plain} | {st['compact'][k]:.3f} | {st['uncompressed'][k]:.3f} | {st['bytes'][k]:.3f} |")
        md.append("")
    body = [
        r"& \multicolumn{2}{c}{I} & \multicolumn{2}{c}{III} & \multicolumn{2}{c}{V} \\",
        r"stage & c & u & c & u & c & u \\",
        r"\midrule",
    ]
    for k, _ in STAGES + [("total", "")]:
        if k == "total":
            body.append(r"\midrule")
        body.append(f"{TEX_STAGE[k]} & " + " & ".join(f"{L[l]['stages'][x][k]:.2f}" for l in LEVELS for x in ("compact", "uncompressed")) + r" \\")
    tex += tex_table(
        "Table 3: stage profile of the compact verifier (c) and of the uncompressed one with points given (u).",
        "Where a verification goes, megacycles: the compact verifier (c) and the verifier on an uncompressed signature with the points given (u), two kernel points and one half-chain.",
        "tab:stages-uncompressed",
        "l r r r r r r",
        body,
        [("a", "Medians per stage over the profiled runs; the timer calls are inside the profiled run.")],
    )

    if len(sys.argv) > 2:
        md += [
            "",
            "## Signing side: what compression costs the signer, megacycles",
            "",
            "From the signing profile of the fast signer (sessions/2026-12-07-fast-sign/profile-after): the hinted basis of the commitment curve with the change of basis by Tate pairings, and the action matrix of the response with the scalars and the encoding.",
            "",
            "| level | signatures | sign, median of the profiled run | hinted basis and change of basis | matrix, scalars, encoding | both | share |",
            "|---|---|---|---|---|---|---|",
        ]
        for lvl in LEVELS:
            s = L[lvl]["signing"]
            md.append(f"| {lvl} | {s['signatures']} | {s['sign_mc']:.2f} | {s['hinted_basis_and_change_of_basis_mc']:.2f} | {s['action_matrix_scalars_encoding_mc']:.2f} | {s['compression_mc']:.2f} | {100 * s['compression_share']:.1f} % |")
        md.append("")

    with open(os.path.join(sdir, "tables.md"), "w") as f:
        f.write("\n".join(md) + "\n")
    with open(os.path.join(sdir, "tables.tex"), "w") as f:
        f.write("\n".join(tex) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
