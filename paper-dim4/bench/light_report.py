#!/usr/bin/env python3
"""The tables of a session on the lighter verifier.

    light_report.py <session-dir>

<session-dir> holds timing/ (the output of paper_session.sh run with
PAPER_FEATURES=uncompressed and BASELINE_PAPER, numbers.json written by
paper_report.py) and, when the second session was run, timing-divstep/
(the same script with the bench built with the feature divstep-inv, no
baseline). Writes numbers-light.json, tables.md and tables.tex into
<session-dir>. The two sessions go to separate tables; no ratio or
difference is taken across them.

A row's value is the median of the three passes' values (paper_report.py).
A stage's value is the median over the passes of the pass's median over its
runs. The three verifiers are the rows of `paper`: two kernel points with
the check at the gluing and one half-chain, as published, with
`HdVerifyOptions::light`, and with `light` and `skip_primality`.
"""
import glob
import json
import os
import statistics
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paper_report  # noqa: E402
from uncompressed_report import stage_rows, stages_of, tex_table, STAGES, TEX_STAGE  # noqa: E402

LEVELS = ("I", "III", "V")
VERIFIERS = (
    ("published", "", "as published"),
    ("light", "-light", "light"),
    ("noprime", "-light-noprime", "light, no primality test"),
)
# The four changes of `light`, then that of `skip_primality`, each by the
# sub-slots of the verifier's profile it touches.
CHANGES = (
    ("challenge recovery from the ladder's final state", "published", "light", ("sub", (0, 1, 2, 3, 4, 5))),
    ("kernel generators from two columns", "published", "light", ("sub", (14,))),
    ("orbit products in the dual steps of the image check", "published", "light", ("sub", (20,))),
    ("$x$-only ladders for $[a_1]P$ and $[a_2]P$", "published", "light", ("sub", (21,))),
    ("the primality test on $2^e - q$ left out", "light", "noprime", ("sub", (17,))),
)


def session_rows(tdir):
    with open(os.path.join(tdir, "numbers.json")) as f:
        return json.load(f)["rows"]


def baseline(tdir, level):
    """The row of the baseline binary: the median of its passes' values."""
    vals = []
    for p in sorted(glob.glob(os.path.join(tdir, "pass[0-9]", "baseline"))):
        vals.append(paper_report.load_pass(p)[f"dim4-{level}-verify-two-onehalf"][0])
    return (statistics.median(vals), vals) if vals else (None, [])


def stage_file_medians(tdir, name, f):
    """Median over the passes of the pass's median of f(row) over the runs."""
    per_pass = []
    for p in sorted(glob.glob(os.path.join(tdir, "pass[0-9]"))):
        path = os.path.join(p, "raw", name + ".csv")
        if not os.path.exists(path):
            return None
        rows = [f(r) for r in stage_rows(path)]
        per_pass.append({k: statistics.median(r[k] for r in rows) / 1e6 for k in rows[0]})
    return {k: statistics.median(p[k] for p in per_pass) for k in per_pass[0]}


def groups(r):
    out = {}
    for _, _, _, (kind, ks) in CHANGES:
        out[kind + "+".join(map(str, ks))] = sum(r[f"{kind}{k}"] for k in ks)
    out["total"] = r["total"]
    return out


def timing(tdir, with_baseline):
    rows = session_rows(tdir)
    out = {}
    for lvl in LEVELS:
        t = {"dim2": rows[f"dim2-{lvl}-verify"]["mc"], "c": rows[f"c-{lvl}-verify"]["mc"]}
        t["passes"] = {"dim2": rows[f"dim2-{lvl}-verify"]["passes_mc"], "c": rows[f"c-{lvl}-verify"]["passes_mc"]}
        for key, suffix, _ in VERIFIERS:
            r = rows[f"dim4-{lvl}-verify-two-onehalf{suffix}"]
            t[key], t["passes"][key] = r["mc"], r["passes_mc"]
        if with_baseline:
            t["main"], t["passes"]["main"] = baseline(tdir, lvl)
        for kind in ("uncompressed", "uncompressed-bytes"):
            for key, suffix, _ in VERIFIERS:
                name = f"dim4-{lvl}-verify-{kind}{suffix}"
                if name in rows:
                    t[f"{kind}:{key}"] = rows[name]["mc"]
        out[lvl] = t
    return out


def profile(tdir):
    out = {}
    for lvl in LEVELS:
        out[lvl] = {}
        for key, suffix, _ in VERIFIERS:
            name = f"dim4-{lvl}-stages-compact{suffix}"
            st = stage_file_medians(tdir, name, lambda r: stages_of(r, "compact"))
            if st is None:
                return None
            out[lvl][key] = {"stages": st, "groups": stage_file_medians(tdir, name, groups)}
    return out


def timing_md(t, title, with_baseline):
    three = lambda f: " | ".join(f(t[l]) for l in LEVELS)
    md = [f"## {title}", "", "Megacycles, median of three passes.", "", "| | I | III | V |", "|---|---:|---:|---:|"]
    md.append("| SQIsign C reference with assembly | " + three(lambda x: f"{x['c']:.2f}") + " |")
    md.append("| dimension 2, Rust | " + three(lambda x: f"{x['dim2']:.2f}") + " |")
    if with_baseline:
        md.append("| dimension 4, main before the two commits | " + three(lambda x: f"{x['main']:.2f}") + " |")
    for key, _, label in VERIFIERS:
        md.append(f"| dimension 4, {label} | " + three(lambda x: f"{x[key]:.2f}") + " |")
    if with_baseline:
        md.append("| as published against main, percent | " + three(lambda x: f"{(x['published'] / x['main'] - 1) * 100:+.2f}") + " |")
    for key, _, label in VERIFIERS[1:]:
        md.append(f"| saving of {label}, percent of as published | " + three(lambda x: f"{(1 - x[key] / x['published']) * 100:.1f}") + " |")
    for key, _, label in VERIFIERS:
        md.append(f"| {label} over dimension 2 | " + three(lambda x: f"{x[key] / x['dim2']:.2f}") + " |")
    for key, _, label in VERIFIERS:
        md.append(f"| {label} over C | " + three(lambda x: f"{x[key] / x['c']:.2f}") + " |")
    md += ["", "Per pass:", "", "| row | I | III | V |", "|---|---|---|---|"]
    names = [("c", "C reference"), ("dim2", "dimension 2")] + ([("main", "main")] if with_baseline else []) + [(k, l) for k, _, l in VERIFIERS]
    for key, label in names:
        md.append(f"| {label} | " + three(lambda x: ", ".join(f"{v:.2f}" for v in x["passes"][key])) + " |")
    if any(k.startswith("uncompressed") for k in t["I"]):
        md += ["", "The uncompressed entry with the same options, megacycles:", "", "| | I | III | V |", "|---|---:|---:|---:|"]
        for kind, what in (("uncompressed", "uncompressed, parsed"), ("uncompressed-bytes", "uncompressed, from bytes")):
            for key, _, label in VERIFIERS:
                md.append(f"| {what}, {label} | " + three(lambda x: f"{x[f'{kind}:{key}']:.2f}") + " |")
    return md + [""]


def timing_tex(t, comment, caption, label, with_baseline):
    three = lambda f: " & ".join(f(t[l]) for l in LEVELS)
    body = [r"& NIST I & NIST III & NIST V \\", r"\midrule", r"\multicolumn{4}{l}{\emph{Verification, megacycles}} \\"]
    body.append(r"SQIsign, C reference with assembly & " + three(lambda x: f"{x['c']:.2f}") + r" \\")
    body.append(r"SQIsign, dimension 2, Rust & " + three(lambda x: f"{x['dim2']:.2f}") + r" \\")
    tex_label = {"published": "as published", "light": r"lighter fixed part\tnote{a}", "noprime": r"the same, no primality test\tnote{b}"}
    for key, _, _ in VERIFIERS:
        body.append(f"dimension 4, {tex_label[key]} & " + three(lambda x: f"{x[key]:.2f}") + r" \\")
    body += [r"\midrule", r"\multicolumn{4}{l}{\emph{Saving, percent of the verifier as published}} \\"]
    body.append(r"lighter fixed part & " + three(lambda x: f"{(1 - x['light'] / x['published']) * 100:.1f}") + r" \\")
    body.append(r"the same, no primality test & " + three(lambda x: f"{(1 - x['noprime'] / x['published']) * 100:.1f}") + r" \\")
    body += [r"\midrule", r"\multicolumn{4}{l}{\emph{Ratio to dimension 2, Rust}} \\"]
    for key, _, _ in VERIFIERS:
        name = {"published": "as published", "light": "lighter fixed part", "noprime": "the same, no primality test"}[key]
        body.append(f"{name} & " + three(lambda x: f"{x[key] / x['dim2']:.2f}") + r" \\")
    body += [r"\midrule", r"\multicolumn{4}{l}{\emph{Ratio to the C reference}} \\"]
    for key, _, _ in VERIFIERS:
        name = {"published": "as published", "light": "lighter fixed part", "noprime": "the same, no primality test"}[key]
        body.append(f"{name} & " + three(lambda x: f"{x[key] / x['c']:.2f}") + r" \\")
    notes = [
        ("a", r"The computations outside the chain reorganised (challenge recovery from the ladder's final state, kernel generators from two columns, orbit products and $x$-only ladders in the image check); the accepted set is unchanged."),
        ("b", r"The forty Miller-Rabin rounds on $2^e - q$ left out; the verifier accepts when the two-squares routine succeeds."),
    ]
    return tex_table(comment, caption, label, "l r r r", body, notes)


def profile_md(p):
    md = ["## Stage profile, megacycles", "", "Two kernel points, the check at the gluing, one half-chain, from bytes. p = as published, l = light, n = light with no primality test.", ""]
    md += ["| stage | I p | I l | I n | III p | III l | III n | V p | V l | V n |", "|---|" + "---:|" * 9]
    for key, label in STAGES + [("total", "total (decode, hash and verify, with the profile's own clock reads)")]:
        cells = [f"{p[l][v]['stages'][key]:.3f}" for l in LEVELS for v, _, _ in VERIFIERS]
        md.append(f"| {label} | " + " | ".join(cells) + " |")
    md += ["", "## Each change on its own, megacycles saved", "", "The difference of the stage's median between the two verifiers named.", "", "| change | between | I | III | V |", "|---|---|---:|---:|---:|"]
    for label, a, b, (kind, ks) in CHANGES:
        g = kind + "+".join(map(str, ks))
        cells = [f"{p[l][a]['groups'][g] - p[l][b]['groups'][g]:.3f}" for l in LEVELS]
        md.append(f"| {label.replace('$', '')} | {a} to {b} | " + " | ".join(cells) + " |")
    for a, b in (("published", "light"), ("published", "noprime")):
        cells = [f"{p[l][a]['groups']['total'] - p[l][b]['groups']['total']:.3f}" for l in LEVELS]
        md.append(f"| the whole profiled call | {a} to {b} | " + " | ".join(cells) + " |")
    return md + [""]


def profile_tex(p):
    body = [r"& \multicolumn{2}{c}{NIST I} & \multicolumn{2}{c}{NIST III} & \multicolumn{2}{c}{NIST V} \\", r"Stage & publ. & light & publ. & light & publ. & light \\", r"\midrule"]
    for key, _ in STAGES + [("total", "")]:
        if key == "total":
            body.append(r"\midrule")
        cells = [f"{p[l][v]['stages'][key]:.2f}" for l in LEVELS for v in ("published", "light")]
        body.append(f"{TEX_STAGE[key]} & " + " & ".join(cells) + r" \\")
    body += [r"\midrule", r"\multicolumn{7}{l}{\emph{Each change on its own, megacycles saved}} \\"]
    for label, a, b, (kind, ks) in CHANGES:
        g = kind + "+".join(map(str, ks))
        cells = [f"\\multicolumn{{2}}{{r}}{{{p[l][a]['groups'][g] - p[l][b]['groups'][g]:.2f}}}" for l in LEVELS]
        body.append(f"{label} & " + " & ".join(cells) + r" \\")
    notes = [("a", "Decoding, the challenge hash and the verification, with the clock reads of the profile; the timing rows are measured without them.")]
    return tex_table(
        "Stage profile of the verifier as published and with the lighter fixed part. Generated by paper-dim4/bench/light_report.py.",
        "Stage profile of verification as published and with the lighter fixed part, megacycles (two kernel points, one half-chain, from bytes).",
        "tab:profile-light",
        "l r r r r r r",
        body,
        notes,
    )


def main():
    sdir = sys.argv[1]
    out, md, tex = {}, [], []
    t = timing(os.path.join(sdir, "timing"), True)
    out["timing"] = t
    md += timing_md(t, "Verification, exponentiation inversion (the default build)", True)
    tex += timing_tex(
        t,
        "Verification before and after the lighter fixed part. Generated by paper-dim4/bench/light_report.py.",
        "Verification with the lighter fixed part, one session, median of three passes.",
        "tab:verify-light",
        True,
    )
    p = profile(os.path.join(sdir, "timing"))
    if p:
        out["profile"] = p
        md += profile_md(p)
        tex += profile_tex(p)
    ddir = os.path.join(sdir, "timing-divstep")
    if os.path.exists(os.path.join(ddir, "numbers.json")):
        d = timing(ddir, False)
        out["timing_divstep"] = d
        md += timing_md(d, "Verification, the bench built with divstep-inv (a separate session; not to be mixed with the table above)", False)
        tex += timing_tex(
            d,
            "The same rows with the bench built with the feature divstep-inv, a separate session. Generated by paper-dim4/bench/light_report.py.",
            "Verification with every field inversion by division steps (feature \\texttt{divstep-inv}), a separate session, median of three passes.",
            "tab:verify-light-divstep",
            False,
        )
        pd = profile(ddir)
        if pd:
            out["profile_divstep"] = pd
    with open(os.path.join(sdir, "numbers-light.json"), "w") as f:
        json.dump(out, f, indent=1)
    with open(os.path.join(sdir, "tables.md"), "w") as f:
        f.write("\n".join(md))
    with open(os.path.join(sdir, "tables.tex"), "w") as f:
        f.write("\n".join(tex))
    print("\n".join(md))


if __name__ == "__main__":
    main()
