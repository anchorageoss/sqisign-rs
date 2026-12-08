# Session of 2026-12-08: the verifier with and without decompression

Two measurements for a like-for-like comparison with ePrint 2026/2983 (Lin,
Zhao, Zheng), whose verifier takes an uncompressed signature
`(E_com, q, R1, R2)` with the two image points as points. Ours takes 139
bytes, rebuilds the points and checks the hints first.

Code: branch `agent/dim4-two-point` at 00abf9c. The compact verifier and
the signer are unchanged by it (176 passed, 0 failed, 3 ignored, as
before). `tables.md` has every number below and the stage profile;
`tables.tex` has the same as three LaTeX tables in the paper's layout
(`threeparttable`; the citation key `LZZ26` is a placeholder).

## 1. Sizes

Bytes at levels I / III / V:

| format | signature | public key |
|---|---|---|
| SQIsign round 3, specification | 200 / 306 / 406 | 83 / 129 / 169 |
| `(E_com, q, R1, R2)` of 2026/2983, as counted here | 267 / 412 / 545 | not stated |
| compact (this work) | 139 / 212 / 278 | 84 / 130 / 170 |

2026/2983 gives no byte sizes. The count assumes: `E_com` as one `F_p^2`
element (its Montgomery coefficient, `2 log2 p` bits), `q` at the width of
our response bound (`(q - 3)/4` in `e - 2` bits, as in the compact layout),
each of `R1`, `R2` as an x-coordinate in `F_p^2` with one sign bit, all
bit-packed and padded once to a whole byte: 2130, 3294 and 4360 bits. With
every field in whole bytes (three `F_p^2` elements, `q`, one byte of signs)
it is 269 / 418 / 548. The figures expected before the count were about
267 / 416 / 546.

The compact signature field by field, bits (`tables.md` has the same for
the uncompressed layout):

| field | I | III | V |
|---|---|---|---|
| `A_com` | 652 | 1010 | 1338 |
| `(q - 3)/4` | 172 | 262 | 344 |
| `a`, `b`, `c_or_d`, each | 89 | 134 | 175 |
| hints of `E_com` | 16 | 16 | 16 |
| padding | 5 | 6 | 1 |
| total | 1107 | 1690 | 2223 |

## 2. Verification with and without decompression

Megacycles, two kernel points with the check at the gluing, one
half-chain, the same signatures and messages in every dimension-4 row; one
session on CPU 13, three passes, the median of the three:

| verifier | I | III | V | over dim 2 | over C |
|---|---|---|---|---|---|
| compact, from bytes | 29.06 | 73.48 | 180.01 | 2.61 / 2.47 / 2.26 | 2.65 / 2.53 / 2.41 |
| uncompressed, points given | 26.50 | 67.08 | 163.25 | 2.38 / 2.25 / 2.05 | 2.42 / 2.31 / 2.19 |
| uncompressed, from bytes | 26.60 | 67.24 | 163.82 | 2.39 / 2.26 / 2.06 | 2.43 / 2.32 / 2.19 |
| dimension 2, Rust | 11.13 | 29.80 | 79.70 | | |
| C reference, assembly build | 10.95 | 29.02 | 74.64 | | |

Decompression costs the verifier 2.56 / 6.40 / 16.76 Mc, that is 8.8 /
8.7 / 9.3 percent of a compact verification.

2026/2983, Table 2, as ratios only, on their machine and for their
uncompressed format: verification 2.63 / 2.48 / 2.37 times SQIsign v3.0 on
Broadwell, 2.79 / 2.58 / 2.47 on plain C.

### What the uncompressed verifier is

`sqisign-verify`, cargo feature `uncompressed`, module
`hd::self_contained::uncompressed`: bench only, hidden from the
documentation, not a format of the crate. It receives `A_com`, `q` and the
two points on `E_chl`, under the compact public key, and:

1. checks the key's hints as the compact verifier does, and finds the
   canonical hints of `E_com` itself (the format has none);
2. computes the challenge curve with the compact verifier's code, without
   pushing any point through the challenge isogeny;
3. builds the basis `(P1, P2)` of `E_com[2^r]` as the compact verifier does;
4. runs the input checks of 2026/2983, Appendix A.1, at our torsion `2^r`:
   both points on `E_chl`, `[2^r] R1 = [2^r] R2 = 0`, and
   `e(R1, R2) = e(P1, P2)^q` by two Weil pairings of order `2^r`, with
   `e(P1, P2)` of exact order `2^r`. The branch has a pairing of that
   order, so no check was left out;
5. runs the compact verifier's own test on `q`, two squares, kernel setup,
   chain and final checks.

What it no longer does is what the stage profile shows: three points
through the challenge isogeny and their lifts, the pairing on the key's
curve and the order check on it, the rescaled basis of `E_chl` (2.17 to
0.25 Mc at level I, the hint search included), and the discrete logarithm
with the two double scalar multiplications that rebuild `R1` and `R2`
(1.44 Mc, against 1.08 Mc for the checks of A.1). The chain itself is the
same to within the noise.

Two remarks on the comparison:

- The entry from bytes takes each point as x and a sign, which costs two
  square roots: 0.10 / 0.16 / 0.57 Mc more than with the points given.
- The key's basis is still lifted to full points on this path although
  only x-coordinates are needed for the challenge kernel, so the
  uncompressed figures are slightly on the high side.

### Check against the compact verifier

`check/level-*.txt`, from `uncompressed_check`: 1000 signatures at level I
under 10 keys, 200 each at levels III and V under 8 keys. Every one is
accepted by the compact verifier and by the uncompressed one, from affine
points and from the layout, with two points and one half-chain and with
four points and two half-chains. Tampered, every one is rejected: `R1`
replaced by `[3] R1`, `[2] R1`, `-R1` or `R1 + R2`, the two points
exchanged, one bit of `x(R1)` flipped, `q + 4`. `R1 + R2` keeps the
pairing and is rejected by the chain (the middle test), the others by the
input checks.

One input is accepted, as it should be: `(-R1, -R2)`, the images under the
negated response, which is a response of the same degree. In this format
that is a second signature of the same message.

### Signing side

From the signing profile of the fast signer
(`../2026-12-07-fast-sign/profile-after`), the two stages counted as
compression: the hinted basis of the commitment curve with the change of
basis by Tate pairings, and the action matrix with the scalars and the
encoding:

| level | sign | hinted basis, change of basis | matrix, scalars, encoding | both | share |
|---|---|---|---|---|---|
| I | 46.59 | 6.25 | 0.24 | 6.50 | 13.9 % |
| III | 142.63 | 16.62 | 0.57 | 17.18 | 12.0 % |
| V | 283.93 | 42.98 | 0.38 | 43.37 | 15.3 % |

Megacycles, medians of the profiled run (46.30 / 142.50 / 285.24 in the
timing session of that day). This is an upper bound on what an
uncompressed signer would save: it still needs a basis of `E_com` and the
images of that basis.

## 3. How it was run

`timing/commands.txt` has the preparation and the launch line,
`timing/session.log` the passes. One build with
`PAPER_FEATURES=uncompressed`, three passes, each after the averaged quiet
rule (1-minute and 5-minute load under 0.10). The verification rows of the
three passes agree within 0.6 percent. The rows that moved by more than
1.5 percent between passes 1 and 2 are key generation and signing rows,
which this session does not use (`timing/numbers.json`).

The uncompressed rows come from `paper` (feature `uncompressed`,
`src/uncompressed_rows.rs`): `dim4-<level>-verify-uncompressed`,
`-verify-uncompressed-bytes`, the stage profiles `-stages-*.csv` with every
slot and sub-slot, and `-sizes.csv`. `uncompressed_report.py` builds the
tables:

    python3 uncompressed_report.py sessions/2026-12-08-uncompressed sessions/2026-12-07-fast-sign/profile-after

## 4. Three checks on paper-dim4/main_standalone.tex (read only)

- MIKE and the two-point technique: credited. "Its fourfolds carry an
  automorphism $[i]$ of order 4 that the chain respects, which MIKE uses to
  compute each step from two points above the kernel instead of
  four~\cite[Appendix E.2]{BDD+26}; our two-point verifier adapts this
  idea."
- 139 bytes against the original SQIsignHD size claim (6.5 lambda bits):
  missing. No mention of 6.5 lambda or of the original claim was found; the
  size is set against the 200 bytes of the specification.
- The file has no section on one half-chain and does not cite 2026/2983.
  Its tables still have the earlier figures (76.5 Mc verification, 360.5 Mc
  signing at level I). It is not the current draft.
