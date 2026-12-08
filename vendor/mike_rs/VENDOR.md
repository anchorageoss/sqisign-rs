# mike_rs, vendored

MIKE as released, for the examples and the tests of "one key, both roles"
in sqisign-rs (README, "One key, both roles"). The published crates
`sqisign-rs` and `sqisign-verify` do not depend on this crate: it is a
dev-dependency of `sqisign-rs` (the examples `one_key` and
`bitcoin_checklist`, the tests behind `--features mike-compat`), it is not
a member of the workspace, and `cargo tree -e normal` on the two published
crates never reaches it.

| | |
|---|---|
| upstream | <https://github.com/tensor-MIKE/mike_rs> |
| commit | `0d79121dad71d1211c68f1f20e4d843fd44faf91` ("allow mike_rs to compile stable builds of rust by upgrading the fp2 crate to 0.5", 2026-10-06 16:14:56 +0100) |
| license | Apache-2.0, the file `LICENSE` here is upstream's, byte for byte (SHA-256 `919fea7000372cb486bb6463307c230424841efc5ac8fdbcb2c48a1db0902e35`); the sqisign-rs workspace is Apache-2.0 OR MIT, so the vendored crate is used under Apache-2.0 |
| copied | `Cargo.toml`, `LICENSE`, `README.md`, `.gitignore`, `src/`, `benches/`; not copied: `.git`, `.github/` (upstream's CI), `Cargo.lock` (the workspace lock file applies) |

## What changed

One parameter set added, and the manifest:

- `src/fields/mod.rs`: the modulus `MIKE_SQI_I_MODULUS` of
  `p = 3 * 2^324 - 1` (six 64-bit limbs) and the field types `MikeSqiIFp`,
  `MikeSqiIFp2` through the `fp2` crate's macros, as the other moduli.
- `src/mike/public_parameters.rs`: the module `mike_p324_3_parameters`
  with `F = 324`, `C = 3`, `E = 228`, `N_P324_3 = 29` and the constants `A`,
  `A24 = (A + 2) / 4`, `x(P)`, `x(Q)`, `x(P - Q)` of MIKE's starting curve
  and its basis of `E_0[2^(e+2)]`, in the layout of the other sets.
- `src/mike/mod.rs`: the instance `MIKE_P324_3`.
- `src/mike/test_data.rs` and the known-answer test macro in
  `src/mike/mike_impl.rs`: the module `mike_p324_3_test_data` (Alice's and
  Bob's keys for the seeds `[0u8; 48]` and `[1u8; 48]` and their shared
  secret) and its `mike_kat!` instantiation, so the crate's own suite covers
  the new set the way it covers the published ones.
- `Cargo.toml`: `publish = false`, and `edition = "2021"` where upstream
  has `"2024"`. The sqisign-rs workspace keeps Rust 1.80 as its minimum, and
  a 1.80 Cargo must be able to read every manifest the workspace names even
  for a build that never compiles this crate. The sources are unchanged and
  build as they are under the 2021 edition; the crate itself still needs
  Rust 1.85 (its dependencies do), which only the tests and examples that
  use it require.
- `src/elliptic/test_data.rs`: a leading blank line removed, so
  `cargo fmt --check` passes; no code changed.

The constants were derived by mike_py (upstream
<https://github.com/tensor-MIKE/mike_py>, commit
`4c9bbf330ffaad86d5474526c97f5faeaaa18b36`, Apache-2.0, not vendored),
whose class derives every constant of a set from `(f, c, e)` exactly as it
does for its own sets (`Mike._precompute_starting_curve_data`): the
starting curve `E_0: y^2 = x^3 - x` carried to its Montgomery model with
`Q_0` above `(0, 0)`, the basis of `E_0[2^(f-1)]` lifted to order `2^f`
and multiplied by `2^(f - e - 2)`. The same run of mike_py wrote the record
`crates/sqisign-rs/tests/vectors/mike_p324_3.txt` that the `mike_compat`
test reads: two key pairs with their kernels and their shared secret. The
test-data seeds are the ones upstream's `mike_kat!` tests use, so
`cargo test` in this directory at this set is mike_rs against mike_py byte
for byte: key generation and shared secret. MIKE's other sets are
untouched; MIKE's own level-I sets stay selectable as upstream has them
(`MIKE_I`, with `--features conservative_parameters` for the rigorous one).

`tools/gen-mike-params/gen_mike_params.py` copies the starting curve and
the basis of this set into `crates/sqisign-rs/src/mike/params.rs`, the only
MIKE data the published crates carry, and `--check` diffs the two.

## Why this prime

SQIsign's level-I prime, `3 * 2^324 - 1`, carries MIKE unchanged with its
fast level-I walk length `e = 228` (`e <= f - 2` holds with room, `E_0[2^(e+2)]`
is rational). Asked on the pqc-forum list on 2026-10-06 whether MIKE could
run on it, one of MIKE's authors answered: "we can use any prime p as long
as a large enough power of 2 divides p+1 ... for your use case you could
simply reuse the exact same primes as for SQIsign".
