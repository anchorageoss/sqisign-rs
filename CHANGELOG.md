# Changelog

## 0.8.2

For measurement only. Signatures are unchanged.

- `CompactSignStats` has one more counter, `restarts_no_basis`: of the
  commitments given up, those whose curve has no hinted basis.
- Bench tools under `paper-dim4` updated: the session uses the same run
  counts at the three levels, the aggressive run times the strict verifier
  with its test, a new tool records the response lattices of many keys,
  and `paper-dim4/next-run` holds the one command that runs them.

From pbarreto-crypto/sqisign-rs at dd3e352, by Paulo Barreto.

## 0.8.1

The dimension-4 signer (feature `compact`) samples its response more
strictly. Signatures for a given seed differ from 0.8.0. The verifier, the
formats, the sizes and the dimension-2 signer are unchanged.

From pbarreto-crypto/sqisign-rs at 80b0c5d, by Paulo Barreto.

### Changed

- The signer draws each coordinate of a response with 128 bits of slack
  (it was 64).
- It computes its sampling box exactly from the quadratic form, so the box
  contains the ball whatever basis the lattice reduction returned.
- When the norm of the auxiliary ideal is not coprime to that of the
  commitment ideal, it draws the auxiliary ideal again instead of giving
  up the commitment.
- The compact vectors under `sqisignhd-harness/round3/Data` are
  regenerated: the signer consumes its randomness differently.

No constant-time review was done on the new code.

## 0.8.0

The compact wire format changed. A compact signature is now the canonical
one of four that the chain accepts, and the verifier rejects the other
three. Signatures made by 0.7 do not all verify. The compact size (139 /
212 / 278 bytes), the compact key, and the standard and compressed
formats are as before.

Ported from pbarreto-crypto/sqisign-rs at 771a4b2, by Paulo Barreto.

### Changed

- Unique compact format (feature `compact`). The signer follows two
  rules. It issues a response only if it is primitive and its degree `q`
  has `9q >= 2^e` (`CompactSignStats::response_not_unique` counts the
  samples left out). Of the four multiples of the response by `1`, `-1`,
  `1 + 2^(r-1)` and `-1 - 2^(r-1)` it sends the one whose first odd scalar
  among `a` and `b` has bits 1 and `r - 1` zero. The verifier rejects the
  other three with the new `HdReject::NonCanonicalResponse`. No second
  signature is known for this format. Strong unforgeability is not proven.
- The explicit entry (`hd_verify_explicit`) is not affected: it has no
  canonical-response check and its verdicts are as in 0.7.1.
- The compact vectors under `sqisignhd-harness/round3/Data` are
  regenerated for the unique format.

### Added

- Aggressive format (`sqisign_verify::hd::aggressive`, feature `compact`):
  128 / 195 / 257 bytes at levels I / III / V. A label of `r - 2` bits
  replaces the degree and the scalars are divided by a unit. A fast
  verifier (the middle test only), a strict verifier (it also evaluates
  one image and recovers the integers of the degree), and the conversions
  `compact_to_aggressive` and `aggressive_to_compact`. The decoder rejects
  the known other encodings of a signature. The aggressive format is not
  strongly unforgeable.
- `sqisign_verify::hd::is_candidate_degree`: the trial-division part of
  the degree test alone.
- Lab feature `light-primes` (`sqisign-rs`, off by default): lighter
  primality tests in the signers. Lab feature `toy` (`sqisign-verify`, off
  by default): a 55-bit prime and toy levels, small enough to try every
  input. Not a parameter set.
- `paper-dim4/dim4_run.sh` and `paper-dim4/aggressive_run.sh` (see
  `paper-dim4/DIM4_RUN.md`), and the bench tools `aggressive`,
  `multiples` and `toy`.

### Measured

Session `DIM4SQI-2026-12-13-0011-0a9264e`, millions of cycles at levels
I / III / V, one pinned core of an n2-standard-32:

- compact verification, two points and one half-chain: 28.8 / 73.3 /
  178.7; with `light` 26.2 / 66.6 / 162.5. Every verification and signing
  row is within 0.9 percent of the session of 2026-12-12 on the fork.
- compact signing (`light-primes`): 45.2 / 136.6 / 274.2. The signer draws
  118.92 samples per signature at level I.
- aggressive verification: fast 22.0 / 56.2 / 139.9, strict 25.7 / 65.5 /
  162.8.

## 0.7.1

- `hd_verify_explicit` reads `HdVerifyOptions::light` (feature `compact`):
  the lighter forms of the fixed part that apply to explicit data (the
  kernel generators from two columns, orbit products in the dual steps,
  x-only ladders in the image condition), off by default, with the same
  verdict and report as without it on every input
  (`crates/sqisign-rs/tests/hd_explicit.rs`).

## 0.7 (unreleased)

Randomisable keys and the Bitcoin key-management checklist, on the round-3
primes. Release 0.6 dropped key randomisation with the round-2 primes;
this brings it back on SQIsign round-3 keys. Everything here is behind
features that are off by default, and experimental. The base scheme does
not move: the 300 known-answer vectors, the formats and the default build
are as in 0.6.

SQIsign signatures are not strongly unforgeable. This shows key management
on SQIsign keys. It is not a proposal to use SQIsign signatures on a
chain. The code is not audited, and `RandSK` is not constant time.

### Added

- Feature `rk` (both crates). `PublicKey::randomise` (`RandPK`, from the
  public key alone, in `sqisign-verify`), `SigningKey::randomise`
  (`RandSK`) and `SigningKey::ver_key` (`VerKey`), at levels I, III and V.
  The technique is that of PRISM-RK (ePrint 2026/1169): a walk of two
  isogenies of degree `2^(f-2)` from the key's curve, chosen by a hash of
  the key and `rho`. A derived key is an ordinary public key; the verifier
  is unchanged. With `compact`, the same on compact (dimension-4) keys at
  the three levels (`CompactPublicKey::randomise`,
  `CompactSigningKey::{randomise, ver_key}`).
- `sqisign_verify::rk::hd` and `sqisign_rs::rk::hd`: unhardened child,
  hardened child, Taproot-style commitment with `verify_commitment`,
  silent-payment output and spend. Each is `RandPK` / `RandSK` with a
  domain-separated `rho`. The module sits under `rk` because
  `sqisign_verify::hd` is the dimension-4 verifier.
- MIKE at level I, on the shared prime `3 * 2^324 - 1`
  ([paper](https://mike.isogeni.es/mike.pdf),
  [mike_rs](https://github.com/tensor-MIKE/mike_rs)):
  `PublicKey::{from_mike_bytes, to_mike_bytes}` and
  `SigningKey::from_mike_secret`. The published crates carry MIKE's
  starting curve and basis for this set and nothing else of MIKE
  (`crates/sqisign-rs/src/mike/params.rs`, generated by
  `tools/gen-mike-params`, digest-checked in a test).
- `vendor/mike_rs`: MIKE's reference implementation with the shared set
  added, under its Apache-2.0 license, with `VENDOR.md`. A dev-dependency
  for the examples and tests only; not a workspace member and not in the
  published crates.
- Feature `mike-compat` (`sqisign-rs`): no library code, it gates the
  tests and the example that run against the vendored MIKE.
- Examples `randomisable_keys`, `one_key` and `bitcoin_checklist`. The
  last prints the eight-row checklist of
  [conduition's post](https://conduition.io/cryptography/isogenies-intro)
  ("Rerandomizable Public Keys"); seven rows are done and multisig is
  pending.
- Known-answer vectors for derived keys at levels I, III and V
  (`crates/sqisign-rs/tests/vectors/rk_*.txt`): master key, `rho`, derived
  public key, derived secret key, a signature. The level-I file also has
  the key of a MIKE secret.
- `crates/sqisign-rs/benches/rk.rs`: cycle counts of the new operations.
- `sqisign_verify::hd::hd_verify_explicit` (feature `compact`): the
  dimension-4 check on data the caller supplies in full, two curves, a
  basis of the `2^r`-torsion with its images, the degree `q` and the two
  squares with `q + a_1^2 + a_2^2 = 2^e`, for an even `e` given at run
  time. The compact verifier is unchanged; its setup now ends in a shared
  function that takes the chain length as a value. The sum of the two
  squares may be composite and the squares may share a factor
  (`crates/sqisign-rs/tests/hd_explicit.rs`). The chain and the image
  condition fix the image points only up to the scalars `c` with
  `c^2 = 1` modulo `2^r`; the option `bind_images` also compares the third
  component of the image with them, at one more evaluation, and leaves
  the common sign alone.
- `HdVerifyOptions::light` and `HdVerifyOptions::skip_primality` (feature
  `compact`), by Paulo Barreto. Both are experimental and off by default;
  the defaults and the formats do not change. `light` reorganises what
  the compact verifier computes outside the chain (the challenge recovery
  from the ladder's final state, the kernel generators from two columns,
  orbit products and x-only ladders in the image check) and accepts the
  same set: 26.1 / 66.3 / 161.8 million cycles against 28.8 / 73.0 /
  178.5 with two kernel points and one half-chain, 9 percent less.
  `skip_primality` leaves out the Miller-Rabin rounds on `2^e - q`: 25.2 /
  64.0 / 158.0, 12 percent less, and the accepted set grows by the
  composite `2^e - q` on which the two-squares routine still succeeds.
  `hd_verify_explicit` reads neither. Session and review:
  `paper-dim4/bench/sessions/2026-12-08-light`.
- Feature `divstep-inv` (`sqisign-verify`): every field inversion by
  division steps (Bernstein-Yang) instead of the exponentiation. Lab
  only, off by default, and not to be used where operands are secret: the
  feature is crate-wide, so it reaches signing through `Fp::inv`. On
  x86-64 the masks of the final normalisation compiled to a branch and
  dudect gave `|t|` from 10 to 47; with the masks behind
  `core::hint::black_box`, as committed, below 2.9 (at most 3.4 in three
  later runs on a busier machine), which is a measurement on one compiler
  and one target and no guarantee.

### Changed

- `HdVerifyOptions` has the two fields above: a struct literal now needs
  them or `..Default::default()`.
- The dimension-4 verifier keeps the Weil pairing of the canonical basis
  as a fraction and normalises with one inversion, 11 inversions fewer on
  every path. No verdict and no vector changes.

- The tail of key generation is a function of its own
  (`sqisign::key_from_images`, `compact::compact_key_from_images`), shared
  with `RandSK`. `ec_montgomery_coefficients` is split out of
  `ec_theta_to_montgomery`. `sqisign::Params` is `Clone` and carries
  `equiv_norm_bits`. No output changes.

### Limits

- The domain separation strings carry the crate's name and are
  provisional, and so are the known-answer vectors that depend on them.
- The joint security of one curve used for signing and for key agreement
  is not analysed.
- `RandPK` children sign but do not do key agreement. A hardened child
  drawn from the seed is a new MIKE key pair and does both.
- There is no NUMS curve, so a commitment cannot disable its key path.
- Multisig is not built.
- MIKE shares a prime with SQIsign at level I only.

## 0.6 (unreleased)

**The version number.** crates.io has `sqisign-rs` and `sqisign-verify` at
0.5.0 (a round-2 release with the `kat-compat` and `sqisign-rk` features),
while the manifest on `main` says 0.4.0 and the release tags stop at
v0.4.31; the local branches assumed 0.5.0 for this work. This release is
the next breaking bump from what is published: the 0.6 line, both crates
together. The manifest carries 0.6.0 and the release workflow mints the
patch number from the commit height on `main` (`scripts/auto-version.sh`),
so the published version is 0.6.x. The workflow tags and makes the
GitHub release but does not publish to crates.io; publishing is
`cargo publish -p sqisign-verify` then `cargo publish -p sqisign-rs` from
the tagged release commit, by a maintainer with the credentials.

SQIsign round 3 is the crate. The round-2 implementation, its formats and
its extensions are removed; there is no compatibility layer and no
conversion of round-2 keys or signatures.

### Added

- SQIsign as submitted to NIST's third round (the-sqisign at tag
  `nist-v3`, commit `6d017708`): primes `3·2^324 − 1`, `27·2^500 − 1`,
  `17·2^664 − 1`; public keys of 83 / 129 / 169 bytes, signatures of
  200 / 306 / 406 bytes, secret keys of 270 / 417 / 549 bytes. The 300
  known-answer vectors of the reference are reproduced byte for byte
  (keys, signed messages), on the assembly kernels and on the portable
  fallback (`crates/kat`).
- Typed API: `Level1` / `Level3` / `Level5` (`sqisign_verify::Level`),
  `PublicKey<L>`, `Signature<L>`, `SigningKey<L>`, `generate`,
  `SigningKey::sign`, `PublicKey::{verify, prepare}`, byte codecs with
  `hybrid_array` lengths, the RustCrypto `signature` traits
  (`Verifier`, `SignatureEncoding`, `RandomizedSigner`). The signing
  key, the protocol-level secret keys and the secret-key encoding
  (`Zeroizing<Vec<u8>>`) zeroize on drop, and the signing path's secret
  intermediates are held in `Zeroizing` wrappers (SECURITY.md lists what
  is and is not covered). The verify crate is `no_std` and heap-free;
  signing uses fixed-precision integers (no `num-bigint`).
- `paper-dim4/`: a short paper on the dimension-4 format at the round-3
  parameters (one `main.tex`, `refs.bib`, figures and tables generated
  from `paper-dim4/BENCH.md` and `docs/COMPACT_R3.md`), with its
  one-session benchmark harness `paper-dim4/bench` and the session it
  reads in `paper-dim4/BENCH.md`.
  `compact_sign_stats` returns the signer's rejection-loop counts next to
  the signature length.
- The compressed format for round 3 ([COMPRESSION.md](COMPRESSION.md)):
  176 / 269 / 353 bytes, three matrix entries and four bits, the fourth
  entry recovered from two Weil pairings. `Signature::compress`,
  `CompressedSignature::{from_bytes, to_bytes, decompress}`,
  `PublicKey::verify_compressed`, and the slice API in
  `sqisign_verify::compressed`. Not in the specification. Recovery costs
  13 to 18 % of a verification (2.2 / 5.2 / 11.0 Mcycles).
- Field arithmetic chosen at run time: on x86-64 with BMI2 and ADX,
  inline-assembly Montgomery kernels of the reference's `broadwell`
  schedule (`mulx`/`adcx`/`adox`) with results in registers and an
  in-place API through the curve and theta layers; portable kernels of
  the same limb layout otherwise; the generated radix backends on other
  architectures. `SQISIGN_FORCE_PORTABLE=1` selects the portable kernels
  for testing (`sqisign_verify::fp::{force_portable_arithmetic,
  arithmetic_backend}`).
- `PreparedPublicKey` (the per-key work once), `verify_batch`,
  `verify_bytes_prepared`.
- Benchmarks in `rdtsc` cycles (`cargo bench -p sqisign-rs --bench
  bench`), a one-session table in [BENCH.md](BENCH.md) with the C
  reference's `broadwell` and `ref` builds named.
- The compact (dimension-4) format at levels III and V (`e = 264`, `346`;
  `r = 134`, `175`), next to level I: the scalars modulo `2^r` are 192-bit
  (`hd::W`), the degree and the norm equation 384-bit (`hd::U6`), and the
  non-residue tables of the basis-from-hint convention at III and V follow
  the rule of `hd::nqr_rule`.
- The two-point compact verifier computes each step's codomain on the ten
  orbits of its permutation: the dual null point and its inverse from the
  two pushed kernel points along one tree through the orbits (25
  multiplications each), the Hadamard transform of a fixed vector in 32
  additions and 4 doublings, the doubling constants on the orbits and
  only when a doubling follows. A step that reads a vanishing coordinate
  runs the four-point computation.
- The two-point compact verifier (`KernelPoints::TwoWithImageCheck`, not
  the default) checks at the gluing that the images of `g2`, `g3` are the
  permutations of those of `g0`, `g1` and that the gluing codomain's null
  point is fixed by the permutation, in release builds too, and falls
  back to four points otherwise.
- The compact verifier can compute one half-chain instead of two
  (`HalfChains::One`, a new field of `HdVerifyOptions`; not the default).
  The second half-chain is the first one read in another theta structure,
  which differs from the first's by the permutation `hd::VARPI` of the
  sixteen coordinates (index bits 0 and 1 exchanged, and 2 and 3) at every
  codomain from the gluing on. The middle comparison becomes
  `N ~ H(VARPI(N))` on the one middle null point, and the dual evaluation
  runs on `VARPI` of the point with the first half-chain's data. The first
  starting matrix is built alone (`hd::starting_symplectic_matrix_f1`); it
  equals the one built through the second. About 0.65 of the cycles of the
  two-point verifier with two half-chains, and 0.54 of its peak heap.
  Tests: `crates/sqisign-rs/tests/one_half.rs`. Struct literals of
  `HdVerifyOptions` need the new field.
- The compact signer reduces its response lattice once per commitment
  instead of once per sample (`quat::lattice::BallSampler`): the same
  signature bytes and the same sample counts for the same key, message and
  randomness (`crates/sqisign-rs/tests/response_loop.rs`, against the old
  loop kept behind the feature `reference-loop`). Signing medians go from
  356 / 902 / 1707 to 46 / 143 / 285 megacycles at levels I / III / V
  (`paper-dim4/bench/sessions/2026-12-07-fast-sign`).
- The compact signature is bit-packed: `A_com` as two `⌈log2 p⌉`-bit
  integers, `(q − 3)/4` in `e − 2` bits, three scalars of `r` bits, two
  hint bytes, least significant bit first, zero padding: 139 / 212 / 278
  bytes at levels I / III / V (142 / 214 / 280 with whole bytes). The
  decoder rejects a coordinate not below `p` and a nonzero padding bit.
- The compact verifier's checks before the chain: the goodness test on `q`
  repeated before Cornacchia (`hd::is_good_degree`: `q < 2^e`, `2^e − q`
  congruent to 1 modulo 4 and passing forty Miller-Rabin rounds with the
  first forty primes as bases), the hints of both curves required to be
  the canonical ones, both pairings required to have exact order `2^r`.
  The compact signer applies the same degree test and the bound
  `v_2(a_2) ≤ 40` to every candidate, and starts over with a fresh
  commitment after 4096 samples without a good degree.
- The compact (dimension-4) format at level I behind the `compact`
  feature, experimental ([docs/COMPACT_R3.md](docs/COMPACT_R3.md)): our
  instantiation of SQIsignHD (ePrint 2023/436) on `3·2^324 − 1` with
  `e = 174`, `r = 89`; the round-2 dimension-4 layer re-parameterised over
  the prime, without `crypto-bigint`; 142-byte signatures, 84-byte keys;
  verification 122 Mcycles (ten times the two-dimensional verifier),
  signing 538 Mcycles on average (a rejection loop on the response
  degree). `CompactPublicKey`, `CompactSignature`, `CompactSigningKey`,
  `generate_compact`. Self-generated vectors are accepted by the SQIsignHD
  library's unmodified Sage verifier at these parameters and the tampered
  ones rejected (`sqisignhd-harness/round3`). The default build carries
  no dimension-4 code. The 0.4.x compact verifier's final image check
  (the paper's) is present here as it was there.

### Removed

- Everything round 2: keys, signatures, the standard / expanded /
  compressed / compact (dimension-4) formats, the `sqisign-rk`
  rerandomizable keys, the `kat-compat` feature and the signer-side
  canonical matrix, the `num-bigint` quaternion layer, the round-2 KATs.
- `ZeroizingAllocator`, the `enable_secure_allocator!` macro and the
  `crates/alloc` audit crate: they scrubbed the round-2 signer's heap
  big-integer temporaries, which the round-3 signer does not have (its
  integers are fixed-precision and live on the stack or in the key).
- `-C target-cpu=native` from `.cargo/config.toml`: it made the
  saturated-limb build slower (level V verification 97.5 against 89.5
  Mcycles without it). Builds are of the default target; the kernels
  dispatch on CPUID.

### Not in this release

- SQIsign-RK on round 3: not planned; it lives in eclipse-rs on ECLIPSE keys.

### Migration

0.5.0 (and 0.4) round-2 keys and signatures do not decode: `PublicKey::from_bytes`
and `Signature::from_bytes` take the round-3 lengths (83 / 129 / 169 and
200 / 306 / 406 bytes). Generate round-3 keys with `generate::<Level1>`.
The default level is no longer implied: `PublicKey<Level1>` where 0.5 had
`PublicKey`. `SecretKey` is `SigningKey<L>`; `keypair` is `generate`;
`sqisign_rs::sign::sign` is `SigningKey::sign`. The compressed format is
`Signature::compress()` and `PublicKey::verify_compressed` (or the
`Verifier` impl); verification no longer detects the format from the
length.

## 0.5.0 and 0.4.x

SQIsign round 2 (v2.0): the standard, expanded, compressed and compact
formats, SQIsign-RK. See the git history before `75671c1`.
