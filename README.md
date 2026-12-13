# sqisign-rs

[![crates.io](https://img.shields.io/crates/v/sqisign-rs.svg)](https://crates.io/crates/sqisign-rs)
[![docs.rs](https://docs.rs/sqisign-rs/badge.svg)](https://docs.rs/sqisign-rs)
[![KAT](https://github.com/anchorageoss/sqisign-rs/actions/workflows/kat.yml/badge.svg?branch=main)](https://github.com/anchorageoss/sqisign-rs/actions/workflows/kat.yml)
[![Tests](https://github.com/anchorageoss/sqisign-rs/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/anchorageoss/sqisign-rs/actions/workflows/tests.yml)

A pure Rust implementation of SQIsign as submitted to the third round of
NIST's post-quantum signature process: key generation, signing and
verification at levels I, III and V. The 300 known-answer vectors of the
reference are reproduced byte for byte. The verifier of the standard
format is `no_std` and heap-free.

Next to the standard signature there are smaller formats of this crate's
own: a compressed one, and a compact one verified in dimension 4, with a
still smaller aggressive variant.

> **Not audited.** Verification of the standard format is designed to be
> constant-time; signing is variable-time by design. The compact format is
> experimental and not constant time. SQIsign signatures are not strongly
> unforgeable. See [SECURITY.md](SECURITY.md).

## Quick start

```rust
use sqisign_rs::{generate, Level1, PublicKey, SigningKey};

let mut rng = rand_core::OsRng;

let (pk, sk): (PublicKey<Level1>, SigningKey<Level1>) = generate(&mut rng);
let sig = sk.sign(b"hello world", &mut rng)?;
pk.verify(b"hello world", &sig)?;
```

Levels III and V are the type parameter: `generate::<Level3>(&mut rng)`.
For a verifier only, depend on
[`sqisign-verify`](https://crates.io/crates/sqisign-verify).

## Signature formats

Sizes in bytes at levels I / III / V:

| format | signature | public key | verified by |
|---|---|---|---|
| standard | 200 / 306 / 406 | 83 / 129 / 169 | any round-3 verifier |
| compressed | 176 / 269 / 353 | 83 / 129 / 169 | this crate |
| compact (dimension 4) | 139 / 212 / 278 | 84 / 130 / 170 | this crate, feature `compact` |
| aggressive (dimension 4) | 128 / 195 / 257 | 84 / 130 / 170 | this crate, feature `compact` |

### Standard

The format of the specification. Keys and signatures are fixed-length
byte arrays with strict decoders.

```rust
use sqisign_rs::{generate, Level1, PublicKey, Signature, SigningKey};

let (pk, sk): (PublicKey<Level1>, SigningKey<Level1>) = generate(&mut rng);
let sig = sk.sign(b"hello world", &mut rng)?;

let pk_bytes = pk.to_bytes(); // 83 bytes
let sig_bytes = sig.to_bytes(); // 200 bytes
let pk = PublicKey::<Level1>::from_bytes(&pk_bytes)?;
let sig = Signature::<Level1>::from_bytes(&sig_bytes)?;
pk.verify(b"hello world", &sig)?;
```

### Compressed

A standard signature with one entry of its matrix dropped. The verifier
recovers the entry from two pairings on data it already has. Anyone can
compress a standard signature; no secret is needed.

```rust
let compressed = sig.compress(); // 176 bytes
pk.verify_compressed(b"hello world", &compressed)?;
```

### Compact (dimension 4), experimental

The signer sends the commitment curve, three scalars
and the degree of the response; the verifier checks the response through
an isogeny in dimension 4. A compact key is its own kind of key: it does
not verify standard signatures, and a standard key does not verify compact
ones. Enable the feature `compact`.

```rust
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::level1;
use sqisign_rs::{generate_compact, CompactPublicKey, CompactSignature, Level1, Verifier};

const N: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;

// the compact signer draws from a SHAKE stream; seed it from the system
let mut seed = [0u8; 32];
rand_core::RngCore::fill_bytes(&mut rand_core::OsRng, &mut seed);
let mut rng = ShakeRng::new(&seed, b"example");

let (pk, sk) = generate_compact::<Level1, N>(level1(), &mut rng).expect("keygen");
let sig = sk.sign(b"hello world", &mut rng)?; // 139 bytes
pk.verify(b"hello world", &sig)?;

let pk = CompactPublicKey::<Level1>::from_bytes(pk.as_bytes())?; // 84 bytes
let sig = CompactSignature::<Level1>::from_bytes(sig.as_bytes())?;
pk.verify(b"hello world", &sig)?;
```

The verifier above pushes four kernel points through two half-chains. Two
cheaper ways to run it give the same verdict and are off by default. They
are options of `sqisign-verify` (feature `compact`):

```rust
use sqisign_verify::hd::{hd_verify_bytes_with, HalfChains, HdVerifyOptions, KernelPoints};

let fast = HdVerifyOptions {
    kernel_points: KernelPoints::TwoWithImageCheck,
    half_chains: HalfChains::One,
    ..Default::default()
};
let (verdict, _report) =
    hd_verify_bytes_with::<Level1>(sig.as_bytes(), pk.as_bytes(), b"hello world", &fast);
verdict?;
```

A third option, `light: true`, is experimental and off by default: the
same verdicts with a lighter fixed part (see Performance).

Since 0.8 the compact format is unique. The signer follows two rules:

1. It issues a response only if it is primitive and its degree `q` has
   `9q >= 2^e`. Other samples are drawn again.
2. The four multiples of the response by `1`, `-1`, `1 + 2^(r-1)` and
   `-1 - 2^(r-1)` all pass the chain. The signer sends one of them: the one
   whose first odd scalar among `a` and `b` has bits 1 and `r - 1` zero.

The verifier rejects the other three multiples
(`HdReject::NonCanonicalResponse`). No second signature is known for this
format. Strong unforgeability is not proven. The wire format changed with
this: a signature made by 0.7 verifies only if it happens to be the
canonical one of its four.

### Aggressive (dimension 4), experimental

The smallest format: 128 / 195 / 257 bytes. It replaces the degree of the
compact signature by a short label and divides the scalars by a unit, so
the verifier needs no sum of two squares and no primality test. Anyone can
convert a compact signature; no secret is needed. The key is the compact
key.

```rust
use sqisign_verify::hd::{
    aggressive_verify_bytes, aggressive_verify_strict_bytes, compact_to_aggressive_bytes,
};

let mut agg = [0u8; 128];
compact_to_aggressive_bytes::<Level1>(sig.as_bytes(), &mut agg)?;

// fast: the middle test only
aggressive_verify_bytes::<Level1>(&agg, pk.as_bytes(), b"hello world")?;
// strict: also the image, which gives back the integers of the degree
aggressive_verify_strict_bytes::<Level1>(&agg, pk.as_bytes(), b"hello world")?;
```

The decoder rejects the known other encodings of a signature (the sign of
the label, the sign and the top bits of the scalars). The aggressive
format is not strongly unforgeable.

## Randomisable keys, experimental

`RandPK` derives a child public key from a public key and a public value
`rho`, `RandSK` derives the matching signing key, and `VerKey` checks the
pair. The verifier does not change. Child keys, a Taproot-style commitment
and silent payments are built on it, following
[conduition's checklist](https://conduition.io/cryptography/isogenies-intro).
At level I a [MIKE](https://mike.isogeni.es/mike.pdf) key pair is also a
SQIsign key pair, on the shared prime `3 * 2^324 - 1`. Feature `rk`, at
levels I, III and V, for standard and compact keys.

```rust
use mike_rs::mike::MIKE_P324_3;
use sqisign_rs::{Level1, PublicKey, SigningKey};
use sqisign_verify::rk::hd;

// One key: a MIKE key pair is a SQIsign key pair.
let (mike_pk, mike_sk) = MIKE_P324_3.keygen_seeded(&seed)?;
let pk = PublicKey::<Level1>::from_mike_bytes(&mike_pk.encode())?;
let sk = SigningKey::<Level1>::from_mike_secret(&mike_sk.encode())?;

// RandPK from public data, RandSK by the signer, VerKey on the pair.
let child_pk = pk.randomise(rho)?;
let child_sk = sk.randomise(rho)?;
assert!(child_sk.ver_key(&child_pk, &mut rng));

// The child is an ordinary key: it signs, and only it verifies.
let sig = child_sk.sign(b"hello world", &mut rng)?;
child_pk.verify(b"hello world", &sig)?;
assert!(pk.verify(b"hello world", &sig).is_err());

// Child keys: unhardened from the public key, hardened from the secret key.
let unhardened_pk = hd::derive_child_unhardened(&pk, 7)?;
let unhardened_sk = sk.derive_child_unhardened(7)?;
let (hardened_sk, hardened_pk) = sk.derive_child_hardened(7)?;

// Taproot-style commitment to a script root: key path and script path.
let output_pk = hd::tweak_public_key(&pk, &root)?;
let output_sk = sk.tweak(&root)?;
assert!(hd::verify_commitment(&output_pk, &pk, &root));

// Silent payment: a MIKE shared secret picks the output key.
let paid_pk = hd::silent_payment_output(&pk, &sender_sk.shared_secret(&mike_pk)?, 0)?;
let spend_sk = sk.silent_payment_spend(&mike_sk.shared_secret(&sender_pk)?, 0)?;
```

This runs as [`examples/one_key.rs`](crates/sqisign-rs/examples/one_key.rs).
The whole checklist, row by row:

```sh
cargo run --release -p sqisign-rs --example bitcoin_checklist --features mike-compat
```

At level I `RandPK` costs 8.4 million cycles, `RandSK` 107.8 and `VerKey`
26.7. A derived key signs and verifies at the cost of any other key.

> SQIsign signatures are not strongly unforgeable. This shows key
> management on SQIsign keys. It is not a proposal to use SQIsign
> signatures on a chain. Experimental and not audited. `RandSK` is not
> constant time. The joint security of one curve used for signing and for
> key agreement is not analysed. `RandPK` children sign but do not do key
> agreement; a child MIKE key pair drawn from the seed does both. There is
> no NUMS curve, so a commitment cannot disable its key path. Multisig is
> not built. The technique is PRISM-RK's (ePrint 2026/1169).
> [mike_rs](https://github.com/tensor-MIKE/mike_rs) is vendored for the
> examples and tests only.

## Performance

Millions of cycles at levels I / III / V, on one pinned core of an
n2-standard-32, release build without a target-cpu flag, session
`DIM4SQI-2026-12-13-0011-0a9264e`. The signers of this session are built
with the lab feature `light-primes`.

| operation | standard | compressed | compact | C reference |
|---|---|---|---|---|
| key generation | 31.8 / 103.4 / 239.4 | as standard | 34.0 / 121.6 / 239.1 | 31.5 / 104.2 / 220.1 |
| sign | 90.3 / 323.9 / 631.6 | as standard | 45.2 / 136.6 / 274.2 | 91.6 / 319.5 / 676.3 |
| verify | 11.1 / 29.8 / 79.6 | 13.2 / 35.2 / 93.3 | 75.2 / 192.2 / 479.2 | 11.0 / 28.9 / 74.5 |
| verify, two points | | | 46.7 / 117.6 / 289.1 | |
| verify, two points, one half-chain | | | 28.8 / 73.3 / 178.7 | |
| the same with `light` | | | 26.2 / 66.6 / 162.5 | |

The compact signer is 2.0 to 2.4 times as fast as the standard one. Its
verifier costs 2.0 to 2.4 times the standard verifier at best.

The aggressive format, same day and core, medians of 100 runs
(`AGGRESSIVE-2026-12-13-0040-0a9264e.txt`): the fast verifier takes
22.0 / 56.2 / 139.9 and the strict one 25.7 / 65.5 / 162.8, against
25.7 / 65.0 / 161.1 for the compact verifier in that run. The raw files
are under `paper-dim4/bench/sessions`.

## Tests and benchmark

```sh
cargo test -p sqisign-kat --release --test kat
cargo test -p sqisign-verify -p sqisign-rs --release --features compact,rk
cargo test -p sqisign-rs --release --features mike-compat

cd paper-dim4/bench
cargo build --release --bin paper
taskset -c 2 ./target/release/paper --out out    # one pinned core, Linux
```

## License

Apache-2.0 OR MIT
