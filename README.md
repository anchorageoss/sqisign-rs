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

Next to the standard signature there are two smaller formats of this
crate's own: a compressed one, and a compact one verified in dimension 4.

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

The smallest format. The signer sends the commitment curve, three scalars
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
};
let (verdict, _report) =
    hd_verify_bytes_with::<Level1>(sig.as_bytes(), pk.as_bytes(), b"hello world", &fast);
verdict?;
```

## Performance

Millions of cycles at levels I / III / V, on one pinned core of an
n2-standard-32, release build without a target-cpu flag, 2026-12-07.

| operation | standard | compressed | compact | C reference |
|---|---|---|---|---|
| key generation | 32.7 / 107.7 / 248.0 | as standard | 35.1 / 125.7 / 251.1 | 31.3 / 103.4 / 219.4 |
| sign | 98.9 / 375.3 / 769.0 | as standard | 46.3 / 142.5 / 285.2 | 91.9 / 308.2 / 676.5 |
| verify | 11.2 / 29.7 / 79.8 | 13.2 / 35.1 / 93.3 | 75.1 / 192.1 / 480.6 | 11.0 / 28.9 / 74.5 |
| verify, two points | | | 46.7 / 117.5 / 289.0 | |
| verify, two points, one half-chain | | | 29.0 / 73.5 / 179.5 | |

The compact signer is 2.1 to 2.7 times as fast as the standard one. Its
verifier costs 2.3 to 2.6 times the standard verifier at best. The raw
files are under `paper-dim4/bench/sessions`.

## Tests and benchmark

```sh
cargo test -p sqisign-kat --release --test kat
cargo test -p sqisign-verify -p sqisign-rs --release --features compact

cd paper-dim4/bench
cargo build --release --bin paper
taskset -c 2 ./target/release/paper --out out    # one pinned core, Linux
```

## License

Apache-2.0 OR MIT
