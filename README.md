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

## Randomisable keys, experimental

A public key can be re-randomised with a public value `rho`. `RandPK`
derives a child public key from the parent's alone, `RandSK` derives the
matching signing key, and `VerKey` checks a pair. The child is an ordinary
public key: the verifier does not change. Enable the feature `rk`. Levels
I, III and V, standard keys and compact keys.

```rust
let child_pk = pk.randomise(rho)?;                  // RandPK, from public data alone
let child_sk = sk.randomise(rho)?;                  // RandSK, on the signer's side
assert!(child_sk.ver_key(&child_pk, &mut rng));     // VerKey

let sig = child_sk.sign(b"paid to a derived key", &mut rng)?;
child_pk.verify(b"paid to a derived key", &sig)?;
assert!(pk.verify(b"paid to a derived key", &sig).is_err());
```

A signature under the child verifies under the child. The parent and the
siblings reject it. The full program is
[`examples/randomisable_keys.rs`](crates/sqisign-rs/examples/randomisable_keys.rs).

The technique is that of PRISM-RK (ePrint 2026/1169), here on SQIsign
keys: a walk of two isogenies of degree `2^(f-2)` from the key's curve,
chosen by a hash of the key and `rho`. `sqisign_verify::rk::hd` and
`sqisign_rs::rk::hd` build child keys, a Taproot-style commitment and a
silent-payment output on it.

> SQIsign signatures are not strongly unforgeable. This shows key
> management on SQIsign keys. It is not a proposal to use SQIsign
> signatures on a chain. The code is experimental and not audited, and
> `RandSK` is not constant time. The domain separation strings are
> provisional.

## One key, both roles

At level I, SQIsign and the key exchange
[MIKE](https://mike.isogeni.es/mike.pdf) can share the prime
`3 * 2^324 - 1`. A MIKE public key then names a SQIsign public key, and
the MIKE secret gives the signing key of the same curve.

```rust
// MIKE key pair at the shared prime (e = 228), from the vendored mike_rs.
let (mike_pk, mike_sk) = mike_rs::mike::MIKE_P324_3.keygen(&mut os_rng)?;

// The MIKE public key names a SQIsign public key. Re-encode once.
let vk = PublicKey::<Level1>::from_mike_bytes(&mike_pk.encode())?;

// The MIKE secret gives the SQIsign signing key of the same curve.
let sk = SigningKey::<Level1>::from_mike_secret(&mike_sk.encode())?;
assert_eq!(sk.public_key().to_bytes(), vk.to_bytes());

// Sign and verify as usual.
let sig = sk.sign(b"one key, two roles", &mut rng)?;
vk.verify(b"one key, two roles", &sig)?;

// The same curve still does key agreement on the MIKE side, untouched.
let shared = mike_sk.shared_secret(&other_mike_pk)?;
```

MIKE's reference implementation is vendored at
[`vendor/mike_rs`](vendor/mike_rs) from
[tensor-MIKE/mike_rs](https://github.com/tensor-MIKE/mike_rs), with one
parameter set added ([VENDOR.md](vendor/mike_rs/VENDOR.md)). It is a
dev-dependency for the examples and tests only. The published crates carry
no MIKE code beyond the starting curve and its basis. The full program is
[`examples/one_key.rs`](crates/sqisign-rs/examples/one_key.rs).

Keys start on the MIKE side. A key from SQIsign's key generation is not a
MIKE key. `RandPK` children sign but do not do key agreement. A hardened
child drawn from the seed is a new MIKE key pair and does both. The joint
security of one curve used for signing and for key agreement is not
analysed.

## Checklist

The Bitcoin key-management checklist of
[conduition's isogeny introduction](https://conduition.io/cryptography/isogenies-intro)
("Rerandomizable Public Keys"), row by row on one SQIsign/MIKE key at the
shared prime. This command prints it, and a test asserts it:

```sh
cargo run --release -p sqisign-rs --example bitcoin_checklist --features mike-compat
```

| item | state |
|---|---|
| one key: MIKE key pair re-encoded and derived | done |
| sign and verify | done |
| unhardened child derivation (BIP32 CKDpub shape) | done |
| hardened child derivation (BIP32 CKDpriv shape) | done |
| Taproot-style commitment (BIP341 shape) | done |
| silent payments (BIP352 shape; nothing but the output key on the wire) | done |
| key agreement (MIKE) | done |
| multisig | pending |

Each derivation row is `RandPK` / `RandSK` with a domain-separated `rho`.
The hardened row also draws a child MIKE key pair from the seed, which
signs and agrees. There is no NUMS curve, so a commitment cannot disable
its key path.
Multisig is not built: there is no multi-party signing protocol for
SQIsign here.

Millions of cycles at level I, median, on one pinned core of the machine
of the table below, 2026-12-08 (`crates/sqisign-rs/benches/rk.rs`):

| operation | Mcycles |
|---|---|
| `RandPK` | 8.4 |
| `RandSK` | 107.8 |
| `VerKey` | 26.7 |
| signing key of a MIKE secret | 41.4 |
| silent-payment scan step (MIKE shared secret, then `RandPK`) | 42.5 |
| sign, master key / derived key | 97.2 / 96.9 |
| verify, master key / derived key | 11.1 / 11.1 |

Key generation is 34.5 in the same run. A derived key signs and verifies
at the cost of any other key.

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
cargo test -p sqisign-verify -p sqisign-rs --release --features compact,rk
cargo test -p sqisign-rs --release --features mike-compat

cd paper-dim4/bench
cargo build --release --bin paper
taskset -c 2 ./target/release/paper --out out    # one pinned core, Linux
```

## License

Apache-2.0 OR MIT
