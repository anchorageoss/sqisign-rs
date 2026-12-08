//! The README's "One key, both roles", kept compiling: a MIKE key pair at
//! the shared level-I prime from the vendored mike_rs, the MIKE public key
//! re-encoded as the SQIsign public key, the SQIsign signing key derived
//! from the MIKE secret, a signature verified by the unmodified verifier,
//! and MIKE's key agreement on the same curve, untouched.
//!
//!     cargo run --release -p sqisign-rs --example one_key --features mike-compat
//!
//! Experimental, not audited. The joint security of one curve used for
//! signing and for key agreement is not analysed.

use mike_rs::mike::MIKE_P324_3;
use rand_core::OsRng;
use sqisign_rs::{Level1, PublicKey, SigningKey};

fn main() {
    // MIKE key pairs at the shared level I prime (3 * 2^324 - 1, e = 228),
    // via the vendored mike_rs; seeded here so the run is reproducible. Any
    // MIKE implementation with this parameter set works.
    let (mike_pk, mike_sk) = MIKE_P324_3.keygen_seeded(&[7u8; 48]).expect("mike keygen");
    let (other_mike_pk, other_mike_sk) =
        MIKE_P324_3.keygen_seeded(&[8u8; 48]).expect("mike keygen");

    // The MIKE public key names a SQIsign public key. Re-encode once.
    let vk = PublicKey::<Level1>::from_mike_bytes(&mike_pk.encode()).expect("re-encoding");

    // The MIKE secret yields the SQIsign signing key for the same curve.
    let sk = SigningKey::<Level1>::from_mike_secret(&mike_sk.encode()).expect("derivation");
    assert_eq!(sk.public_key().to_bytes(), vk.to_bytes());

    // Sign and verify as usual.
    let sig = sk.sign(b"one key, two roles", &mut OsRng).expect("sign");
    assert!(vk.verify(b"one key, two roles", &sig).is_ok());

    // The reverse encoding gives MIKE's bytes back.
    let mut mike_buf = [0u8; 2 * 41];
    assert_eq!(
        vk.to_mike_bytes(&mut mike_buf).expect("encoding"),
        &mike_pk.encode()[..]
    );

    // The same curve still does key agreement on the MIKE side, untouched.
    let shared = mike_sk
        .shared_secret(&other_mike_pk)
        .expect("shared secret");
    assert_eq!(
        shared,
        other_mike_sk
            .shared_secret(&mike_pk)
            .expect("shared secret")
    );
    println!(
        "ok: MIKE pk {} B -> SQIsign pk {} B, signature verified, shared secret {} B",
        mike_pk.encode().len(),
        vk.to_bytes().len(),
        shared.len()
    );
}
