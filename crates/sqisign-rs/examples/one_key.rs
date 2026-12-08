//! The README's example of the randomisable keys, kept compiling: one MIKE
//! key pair at the shared level-I prime used as a SQIsign key, then
//! `RandPK` / `RandSK` / `VerKey`, child keys, a Taproot-style commitment
//! and a silent payment on it.
//!
//!     cargo run --release -p sqisign-rs --example one_key --features mike-compat
//!
//! Experimental, not audited; `RandSK` is not constant time. SQIsign
//! signatures are not strongly unforgeable. The joint security of one curve
//! used for signing and for key agreement is not analysed.

use mike_rs::mike::MIKE_P324_3;
use rand_core::OsRng;
use sqisign_rs::{Level1, PublicKey, SigningKey};
use sqisign_verify::rk::hd;

fn main() {
    let mut rng = OsRng;
    let bytes = |k: &SigningKey<Level1>| k.public_key().to_bytes();

    // One key: a MIKE key pair at 3 * 2^324 - 1 is a SQIsign key pair.
    // Seeded here so the run is reproducible.
    let (mike_pk, mike_sk) = MIKE_P324_3.keygen_seeded(&[7u8; 48]).unwrap();
    let pk = PublicKey::<Level1>::from_mike_bytes(&mike_pk.encode()).unwrap();
    let sk = SigningKey::<Level1>::from_mike_secret(&mike_sk.encode()).unwrap();
    assert_eq!(bytes(&sk), pk.to_bytes());

    // RandPK from public data, RandSK by the signer, VerKey on the pair.
    let rho = b"any public bytes";
    let child_pk = pk.randomise(rho).unwrap();
    let child_sk = sk.randomise(rho).unwrap();
    assert!(child_sk.ver_key(&child_pk, &mut rng));

    // The child is an ordinary key: it signs, and only it verifies.
    let sig = child_sk.sign(b"hello world", &mut rng).unwrap();
    assert!(child_pk.verify(b"hello world", &sig).is_ok());
    assert!(pk.verify(b"hello world", &sig).is_err());

    // Child keys: unhardened from the public key, hardened from the secret key.
    let unhardened_pk = hd::derive_child_unhardened(&pk, 7).unwrap();
    let unhardened_sk = sk.derive_child_unhardened(7).unwrap();
    assert_eq!(bytes(&unhardened_sk), unhardened_pk.to_bytes());
    let (hardened_sk, hardened_pk) = sk.derive_child_hardened(7).unwrap();
    assert_eq!(bytes(&hardened_sk), hardened_pk.to_bytes());

    // Taproot-style commitment to a script root: key path and script path.
    let root = [0x5c; 32];
    let output_pk = hd::tweak_public_key(&pk, &root).unwrap();
    let output_sk = sk.tweak(&root).unwrap();
    assert_eq!(bytes(&output_sk), output_pk.to_bytes());
    assert!(hd::verify_commitment(&output_pk, &pk, &root));

    // Silent payment: a MIKE shared secret picks the output key, and only
    // the recipient can spend it.
    let (sender_pk, sender_sk) = MIKE_P324_3.keygen_seeded(&[8u8; 48]).unwrap();
    let shared = sender_sk.shared_secret(&mike_pk).unwrap();
    let paid_pk = hd::silent_payment_output(&pk, &shared, 0).unwrap();
    let shared = mike_sk.shared_secret(&sender_pk).unwrap();
    let spend_sk = sk.silent_payment_spend(&shared, 0).unwrap();
    assert_eq!(bytes(&spend_sk), paid_pk.to_bytes());

    println!("ok: one MIKE key signs, derives children, commits and receives a silent payment");
}
