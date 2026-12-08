//! The README's randomisable keys, kept compiling: `RandPK` from public
//! data, `RandSK` on the signer's side, `VerKey` on the pair, and a
//! signature under the derived key that verifies under that key and not
//! under the parent or a sibling. The technique is PRISM-RK's (ePrint
//! 2026/1169), here on SQIsign keys.
//!
//!     cargo run --release -p sqisign-rs --example randomisable_keys --features rk
//!
//! Experimental, not audited; `RandSK` is not constant time. SQIsign
//! signatures are not strongly unforgeable.

use rand_core::OsRng;
use sqisign_rs::{generate, Level1, PublicKey, SigningKey};

fn main() {
    let mut rng = OsRng;
    let (pk, sk): (PublicKey<Level1>, SigningKey<Level1>) = generate(&mut rng);

    // rho is public: a hierarchical index, or a stealth value the sender publishes
    let rho = b"derivation input, 32 bytes......";

    // anyone derives the child public key from the parent's and rho
    let child_pk = pk.randomise(rho).expect("RandPK");
    // the holder of the secret key derives the matching secret key
    let child_sk = sk.randomise(rho).expect("RandSK");
    assert_eq!(child_sk.public_key().to_bytes(), child_pk.to_bytes());
    // and the pair checks
    assert!(child_sk.ver_key(&child_pk, &mut rng));
    assert!(!sk.ver_key(&child_pk, &mut rng));

    // a signature under the child verifies under the child key, not the parent's
    let sig = child_sk
        .sign(b"paid to a derived key", &mut rng)
        .expect("sign");
    assert!(child_pk.verify(b"paid to a derived key", &sig).is_ok());
    assert!(pk.verify(b"paid to a derived key", &sig).is_err());

    // another rho, another key
    let other_pk = pk
        .randomise(b"another derivation input, 32 by.")
        .expect("RandPK");
    assert!(other_pk.verify(b"paid to a derived key", &sig).is_err());
    println!("ok: child key derived on both sides, signature verifies under it only");
}
