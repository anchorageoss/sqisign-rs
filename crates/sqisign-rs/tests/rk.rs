//! Randomisable keys (feature `rk`) at levels I, III and V: `RandSK` then
//! sign, `RandPK` then verify; the negatives (a child's signature under the
//! parent and under a sibling, a parent's signature under a child);
//! determinism; `VerKey`; a nested derivation; every single-bit flip of
//! `rho`; the derivation profiles of `rk::hd` (children, commitment,
//! silent payment). The number of randomisers per level is
//! `SQISIGN_RK_ROUNDS` (default 20 in release builds, 2 in debug builds).

mod common;

use common::{all_levels, rng};
use sqisign_rs::rk::hd::hardened_rho;
use sqisign_rs::{generate, Level1, Level3, Level5, PublicKey, SigningKey, SigningLevel};
use sqisign_verify::rk::hd::{
    child_rho, derive_child_unhardened, silent_payment_output, tweak_public_key, verify_commitment,
};
use sqisign_verify::rng::Rng;
use std::collections::HashSet;

fn rounds() -> usize {
    std::env::var("SQISIGN_RK_ROUNDS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(if cfg!(debug_assertions) { 2 } else { 20 })
}

fn rho(name: &str, i: usize) -> [u8; 32] {
    let mut out = [0u8; 32];
    assert!(rng(&format!("{name}-rho-{i}"), b"rk").0.fill(&mut out));
    out
}

fn bytes<L: SigningLevel>(pk: &PublicKey<L>) -> Vec<u8> {
    pk.to_bytes().to_vec()
}

/// `RandSK` and `RandPK` agree, the derived key signs, and the signature
/// is the child's alone.
fn round_trips<L: SigningLevel>(name: &str) {
    let mut r = rng(name, b"rk");
    let (pk, sk): (PublicKey<L>, SigningKey<L>) = generate(&mut r);
    let msg = b"randomised key";
    let master_sig = sk.sign(msg, &mut r).expect("sign");
    assert!(pk.verify(msg, &master_sig).is_ok());
    assert!(sk.ver_key(&pk, &mut r), "{name}: VerKey master");

    let mut prev: Option<PublicKey<L>> = None;
    for i in 0..rounds() {
        let rh = rho(name, i);
        let pk2 = pk.randomise(&rh).expect("RandPK");
        let sk2 = sk.randomise(&rh).expect("RandSK");
        assert_eq!(
            bytes(&pk2),
            bytes(sk2.public_key()),
            "{name} rho {i}: RandSK's public key is RandPK's"
        );
        assert_ne!(bytes(&pk2), bytes(&pk), "{name}: the derived key differs");
        // a derived key carries nothing but its curve: it decodes as any
        // public key does and has a fresh key's length
        let decoded = PublicKey::<L>::from_bytes(&pk2.to_bytes()).expect("decode");
        assert_eq!(bytes(&decoded), bytes(&pk2));
        // determinism
        assert_eq!(bytes(&pk2), bytes(&pk.randomise(&rh).expect("RandPK")));
        if i < 2 {
            assert_eq!(
                *sk2.to_bytes(),
                *sk.randomise(&rh).expect("RandSK").to_bytes(),
                "{name} rho {i}: RandSK is deterministic"
            );
            assert!(sk2.ver_key(&pk2, &mut r), "{name}: VerKey derived");
            assert!(!sk2.ver_key(&pk, &mut r), "{name}: VerKey, child on parent");
            assert!(!sk.ver_key(&pk2, &mut r), "{name}: VerKey, parent on child");
            // the derived key survives its byte encoding
            let again = SigningKey::<L>::from_bytes(&sk2.to_bytes()).expect("sk decode");
            let sig = again.sign(msg, &mut r).expect("sign");
            assert!(pk2.verify(msg, &sig).is_ok(), "{name}: key from bytes");
        }
        let sig = sk2.sign(msg, &mut r).expect("sign");
        assert!(
            pk2.verify(msg, &sig).is_ok(),
            "{name} rho {i}: the child's signature verifies under the child"
        );
        assert!(
            pk.verify(msg, &sig).is_err(),
            "{name} rho {i}: the child's signature under the parent"
        );
        assert!(
            pk2.verify(msg, &master_sig).is_err(),
            "{name} rho {i}: the parent's signature under the child"
        );
        assert!(pk2.verify(b"another message", &sig).is_err());
        if let Some(sibling) = &prev {
            assert!(
                sibling.verify(msg, &sig).is_err(),
                "{name} rho {i}: the child's signature under a sibling"
            );
        }
        prev = Some(pk2);
    }
}

/// A child of a child: both sides agree, and the grandchild's signature is
/// rejected by the child and by the master key.
fn nested<L: SigningLevel>(name: &str) {
    let mut r = rng(name, b"rk-nested");
    let (pk, sk): (PublicKey<L>, SigningKey<L>) = generate(&mut r);
    let (r1, r2) = (rho(name, 1001), rho(name, 1002));
    let pk1 = pk.randomise(&r1).expect("RandPK");
    let pk2 = pk1.randomise(&r2).expect("RandPK");
    let sk2 = sk
        .randomise(&r1)
        .expect("RandSK")
        .randomise(&r2)
        .expect("RandSK");
    assert_eq!(bytes(&pk2), bytes(sk2.public_key()), "{name}: nested");
    assert!(sk2.ver_key(&pk2, &mut r), "{name}: VerKey nested");
    // the order of the two randomisers matters
    let swapped = pk
        .randomise(&r2)
        .expect("RandPK")
        .randomise(&r1)
        .expect("RandPK");
    assert_ne!(bytes(&pk2), bytes(&swapped));
    let msg = b"nested";
    let sig = sk2.sign(msg, &mut r).expect("sign");
    assert!(pk2.verify(msg, &sig).is_ok());
    assert!(pk1.verify(msg, &sig).is_err());
    assert!(pk.verify(msg, &sig).is_err());
}

/// The 256 keys derived under the single-bit flips of a `rho` and the key
/// under `rho` itself are 257 different keys.
fn bit_flips<L: SigningLevel>(name: &str) {
    let mut r = rng(name, b"rk-flips");
    let (pk, _sk): (PublicKey<L>, SigningKey<L>) = generate(&mut r);
    let rh = rho(name, 2001);
    let mut seen = HashSet::new();
    assert!(seen.insert(bytes(&pk)));
    assert!(seen.insert(bytes(&pk.randomise(&rh).expect("RandPK"))));
    for bit in 0..256 {
        let mut flipped = rh;
        flipped[bit / 8] ^= 1 << (bit % 8);
        let derived = pk.randomise(&flipped).expect("RandPK");
        assert!(seen.insert(bytes(&derived)), "{name}: bit {bit} of rho");
    }
    assert_eq!(seen.len(), 258);
}

/// Unhardened and hardened children.
fn children<L: SigningLevel>(name: &str) {
    let mut r = rng(name, b"rk-hd");
    let (pk, sk): (PublicKey<L>, SigningKey<L>) = generate(&mut r);
    let msg = b"child";

    // unhardened: the public side needs the public key alone
    let vk0 = derive_child_unhardened(&pk, 0).expect("CKDpub");
    let vk1 = derive_child_unhardened(&pk, 1).expect("CKDpub");
    let sk0 = sk.derive_child_unhardened(0).expect("CKDpriv");
    assert_eq!(bytes(&vk0), bytes(sk0.public_key()));
    assert_ne!(bytes(&vk0), bytes(&vk1));
    let sig = sk0.sign(msg, &mut r).expect("sign");
    assert!(vk0.verify(msg, &sig).is_ok());
    assert!(vk1.verify(msg, &sig).is_err(), "{name}: sibling");
    assert!(pk.verify(msg, &sig).is_err(), "{name}: parent");

    // hardened: rho is a hash of the secret key
    let (hsk, hvk) = sk.derive_child_hardened(0).expect("hardened");
    assert_eq!(bytes(&hvk), bytes(hsk.public_key()));
    assert_ne!(
        bytes(&hvk),
        bytes(&vk0),
        "{name}: hardened is not unhardened"
    );
    assert_ne!(*hardened_rho(&sk, 0), child_rho(&pk, 0));
    assert_ne!(*hardened_rho(&sk, 0), *hardened_rho(&sk, 1));
    let (_, hvk1) = sk.derive_child_hardened(1).expect("hardened");
    assert_ne!(bytes(&hvk), bytes(&hvk1));
    let sig = hsk.sign(msg, &mut r).expect("sign");
    assert!(hvk.verify(msg, &sig).is_ok());
    assert!(hvk1.verify(msg, &sig).is_err());
    assert!(pk.verify(msg, &sig).is_err());

    // a grandchild along the path 0 / 5
    let g_vk = derive_child_unhardened(&vk0, 5).expect("CKDpub");
    let g_sk = sk0.derive_child_unhardened(5).expect("CKDpriv");
    assert_eq!(bytes(&g_vk), bytes(g_sk.public_key()));
}

/// The Taproot-shaped commitment: key path, script path, wrong root.
fn commitment<L: SigningLevel>(name: &str) {
    let mut r = rng(name, b"rk-tweak");
    let (pk, sk): (PublicKey<L>, SigningKey<L>) = generate(&mut r);
    let (other, _): (PublicKey<L>, SigningKey<L>) = generate(&mut r);
    let root = rho(name, 3001);
    let mut wrong = root;
    wrong[31] ^= 0x80;

    let output = tweak_public_key(&pk, &root).expect("tweak");
    // key path: the holder of the internal key signs for the output key
    let out_sk = sk.tweak(&root).expect("tweak sk");
    assert_eq!(bytes(&output), bytes(out_sk.public_key()));
    let msg = b"spend by key path";
    let sig = out_sk.sign(msg, &mut r).expect("sign");
    assert!(output.verify(msg, &sig).is_ok(), "{name}: key path");
    assert!(pk.verify(msg, &sig).is_err());
    // script path: the commitment opens from public data
    assert!(
        verify_commitment(&output, &pk, &root),
        "{name}: script path"
    );
    assert!(
        !verify_commitment(&output, &pk, &wrong),
        "{name}: wrong root"
    );
    assert!(
        !verify_commitment(&output, &other, &root),
        "{name}: wrong internal key"
    );
    assert!(!verify_commitment(&pk, &pk, &root));
}

/// The silent-payment output from a shared secret (here a byte string; the
/// key agreement itself is in the `mike_compat` and `bitcoin_checklist`
/// tests): both parties derive the same key, another secret gives another
/// key, the spend verifies.
fn silent_payment<L: SigningLevel>(name: &str) {
    let mut r = rng(name, b"rk-sp");
    let (pk, sk): (PublicKey<L>, SigningKey<L>) = generate(&mut r);
    let shared = rho(name, 4001);
    let guess = rho(name, 4002);

    let output = silent_payment_output(&pk, &shared, 0).expect("output");
    let spend = sk.silent_payment_spend(&shared, 0).expect("spend key");
    assert_eq!(bytes(&output), bytes(spend.public_key()));
    assert_ne!(
        bytes(&output),
        bytes(&silent_payment_output(&pk, &shared, 1).expect("output"))
    );
    assert_ne!(
        bytes(&output),
        bytes(&silent_payment_output(&pk, &guess, 0).expect("output")),
        "{name}: another secret, another key"
    );
    let msg = b"spend";
    let sig = spend.sign(msg, &mut r).expect("sign");
    assert!(output.verify(msg, &sig).is_ok(), "{name}: spend");
    assert!(pk.verify(msg, &sig).is_err());
}

macro_rules! level_tests {
    ($level:ty, $name:literal, $rt:ident, $ne:ident, $bf:ident, $ch:ident, $co:ident, $sp:ident) => {
        #[test]
        fn $rt() {
            if <$level as Skip>::SKIP && !all_levels() {
                return;
            }
            round_trips::<$level>($name);
        }
        #[test]
        fn $ne() {
            if <$level as Skip>::SKIP && !all_levels() {
                return;
            }
            nested::<$level>($name);
        }
        #[test]
        fn $bf() {
            if !all_levels() {
                return;
            }
            bit_flips::<$level>($name);
        }
        #[test]
        fn $ch() {
            if <$level as Skip>::SKIP && !all_levels() {
                return;
            }
            children::<$level>($name);
        }
        #[test]
        fn $co() {
            if <$level as Skip>::SKIP && !all_levels() {
                return;
            }
            commitment::<$level>($name);
        }
        #[test]
        fn $sp() {
            if <$level as Skip>::SKIP && !all_levels() {
                return;
            }
            silent_payment::<$level>($name);
        }
    };
}

/// Whether the level is left to release builds (`common::all_levels`).
trait Skip {
    const SKIP: bool;
}
impl Skip for Level1 {
    const SKIP: bool = false;
}
impl Skip for Level3 {
    const SKIP: bool = true;
}
impl Skip for Level5 {
    const SKIP: bool = true;
}

level_tests!(
    Level1,
    "level1",
    round_trips_level1,
    nested_level1,
    bit_flips_level1,
    children_level1,
    commitment_level1,
    silent_payment_level1
);
level_tests!(
    Level3,
    "level3",
    round_trips_level3,
    nested_level3,
    bit_flips_level3,
    children_level3,
    commitment_level3,
    silent_payment_level3
);
level_tests!(
    Level5,
    "level5",
    round_trips_level5,
    nested_level5,
    bit_flips_level5,
    children_level5,
    commitment_level5,
    silent_payment_level5
);
