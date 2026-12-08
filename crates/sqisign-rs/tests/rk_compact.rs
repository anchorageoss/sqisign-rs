//! Randomisable keys on compact (dimension-4) keys, features `rk` and
//! `compact`, levels I, III and V: `RandSK` then sign, `RandPK` then
//! verify with the unmodified compact verifier; the negatives; `VerKey`; a
//! nested derivation; and the child curve of a compact key is the child
//! curve of the standard key on the same curve.

mod common;

use common::all_levels;
use sqisign_rs::compact::CompactSigningKey;
use sqisign_rs::generate_compact;
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::compact::{CompactLevel, CompactPublicKey};
use sqisign_verify::ec::EcCurve;
use sqisign_verify::hd::parse_public_key;
use sqisign_verify::rk::{key_torsion, public_key_at, rand_pk};
use sqisign_verify::rng::Rng;
use sqisign_verify::{P324_3, P500_27, P664_17};

const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;

fn rho(name: &str, i: usize) -> [u8; 32] {
    let mut out = [0u8; 32];
    assert!(ShakeRng::new(format!("{name}-rho-{i}").as_bytes(), b"rkc").fill(&mut out));
    out
}

fn suite<L: CompactLevel, const N: usize>(params: Params<N>, name: &str) {
    let mut r = ShakeRng::new(name.as_bytes(), b"rkc");
    let t = key_torsion(&params.verify);
    let (pk, sk): (CompactPublicKey<L>, CompactSigningKey<L, N>) =
        generate_compact::<L, N>(params, &mut r).expect("keygen");
    let msg = b"randomised compact key";
    let master_sig = sk.sign(msg, &mut r).expect("sign");
    assert!(pk.verify_compact(msg, &master_sig).is_ok());
    assert!(sk.ver_key(&pk, &mut r), "{name}: VerKey master");

    let mut prev: Option<CompactPublicKey<L>> = None;
    for i in 0..2 {
        let rh = rho(name, i);
        let pk2 = pk.randomise(&rh).expect("RandPK");
        let sk2 = sk.randomise(&rh).expect("RandSK");
        assert_eq!(
            pk2.as_bytes(),
            sk2.public_key().expect("pk").as_bytes(),
            "{name} rho {i}: RandSK's public key is RandPK's"
        );
        assert_ne!(pk2.as_bytes(), pk.as_bytes());
        assert_eq!(
            pk2.as_bytes(),
            pk.randomise(&rh).expect("RandPK").as_bytes()
        );
        assert!(sk2.ver_key(&pk2, &mut r), "{name}: VerKey derived");
        assert!(!sk2.ver_key(&pk, &mut r), "{name}: VerKey, child on parent");
        assert!(!sk.ver_key(&pk2, &mut r), "{name}: VerKey, parent on child");

        // the same walk as the standard key on the same curve
        let a = parse_public_key::<L>(pk.as_bytes()).expect("parse").a_pk;
        let standard = public_key_at(EcCurve::<L>::from_a(&a).expect("curve"), t).expect("pk");
        let mut child = rand_pk::<L>(t, &standard, &rh).expect("RandPK").curve;
        child.normalize();
        let a2 = parse_public_key::<L>(pk2.as_bytes()).expect("parse").a_pk;
        assert_eq!(
            child.a.encode(),
            a2.encode(),
            "{name}: the child curve of the standard key"
        );

        let sig = sk2.sign(msg, &mut r).expect("sign");
        assert!(
            pk2.verify_compact(msg, &sig).is_ok(),
            "{name} rho {i}: the child's signature verifies under the child"
        );
        assert!(
            pk.verify_compact(msg, &sig).is_err(),
            "{name} rho {i}: the child's signature under the parent"
        );
        assert!(
            pk2.verify_compact(msg, &master_sig).is_err(),
            "{name} rho {i}: the parent's signature under the child"
        );
        if let Some(sibling) = &prev {
            assert!(
                sibling.verify_compact(msg, &sig).is_err(),
                "{name} rho {i}: the child's signature under a sibling"
            );
        }
        prev = Some(pk2);
    }

    // nested
    let (r1, r2) = (rho(name, 1001), rho(name, 1002));
    let pk1 = pk.randomise(&r1).expect("RandPK");
    let pk2 = pk1.randomise(&r2).expect("RandPK");
    let sk2 = sk
        .randomise(&r1)
        .expect("RandSK")
        .randomise(&r2)
        .expect("RandSK");
    assert_eq!(pk2.as_bytes(), sk2.public_key().expect("pk").as_bytes());
    let sig = sk2.sign(msg, &mut r).expect("sign");
    assert!(pk2.verify_compact(msg, &sig).is_ok(), "{name}: nested");
    assert!(pk1.verify_compact(msg, &sig).is_err());
    assert!(pk.verify_compact(msg, &sig).is_err());
}

#[test]
fn compact_level1() {
    suite::<P324_3, N1>(level1(), "compact-level1");
}

#[test]
fn compact_level3() {
    if !all_levels() {
        return;
    }
    suite::<P500_27, N3>(level3(), "compact-level3");
}

#[test]
fn compact_level5() {
    if !all_levels() {
        return;
    }
    suite::<P664_17, N5>(level5(), "compact-level5");
}
