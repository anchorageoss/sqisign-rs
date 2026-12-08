//! One key for signing and key agreement, against MIKE as released
//! (`vendor/mike_rs`, the shared level-I set `3 * 2^324 - 1`, `e = 228`).
//! Two MIKE key pairs from
//! the vendored crate, checked against mike_py's record of the same keys
//! (`vectors/mike_p324_3.txt`): the walk recomputed here lands on the
//! published curve under MIKE's canonical rule; the re-encoding gives the
//! SQIsign public key and the reverse encoding gives MIKE's bytes back;
//! the derivation from each MIKE secret publishes that key, passes
//! `VerKey` and is a function of the secret alone; ten messages per key
//! signed under it verify with the unmodified verifier against the
//! re-encoded MIKE key and fifty negatives per key are rejected; mike_rs's
//! shared secret agrees both ways and with mike_py's.
//!
//! SQIsign signatures are not strongly unforgeable; the negatives here are
//! a wrong message, a wrong key and flipped bytes, not a claim about
//! malleability.

mod common;

use common::rng;
use mike_rs::mike::MIKE_P324_3 as MIKE;
use sqisign_rs::mike::{kernel_coordinates, onto_e0, secret_key_from_mike, walk_codomain, MikeSet};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, secret_key_to_bytes};
use sqisign_rs::{Level1, PublicKey, Signature, SigningKey};
use sqisign_verify::ec::point::{
    ec_biscalar_mul, ec_dbl_iter, ec_dbl_iter_basis, ec_ladder3pt, test_point_order_twof,
};
use sqisign_verify::ec::{EcBasis, EcCurve, EcPoint, MAX_ORDER_WORDS};
use sqisign_verify::fp::Fp2;
use sqisign_verify::mike::mike_canonical;
use sqisign_verify::params::Prime;
use sqisign_verify::sqisign::public_key_from_bytes;
use sqisign_verify::P324_3 as L;
use std::collections::HashMap;

const N: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
const FP_BYTES: usize = 41;

fn unhex(s: &str) -> Vec<u8> {
    (0..s.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&s[i..i + 2], 16).expect("hex"))
        .collect()
}

fn fp2(b: &[u8]) -> Fp2<L> {
    Fp2::<L>::decode(b).expect("field element")
}

/// Whether the projective point has the affine abscissa `x`.
fn x_matches(p: &EcPoint<L>, x: &[u8]) -> bool {
    let x = fp2(x);
    !bool::from(p.z.ct_is_zero()) && bool::from(p.x.ct_equal(&x.mul(&p.z)))
}

/// One MIKE key pair of the record.
struct Party {
    name: String,
    /// The 48-byte seed of mike_rs's DRBG that gives this key pair.
    seed: Vec<u8>,
    /// The MIKE secret, little-endian.
    s: Vec<u8>,
    /// MIKE's encoding of the public key.
    pk: Vec<u8>,
    /// `x(K)`, `K = P_0 + [s] Q_0` on MIKE's model of `E_0`, and `x([4] K)`.
    xk: Vec<u8>,
    x4k: Vec<u8>,
    /// `same` or `conjugate`: the published curve against the walk's codomain.
    published: String,
}

/// The record of mike_py's keys.
struct Record {
    e: u32,
    e0_a: Vec<u8>,
    xp0: Vec<u8>,
    xq0: Vec<u8>,
    xpq0: Vec<u8>,
    parties: Vec<Party>,
    shared_secret: Vec<u8>,
}

fn record() -> Record {
    let path = format!(
        "{}/tests/vectors/mike_p324_3.txt",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).expect("the record");
    let mut kv: HashMap<&str, &str> = HashMap::new();
    let mut e = None;
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix('#') {
            if let Some(i) = rest.find("e = ") {
                let digits: String = rest[i + 4..]
                    .chars()
                    .take_while(|c| c.is_ascii_digit())
                    .collect();
                e = digits.parse().ok();
            }
            continue;
        }
        if line.is_empty() {
            continue;
        }
        let (k, v) = line.split_once(' ').expect("key value");
        kv.insert(k, v);
    }
    let get = |k: &str| unhex(kv.get(k).unwrap_or_else(|| panic!("record key {k}")));
    let parties = ["alice", "bob"]
        .iter()
        .map(|name| Party {
            name: name.to_string(),
            seed: get(&format!("{name}_seed")),
            s: get(&format!("{name}_s")),
            pk: get(&format!("{name}_pk")),
            xk: get(&format!("{name}_xk")),
            x4k: get(&format!("{name}_x4k")),
            published: kv[format!("{name}_published").as_str()].to_string(),
        })
        .collect();
    Record {
        e: e.expect("the record's header names e"),
        e0_a: get("e0_a"),
        xp0: get("e0_xp0"),
        xq0: get("e0_xq0"),
        xpq0: get("e0_xp0mq0"),
        parties,
        shared_secret: get("shared_secret"),
    }
}

/// `K = P + [s] Q` and `[4] K` on `curve` by the three-point ladder.
fn kernel_point(s: &[u8], curve: &mut EcCurve<L>, basis: &EcBasis<L>) -> (EcPoint<L>, EcPoint<L>) {
    curve.normalize_curve_and_a24();
    let mut m = [0u64; MAX_ORDER_WORDS];
    for (i, b) in s.iter().enumerate() {
        m[i / 8] |= (*b as u64) << (8 * (i % 8));
    }
    let k =
        ec_ladder3pt(&m[..L::ORDER_WORDS], &basis.p, &basis.q, &basis.pmq, curve).expect("ladder");
    let k4 = ec_dbl_iter(&k, 2, curve);
    (k, k4)
}

/// mike_rs at the shared set reproduces mike_py's keys and shared secret
/// byte for byte, and the shared secret agrees both ways.
#[test]
fn mike_rs_reproduces_mike_py() {
    let rec = record();
    let mut keys = vec![];
    for party in &rec.parties {
        let (pk, sk) = MIKE.keygen_seeded(&party.seed).expect("mike keygen");
        assert_eq!(
            &sk.encode()[..],
            &party.s[..],
            "{}: mike_rs's secret is mike_py's",
            party.name
        );
        assert_eq!(
            &pk.encode()[..],
            &party.pk[..],
            "{}: mike_rs's public key is mike_py's",
            party.name
        );
        keys.push((pk, sk));
    }
    let ss_ab = keys[0].1.shared_secret(&keys[1].0).expect("shared secret");
    let ss_ba = keys[1].1.shared_secret(&keys[0].0).expect("shared secret");
    assert_eq!(ss_ab, ss_ba, "shared secrets agree both ways");
    assert_eq!(
        &ss_ab[..],
        &rec.shared_secret[..],
        "shared secret is mike_py's"
    );
}

/// The table's constants are mike_py's; the published curve is the walk's
/// codomain or its conjugate as MIKE's rule says; the two encodings are
/// inverse to each other on MIKE keys; non-canonical input is rejected.
#[test]
fn re_encoding_is_mike_canonical_rule() {
    let rec = record();
    let set: &MikeSet = MikeSet::for_prime::<L>().expect("the shared set");
    assert_eq!(rec.e, set.e);
    let (e0m, bm) = set.e0::<L>().expect("E_0 on this prime");
    assert!(
        bool::from(e0m.a.ct_equal(&fp2(&rec.e0_a))),
        "E_0 of the table is mike_py's"
    );
    // the table's basis (mike_rs's published one) is the record's (mike_py's
    // derived one) up to the lift of each point to order 2^(e+2): at e = f - 2
    // nothing multiplies the lift's ambiguity away, and the two can differ by
    // a two-torsion translate (the kernels <[4] K> and the keys agree)
    let same_basis =
        x_matches(&bm.p, &rec.xp0) && x_matches(&bm.q, &rec.xq0) && x_matches(&bm.pmq, &rec.xpq0);
    {
        let mut c = e0m.clone();
        for (pt, want) in [(&bm.p, &rec.xp0), (&bm.q, &rec.xq0), (&bm.pmq, &rec.xpq0)] {
            let four = ec_dbl_iter(pt, 2, &mut c);
            let want4 = ec_dbl_iter(&EcPoint::from_x(fp2(want)), 2, &mut c);
            assert!(
                bool::from(four.x.mul(&want4.z).ct_equal(&want4.x.mul(&four.z))),
                "[4] of the table's basis is [4] of mike_py's"
            );
        }
    }
    for party in &rec.parties {
        // the kernel on MIKE's model, as the record has it
        let mut c = e0m.clone();
        let (k, k4) = kernel_point(&party.s, &mut c, &bm);
        if same_basis {
            assert!(x_matches(&k, &party.xk), "{}: x(K)", party.name);
        }
        assert!(x_matches(&k4, &party.x4k), "{}: x([4] K)", party.name);
        assert!(test_point_order_twof(&k, &c, (rec.e + 2) as usize));
        // the walk's codomain and MIKE's canonical rule give the published bytes
        let codomain = walk_codomain::<L>(set, &party.s).expect("walk");
        let (published, conjugate) = mike_canonical::<L>(&codomain.a).expect("rule");
        assert_eq!(
            &published.encode()[..],
            &party.pk[..],
            "{}: MIKE's canonical coefficient",
            party.name
        );
        assert_eq!(
            conjugate,
            party.published == "conjugate",
            "{}: codomain or conjugate",
            party.name
        );
        // re-encoding and back
        let vk = PublicKey::<Level1>::from_mike_bytes(&party.pk).expect("re-encoding");
        let mut out = [0u8; 2 * FP_BYTES];
        assert_eq!(vk.to_mike_bytes(&mut out).expect("encoding"), &party.pk[..]);
        let pkb = vk.to_bytes().to_vec();
        assert_eq!(pkb.len(), 2 * FP_BYTES + 1);
        assert!(PublicKey::<Level1>::from_bytes(&pkb).is_ok());
        assert_ne!(
            &pkb[..2 * FP_BYTES],
            &party.pk[..],
            "{}: the two canonical coefficients differ",
            party.name
        );
        // MIKE's bytes with SQIsign's hint are not SQIsign's encoding of the
        // key: another model of the curve, hence another basis and key
        let mut raw = party.pk.clone();
        raw.push(vk.inner().hint_pk);
        assert_ne!(raw, pkb, "MIKE's bytes are not SQIsign's");
        // non-canonical MIKE encodings are rejected: the negated coefficient,
        // the conjugate, a wrong length
        let a = fp2(&party.pk);
        for bad in [
            a.neg().encode().to_vec(),
            a.conjugate().encode().to_vec(),
            party.pk[..2 * FP_BYTES - 1].to_vec(),
        ] {
            assert!(PublicKey::<Level1>::from_mike_bytes(&bad).is_none());
        }
    }
}

/// The derivation, then signatures and negatives.
#[test]
fn mike_keys_sign_and_verify() {
    let params = level1();
    let f = L::TWO_ADIC_EXPONENT;
    let rec = record();
    let set: &MikeSet = MikeSet::for_prime::<L>().expect("the shared set");
    let (e0m, bm) = set.e0::<L>().expect("E_0 on this prime");
    let mut keys: Vec<(String, SigningKey<Level1>, PublicKey<Level1>)> = vec![];
    for (idx, party) in rec.parties.iter().enumerate() {
        // the kernel's coordinates on E_0's basis give [4] K back
        let basis0 = onto_e0(&e0m, &bm, rec.e).expect("MIKE's E_0 is E_0");
        let mut e0 = sqisign_rs::id2iso::e0_curve::<L>();
        let (_, k40) = kernel_point(&party.s, &mut e0, &basis0);
        let coords: sqisign_rs::quat::Vec2<N> =
            kernel_coordinates::<L, N>(&basis0, &party.s, rec.e).expect("discrete logarithms");
        let mut c1 = [0u64; MAX_ORDER_WORDS];
        let mut c2 = [0u64; MAX_ORDER_WORDS];
        coords.0[0].to_digits(&mut c1);
        coords.0[1].to_digits(&mut c2);
        let be = ec_dbl_iter_basis(
            &sqisign_rs::id2iso::e0_basis_even::<L>(),
            (f - rec.e) as usize,
            &mut e0,
        );
        let g = ec_biscalar_mul(&c1, &c2, rec.e as usize, &be, &e0).expect("biladder");
        assert!(
            bool::from(g.x.mul(&k40.z).ct_equal(&k40.x.mul(&g.z))),
            "{}: [c1] P0 + [c2] Q0 is [4] K",
            party.name
        );

        // the derivation publishes the re-encoded key, passes VerKey, is a
        // function of s, and another secret gives another key
        let vk = PublicKey::<Level1>::from_mike_bytes(&party.pk).expect("re-encoding");
        let ((pk_low, sk_low), conjugate) =
            secret_key_from_mike::<L, N>(&params, set, &party.s).expect("derivation");
        assert_eq!(conjugate, party.published == "conjugate");
        let sk = SigningKey::<Level1>::from_mike_secret(&party.s).expect("derivation");
        assert_eq!(
            *secret_key_to_bytes(&params, &sk_low, &pk_low),
            *sk.to_bytes(),
            "{}: deterministic in s",
            party.name
        );
        assert_eq!(
            sk.public_key().to_bytes(),
            vk.to_bytes(),
            "{}: the derived key's public key is the re-encoding",
            party.name
        );
        assert!(
            public_key_from_bytes::<L>(&params.verify, &vk.to_bytes()).is_some(),
            "the re-encoded key decodes"
        );
        assert!(
            sk.ver_key(&vk, &mut rng("verkey", b"mike")),
            "{}: VerKey",
            party.name
        );
        let other = &rec.parties[1 - idx].s;
        let other_sk = SigningKey::<Level1>::from_mike_secret(other).expect("derivation");
        assert_ne!(
            sk.public_key().to_bytes(),
            other_sk.public_key().to_bytes(),
            "another secret, another key"
        );
        assert!(
            !other_sk.ver_key(&vk, &mut rng("verkey", b"mike")),
            "VerKey of the other key"
        );
        assert!(
            SigningKey::<Level1>::from_mike_secret(&party.s[..set.secret_bytes - 1]).is_none(),
            "a short secret"
        );
        let mut high = party.s.clone();
        let spare = (8 * set.secret_bytes) as u32 - rec.e;
        high[set.secret_bytes - 1] |= 0xffu8 << (8 - spare);
        assert!(
            SigningKey::<Level1>::from_mike_secret(&high).is_none(),
            "a secret of more than e bits"
        );
        keys.push((party.name.clone(), sk, vk));
    }

    // ten signatures per key through the unmodified verifier, against the
    // key re-encoded from MIKE's bytes; fifty negatives per key: another
    // message, the other MIKE key, a byte flipped at the start, middle and
    // end of the encoding
    let mut r = rng("sign", b"mike");
    let (mut accepted, mut rejected) = (0usize, 0usize);
    for (idx, (name, sk, vk)) in keys.iter().enumerate() {
        let other = &keys[1 - idx].2;
        let (mut acc, mut rej) = (0usize, 0usize);
        for m in 0..10 {
            let msg = format!("MIKE p324_3 key {name} message {m}");
            let sig = sk.sign(msg.as_bytes(), &mut r).expect("sign");
            assert!(
                vk.verify(msg.as_bytes(), &sig).is_ok(),
                "{name} message {m}"
            );
            acc += 1;
            assert!(
                vk.verify(b"another message", &sig).is_err(),
                "wrong message"
            );
            rej += 1;
            assert!(
                other.verify(msg.as_bytes(), &sig).is_err(),
                "the other MIKE key"
            );
            rej += 1;
            let sigb = sig.to_bytes();
            let n = sigb.len();
            for pos in [0usize, n / 2, n - 1] {
                let mut tampered = sigb.to_vec();
                tampered[pos] ^= 1;
                if let Ok(s2) = Signature::<Level1>::from_bytes(&tampered) {
                    assert!(
                        vk.verify(msg.as_bytes(), &s2).is_err(),
                        "tampered byte {pos}"
                    );
                }
                rej += 1;
            }
        }
        assert_eq!(
            (acc, rej),
            (10, 50),
            "{name}: ten signatures, fifty negatives"
        );
        accepted += acc;
        rejected += rej;
    }
    assert_eq!((accepted, rejected), (20, 100));
}

/// Both branches of MIKE's canonical rule, on eight more key pairs from
/// the vendored crate: whether the published curve is the walk's codomain
/// or its Frobenius conjugate, the derived signing key's public key is the
/// re-encoding of MIKE's bytes, and the key signs.
#[test]
fn both_branches_of_the_canonical_rule() {
    let params = level1();
    let set: &MikeSet = MikeSet::for_prime::<L>().expect("the shared set");
    let mut r = rng("branches", b"mike");
    let (mut same, mut conj) = (0usize, 0usize);
    for i in 0..8u8 {
        let mut seed = [0u8; 48];
        use sqisign_verify::rng::Rng;
        assert!(ShakeRng::new(&[i], b"mike-branches").fill(&mut seed));
        let (mpk, msk) = MIKE.keygen_seeded(&seed).expect("mike keygen");
        let s = msk.encode();
        let ((pk, _), conjugate) =
            secret_key_from_mike::<L, N>(&params, set, &s).expect("derivation");
        if conjugate {
            conj += 1;
        } else {
            same += 1;
        }
        let vk = PublicKey::<Level1>::from_mike_bytes(&mpk.encode()).expect("re-encoding");
        assert_eq!(pk.hint_pk, vk.inner().hint_pk);
        let sk = SigningKey::<Level1>::from_mike_secret(&s).expect("derivation");
        assert_eq!(sk.public_key().to_bytes(), vk.to_bytes(), "seed {i}");
        let sig = sk.sign(b"both branches", &mut r).expect("sign");
        assert!(vk.verify(b"both branches", &sig).is_ok(), "seed {i}");
    }
    assert!(same > 0 && conj > 0, "same {same}, conjugate {conj}");
}
