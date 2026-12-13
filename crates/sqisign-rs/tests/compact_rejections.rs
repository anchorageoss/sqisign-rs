//! The compact verifier's rejections before the chain, at levels I, III
//! and V: a degree that is not good (the goodness test repeated before
//! Cornacchia), hints that are not the canonical ones of their curves, a
//! pairing of order below `2^r`, `a` and `b` both even; and the signer's
//! restart on a fresh commitment. On every tampered input the verifier with
//! one half-chain gives the verdict and the reason of the verifier with
//! two, in the three kernel modes. Feature `compact`.
#![cfg(feature = "compact")]

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign,
    compact_sign_stats_with_budget, compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::hd::{
    canonical_hints, hd_torsion_basis, hd_verify_bytes, hd_verify_bytes_with, hd_verify_parsed,
    hd_verify_parsed_with, is_good_degree, parse_public_key, parse_signature, HalfChains, HdLevel,
    HdReject, HdVerifyOptions, KernelPoints, ParsedPublicKey, ParsedSignature, U6, W,
};
use sqisign_verify::{P324_3, P500_27, P664_17};

const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;

/// The two verifiers of each kernel mode: two half-chains, then one.
fn half_chain_options() -> [[HdVerifyOptions; 2]; 3] {
    [
        KernelPoints::Four,
        KernelPoints::TwoWithImageCheck,
        KernelPoints::TwoWithoutImageCheck,
    ]
    .map(|kernel_points| {
        [HalfChains::Two, HalfChains::One].map(|half_chains| HdVerifyOptions {
            kernel_points,
            half_chains,
            light: false,
            skip_primality: false,
        })
    })
}

/// The default verifier's verdict on a parsed input, after checking that
/// in each kernel mode the verifier with one half-chain gives the verdict
/// and the reason of the verifier with two.
fn verdict_parsed<L: HdLevel>(
    sig: &ParsedSignature<L>,
    pk: &ParsedPublicKey<L>,
    msg: &[u8],
) -> Result<(), HdReject> {
    for [two, one] in half_chain_options() {
        assert_eq!(
            hd_verify_parsed_with::<L>(sig, pk, msg, &one).0,
            hd_verify_parsed_with::<L>(sig, pk, msg, &two).0,
            "one half-chain against two, {:?}",
            two.kernel_points
        );
    }
    hd_verify_parsed::<L>(sig, pk, msg)
}

/// [`verdict_parsed`] from bytes.
fn verdict_bytes<L: HdLevel>(sig: &[u8], pk: &[u8], msg: &[u8]) -> Result<(), HdReject> {
    for [two, one] in half_chain_options() {
        assert_eq!(
            hd_verify_bytes_with::<L>(sig, pk, msg, &one).0,
            hd_verify_bytes_with::<L>(sig, pk, msg, &two).0,
            "one half-chain against two, {:?}",
            two.kernel_points
        );
    }
    hd_verify_bytes::<L>(sig, pk, msg)
}

fn signed<L: HdLevel, const N: usize>(
    params: &Params<N>,
    label: &[u8],
) -> (ParsedPublicKey<L>, ParsedSignature<L>, Vec<u8>) {
    let mut rng = ShakeRng::new(label, b"rej");
    let (pk, sk) = compact_keygen::<L, N>(params, &mut rng).expect("keygen");
    let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
    compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
    let msg = b"rejections".to_vec();
    let mut sig = vec![0u8; compact_signature_bytes::<L>()];
    compact_sign::<L, N>(params, &pk, &sk, &msg, &mut rng, &mut sig).expect("sign");
    assert_eq!(hd_verify_bytes::<L>(&sig, &pkb, &msg), Ok(()));
    (
        parse_public_key::<L>(&pkb).unwrap(),
        parse_signature::<L>(&sig).unwrap(),
        msg,
    )
}

fn rejections<L: HdLevel, const N: usize>(params: &Params<N>, label: &[u8]) {
    let (pk, sig, msg) = signed::<L, N>(params, label);
    assert_eq!(verdict_parsed::<L>(&sig, &pk, &msg), Ok(()));
    let e = L::E_EMBED;
    assert!(is_good_degree(e, &sig.q));

    // The degree. q >= 2^e; q even (2^e - q even); q = 1 mod 4 (2^e - q = 3
    // mod 4); q = 3 mod 4 with 2^e - q composite.
    let with_q = |q: U6| {
        let mut s = sig.clone();
        s.q = q;
        verdict_parsed::<L>(&s, &pk, &msg)
    };
    assert_eq!(with_q(U6::pow2(e)), Err(HdReject::DegreeNotGood));
    assert_eq!(
        with_q(sig.q.wrapping_add(&U6::ONE)),
        Err(HdReject::DegreeNotGood)
    );
    assert_eq!(
        with_q(sig.q.wrapping_add(&U6::from_u64(2))),
        Err(HdReject::DegreeNotGood)
    );
    let mut composite = sig.q;
    loop {
        composite = composite.wrapping_add(&U6::from_u64(4));
        if !is_good_degree(e, &composite) {
            break;
        }
    }
    assert_eq!(with_q(composite), Err(HdReject::DegreeNotGood));
    // a good degree that is not the signature's passes the test and fails later
    let mut other = sig.q;
    loop {
        other = other.wrapping_add(&U6::from_u64(4));
        if is_good_degree(e, &other) {
            break;
        }
    }
    let verdict = with_q(other);
    assert!(verdict.is_err() && verdict != Err(HdReject::DegreeNotGood));

    // The hints: each of the four moved to another table entry.
    assert_eq!(
        canonical_hints::<L>(&pk.a_pk),
        Some((pk.hint_pk_p, pk.hint_pk_q))
    );
    assert_eq!(
        canonical_hints::<L>(&sig.a_com),
        Some((sig.hint_com_p, sig.hint_com_q))
    );
    for which in 0..4 {
        for delta in [1u32, 2, 7] {
            let (mut p, mut s) = (pk.clone(), sig.clone());
            let h = match which {
                0 => &mut p.hint_pk_p,
                1 => &mut p.hint_pk_q,
                2 => &mut s.hint_com_p,
                _ => &mut s.hint_com_q,
            };
            *h += delta;
            assert_eq!(
                verdict_parsed::<L>(&s, &p, &msg),
                Err(HdReject::NonCanonicalHint),
                "hint {which} + {delta}"
            );
        }
    }

    // a and b both even: the rule for the dropped entry is not defined.
    let mut s = sig.clone();
    s.a = s.a & (W::mask(L::R) ^ W::ONE);
    s.b = s.b & (W::mask(L::R) ^ W::ONE);
    assert!(verdict_parsed::<L>(&s, &pk, &msg).is_err());
}

#[test]
fn rejections_level1() {
    rejections::<P324_3, N1>(&level1(), b"rejections I");
}

#[test]
fn rejections_level3() {
    rejections::<P500_27, N3>(&level3(), b"rejections III");
}

#[test]
fn rejections_level5() {
    rejections::<P664_17, N5>(&level5(), b"rejections V");
}

/// A hint past the tables whose point is in `2 E`: the "basis" it gives has
/// order below `2^f`, the pairing of its `2^r`-torsion multiples has order
/// below `2^r`, and the response recovery reports it.
#[test]
fn pairing_of_small_order_is_reported() {
    use sqisign_verify::ec::basis::is_on_curve;
    use sqisign_verify::ec::EcCurve;
    use sqisign_verify::hd::{challenge_limbs, NoProfiler, ResponseScalars};
    use sqisign_verify::hd::{recover_challenge, recover_response_prof, ResponseError};
    use sqisign_verify::Fp2;
    type L = P324_3;
    let (pk, sig, msg) = signed::<L, N1>(&level1(), b"pairing order");
    let chal_limbs = challenge_limbs::<L>(&sig, &pk, &msg).unwrap();
    let chal =
        recover_challenge::<L>(&pk.a_pk, pk.hint_pk_p, pk.hint_pk_q, &chal_limbs).expect("chal");
    let scalars = ResponseScalars {
        a: sig.a,
        b: sig.b,
        c_or_d: sig.c_or_d,
        q: sig.q.low_w(),
    };
    // the honest hints: fine
    assert!(recover_response_prof::<L, _>(
        &chal,
        &sig.a_com,
        sig.hint_com_p,
        sig.hint_com_q,
        scalars,
        &mut NoProfiler
    )
    .is_ok());
    // x = h + i past the table, a square (so the point is a double) on the curve
    let curve = EcCurve::<L>::from_a(&sig.a_com).unwrap();
    let i = Fp2::<L>::i_element();
    let h = (20u32..2000)
        .find(|&h| {
            let x = Fp2::<L>::from_small(h as u64).add(&i);
            bool::from(x.is_square()) && bool::from(is_on_curve(&x, &curve))
        })
        .expect("a square x on the curve");
    assert!(hd_torsion_basis::<L>(&sig.a_com, h, sig.hint_com_q).is_some());
    let got = recover_response_prof::<L, _>(
        &chal,
        &sig.a_com,
        h,
        sig.hint_com_q,
        scalars,
        &mut NoProfiler,
    );
    assert_eq!(got.err(), Some(ResponseError::PairingOrder));
}

/// With a budget of two samples per commitment the signer restarts on
/// fresh commitments until a good degree is found, and the signatures
/// verify.
#[test]
fn restart_on_a_fresh_commitment() {
    type L = P324_3;
    let params = level1();
    let mut rng = ShakeRng::new(b"restart", b"rej");
    let (pk, sk) = compact_keygen::<L, N1>(&params, &mut rng).expect("keygen");
    let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
    compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
    let mut restarts = 0;
    for n in 0..4u8 {
        let msg = [n; 3];
        let mut sig = vec![0u8; compact_signature_bytes::<L>()];
        let (len, stats) =
            compact_sign_stats_with_budget::<L, N1>(&params, &pk, &sk, &msg, &mut rng, &mut sig, 2)
                .expect("sign with restarts");
        assert_eq!(len, sig.len());
        assert_eq!(hd_verify_bytes::<L>(&sig, &pkb, &msg), Ok(()));
        assert!(stats.response_samples <= 2 * (stats.restarts + 1));
        restarts += stats.restarts;
    }
    assert!(
        restarts > 0,
        "a budget of two samples restarted at least once"
    );
}

/// The top bit of a transmitted scalar: flipping it changes the action by a
/// map into the 2-torsion, which the chain accepts when the top bits of
/// all the odd scalars are flipped together. The format keeps one of the
/// two, so none verifies. Twelve trials at level I (the top bit of `a` and
/// of `b` on six signatures), on each signature the flip of the top bits
/// of all its odd scalars, and on one signature every other bit of the
/// three scalars.
#[test]
fn top_bit_of_a_scalar_level1() {
    type L = P324_3;
    let r = L::R as usize;
    let q0 = 2 * L::P_BITS as usize;
    let a0 = q0 + L::E_EMBED as usize - 2;
    let flip = |sig: &[u8], bit: usize| {
        let mut t = sig.to_vec();
        t[bit / 8] ^= 1 << (bit % 8);
        t
    };
    let params = level1();
    let mut rng = ShakeRng::new(b"top bit", b"rej");
    let (pk, sk) = compact_keygen::<L, N1>(&params, &mut rng).expect("keygen");
    let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
    compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
    let (mut valid, mut trials) = (0, 0);
    for n in 0..6u8 {
        let msg = [n; 4];
        let mut sig = vec![0u8; compact_signature_bytes::<L>()];
        compact_sign::<L, N1>(&params, &pk, &sk, &msg, &mut rng, &mut sig).expect("sign");
        for scalar in 0..2 {
            let top = a0 + scalar * r + r - 1;
            trials += 1;
            valid += verdict_bytes::<L>(&flip(&sig, top), &pkb, &msg).is_ok() as usize;
        }
        // the top bits of all the odd scalars: the multiple by 1 + 2^(r-1),
        // which the chain accepts and the canonical form rejects
        let mut all = sig.clone();
        for scalar in 0..3 {
            let low = a0 + scalar * r;
            if all[low / 8] >> (low % 8) & 1 == 1 {
                let top = low + r - 1;
                all[top / 8] ^= 1 << (top % 8);
            }
        }
        assert_eq!(
            sqisign_verify::hd::hd_verify_bytes_with::<L>(
                &all,
                &pkb,
                &msg,
                &sqisign_verify::hd::HdVerifyOptions::default()
            )
            .0,
            Err(sqisign_verify::hd::HdReject::NonCanonicalResponse),
            "signature {n}"
        );
        if n == 0 {
            for scalar in 0..3 {
                for bit in 0..r - 1 {
                    let t = flip(&sig, a0 + scalar * r + bit);
                    assert!(
                        verdict_bytes::<L>(&t, &pkb, &msg).is_err(),
                        "scalar {scalar} bit {bit}"
                    );
                }
            }
        }
    }
    eprintln!("top bit of a or b: {valid} of {trials} flipped signatures verify; no other bit of a scalar does either (264 flips on one signature)");
    assert_eq!(trials, 12);
    assert_eq!(valid, 0, "a flipped signature verifies");
}

/// What the signer issues, on 2000 level-I signatures: scalars in canonical
/// form, and a degree with `9q >= 2^e`, so that no odd multiple of the
/// response has a degree below `2^e`. The signer also issues primitive
/// responses only, which no verifier can test; what can be tested is that
/// a third of the response is never accepted: the degree divided by 9 when
/// 9 divides it, the scalars divided by 3.
#[test]
fn issued_responses_have_no_multiples_level1() {
    use sqisign_verify::hd::{canonical_scalars, norm_equation_2f_minus_q, scalars_are_canonical};
    type L = P324_3;
    let params = level1();
    let mut rng = ShakeRng::new(b"multiples", b"rej");
    let (pk, sk) = compact_keygen::<L, N1>(&params, &mut rng).expect("keygen");
    let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
    compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
    let ppk = parse_public_key::<L>(&pkb).unwrap();
    let two_e = U6::pow2(L::E_EMBED);
    let nine = U6::from_u64(9);
    let third = W::from_u64(3).inv_odd();
    let (mut divisible, mut tried) = (0, 0);
    for n in 0..2000u32 {
        let msg = n.to_le_bytes();
        let mut sig = vec![0u8; compact_signature_bytes::<L>()];
        compact_sign::<L, N1>(&params, &pk, &sk, &msg, &mut rng, &mut sig).expect("sign");
        let s = parse_signature::<L>(&sig).unwrap();
        assert!(scalars_are_canonical(s.a, s.b, s.c_or_d, L::R), "{n}");
        // q < 2^e < 2^174, so 9q does not wrap in a U6
        assert!(!s.q.wrapping_mul(&nine).lt(&two_e), "{n}: 9q < 2^e");
        if s.q.rem_u64(9) != 0 {
            continue;
        }
        divisible += 1;
        // q / 9, exactly, by the inverse of 9 modulo 2^384
        let mut inv = U6::from_u64(1);
        for _ in 0..9 {
            // Newton: inv <- inv (2 - 9 inv)
            let t = U6::from_u64(2).wrapping_sub(&nine.wrapping_mul(&inv));
            inv = inv.wrapping_mul(&t);
        }
        let q3 = s.q.wrapping_mul(&inv);
        assert_eq!(q3.wrapping_mul(&nine), s.q);
        if norm_equation_2f_minus_q(L::E_EMBED, &q3).is_none() {
            continue;
        }
        tried += 1;
        let mut t = s.clone();
        t.q = q3;
        (t.a, t.b, t.c_or_d) = canonical_scalars(
            s.a.wrapping_mul(third),
            s.b.wrapping_mul(third),
            s.c_or_d.wrapping_mul(third),
            L::R,
        );
        assert!(hd_verify_parsed::<L>(&t, &ppk, &msg).is_err(), "{n}");
    }
    assert!(tried > 0, "no candidate in the sample");
    eprintln!("2000 signatures: 9 divides the degree of {divisible}; a third of the response was a candidate for {tried} and is never accepted");
}
