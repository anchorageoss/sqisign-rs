//! The aggressive format (`sqisign_verify::hd::aggressive`) at levels I,
//! III and V. Feature `compact`.
//!
//! (1) Round trip: the aggressive form of a compact signature is accepted
//! by the fast verifier with one and with two half-chains; the strict
//! verifier returns the integers of the compact degree; the conversion
//! back gives a compact signature that the compact verifier accepts and
//! whose aggressive form is the same bytes.
//! (2) The four known changes of an accepted signature (the label negated,
//! the scalars negated, the top bits of the odd scalars, and the three
//! together) are accepted by the verifiers on the decoded fields and
//! rejected by the decoder.
//! (3) The other top-bit patterns, a wrong message and a wrong key are
//! rejected by the fast verifier.
#![cfg(feature = "compact")]

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign,
    compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::hd::{
    aggressive_to_compact, aggressive_verify_bytes, aggressive_verify_bytes_with,
    aggressive_verify_parsed_with, aggressive_verify_strict_bytes, aggressive_wire_bytes,
    compact_to_aggressive, compact_to_aggressive_bytes, degree_of_integers, encode_aggressive,
    hd_verify_parsed_with, norm_equation_2f_minus_q, parse_aggressive, parse_public_key,
    parse_signature, HalfChains, HdLevel, HdReject, HdVerifyOptions, KernelPoints,
    ParsedAggressive, AGGRESSIVE_OPTIONS, W,
};
use sqisign_verify::{P324_3, P500_27, P664_17};

const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;

const TWO: HdVerifyOptions = HdVerifyOptions {
    kernel_points: KernelPoints::TwoWithImageCheck,
    half_chains: HalfChains::Two,
    light: true,
    skip_primality: true,
};

fn level<L: HdLevel, const N: usize>(params: &Params<N>, count: usize, bytes: usize) {
    assert_eq!(aggressive_wire_bytes::<L>(), bytes);
    let r = L::R;
    let mask = W::mask(r);
    for i in 0..count {
        let label = format!("aggressive test {i}");
        let mut rng = ShakeRng::new(label.as_bytes(), b"kat");
        let (pk, sk) = compact_keygen::<L, N>(params, &mut rng).expect("keygen");
        let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
        compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
        let msg = format!("message {i}").into_bytes();
        let mut compact = vec![0u8; compact_signature_bytes::<L>()];
        compact_sign::<L, N>(params, &pk, &sk, &msg, &mut rng, &mut compact).expect("sign");
        let (pk2, _) = compact_keygen::<L, N>(params, &mut rng).expect("keygen 2");
        let mut other_pk = vec![0u8; compact_public_key_bytes::<L>()];
        compact_public_key_to_bytes(&pk2, &mut other_pk).unwrap();

        // (1) round trip
        let mut agg = vec![0u8; bytes];
        assert_eq!(
            compact_to_aggressive_bytes::<L>(&compact, &mut agg),
            Ok(bytes)
        );
        assert_eq!(aggressive_verify_bytes::<L>(&agg, &pkb, &msg), Ok(()));
        assert_eq!(
            aggressive_verify_bytes_with::<L>(&agg, &pkb, &msg, &TWO),
            Ok(())
        );
        let c = parse_signature::<L>(&compact).unwrap();
        let (x1, x2) = norm_equation_2f_minus_q(L::E_EMBED, &c.q).unwrap();
        let (b1, b2) = aggressive_verify_strict_bytes::<L>(&agg, &pkb, &msg).expect("strict");
        assert_eq!((b1, b2), (x1.low_w(), x2.low_w()));
        assert_eq!(degree_of_integers::<L>(b1, b2), c.q);
        let ppk = parse_public_key::<L>(&pkb).unwrap();
        let p = parse_aggressive::<L>(&agg).unwrap();
        let back = aggressive_to_compact::<L>(&p, &ppk, &msg, &AGGRESSIVE_OPTIONS).expect("back");
        assert_eq!(back.q, c.q);
        assert_eq!(
            hd_verify_parsed_with::<L>(&back, &ppk, &msg, &AGGRESSIVE_OPTIONS).0,
            Ok(())
        );
        let again = compact_to_aggressive::<L>(&back).unwrap();
        let mut e = vec![0u8; bytes];
        encode_aggressive::<L>(&again, &mut e).unwrap();
        assert_eq!(e, agg);

        // (2) the four known changes: accepted on the fields, rejected by
        // the decoder
        let with = |c: W, a: W, b: W, d: W| ParsedAggressive::<L> {
            a_com: p.a_com.clone(),
            c,
            a,
            b,
            c_or_d: d,
            hint_com_p: p.hint_com_p,
            hint_com_q: p.hint_com_q,
        };
        let neg = |x: W| x.wrapping_neg() & mask;
        let top = W::pow2(r - 1);
        let lift = |x: W| if x.is_odd() { x ^ top } else { x };
        let variants = [
            with(p.c.wrapping_neg() & W::mask(r - 1), p.a, p.b, p.c_or_d),
            with(p.c, neg(p.a), neg(p.b), neg(p.c_or_d)),
            with(p.c, lift(p.a), lift(p.b), lift(p.c_or_d)),
            with(
                p.c.wrapping_neg() & W::mask(r - 1),
                lift(neg(p.a)),
                lift(neg(p.b)),
                lift(neg(p.c_or_d)),
            ),
        ];
        for v in &variants {
            for o in [&AGGRESSIVE_OPTIONS, &TWO] {
                assert_eq!(
                    aggressive_verify_parsed_with::<L>(v, &ppk, &msg, o).0,
                    Ok(())
                );
            }
            let mut e = vec![0u8; bytes];
            encode_aggressive::<L>(v, &mut e).unwrap();
            assert_ne!(e, agg);
            assert_eq!(
                aggressive_verify_bytes::<L>(&e, &pkb, &msg),
                Err(HdReject::MalformedInput)
            );
        }

        // (3) the six other top-bit patterns, a wrong message, a wrong key
        let odd = [p.a.is_odd(), p.b.is_odd(), p.c_or_d.is_odd()];
        for pat in 1..8u32 {
            if (0..3).all(|i| (pat >> i & 1 == 1) == odd[i]) {
                continue;
            }
            let f = |i: usize, x: W| if pat >> i & 1 == 1 { x ^ top } else { x };
            let v = with(p.c, f(0, p.a), f(1, p.b), f(2, p.c_or_d));
            for o in [&AGGRESSIVE_OPTIONS, &TWO] {
                assert_eq!(
                    aggressive_verify_parsed_with::<L>(&v, &ppk, &msg, o).0,
                    Err(HdReject::MiddleCodomainMismatch)
                );
            }
        }
        assert!(aggressive_verify_bytes::<L>(&agg, &pkb, b"another message").is_err());
        assert!(aggressive_verify_bytes::<L>(&agg, &other_pk, &msg).is_err());
        let mut short = agg.clone();
        short.pop();
        assert_eq!(
            aggressive_verify_bytes::<L>(&short, &pkb, &msg),
            Err(HdReject::MalformedInput)
        );
    }
}

#[test]
fn aggressive_level_1() {
    level::<P324_3, N1>(&level1(), 3, 128);
}

#[test]
fn aggressive_level_3() {
    level::<P500_27, N3>(&level3(), 2, 195);
}

#[test]
fn aggressive_level_5() {
    level::<P664_17, N5>(&level5(), 2, 257);
}
