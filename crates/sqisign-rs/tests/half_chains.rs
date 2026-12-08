//! Review tests of the verifier with one half-chain, beside
//! `one_half.rs`. Feature `compact`.
//!
//! (1) The first starting matrix: `starting_symplectic_matrix_f1` is the
//! `M1` of `starting_two_symplectic_matrices`, and is `None` exactly when
//! that is, on every `(a1, a2, q)` the verifier can form (it solves the norm
//! equation of a good degree `q` itself), at the three levels. On triples
//! that break the norm equation, which the verifier never forms, the two
//! functions are counted and not required to agree.
//! (2) The second half of the image check on vectors other than the image
//! of `T`: the zero vector is rejected by both verifiers' duals, on an
//! honest signature and on a tampered one, and the null point of the middle
//! codomain goes to the same four components up to sign.
#![cfg(feature = "compact")]

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign,
    compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::ec::JacPoint;
use sqisign_verify::hd::{
    challenge_limbs, hd_codomains, hd_dual_images, hd_verify_with, is_good_degree,
    is_symplectic_dim4, norm_equation_2f_minus_q, parse_public_key, parse_signature,
    starting_symplectic_matrix_f1, starting_two_symplectic_matrices, HalfChains, HdLevel, HdReject,
    HdSignature, HdVerifyOptions, KernelPoints, ThetaPointDim4, U6, W,
};
use sqisign_verify::{Fp2, P324_3, P500_27, P664_17};

const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;

struct XorShift(u64);
impl XorShift {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
}

/// Good degrees below `2^e`: `random` of them from random starting points,
/// then `2^e - p` for small primes `p` and for `p = a1^2 + 2^(2m)` over the
/// range of `m = v2(a2)` and past the verifier's bound of 40.
fn good_degrees(e: u32, random: usize, seed: u64) -> Vec<U6> {
    let mut xs = XorShift(seed);
    let mut out = Vec::new();
    while out.len() < random {
        let bytes: Vec<u8> = (0..6).flat_map(|_| xs.next().to_le_bytes()).collect();
        // below 2^e and 3 modulo 4
        let start = U6::from_le_bytes(&bytes).shr(8 * 48 - e + 1);
        let mut q = start.wrapping_sub(&U6::from_u64(start.rem_u64(4)));
        q = q.wrapping_add(&U6::from_u64(3));
        for _ in 0..4000 {
            if is_good_degree(e, &q) {
                out.push(q);
                break;
            }
            q = q.wrapping_add(&U6::from_u64(4));
        }
    }
    for p in [5u64, 13, 17, 29, 37, 41, 257, 65537] {
        out.push(U6::pow2(e).wrapping_sub(&U6::from_u64(p)));
    }
    for m in 1u32..=48 {
        let a2sq = U6::pow2(2 * m);
        let found = (1u64..4000).step_by(2).find_map(|a1| {
            let q = U6::pow2(e).wrapping_sub(&a2sq.wrapping_add(&U6::from_u64(a1 * a1)));
            is_good_degree(e, &q).then_some(q)
        });
        out.extend(found);
    }
    out
}

/// Returns (triples, of which `None` in both, largest `v2(a2)`), then for
/// the triples that break the norm equation (compared, the same, `None` in
/// one only).
fn first_matrix<L: HdLevel>(random: usize) -> ([usize; 3], [usize; 3]) {
    let e = L::E_EMBED;
    let mask = W::mask(L::R);
    let (mut n, mut none, mut max_m) = (0, 0, 0);
    let (mut broken, mut broken_same, mut broken_one_sided) = (0, 0, 0);
    let mut compare = |a1: W, a2: W, q: W, consistent: bool| {
        let one = starting_symplectic_matrix_f1(a1, a2, q, mask);
        let two = starting_two_symplectic_matrices(a1, a2, q, mask).map(|(m1, _)| m1);
        if consistent {
            n += 1;
            none += one.is_none() as usize;
            assert_eq!(one, two, "a1 {a1:?} a2 {a2:?} q {q:?}");
            if let Some(m1) = &one {
                assert!(is_symplectic_dim4(m1, mask));
            }
        } else {
            broken += 1;
            broken_same += (one == two) as usize;
            broken_one_sided += (one.is_some() != two.is_some()) as usize;
        }
    };
    for q in good_degrees(e, random, 0x243f6a8885a308d3 ^ e as u64) {
        assert!(is_good_degree(e, &q));
        let (a1u, a2u) = norm_equation_2f_minus_q(e, &q).expect("a good degree has a solution");
        let (a1, a2, q4) = (a1u.low_w(), a2u.low_w(), q.low_w());
        assert!(a1.is_odd() && !a2.is_odd());
        max_m = max_m.max(a2.trailing_zeros() as usize);
        compare(a1, a2, q4, true);
        // what the verifier cannot form: the norm equation broken modulo 2^r
        let two = W::from_u64(2);
        compare(a1.wrapping_add(two) & mask, a2, q4, false);
        compare(a1, a2.wrapping_add(two) & mask, q4, false);
        compare(a1, a2, q4.wrapping_add(W::from_u64(4)) & mask, false);
        compare(a2, a1, q4, false);
        compare(a1, a2, q4.wrapping_add(W::ONE) & mask, false);
    }
    ([n, none, max_m], [broken, broken_same, broken_one_sided])
}

#[test]
fn first_starting_matrix_alone() {
    for (roman, (ok, broken)) in [
        ("I", first_matrix::<P324_3>(600)),
        ("III", first_matrix::<P500_27>(400)),
        ("V", first_matrix::<P664_17>(300)),
    ] {
        eprintln!(
            "level {roman}: {} triples from good degrees, the first matrix alone equal to M1 of the two \
             ({} None in both, v2(a2) up to {}); {} triples that break the norm equation: equal for {}, \
             None in one only for {}",
            ok[0], ok[1], ok[2], broken[0], broken[1], broken[2]
        );
        assert_eq!(ok[1], 0, "level {roman}: no completion");
    }
}

/// The same point up to sign: both with `z = 0`, or the same affine `x`.
fn x_same<L: HdLevel>(a: &JacPoint<L>, b: &JacPoint<L>) -> bool {
    let (az, bz) = (bool::from(a.z.ct_is_zero()), bool::from(b.z.ct_is_zero()));
    if az || bz {
        return az && bz;
    }
    let (az2, bz2) = (a.z.sqr(), b.z.sqr());
    bool::from(a.x.mul(&bz2).ct_equal(&b.x.mul(&az2)))
}

fn dual_images<L: HdLevel, const N: usize>(params: &Params<N>, label: &[u8]) {
    let mut rng = ShakeRng::new(label, b"half");
    let (pk, sk) = compact_keygen::<L, N>(params, &mut rng).expect("keygen");
    let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
    compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
    let msg = b"half chains".to_vec();
    let mut sig = vec![0u8; compact_signature_bytes::<L>()];
    compact_sign::<L, N>(params, &pk, &sk, &msg, &mut rng, &mut sig).expect("sign");
    let s = parse_signature::<L>(&sig).unwrap();
    let p = parse_public_key::<L>(&pkb).unwrap();
    let chal = challenge_limbs::<L>(&s, &p, &msg).unwrap();
    let honest = HdSignature::<L> {
        a_pk: p.a_pk.clone(),
        a_com: s.a_com.clone(),
        hint_pk_p: p.hint_pk_p,
        hint_pk_q: p.hint_pk_q,
        hint_com_p: s.hint_com_p,
        hint_com_q: s.hint_com_q,
        chal_limbs: &chal,
        resp_a: s.a,
        resp_b: s.b,
        resp_c_or_d: s.c_or_d,
        q: s.q,
    };
    // a tampered signature whose half-chains are computable
    let mut tampered = HdSignature::<L> {
        a_pk: p.a_pk.clone(),
        a_com: s.a_com.clone(),
        ..honest
    };
    tampered.resp_a = tampered.resp_a.wrapping_add(W::pow2(3)) & W::mask(L::R);
    let one = HdVerifyOptions {
        kernel_points: KernelPoints::Four,
        half_chains: HalfChains::One,
        light: false,
        skip_primality: false,
    };
    assert_eq!(hd_verify_with::<L>(&honest, &one).0, Ok(()));
    assert_eq!(
        hd_verify_with::<L>(&tampered, &one).0,
        Err(HdReject::MiddleCodomainMismatch)
    );
    let zero = ThetaPointDim4::<L>::new(core::array::from_fn(|_| Fp2::zero()));
    for (name, hd) in [("honest", &honest), ("tampered", &tampered)] {
        let (two, one) = hd_dual_images::<L>(hd, &zero).expect("the half-chains");
        assert!(two.is_none(), "{name}: the zero vector, two half-chains");
        assert!(one.is_none(), "{name}: the zero vector, one half-chain");
    }
    // the null point of the middle codomain, on the honest signature
    let cod = hd_codomains::<L>(&honest, &HdVerifyOptions::default()).expect("codomains");
    let null = cod.plain[0].last().expect("a plain step");
    let (two, one) = hd_dual_images::<L>(&honest, null).expect("the half-chains");
    match (two, one) {
        (Some(two), Some(one)) => {
            for k in 0..4 {
                assert!(
                    x_same(&two.c[k], &one.c[k]),
                    "the null point, component {k}"
                );
            }
        }
        (two, one) => assert_eq!(
            two.is_some(),
            one.is_some(),
            "the null point is read by one dual only"
        ),
    }
}

#[test]
fn dual_images_level1() {
    dual_images::<P324_3, N1>(&level1(), b"half chains I");
}

#[test]
fn dual_images_level3() {
    dual_images::<P500_27, N3>(&level3(), b"half chains III");
}

#[test]
fn dual_images_level5() {
    dual_images::<P664_17, N5>(&level5(), b"half chains V");
}
