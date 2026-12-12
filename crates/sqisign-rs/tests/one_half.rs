//! The verifier with one half-chain ([`HalfChains::One`]) against the
//! verifier with two, at levels I, III and V. Feature `compact`.
//!
//! (1) The same verdict and the same reason on five vectors per level, on
//! their tampered variants and on structured changes of the parsed
//! signature (another good degree `q`, shifted response scalars); the same
//! image `F(T)` up to the sign of each component.
//! (2) The relation behind it: at every codomain from the gluing on, the
//! null point of the second half-chain is `VARPI` of the first's; the
//! middle test holds at the last codomain and at no earlier one; among all
//! linear permutations of the index, only `VARPI` and `VARPI` composed with
//! `PI` pass it.
//! (3) The first starting matrix does not depend on the second.
#![allow(unused_imports, dead_code)]
#![cfg(feature = "compact")]

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign,
    compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::hd::{
    challenge_limbs, gluing_images_paired, hd_codomains, hd_kernel_setup, hd_verify_bytes,
    hd_verify_bytes_with, null_fixed_by_pi, parse_public_key, parse_signature, run_strategy_chain,
    run_strategy_chain_two_point_checked, HalfChains, HdLevel, HdReject, HdSignature,
    HdVerifyOptions, KernelPoints, ThetaPointDim4, ThetaStructureDim4,
};
use sqisign_verify::{P324_3, P500_27, P664_17};

const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;
/// Vectors per level.
const COUNT: usize = 5;

const FOUR: HdVerifyOptions = HdVerifyOptions {
    kernel_points: KernelPoints::Four,
    half_chains: HalfChains::Two,
    light: false,
    skip_primality: false,
};
const TWO_CHECK: HdVerifyOptions = HdVerifyOptions {
    kernel_points: KernelPoints::TwoWithImageCheck,
    half_chains: HalfChains::Two,
    light: false,
    skip_primality: false,
};
const TWO_NO_CHECK: HdVerifyOptions = HdVerifyOptions {
    kernel_points: KernelPoints::TwoWithoutImageCheck,
    half_chains: HalfChains::Two,
    light: false,
    skip_primality: false,
};

/// A vector: the public key, the signature and the message.
struct Vector {
    pk: Vec<u8>,
    sig: Vec<u8>,
    msg: Vec<u8>,
    /// A second key of the same seed stream, for the wrong-key negative.
    other_pk: Vec<u8>,
}

/// `count` vectors from the seeds `"<prefix> <i>"`.
fn vectors<L: HdLevel, const N: usize>(
    params: &Params<N>,
    prefix: &str,
    count: usize,
) -> Vec<Vector> {
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let label = format!("{prefix} {i}");
        let mut rng = ShakeRng::new(label.as_bytes(), b"kat");
        let (pk, sk) = compact_keygen::<L, N>(params, &mut rng).expect("keygen");
        let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
        compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
        let msg = format!("message {i}").into_bytes();
        let mut sig = vec![0u8; compact_signature_bytes::<L>()];
        compact_sign::<L, N>(params, &pk, &sk, &msg, &mut rng, &mut sig).expect("sign");
        let (pk2, _) = compact_keygen::<L, N>(params, &mut rng).expect("keygen 2");
        let mut other_pk = vec![0u8; compact_public_key_bytes::<L>()];
        compact_public_key_to_bytes(&pk2, &mut other_pk).unwrap();
        out.push(Vector {
            pk: pkb,
            sig,
            msg,
            other_pk,
        });
    }
    out
}

/// The three verdicts of one input (Four, then the two two-point modes) and
/// the fall-back flags of the checked two-point run.
#[allow(clippy::type_complexity)]
fn verdicts<L: HdLevel>(
    sig: &[u8],
    pk: &[u8],
    msg: &[u8],
) -> ([Result<(), HdReject>; 3], [bool; 2]) {
    let four = hd_verify_bytes::<L>(sig, pk, msg);
    let (two_check, report) = hd_verify_bytes_with::<L>(sig, pk, msg, &TWO_CHECK);
    let (two_no_check, _) = hd_verify_bytes_with::<L>(sig, pk, msg, &TWO_NO_CHECK);
    ([four, two_check, two_no_check], report.fell_back)
}

/// A variant: its label, the signature bytes, the public key and the
/// message.
type Variant = (String, Vec<u8>, Vec<u8>, Vec<u8>);

/// The bit offsets of the fields of a signature: `q`, `a`, `b`, `c_or_d`.
fn field_bits<L: HdLevel>() -> [usize; 4] {
    let q = 2 * L::P_BITS as usize;
    let a = q + L::E_EMBED as usize - 2;
    let r = L::R as usize;
    [q, a, a + r, a + 2 * r]
}

fn flip(sig: &[u8], bit: usize) -> Vec<u8> {
    let mut t = sig.to_vec();
    t[bit / 8] ^= 1 << (bit % 8);
    t
}

/// The tampered variants of a vector, and the flips that land on the top
/// bit of a transmitted scalar.
fn tampered<L: HdLevel>(v: &Vector) -> (Vec<Variant>, Vec<Variant>) {
    let [q0, a0, b0, cd0] = field_bits::<L>();
    let r = L::R as usize;
    let top_bits = [a0 + r - 1, b0 + r - 1, cd0 + r - 1];
    let n = v.sig.len();
    let mut out = vec![(
        "wrong message".to_string(),
        v.sig.clone(),
        v.pk.clone(),
        b"another message".to_vec(),
    )];
    for (name, bit) in [("A_com bit", 0usize), ("q bit", q0), ("a bit", a0)] {
        out.push((
            name.to_string(),
            flip(&v.sig, bit),
            v.pk.clone(),
            v.msg.clone(),
        ));
    }
    out.push((
        "truncated".to_string(),
        v.sig[..n - 1].to_vec(),
        v.pk.clone(),
        v.msg.clone(),
    ));
    out.push((
        "wrong key".to_string(),
        v.sig.clone(),
        v.other_pk.clone(),
        v.msg.clone(),
    ));
    let mut top = Vec::new();
    for pos in (n - 60..n).step_by(7) {
        let bit = 8 * pos;
        let variant = (
            format!("flip bit {bit}"),
            flip(&v.sig, bit),
            v.pk.clone(),
            v.msg.clone(),
        );
        if top_bits.contains(&bit) {
            top.push(variant);
        } else {
            out.push(variant);
        }
    }
    (out, top)
}

/// The parsed signature of a vector as the `hd` layer's input.
fn with_hd_signature<L: HdLevel, T>(
    sig: &[u8],
    pk: &[u8],
    msg: &[u8],
    f: impl FnOnce(&HdSignature<L>) -> T,
) -> T {
    let s = parse_signature::<L>(sig).unwrap();
    let p = parse_public_key::<L>(pk).unwrap();
    let chal = challenge_limbs::<L>(&s, &p, msg).unwrap();
    let hdsig = HdSignature {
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
    f(&hdsig)
}

use sqisign_verify::hd::{
    hd_image, hd_image_one_half, hd_verify_with, is_good_degree, middle_codomain_matches,
    middle_fixed_by_involution, permute_varpi, starting_symplectic_matrix_f1,
    starting_two_symplectic_matrices, PI, U6, VARPI, W,
};
use std::collections::BTreeMap;
use std::time::Instant;

const ONE_FOUR: HdVerifyOptions = HdVerifyOptions {
    kernel_points: KernelPoints::Four,
    half_chains: HalfChains::One,
    light: false,
    skip_primality: false,
};
const ONE_TWO_CHECK: HdVerifyOptions = HdVerifyOptions {
    kernel_points: KernelPoints::TwoWithImageCheck,
    half_chains: HalfChains::One,
    light: false,
    skip_primality: false,
};
const ONE_TWO_NO_CHECK: HdVerifyOptions = HdVerifyOptions {
    kernel_points: KernelPoints::TwoWithoutImageCheck,
    half_chains: HalfChains::One,
    light: false,
    skip_primality: false,
};

type Jac<L> = sqisign_verify::ec::JacPoint<L>;

fn x_same<L: HdLevel>(a: &Jac<L>, b: &Jac<L>) -> bool {
    let (az, bz) = (bool::from(a.z.ct_is_zero()), bool::from(b.z.ct_is_zero()));
    if az || bz {
        return az && bz;
    }
    let (az2, bz2) = (a.z.sqr(), b.z.sqr());
    bool::from(a.x.mul(&bz2).ct_equal(&b.x.mul(&az2)))
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

fn reason(r: &Result<(), HdReject>) -> String {
    match r {
        Ok(()) => "accepted".to_string(),
        Err(e) => format!("{e:?}"),
    }
}

/// A copy of `hd` with another degree and other response scalars.
fn changed<'a, L: HdLevel>(
    hd: &HdSignature<'a, L>,
    q: U6,
    a: W,
    b: W,
    cd: W,
) -> HdSignature<'a, L> {
    HdSignature {
        a_pk: hd.a_pk.clone(),
        a_com: hd.a_com.clone(),
        hint_pk_p: hd.hint_pk_p,
        hint_pk_q: hd.hint_pk_q,
        hint_com_p: hd.hint_com_p,
        hint_com_q: hd.hint_com_q,
        chal_limbs: hd.chal_limbs,
        resp_a: a,
        resp_b: b,
        resp_c_or_d: cd,
        q,
    }
}

/// All invertible 4x4 matrices over F_2, as four column masks.
fn gl4() -> Vec<[usize; 4]> {
    let mut out = Vec::new();
    for c0 in 1..16usize {
        for c1 in 1..16usize {
            if c1 == c0 {
                continue;
            }
            for c2 in 1..16usize {
                if [c0, c1, c0 ^ c1].contains(&c2) {
                    continue;
                }
                for c3 in 1..16usize {
                    let span = [c0, c1, c0 ^ c1, c2, c2 ^ c0, c2 ^ c1, c2 ^ c0 ^ c1];
                    if !span.contains(&c3) {
                        out.push([c0, c1, c2, c3]);
                    }
                }
            }
        }
    }
    out
}

fn index_map(a: &[usize; 4]) -> [usize; 16] {
    core::array::from_fn(|i| {
        (0..4)
            .filter(|b| (i >> b) & 1 == 1)
            .fold(0, |r, b| r ^ a[b])
    })
}

fn permuted<L: HdLevel>(v: &ThetaPointDim4<L>, map: &[usize; 16]) -> ThetaPointDim4<L> {
    let c = v.coords();
    ThetaPointDim4::new(core::array::from_fn(|i| c[map[i]].clone()))
}

fn run<L: HdLevel, const N: usize>(params: &Params<N>, prefix: &str, search: bool) {
    let vs = vectors::<L, N>(params, prefix, COUNT);
    let mut hist: BTreeMap<String, usize> = BTreeMap::new();
    let (mut steps, mut structured) = (0usize, 0usize);
    for (i, v) in vs.iter().enumerate() {
        // (1) honest: accepted in the three kernel modes, no fall-back
        for opts in [&ONE_FOUR, &ONE_TWO_CHECK, &ONE_TWO_NO_CHECK] {
            let (r, rep) = hd_verify_bytes_with::<L>(&v.sig, &v.pk, &v.msg, opts);
            assert_eq!(r, Ok(()), "{prefix} {i}: honest signature rejected");
            assert_eq!(rep.fell_back, [false, false]);
        }
        // tampered: the same verdict and reason as with two half-chains
        let (bad, top) = tampered::<L>(v);
        for (name, sig, pk, msg) in bad.iter().chain(top.iter()) {
            let (r2, _) = hd_verify_bytes_with::<L>(sig, pk, msg, &TWO_CHECK);
            let (r1, _) = hd_verify_bytes_with::<L>(sig, pk, msg, &ONE_TWO_CHECK);
            assert_eq!(r1, r2, "{prefix} {i}: {name}");
            *hist.entry(reason(&r1)).or_default() += 1;
        }
        with_hd_signature::<L, _>(&v.sig, &v.pk, &v.msg, |hd| {
            // the image F(T): the same four components up to sign
            let (f2, _, _) = hd_image::<L>(hd).expect("image, two halves");
            let (f1, _, _) = hd_image_one_half::<L>(hd).expect("image, one half");
            for c in 0..4 {
                assert!(x_same(&f2.c[c], &f1.c[c]), "{prefix} {i}: component {c}");
            }
            // (2) the relation between the two half-chains
            let c = hd_codomains::<L>(hd, &FOUR).expect("chains");
            assert!(c.gluing[1].projective_eq(&permute_varpi(&c.gluing[0])));
            let n = c.plain[0].len();
            for k in 0..n {
                assert!(
                    c.plain[1][k].projective_eq(&permute_varpi(&c.plain[0][k])),
                    "{prefix} {i}: step {k}"
                );
                assert_eq!(
                    middle_fixed_by_involution(&c.plain[0][k]),
                    k == n - 1,
                    "{prefix} {i}: middle test at step {k} of {n}"
                );
                steps += 1;
            }
            assert!(!middle_fixed_by_involution(&c.gluing[0]));
            if search && i < 2 {
                let last = &c.plain[0][n - 1];
                let pass: Vec<[usize; 16]> = gl4()
                    .iter()
                    .map(index_map)
                    .filter(|map| middle_codomain_matches(last, &permuted(last, map)))
                    .collect();
                let varpi_pi: [usize; 16] = core::array::from_fn(|j| VARPI[PI[j]]);
                assert_eq!(
                    pass.len(),
                    2,
                    "{prefix} {i}: permutations passing the middle test"
                );
                assert!(pass.contains(&VARPI) && pass.contains(&varpi_pi));
            }
            // (3) the first starting matrix alone
            let ks = hd_kernel_setup::<L>(hd).expect("setup");
            let mask = W::mask(L::R);
            let q4 = hd.q.low_w();
            let (m1, _) = starting_two_symplectic_matrices(ks.a1, ks.a2, q4, mask).unwrap();
            assert_eq!(
                starting_symplectic_matrix_f1(ks.a1, ks.a2, q4, mask).unwrap(),
                m1
            );
            // structured changes of the parsed signature
            let mut variants: Vec<(String, HdSignature<L>)> = Vec::new();
            let two = U6::from_u64(2);
            let mut q = hd.q.wrapping_add(&two);
            let mut found = 0;
            for _ in 0..200_000 {
                if is_good_degree(L::E_EMBED, &q) {
                    variants.push((
                        format!("good q no. {found}"),
                        changed(hd, q, hd.resp_a, hd.resp_b, hd.resp_c_or_d),
                    ));
                    found += 1;
                    if found == 3 {
                        break;
                    }
                }
                q = q.wrapping_add(&two);
            }
            assert!(found > 0, "no other good degree found");
            let mask_r = W::mask(L::R);
            for j in [0u32, 1, 2, 3, L::R / 2, L::R - 2] {
                let d = W::pow2(j);
                variants.push((
                    format!("a + 2^{j}"),
                    changed(
                        hd,
                        hd.q,
                        hd.resp_a.wrapping_add(d) & mask_r,
                        hd.resp_b,
                        hd.resp_c_or_d,
                    ),
                ));
                variants.push((
                    format!("b + 2^{j}"),
                    changed(
                        hd,
                        hd.q,
                        hd.resp_a,
                        hd.resp_b.wrapping_add(d) & mask_r,
                        hd.resp_c_or_d,
                    ),
                ));
                variants.push((
                    format!("c or d + 2^{j}"),
                    changed(
                        hd,
                        hd.q,
                        hd.resp_a,
                        hd.resp_b,
                        hd.resp_c_or_d.wrapping_add(d) & mask_r,
                    ),
                ));
            }
            variants.push((
                "a and b exchanged".to_string(),
                changed(hd, hd.q, hd.resp_b, hd.resp_a, hd.resp_c_or_d),
            ));
            for (name, t) in &variants {
                let (r2, _) = hd_verify_with::<L>(t, &TWO_CHECK);
                let (r1, _) = hd_verify_with::<L>(t, &ONE_TWO_CHECK);
                assert_eq!(r1, r2, "{prefix} {i}: {name}");
                assert!(r1.is_err(), "{prefix} {i}: {name} accepted");
                *hist.entry(reason(&r1)).or_default() += 1;
                structured += 1;
            }
        });
    }
    // timing, medians over the vectors and repetitions
    let reps = 7;
    let mut t: [Vec<f64>; 4] = Default::default();
    for v in &vs {
        for _ in 0..reps {
            for (k, opts) in [&FOUR, &TWO_CHECK, &ONE_FOUR, &ONE_TWO_CHECK]
                .iter()
                .enumerate()
            {
                let s = Instant::now();
                assert!(hd_verify_bytes_with::<L>(&v.sig, &v.pk, &v.msg, opts)
                    .0
                    .is_ok());
                t[k].push(s.elapsed().as_secs_f64() * 1e3);
            }
        }
    }
    let [m4, m2, m1f, m1] = t.map(median);
    println!(
        "{prefix}: {steps} plain steps related by VARPI; {structured} structured variants; verdicts of the changed inputs, the same in both verifiers: {hist:?}"
    );
    println!(
        "{prefix}: ms, two half-chains: four-point {m4:.2}, two-point {m2:.2}; one half-chain: four-point {m1f:.2}, two-point {m1:.2}; one half two-point / two halves two-point = {:.3}, / two halves four-point = {:.3}",
        m1 / m2,
        m1 / m4
    );
}

#[test]
fn one_half_level1() {
    run::<P324_3, N1>(&level1(), "compact level I vector", true);
}
#[test]
fn one_half_level3() {
    run::<P500_27, N3>(&level3(), "compact level III vector", false);
}
#[test]
fn one_half_level5() {
    run::<P664_17, N5>(&level5(), "compact level V vector", false);
}

/// Flips of the top bit of a transmitted scalar. The chain accepts the
/// flip of the top bits of all the odd scalars together; the format keeps
/// one of the two, so no flipped signature is valid. On 24 level-I
/// signatures, the verifier with one half-chain returns the verdict of
/// the verifier with two, with the same reason.
#[test]
fn one_half_top_bit_flips_level1() {
    let vs = vectors::<P324_3, N1>(&level1(), "compact level I signature", 24);
    let (mut total, mut valid) = (0usize, 0usize);
    for (i, v) in vs.iter().enumerate() {
        let (_, top) = tampered::<P324_3>(v);
        for (name, sig, pk, msg) in &top {
            let (r4, _) = hd_verify_bytes_with::<P324_3>(sig, pk, msg, &FOUR);
            let (r2, _) = hd_verify_bytes_with::<P324_3>(sig, pk, msg, &TWO_CHECK);
            for opts in [&ONE_FOUR, &ONE_TWO_CHECK, &ONE_TWO_NO_CHECK] {
                let (r1, _) = hd_verify_bytes_with::<P324_3>(sig, pk, msg, opts);
                assert_eq!(r1, r2, "signature {i}: {name}");
            }
            assert_eq!(r4, r2, "signature {i}: {name}");
            total += 1;
            valid += usize::from(r2.is_ok());
        }
    }
    eprintln!("level I, 24 signatures: {total} top-bit flips, {valid} valid, the same verdict with one half-chain and with two");
    assert_eq!(valid, 0, "a flipped signature is valid");
}
