//! Rational multiples of a response: for honest signatures, the degree
//! multiplied by (k/l)^2 when l^2 divides it and the scalars by k/l, the
//! scalars put in canonical form, given to every verifier. With a signer
//! that issues only primitive responses with 9q >= 2^e, nothing may be
//! accepted.
//!
//!   multiples <level> <nsig> <seed>
use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign_stats,
    compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::hd::{
    aggressive_verify_parsed_with, aggressive_verify_strict_parsed_with, canonical_scalars,
    compact_to_aggressive, hd_verify_parsed_with, norm_equation_2f_minus_q, parse_public_key,
    parse_signature, HalfChains, HdLevel, HdVerifyOptions, KernelPoints, AGGRESSIVE_OPTIONS, U6, W,
};
use sqisign_verify::{P324_3, P500_27, P664_17};

fn mul_small(q: &U6, m: u32) -> Option<U6> {
    let b = q.to_le_bytes();
    let mut o = b;
    let mut carry = 0u32;
    for i in 0..b.len() {
        let t = b[i] as u32 * m + carry;
        o[i] = t as u8;
        carry = t >> 8;
    }
    if carry != 0 {
        return None;
    }
    Some(U6::from_le_bytes(&o))
}
fn div_small(q: &U6, d: u32) -> Option<U6> {
    let b = q.to_le_bytes();
    let mut o = b;
    let mut rem = 0u32;
    for i in (0..b.len()).rev() {
        let t = (rem << 8) | b[i] as u32;
        o[i] = (t / d) as u8;
        rem = t % d;
    }
    if rem != 0 {
        return None;
    }
    Some(U6::from_le_bytes(&o))
}
fn bits(q: &U6) -> u32 {
    let b = q.to_le_bytes();
    for i in (0..b.len()).rev() {
        if b[i] != 0 {
            return 8 * i as u32 + 8 - b[i].leading_zeros();
        }
    }
    0
}

fn run<L: HdLevel, const N: usize>(params: &Params<N>, n: usize, seed: &str) {
    let opt = |k, light, skip| HdVerifyOptions {
        kernel_points: k,
        half_chains: HalfChains::One,
        light,
        skip_primality: skip,
    };
    let sets = [
        ("four points", opt(KernelPoints::Four, false, false)),
        (
            "as published",
            opt(KernelPoints::TwoWithImageCheck, false, false),
        ),
        ("light", opt(KernelPoints::TwoWithImageCheck, true, false)),
        ("light, no primality", AGGRESSIVE_OPTIONS),
        (
            "two half-chains",
            HdVerifyOptions {
                kernel_points: KernelPoints::TwoWithImageCheck,
                half_chains: HalfChains::Two,
                light: true,
                skip_primality: true,
            },
        ),
    ];
    let mut r = ShakeRng::new(b"triple", seed.as_bytes());
    let mask = W::mask(L::R);
    let ratios: [(u32, u32); 8] = [
        (3, 1),
        (5, 1),
        (7, 1),
        (1, 3),
        (1, 5),
        (5, 3),
        (7, 3),
        (3, 5),
    ];
    let mut fits = [0usize; 8];
    let mut acc = [0usize; 8];
    let (mut samples, mut left_out, mut tests) = (0u64, 0u64, 0u64);
    let mut key = None;
    for j in 0..n {
        if j % 64 == 0 {
            let (pk, sk) = compact_keygen::<L, N>(params, &mut r).unwrap();
            let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
            compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
            key = Some((pk, sk, parse_public_key::<L>(&pkb).unwrap()));
        }
        let (pk, sk, ppk) = key.as_ref().unwrap();
        let msg = format!("triple {seed} {j}").into_bytes();
        let mut sig = vec![0u8; compact_signature_bytes::<L>()];
        let (_, st) = compact_sign_stats::<L, N>(params, pk, sk, &msg, &mut r, &mut sig).unwrap();
        samples += st.response_samples as u64;
        left_out += st.response_not_unique as u64;
        tests += st.primality_tests as u64;
        let s = parse_signature::<L>(&sig).unwrap();
        for (i, &(k, l)) in ratios.iter().enumerate() {
            // q' = q k^2 / l^2, scalars times k / l
            let Some(q1) = div_small(&s.q, l * l) else {
                continue;
            };
            let q2 = match mul_small(&q1, k * k) {
                Some(x) if bits(&x) <= L::E_EMBED => x,
                _ => continue,
            };
            fits[i] += 1;
            if norm_equation_2f_minus_q(L::E_EMBED, &q2).is_none() {
                continue;
            }
            let f = W::from_u64(k as u64).wrapping_mul(W::from_u64(l as u64).inv_odd()) & mask;
            let mut t = s.clone();
            t.q = q2;
            let (a, b, c_or_d) = canonical_scalars(
                s.a.wrapping_mul(f),
                s.b.wrapping_mul(f),
                s.c_or_d.wrapping_mul(f),
                L::R,
            );
            (t.a, t.b, t.c_or_d) = (a, b, c_or_d);
            let _ = mask;
            let v: Vec<bool> = sets
                .iter()
                .map(|(_, o)| hd_verify_parsed_with::<L>(&t, ppk, &msg, o).0.is_ok())
                .collect();
            let ag = compact_to_aggressive::<L>(&t).map(|pa| {
                (
                    aggressive_verify_parsed_with::<L>(&pa, ppk, &msg, &AGGRESSIVE_OPTIONS)
                        .0
                        .is_ok(),
                    aggressive_verify_strict_parsed_with::<L>(&pa, ppk, &msg, &AGGRESSIVE_OPTIONS)
                        .0
                        .is_ok(),
                )
            });
            if v.iter().any(|&x| x) {
                acc[i] += 1;
            }
            println!(
                "sig {j}: ratio {k}/{l} bits(q)={} bits(q')={} verifiers {v:?} aggressive {ag:?}",
                bits(&s.q),
                bits(&q2)
            );
        }
    }
    println!(
        "SIGNER e={} seed {seed} n={n}: lattice samples {samples}, left out by the two rules {left_out}, primality tests {tests}",
        L::E_EMBED
    );
    for (i, &(k, l)) in ratios.iter().enumerate() {
        println!(
            "TOTAL e={} seed {seed} n={n} ratio {k}/{l}: degree divides and fits {}, accepted {}",
            L::E_EMBED,
            fits[i],
            acc[i]
        );
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let n: usize = a[2].parse().unwrap();
    match a[1].as_str() {
        "1" => run::<P324_3, { sqisign_rs::precomp::p324_3::IBZ_NLIMBS }>(&level1(), n, &a[3]),
        "3" => run::<P500_27, { sqisign_rs::precomp::p500_27::IBZ_NLIMBS }>(&level3(), n, &a[3]),
        _ => run::<P664_17, { sqisign_rs::precomp::p664_17::IBZ_NLIMBS }>(&level5(), n, &a[3]),
    }
}
