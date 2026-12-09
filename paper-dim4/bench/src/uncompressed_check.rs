//! The bench-only verifier on an uncompressed signature `(E_com, q, R1, R2)`
//! against the compact verifier (cargo feature `uncompressed`; never part
//! of a timing session):
//!
//!     uncompressed_check --level 1|3|5 --keys <k> --sigs <n per key> --out <file>
//!
//! One thread per key. For every compact signature the compact verifier
//! accepts (two points with the check, one half-chain, and the default four
//! points with two half-chains), the uncompressed verifier must accept the
//! points the compact verifier rebuilds, given as affine points and through
//! the bit-packed layout. Then one point or `q` is tampered and the
//! uncompressed verifier must reject:
//!
//! - `R1` replaced by `[3] R1`, by `[2] R1`, by `-R1`, by `R1 + R2`;
//! - `R1` and `R2` exchanged;
//! - the low bit of `x(R1)` flipped in the layout;
//! - `q + 4` in the place of `q`.
//!
//! `R1 + R2` keeps the pairing of the two points, so that input passes the
//! input checks and is left to the chain. One more input is recorded and
//! not required to reject: `(-R1, -R2)`, the images under the negated
//! response, which is a response of the same degree.
//!
//! The exit status is 3 when an honest signature is rejected or a tampered
//! one accepted.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign_stats,
    compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::ec::jacobian::{jac_add, jac_dbl};
use sqisign_verify::ec::JacPoint;
use sqisign_verify::fp::Fp2;
use sqisign_verify::hd::self_contained::uncompressed::{
    encode_uncompressed, hd_verify_uncompressed, hd_verify_uncompressed_bytes, parse_uncompressed,
    uncompressed_bytes, uncompressed_from_compact, ImagePoint, UncompressedSignature,
};
use sqisign_verify::hd::{
    challenge_limbs, hd_verify_bytes_with, jac_to_affine, parse_public_key, parse_signature,
    recover_challenge, HalfChains, HdLevel, HdVerifyOptions, KernelPoints, U6,
};
use sqisign_verify::{P324_3, P500_27, P664_17};

const FAST: HdVerifyOptions = HdVerifyOptions {
    kernel_points: KernelPoints::TwoWithImageCheck,
    half_chains: HalfChains::One,
    light: false,
    skip_primality: false,
};

const TAMPERS: [&str; 7] = [
    "R1 -> [3] R1",
    "R1 -> [2] R1",
    "R1 -> -R1",
    "R1 -> R1 + R2 (same pairing)",
    "R1 and R2 exchanged",
    "low bit of x(R1) flipped in the layout",
    "q -> q + 4",
];

#[derive(Default, Clone)]
struct Counts {
    signatures: u64,
    compact_accepts: u64,
    points_accept: [u64; 2],
    bytes_accept: [u64; 2],
    layout_round_trip: u64,
    /// Per tamper: verdict -> count.
    tampered: Vec<BTreeMap<String, u64>>,
    negated_pair: BTreeMap<String, u64>,
    failures: Vec<String>,
}

fn affine<L: HdLevel>(p: &JacPoint<L>) -> ImagePoint<L> {
    let (x, y) = jac_to_affine(p);
    ImagePoint::Affine(x, y)
}

fn jac<L: HdLevel>(p: &ImagePoint<L>) -> JacPoint<L> {
    match p {
        ImagePoint::Affine(x, y) => JacPoint {
            x: x.clone(),
            y: y.clone(),
            z: Fp2::one(),
        },
        ImagePoint::Compressed(..) => unreachable!("the check works on affine points"),
    }
}

fn one_key<L: HdLevel, const N: usize>(
    params: &Params<N>,
    label: &str,
    key: usize,
    sigs: usize,
) -> Counts {
    let seed = format!("uncompressed check {label} key {key}");
    let mut r = ShakeRng::new(seed.as_bytes(), b"key");
    let (pk, sk) = compact_keygen::<L, N>(params, &mut r).expect("keygen");
    let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
    compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
    let ppk = parse_public_key::<L>(&pkb).unwrap();
    let mut c = Counts {
        tampered: vec![BTreeMap::new(); TAMPERS.len()],
        ..Default::default()
    };
    let verdict = |v: Result<(), sqisign_verify::hd::HdReject>| match v {
        Ok(()) => "accept".to_string(),
        Err(e) => format!("{e:?}"),
    };
    for i in 0..sigs {
        let msg = format!("{label} key {key} message {i}").into_bytes();
        let mut sig = vec![0u8; compact_signature_bytes::<L>()];
        compact_sign_stats::<L, N>(params, &pk, &sk, &msg, &mut r, &mut sig).unwrap();
        c.signatures += 1;
        let id = format!("{label} key {key} message {i}");
        let both = [FAST, HdVerifyOptions::default()];
        if both
            .iter()
            .any(|o| hd_verify_bytes_with::<L>(&sig, &pkb, &msg, o).0.is_err())
        {
            c.failures
                .push(format!("{id}: the compact verifier rejects"));
            continue;
        }
        c.compact_accepts += 1;
        let ps = parse_signature::<L>(&sig).unwrap();
        let u = uncompressed_from_compact::<L>(&ps, &ppk, &msg).unwrap();
        let bytes = encode_uncompressed::<L>(&u).unwrap();
        assert_eq!(bytes.len(), uncompressed_bytes::<L>());
        if encode_uncompressed::<L>(&parse_uncompressed::<L>(&bytes).unwrap()).as_ref()
            == Some(&bytes)
        {
            c.layout_round_trip += 1;
        } else {
            c.failures
                .push(format!("{id}: the layout does not round-trip"));
        }
        for (k, o) in both.iter().enumerate() {
            if hd_verify_uncompressed::<L>(&u, &ppk, &msg, o).0.is_ok() {
                c.points_accept[k] += 1;
            } else {
                c.failures
                    .push(format!("{id}: points rejected, options {k}"));
            }
            if hd_verify_uncompressed_bytes::<L>(&bytes, &pkb, &msg, o)
                .0
                .is_ok()
            {
                c.bytes_accept[k] += 1;
            } else {
                c.failures
                    .push(format!("{id}: bytes rejected, options {k}"));
            }
        }

        // the tampered inputs, on the challenge curve of this signature
        let chal = challenge_limbs::<L>(&ps, &ppk, &msg).unwrap();
        let e_chal = recover_challenge::<L>(&ppk.a_pk, ppk.hint_pk_p, ppk.hint_pk_q, &chal)
            .unwrap()
            .e_chal;
        let (r1, r2) = (jac::<L>(&u.r1), jac::<L>(&u.r2));
        let with = |a: &JacPoint<L>, b: &JacPoint<L>, q: U6| UncompressedSignature {
            a_com: u.a_com.clone(),
            q,
            r1: affine::<L>(a),
            r2: affine::<L>(b),
        };
        let dbl = jac_dbl(&r1, &e_chal);
        let mut flipped = bytes.clone();
        let bit = 2 * L::P_BITS as usize + (L::E_EMBED - 2) as usize;
        flipped[bit / 8] ^= 1 << (bit % 8);
        let inputs: [Option<UncompressedSignature<L>>; 7] = [
            Some(with(&jac_add(&dbl, &r1, &e_chal), &r2, u.q)),
            Some(with(&dbl, &r2, u.q)),
            Some(with(&r1.neg(), &r2, u.q)),
            Some(with(&jac_add(&r1, &r2, &e_chal), &r2, u.q)),
            Some(with(&r2, &r1, u.q)),
            None,
            Some(with(&r1, &r2, u.q.wrapping_add(&U6::from_u64(4)))),
        ];
        for (t, input) in inputs.iter().enumerate() {
            let v = match input {
                Some(s) => hd_verify_uncompressed::<L>(s, &ppk, &msg, &FAST).0,
                None => hd_verify_uncompressed_bytes::<L>(&flipped, &pkb, &msg, &FAST).0,
            };
            if v.is_ok() {
                c.failures
                    .push(format!("{id}: accepted with {}", TAMPERS[t]));
            }
            *c.tampered[t].entry(verdict(v)).or_default() += 1;
        }
        let neg = with(&r1.neg(), &r2.neg(), u.q);
        let v = hd_verify_uncompressed::<L>(&neg, &ppk, &msg, &FAST).0;
        *c.negated_pair.entry(verdict(v)).or_default() += 1;
    }
    c
}

fn level<L: HdLevel, const N: usize>(
    params: &Params<N>,
    label: &str,
    keys: usize,
    sigs: usize,
) -> Counts {
    let all: Vec<Counts> = std::thread::scope(|s| {
        let handles: Vec<_> = (0..keys)
            .map(|k| s.spawn(move || one_key::<L, N>(params, label, k, sigs)))
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("a key's thread"))
            .collect()
    });
    let mut t = Counts {
        tampered: vec![BTreeMap::new(); TAMPERS.len()],
        ..Default::default()
    };
    for c in all {
        t.signatures += c.signatures;
        t.compact_accepts += c.compact_accepts;
        t.layout_round_trip += c.layout_round_trip;
        for k in 0..2 {
            t.points_accept[k] += c.points_accept[k];
            t.bytes_accept[k] += c.bytes_accept[k];
        }
        for (a, b) in t.tampered.iter_mut().zip(c.tampered) {
            for (k, v) in b {
                *a.entry(k).or_default() += v;
            }
        }
        for (k, v) in c.negated_pair {
            *t.negated_pair.entry(k).or_default() += v;
        }
        t.failures.extend(c.failures);
    }
    t
}

fn main() {
    const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
    const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
    const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;
    let argv: Vec<String> = std::env::args().collect();
    let get = |name: &str| {
        argv.iter()
            .position(|a| a == name)
            .and_then(|i| argv.get(i + 1))
            .cloned()
    };
    let lvl = get("--level").expect("--level 1|3|5");
    let keys: usize = get("--keys").expect("--keys").parse().unwrap();
    let sigs: usize = get("--sigs").expect("--sigs").parse().unwrap();
    let out = get("--out").expect("--out <file>");
    let (label, c) = match lvl.as_str() {
        "1" => ("I", level::<P324_3, N1>(&level1(), "I", keys, sigs)),
        "3" => ("III", level::<P500_27, N3>(&level3(), "III", keys, sigs)),
        "5" => ("V", level::<P664_17, N5>(&level5(), "V", keys, sigs)),
        _ => panic!("--level 1|3|5"),
    };
    let mut s = String::new();
    writeln!(
        s,
        "level {label}: {} compact signatures under {keys} keys",
        c.signatures
    )
    .unwrap();
    writeln!(s, "accepted by the compact verifier (two points with the check and one half-chain, and four points with two half-chains): {}", c.compact_accepts).unwrap();
    writeln!(
        s,
        "the uncompressed layout encodes, decodes and encodes to the same bytes: {}",
        c.layout_round_trip
    )
    .unwrap();
    for (k, name) in [
        "two points with the check, one half-chain",
        "four points, two half-chains",
    ]
    .iter()
    .enumerate()
    {
        writeln!(s, "accepted by the uncompressed verifier, {name}: {} from affine points, {} from the layout", c.points_accept[k], c.bytes_accept[k]).unwrap();
    }
    writeln!(
        s,
        "tampered inputs (two points with the check, one half-chain), verdicts:"
    )
    .unwrap();
    for (t, name) in TAMPERS.iter().enumerate() {
        let v: Vec<String> = c.tampered[t]
            .iter()
            .map(|(k, n)| format!("{k} {n}"))
            .collect();
        writeln!(s, "  {name}: {}", v.join(", ")).unwrap();
    }
    let v: Vec<String> = c
        .negated_pair
        .iter()
        .map(|(k, n)| format!("{k} {n}"))
        .collect();
    writeln!(
        s,
        "recorded, not required to reject: (-R1, -R2): {}",
        v.join(", ")
    )
    .unwrap();
    writeln!(s, "failures: {}", c.failures.len()).unwrap();
    for f in &c.failures {
        writeln!(s, "  {f}").unwrap();
    }
    print!("{s}");
    fs::write(&out, &s).expect("write the record");
    if !c.failures.is_empty() {
        std::process::exit(3);
    }
}
