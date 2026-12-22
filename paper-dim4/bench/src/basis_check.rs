//! The merged basis-from-hints routine against the two routines it
//! replaces. Paper: "Improving the Efficiency of 4-Dimensional SQIsign"
//! (Ray, Barreto; ePrint 2026/2906); scheme: the COMPACT dimension-4
//! format. A test of the verifier's code, not a measurement.
//!
//!   basis_check <level 1|3|5> <keys> <signatures per key>
//!
//! For the public-key curve of each key and the commitment curve of each
//! signature:
//!   1. with the canonical hints, `hd_torsion_basis_canonical` must return
//!      the points of `hd_torsion_basis`, compared as affine points;
//!   2. with each of the 399 other pairs of hints, it must refuse, as the
//!      comparison with `canonical_hints` does.

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign_stats,
    compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::hd::{
    canonical_hints, hd_torsion_basis, hd_torsion_basis_canonical, jac_to_affine, parse_public_key,
    parse_signature, CanonicalBasis, HdLevel,
};
use sqisign_verify::{Fp2, P324_3, P500_27, P664_17};

#[derive(Default)]
struct Tally {
    curves: u64,
    same_basis: u64,
    degenerate: u64,
    wrong_basis: u64,
    other_pairs: u64,
    refused: u64,
    accepted_wrongly: u64,
}

fn one_curve<L: HdLevel>(a: &Fp2<L>, hp: u32, hq: u32, t: &mut Tally) {
    t.curves += 1;
    assert_eq!(
        canonical_hints::<L>(a),
        Some((hp, hq)),
        "the signer's hints are not canonical"
    );
    let (p0, q0) = hd_torsion_basis::<L>(a, hp, hq).expect("the old basis");
    match hd_torsion_basis_canonical::<L>(a, hp, hq) {
        CanonicalBasis::Basis(p1, q1) => {
            let same = |x: &sqisign_verify::ec::JacPoint<L>,
                        y: &sqisign_verify::ec::JacPoint<L>| {
                let ((x0, y0), (x1, y1)) = (jac_to_affine(x), jac_to_affine(y));
                bool::from(x0.ct_equal(&x1)) && bool::from(y0.ct_equal(&y1))
            };
            if same(&p0, &p1) && same(&q0, &q1) {
                t.same_basis += 1;
            } else {
                t.wrong_basis += 1;
            }
        }
        CanonicalBasis::Degenerate => t.degenerate += 1,
        CanonicalBasis::NonCanonical => t.wrong_basis += 1,
    }
    for h1 in 0..20u32 {
        for h2 in 0..20u32 {
            if (h1, h2) == (hp, hq) {
                continue;
            }
            t.other_pairs += 1;
            match hd_torsion_basis_canonical::<L>(a, h1, h2) {
                CanonicalBasis::NonCanonical => t.refused += 1,
                // the caller then compares with canonical_hints, which refuses
                CanonicalBasis::Degenerate => t.refused += 1,
                CanonicalBasis::Basis(..) => t.accepted_wrongly += 1,
            }
        }
    }
}

fn run<L: HdLevel, const N: usize>(name: &str, params: &Params<N>, keys: usize, sigs: usize) {
    let tag = format!("DIM4 COMPACT | level {name} | basis check");
    let (pk_len, sig_len) = (
        compact_public_key_bytes::<L>(),
        compact_signature_bytes::<L>(),
    );
    let mut t = Tally::default();
    for key in 0..keys {
        let mut r = ShakeRng::new(format!("basis check {name} key {key}").as_bytes(), b"bck");
        let (pk, sk) = compact_keygen::<L, N>(params, &mut r).unwrap();
        let mut pkb = vec![0u8; pk_len];
        compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
        let pp = parse_public_key::<L>(&pkb).unwrap();
        one_curve::<L>(&pp.a_pk, pp.hint_pk_p, pp.hint_pk_q, &mut t);
        for j in 0..sigs {
            let msg = format!("basis check, level {name}, key {key}, signature {j}").into_bytes();
            let mut sb = vec![0u8; sig_len];
            compact_sign_stats::<L, N>(params, &pk, &sk, &msg, &mut r, &mut sb).unwrap();
            let ps = parse_signature::<L>(&sb).unwrap();
            one_curve::<L>(&ps.a_com, ps.hint_com_p, ps.hint_com_q, &mut t);
        }
    }
    println!(
        "{tag} | {} curves ({keys} public keys, {} commitments)",
        t.curves,
        keys * sigs
    );
    println!(
        "{tag} | canonical hints: same basis as before on {}, fell back on {}, DIFFERENT on {}",
        t.same_basis, t.degenerate, t.wrong_basis
    );
    println!(
        "{tag} | other hint pairs: {} tried, {} refused, {} ACCEPTED WRONGLY",
        t.other_pairs, t.refused, t.accepted_wrongly
    );
    let ok = t.wrong_basis == 0 && t.accepted_wrongly == 0;
    println!("{tag} | {}", if ok { "PASS" } else { "FAIL" });
    if !ok {
        std::process::exit(1);
    }
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    if argv.len() != 3 {
        eprintln!("usage: basis_check <level 1|3|5> <keys> <signatures per key>");
        std::process::exit(2);
    }
    let n = |i: usize| -> usize { argv[i].parse().expect("a number") };
    const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
    const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
    const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;
    match argv[0].as_str() {
        "1" => run::<P324_3, N1>("I", &level1(), n(1), n(2)),
        "3" => run::<P500_27, N3>("III", &level3(), n(1), n(2)),
        "5" => run::<P664_17, N5>("V", &level5(), n(1), n(2)),
        l => panic!("unknown level {l} (1, 3 or 5)"),
    }
}
