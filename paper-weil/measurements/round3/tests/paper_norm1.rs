//! The two inversions before the discrete logarithm can be conjugations.
//!
//! The compressed verifier computes `g = e(P, Q)` on `E_chl` and
//! `h = e(P_aux, Q_aux)` on `E_aux`, two Weil pairings at `2^N`, and then
//! `y = log_g(h^-1)` as `fp2_dlog_2e(h^-1, g^-1)`. Both values are `2^N`-th
//! roots of unity in `F_p^2`, and `2^N` divides `p + 1`, so they have norm
//! one: `x^(p + 1) = x * conj(x) = 1`, that is `x^-1 = conj(x)`. A
//! conjugation is one negation in `F_p`; an inversion in `F_p^2` is an
//! inversion in `F_p` and a few multiplications.
//!
//! On each of the 100 KAT vectors at each level this test checks
//!   1. `g * conj(g) = 1` and `h * conj(h) = 1`,
//!   2. `g^-1 = conj(g)` and `h^-1 = conj(h)` as field elements,
//!   3. the discrete logarithm from the conjugates equals the one from the
//!      inverses, word for word,
//!   4. `g` has order exactly `2^N` (so the subgroup is the one the
//!      argument is about),
//! and then times the two inversions against the two conjugations (the
//! median of 2000 iterations after 20 warm-ups per vector, then the median
//! over the vectors).
//!
//! Run in release from a copy in `crates/kat/tests`:
//!   cargo test -p sqisign-kat --release --test paper_norm1 -- --nocapture

use std::hint::black_box;
use std::time::Instant;

use sqisign_verify::compressed::compress;
use sqisign_verify::ec::basis::ec_curve_to_basis_2f_from_hint;
use sqisign_verify::ec::isogeny::iso_isogeny_2chain_from;
use sqisign_verify::ec::pairing::{fp2_dlog_2e, weil};
use sqisign_verify::ec::point::ec_ladder3pt;
use sqisign_verify::ec::{EcBasis, EcCurve, MAX_ORDER_WORDS};
use sqisign_verify::fp::Fp2;
use sqisign_verify::precomp::EXTRA_TORSION;
use sqisign_verify::sqisign::{
    public_key_from_bytes, signature_from_bytes, PublicKey, Scalar, VerifyParams, HD_EXTRA_TORSION,
};
use sqisign_verify::{Level, Level1, Level3, Level5};

const KAT_L1: &str = include_str!("../kat/PQCsignKAT_270_SQIsign_p324_3.rsp");
const KAT_L3: &str = include_str!("../kat/PQCsignKAT_417_SQIsign_p500_27.rsp");
const KAT_L5: &str = include_str!("../kat/PQCsignKAT_549_SQIsign_p664_17.rsp");

const ITERS: usize = 2000;
const WARMUPS: usize = 20;

struct Entry {
    count: usize,
    pk: Vec<u8>,
    sm: Vec<u8>,
}

fn parse_rsp(text: &str) -> Vec<Entry> {
    let mut out = Vec::new();
    let mut cur: Option<Entry> = None;
    for line in text.lines() {
        let Some((k, v)) = line.split_once('=') else {
            continue;
        };
        let (k, v) = (k.trim(), v.trim());
        if k == "count" {
            out.extend(cur.take());
            cur = Some(Entry {
                count: v.parse().unwrap(),
                pk: vec![],
                sm: vec![],
            });
            continue;
        }
        let e = cur.as_mut().expect("count first");
        match k {
            "pk" => e.pk = hex::decode(v).unwrap(),
            "sm" => e.sm = hex::decode(v).unwrap(),
            _ => {}
        }
    }
    out.extend(cur.take());
    out
}

fn pk_basis<L: Level>(params: &VerifyParams, pk: &PublicKey<L>) -> (EcCurve<L>, EcBasis<L>) {
    let mut curve = pk.curve.clone();
    let f_chall = params.challenge_bits + EXTRA_TORSION;
    let basis = ec_curve_to_basis_2f_from_hint(&mut curve, f_chall, pk.hint_pk).unwrap();
    (curve, basis)
}

fn challenge_curve<L: Level>(
    params: &VerifyParams,
    e_pk: &EcCurve<L>,
    b_pk: &EcBasis<L>,
    chall: &Scalar,
) -> EcCurve<L> {
    let f_chall = params.challenge_bits + EXTRA_TORSION;
    let kernel = ec_ladder3pt(&chall[..L::ORDER_WORDS], &b_pk.p, &b_pk.q, &b_pk.pmq, e_pk).unwrap();
    iso_isogeny_2chain_from(e_pk, &kernel, f_chall).unwrap()
}

fn eq<L: Level>(a: &Fp2<L>, b: &Fp2<L>) -> bool {
    bool::from(a.ct_equal(b))
}

/// `x^(2^k)`.
fn pow_2k<L: Level>(x: &Fp2<L>, k: u32) -> Fp2<L> {
    let mut y = x.clone();
    for _ in 0..k {
        y = y.sqr();
    }
    y
}

fn median_us(samples: &mut [f64]) -> f64 {
    samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = samples.len();
    if n % 2 == 0 {
        (samples[n / 2 - 1] + samples[n / 2]) / 2.0
    } else {
        samples[n / 2]
    }
}

fn time_us<T>(mut f: impl FnMut() -> T) -> f64 {
    for _ in 0..WARMUPS {
        black_box(f());
    }
    let mut samples = Vec::with_capacity(ITERS);
    for _ in 0..ITERS {
        let t0 = Instant::now();
        let out = f();
        let dt = t0.elapsed();
        black_box(out);
        samples.push(dt.as_secs_f64() * 1e6);
    }
    median_us(&mut samples)
}

fn norm1<L: Level>(name: &str, rsp: &str) {
    let params = &L::PARAMS;
    let n = params.response_bits + HD_EXTRA_TORSION;
    let w = L::ORDER_WORDS;
    let entries = parse_rsp(rsp);
    assert_eq!(entries.len(), 100);
    let one = Fp2::<L>::one();

    let (mut norm_g, mut norm_h, mut inv_g, mut inv_h, mut same_y, mut order_g) =
        (0usize, 0usize, 0usize, 0usize, 0usize, 0usize);
    let mut t_inv = Vec::with_capacity(entries.len());
    let mut t_conj = Vec::with_capacity(entries.len());
    let mut t_dlog_inv = Vec::with_capacity(entries.len());
    let mut t_dlog_conj = Vec::with_capacity(entries.len());

    for (i, e) in entries.iter().enumerate() {
        assert_eq!(e.count, i, "KAT entries in order");
        let pk = public_key_from_bytes::<L>(params, &e.pk).unwrap();
        let sig = signature_from_bytes::<L>(params, &e.sm[..params.signature_bytes]).unwrap();
        let cs = compress(params, &sig).unwrap();
        let (e_pk, b_pk) = pk_basis(params, &pk);
        let mut ec = challenge_curve(params, &e_pk, &b_pk, &cs.chall_coeff);
        let mut ea = EcCurve::<L>::from_a(&cs.e_aux_a).unwrap();
        let bc = ec_curve_to_basis_2f_from_hint(&mut ec, n, cs.hint_chall).unwrap();
        let ba = ec_curve_to_basis_2f_from_hint(&mut ea, n, cs.hint_aux).unwrap();
        let g = weil::<L>(n, &bc.p, &bc.q, &bc.pmq, &mut ec.clone());
        let h = weil::<L>(n, &ba.p, &ba.q, &ba.pmq, &mut ea.clone());

        // 1. norm one
        norm_g += eq(&g.mul(&g.conjugate()), &one) as usize;
        norm_h += eq(&h.mul(&h.conjugate()), &one) as usize;
        // 2. the inverse is the conjugate
        inv_g += eq(&g.inv(), &g.conjugate()) as usize;
        inv_h += eq(&h.inv(), &h.conjugate()) as usize;
        // 3. the discrete logarithm is the same either way
        let mut y_inv = [0u64; MAX_ORDER_WORDS];
        let mut y_conj = [0u64; MAX_ORDER_WORDS];
        fp2_dlog_2e::<L>(&mut y_inv[..w], &h.inv(), &g.inv(), n).unwrap();
        fp2_dlog_2e::<L>(&mut y_conj[..w], &h.conjugate(), &g.conjugate(), n).unwrap();
        same_y += (y_inv == y_conj) as usize;
        // 4. g has order exactly 2^N
        order_g += (eq(&pow_2k(&g, n), &one) && !eq(&pow_2k(&g, n - 1), &one)) as usize;

        // timings: the two inversions against the two conjugations, alone
        // and together with the discrete logarithm they feed
        t_inv.push(time_us(|| (black_box(&h).inv(), black_box(&g).inv())));
        t_conj.push(time_us(|| {
            (black_box(&h).conjugate(), black_box(&g).conjugate())
        }));
        t_dlog_inv.push(time_us(|| {
            let mut y = [0u64; MAX_ORDER_WORDS];
            fp2_dlog_2e::<L>(&mut y[..w], &h.inv(), &g.inv(), n).unwrap();
            y
        }));
        t_dlog_conj.push(time_us(|| {
            let mut y = [0u64; MAX_ORDER_WORDS];
            fp2_dlog_2e::<L>(&mut y[..w], &h.conjugate(), &g.conjugate(), n).unwrap();
            y
        }));
    }

    let total = entries.len();
    println!(
        "==== {name}: {total} KAT vectors, N = {n}; kernels: {} ====",
        sqisign_kat::arithmetic_from_env()
    );
    println!("g * conj(g) == 1: {norm_g}/{total}; h * conj(h) == 1: {norm_h}/{total}");
    println!("g^-1 == conj(g): {inv_g}/{total}; h^-1 == conj(h): {inv_h}/{total}");
    println!("dlog from the conjugates == dlog from the inverses: {same_y}/{total}");
    println!("g of order exactly 2^N: {order_g}/{total}");
    let (mi, mc) = (median_us(&mut t_inv), median_us(&mut t_conj));
    let (di, dc) = (median_us(&mut t_dlog_inv), median_us(&mut t_dlog_conj));
    println!(
        "two inversions {mi:.2} us, two conjugations {mc:.3} us (per vector the median of {ITERS} iterations after {WARMUPS} warm-ups, then the median over the vectors)"
    );
    println!(
        "inversions and discrete logarithm {di:.1} us, conjugations and discrete logarithm {dc:.1} us, saving {:.1} us ({:.1}%)",
        di - dc,
        100.0 * (di - dc) / di
    );

    assert_eq!(norm_g, total, "g has norm one");
    assert_eq!(norm_h, total, "h has norm one");
    assert_eq!(inv_g, total, "the inverse of g is its conjugate");
    assert_eq!(inv_h, total, "the inverse of h is its conjugate");
    assert_eq!(same_y, total, "same discrete logarithm");
    assert_eq!(order_g, total, "g of order 2^N");
}

#[test]
fn paper_norm1_level1() {
    norm1::<Level1>("level I (p324_3)", KAT_L1);
}

#[test]
fn paper_norm1_level3() {
    norm1::<Level3>("level III (p500_27)", KAT_L3);
}

#[test]
fn paper_norm1_level5() {
    norm1::<Level5>("level V (p664_17)", KAT_L5);
}
