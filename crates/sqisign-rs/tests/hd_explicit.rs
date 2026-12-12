//! The dimension-4 check on explicit data ([`hd_verify_explicit`]): the two
//! curves, a basis and its images, `q` and the two squares all supplied by
//! the caller. Feature `compact`.
//!
//! (1) Compact signatures read through the explicit entry: the same verdict
//! as the compact verifier under every option, and the changes of the data
//! that must be rejected.
//! (2) Isogenies of prime degree `q = 2^e - a_1^2 - a_2^2` built here with
//! the ideal-to-isogeny layer, for `a_1^2 + a_2^2` prime, composite, and
//! with `gcd(a_1, a_2) > 1`, at two chain lengths and several `v_2(a_2)`.
//! The compact verifier only ever meets a prime sum (it tests for one
//! before Cornacchia's algorithm); the chain itself does not need it.
//! (3) The option `light`: every call of the entry in this file runs
//! twice, without and with it, and the two verdicts and reports must be
//! equal ([`both_ways`]); one test per level then goes through valid and
//! changed data under every combination of the other options.
#![cfg(feature = "compact")]

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign,
    compact_signature_bytes,
};
use sqisign_rs::id2iso::arbitrary_isogeny_evaluation;
use sqisign_rs::mp::{Ibz, ShakeRng};
use sqisign_rs::quat::QuatIdeal;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::ec::basis::lift_basis;
use sqisign_verify::ec::jacobian::{jac_add, jac_dbl};
use sqisign_verify::ec::{EcBasis, EcCurve, JacPoint};
use sqisign_verify::fp::{Fp2, FpBackend};
use sqisign_verify::hd::{
    challenge_limbs, explicit_from_compact, hd_verify_explicit, hd_verify_with, jac_to_affine,
    parse_public_key, parse_signature, HalfChains, HdExplicit, HdExplicitOptions, HdLevel,
    HdReject, HdSignature, HdVerifyOptions, HdVerifyReport, KernelPoints, U6, W,
};
use sqisign_verify::{P324_3, P500_27, P664_17};

const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;

/// Every combination of kernel points and half-chains.
fn all_options() -> Vec<HdVerifyOptions> {
    let mut out = Vec::new();
    for half_chains in [HalfChains::Two, HalfChains::One] {
        for kernel_points in [
            KernelPoints::Four,
            KernelPoints::TwoWithImageCheck,
            KernelPoints::TwoWithoutImageCheck,
        ] {
            out.push(HdVerifyOptions {
                kernel_points,
                half_chains,
                light: false,
                skip_primality: false,
            });
        }
    }
    out
}

/// Two points and one half-chain, the cheapest checked combination.
const TWO_ONE: HdVerifyOptions = HdVerifyOptions {
    kernel_points: KernelPoints::TwoWithImageCheck,
    half_chains: HalfChains::One,
    light: false,
    skip_primality: false,
};

/// The entry with `light` off and with it on, whatever `opts.chain.light`
/// says: the verdict, with its reason, and the report must be the same,
/// and are returned once.
fn both_ways<L: HdLevel>(
    x: &HdExplicit<L>,
    opts: HdExplicitOptions,
) -> (Result<(), HdReject>, HdVerifyReport) {
    let run = |light: bool| {
        let chain = HdVerifyOptions {
            light,
            ..opts.chain
        };
        hd_verify_explicit::<L>(x, &HdExplicitOptions { chain, ..opts })
    };
    let (off, on) = (run(false), run(true));
    assert_eq!(off, on, "light off against light on, {opts:?}");
    off
}

fn explicit<L: HdLevel>(x: &HdExplicit<L>, chain: HdVerifyOptions) -> Result<(), HdReject> {
    let opts = HdExplicitOptions {
        chain,
        check_points: true,
        bind_images: false,
    };
    both_ways::<L>(x, opts).0
}

/// The same without the tests on the points: what the chain alone decides.
fn chain_only<L: HdLevel>(x: &HdExplicit<L>, chain: HdVerifyOptions) -> Result<(), HdReject> {
    let opts = HdExplicitOptions {
        chain,
        check_points: false,
        bind_images: false,
    };
    both_ways::<L>(x, opts).0
}

/// With the third component of the image compared with the image points.
fn bound<L: HdLevel>(x: &HdExplicit<L>, chain: HdVerifyOptions) -> Result<(), HdReject> {
    let opts = HdExplicitOptions {
        chain,
        check_points: true,
        bind_images: true,
    };
    both_ways::<L>(x, opts).0
}

/// `[k] P + [2^n] Q` on `y^2 = x^3 + a x^2 + x`, affine, for `k` in
/// `{0, 1}`.
fn add_multiple<L: HdLevel>(
    a: &Fp2<L>,
    k: u32,
    p: &[Fp2<L>; 2],
    n: u32,
    q: &[Fp2<L>; 2],
) -> [Fp2<L>; 2] {
    let mut curve = EcCurve::<L>::from_a(a).expect("a curve");
    curve.normalize_a24();
    let jac = |p: &[Fp2<L>; 2]| JacPoint::<L>::new(p[0].clone(), p[1].clone(), Fp2::one());
    let top = double_times(&jac(q), n, &curve);
    if k == 0 {
        affine::<L>(&top)
    } else {
        affine::<L>(&jac_add(&jac(p), &top, &curve))
    }
}

/// What the comparison of the third component adds: the image points
/// multiplied by `1 + 2^(r-1)` pass the chain and the tests on the points
/// and are refused with it; so is a shift of one image by a point of
/// order 2 that keeps the pairing. `x` carries `t_s`.
fn bound_images<L: HdLevel>(x: &HdExplicit<L>, label: &str) {
    let r = x.e / 2 + 2;
    for opts in all_options() {
        assert_eq!(bound(x, opts), Ok(()), "{label}: bound, {opts:?}");
    }
    let mut y = x.clone();
    y.images = [negate(&x.images[0]), negate(&x.images[1])];
    assert_eq!(bound(&y, TWO_ONE), Ok(()), "{label}: bound, both negated");
    let mut y = x.clone();
    y.t = negate(&x.t);
    y.t_s = x.t_s.as_ref().map(negate);
    assert_eq!(bound(&y, TWO_ONE), Ok(()), "{label}: bound, -T and -T_S");

    // ([c] R', [c] S') for c = 1 + 2^(r-1)
    let mut y = x.clone();
    for k in 0..2 {
        y.images[k] = add_multiple::<L>(&x.a_cod, 1, &x.images[k], r - 1, &x.images[k]);
    }
    for opts in all_options() {
        assert_eq!(explicit(&y, opts), Ok(()), "{label}: scaled, {opts:?}");
        assert_eq!(
            bound(&y, opts),
            Err(HdReject::HdImageMismatch),
            "{label}: scaled, bound, {opts:?}"
        );
    }

    // S' + [2^(r-1)] R': the pairing is the same, the chain refuses
    let mut y = x.clone();
    y.images[1] = add_multiple::<L>(&x.a_cod, 1, &x.images[1], r - 1, &x.images[0]);
    assert!(explicit(&y, TWO_ONE).is_err(), "{label}: one image shifted");
    assert!(
        bound(&y, TWO_ONE).is_err(),
        "{label}: one image shifted, bound"
    );

    // the second point is required, and must lie above ±S
    let mut y = x.clone();
    y.t_s = None;
    assert_eq!(
        bound(&y, TWO_ONE),
        Err(HdReject::MalformedInput),
        "{label}: no T_S"
    );
    y.t_s = Some(x.t.clone());
    assert_eq!(
        bound(&y, TWO_ONE),
        Err(HdReject::MalformedInput),
        "{label}: T_S above R"
    );
    let mut y = x.clone();
    y.t = x.t_s.clone().unwrap();
    assert_eq!(
        bound(&y, TWO_ONE),
        Err(HdReject::MalformedInput),
        "{label}: T above S"
    );
}

fn negate<L: FpBackend>(p: &[Fp2<L>; 2]) -> [Fp2<L>; 2] {
    [p[0].clone(), p[1].neg()]
}

/// The changes of valid data that both the tests on the points and the
/// chain alone must reject, and the one change that is the same data.
fn rejections<L: HdLevel>(x: &HdExplicit<L>, label: &str) {
    assert_eq!(explicit(x, TWO_ONE), Ok(()), "{label}: valid data");

    // (-R', -S') is the data of -phi: accepted. One negated point is not
    // the image of a basis under any isogeny of degree q.
    let mut y = x.clone();
    y.images = [negate(&x.images[0]), negate(&x.images[1])];
    assert_eq!(
        explicit(&y, TWO_ONE),
        Ok(()),
        "{label}: both images negated"
    );
    for k in 0..2 {
        let mut y = x.clone();
        y.images[k] = negate(&x.images[k]);
        assert!(explicit(&y, TWO_ONE).is_err(), "{label}: image {k} negated");
        assert!(
            chain_only(&y, TWO_ONE).is_err(),
            "{label}: image {k} negated, chain"
        );
    }

    // the images exchanged, and one image doubled
    let mut y = x.clone();
    y.images.swap(0, 1);
    assert!(explicit(&y, TWO_ONE).is_err(), "{label}: images exchanged");
    assert!(
        chain_only(&y, TWO_ONE).is_err(),
        "{label}: images exchanged, chain"
    );

    // the two squares exchanged: a_1 must be the odd one
    let mut y = x.clone();
    y.squares.swap(0, 1);
    assert_eq!(
        explicit(&y, TWO_ONE),
        Err(HdReject::NormEquation),
        "{label}: squares exchanged"
    );

    // a square replaced by its negative modulo 2^r, or moved by 2: the
    // equation is over the integers
    let r = x.e / 2 + 2;
    for k in 0..2 {
        let mut y = x.clone();
        y.squares[k] = x.squares[k].wrapping_neg() & W::mask(r);
        assert_eq!(
            explicit(&y, TWO_ONE),
            Err(HdReject::NormEquation),
            "{label}: -a_{k}"
        );
        let mut y = x.clone();
        y.squares[k] = x.squares[k].wrapping_add(W::from_u64(2));
        assert_eq!(
            explicit(&y, TWO_ONE),
            Err(HdReject::NormEquation),
            "{label}: a_{k} + 2"
        );
    }

    // another degree, with or without its own equation
    let mut y = x.clone();
    y.q = x.q.wrapping_add(&U6::from_u64(4));
    assert_eq!(
        explicit(&y, TWO_ONE),
        Err(HdReject::NormEquation),
        "{label}: q + 4"
    );

    // an odd e
    let mut y = x.clone();
    y.e = x.e + 1;
    assert_eq!(
        explicit(&y, TWO_ONE),
        Err(HdReject::MalformedInput),
        "{label}: e odd"
    );

    // an e too long for the level's torsion: e + 3 > f
    let mut y = x.clone();
    y.e = (L::TWO_ADIC_EXPONENT - 2) & !1;
    assert_eq!(
        explicit(&y, TWO_ONE),
        Err(HdReject::MalformedInput),
        "{label}: e + 3 > f"
    );

    // a point off its curve
    let mut y = x.clone();
    y.t[1] = y.t[1].add(&Fp2::one());
    assert_eq!(
        explicit(&y, TWO_ONE),
        Err(HdReject::MalformedInput),
        "{label}: T off the curve"
    );

    // T must have exact order 2^f, with or without the tests on the other
    // points: a point of order 2^r, its double, and the point of order 2
    // are refused; another point of order 2^f passes
    for t in [&x.basis[0], &x.basis[1]] {
        let mut y = x.clone();
        y.t = t.clone();
        assert_eq!(
            explicit(&y, TWO_ONE),
            Err(HdReject::MalformedInput),
            "{label}: T of order 2^r"
        );
        assert_eq!(
            chain_only(&y, TWO_ONE),
            Err(HdReject::MalformedInput),
            "{label}: T of order 2^r, chain"
        );
    }
    let mut y = x.clone();
    y.t = [Fp2::zero(), Fp2::zero()];
    assert_eq!(
        chain_only(&y, TWO_ONE),
        Err(HdReject::MalformedInput),
        "{label}: T = (0, 0)"
    );
    let mut y = x.clone();
    y.t = negate(&x.t);
    assert_eq!(explicit(&y, TWO_ONE), Ok(()), "{label}: -T");
}

/// (1) at one level: `count` compact signatures through both verifiers.
fn compact_through_explicit<L: HdLevel, const N: usize>(
    params: &Params<N>,
    tag: &str,
    count: usize,
) {
    for i in 0..count {
        let label = format!("hd explicit {tag} {i}");
        let mut rng = ShakeRng::new(label.as_bytes(), b"kat");
        let (pk, sk) = compact_keygen::<L, N>(params, &mut rng).expect("keygen");
        let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
        compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
        let msg = format!("message {i}").into_bytes();
        let mut sigb = vec![0u8; compact_signature_bytes::<L>()];
        compact_sign::<L, N>(params, &pk, &sk, &msg, &mut rng, &mut sigb).expect("sign");

        let sig = parse_signature::<L>(&sigb).unwrap();
        let ppk = parse_public_key::<L>(&pkb).unwrap();
        let chal = challenge_limbs::<L>(&sig, &ppk, &msg).unwrap();
        let hdsig = HdSignature {
            a_pk: ppk.a_pk.clone(),
            a_com: sig.a_com.clone(),
            hint_pk_p: ppk.hint_pk_p,
            hint_pk_q: ppk.hint_pk_q,
            hint_com_p: sig.hint_com_p,
            hint_com_q: sig.hint_com_q,
            chal_limbs: &chal,
            resp_a: sig.a,
            resp_b: sig.b,
            resp_c_or_d: sig.c_or_d,
            q: sig.q,
        };
        let x = explicit_from_compact::<L>(&hdsig).expect("the compact signature's data");
        assert_eq!(x.e, L::E_EMBED);
        for opts in all_options() {
            let (compact, report) = hd_verify_with::<L>(&hdsig, &opts);
            let lighter = HdVerifyOptions {
                light: true,
                ..opts
            };
            assert_eq!(
                hd_verify_with::<L>(&hdsig, &lighter),
                (compact, report),
                "{label}: compact, light, {opts:?}"
            );
            let (ours, ours_report) = both_ways::<L>(
                &x,
                HdExplicitOptions {
                    chain: opts,
                    check_points: true,
                    bind_images: false,
                },
            );
            assert_eq!(compact, Ok(()), "{label}: compact, {opts:?}");
            assert_eq!(ours, Ok(()), "{label}: explicit, {opts:?}");
            assert_eq!(report, ours_report, "{label}: report, {opts:?}");
            assert_eq!(
                chain_only(&x, opts),
                Ok(()),
                "{label}: chain only, {opts:?}"
            );
        }
        if i == 0 {
            rejections(&x, &label);
        }
    }
}

#[test]
fn compact_signatures_through_the_explicit_entry_level1() {
    compact_through_explicit::<P324_3, N1>(&level1(), "I", 3);
}

#[test]
fn compact_signatures_through_the_explicit_entry_level3() {
    compact_through_explicit::<P500_27, N3>(&level3(), "III", 1);
}

#[test]
fn compact_signatures_through_the_explicit_entry_level5() {
    compact_through_explicit::<P664_17, N5>(&level5(), "V", 1);
}

// (2) isogenies built here

/// What is asked of `a_1^2 + a_2^2`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Sum {
    /// A prime: the compact verifier's case.
    Prime,
    /// Composite, with `gcd(a_1, a_2) = 1`.
    Composite,
    /// `a_1` and `a_2` both divisible by this odd number.
    CommonFactor(u64),
}

fn pow2<const N: usize>(k: u32) -> Ibz<N> {
    Ibz::<N>::one().mul_2exp(k)
}

fn limbs<const N: usize, const K: usize>(x: &Ibz<N>) -> [u64; K] {
    let mut d = [0u64; K];
    x.to_digits(&mut d);
    d
}

/// `(a_1, a_2, q)` with `a_1` odd, `v_2(a_2) = m`, both below `2^(e/2 - 1)`,
/// `q = 2^e - a_1^2 - a_2^2` prime and the sum as asked.
fn sample_squares<const N: usize>(
    e: u32,
    m: u32,
    want: Sum,
    rng: &mut ShakeRng,
) -> (Ibz<N>, Ibz<N>, Ibz<N>) {
    let g = match want {
        Sum::CommonFactor(g) => Ibz::<N>::set(g as i64, 16),
        _ => Ibz::<N>::one(),
    };
    let half = e / 2 - 1;
    // u below 2^(half - 5 - m), so that g * 2^m * (2u + 1) stays below 2^half
    let top = pow2::<N>(half - 6 - m);
    loop {
        let odd = |rng: &mut ShakeRng| {
            let u = Ibz::<N>::rand_interval(&Ibz::zero(), &top, rng).unwrap();
            u.add(&u).add(&Ibz::one())
        };
        let mut a1 = odd(rng).mul(&g);
        let mut a2 = odd(rng).mul_2exp(m).mul(&g);
        a1.set_bound(half as i32 + 1);
        a2.set_bound(half as i32 + 1);
        assert!(a1.is_odd() && (a1.bitsize() as u32) <= half && (a2.bitsize() as u32) <= half);
        let mut sum = a1.mul(&a1).add(&a2.mul(&a2));
        sum.set_bound(e as i32 + 1);
        let mut q = pow2::<N>(e).sub(&sum);
        q.set_bound(e as i32 + 1);
        if !q.probab_prime(32, rng) {
            continue;
        }
        let coprime = a1.gcd(&a2).is_one();
        let sum_prime = sum.probab_prime(32, rng);
        let ok = match want {
            Sum::Prime => sum_prime,
            Sum::Composite => !sum_prime && coprime,
            Sum::CommonFactor(_) => !coprime,
        };
        if ok {
            return (a1, a2, q);
        }
    }
}

/// `2^k P`.
fn double_times<L: FpBackend>(p: &JacPoint<L>, k: u32, curve: &EcCurve<L>) -> JacPoint<L> {
    let mut p = p.clone();
    for _ in 0..k {
        p = jac_dbl(&p, curve);
    }
    p
}

/// A basis of `E[2^f]` as two full points, with the curve's coefficient.
fn lifted<L: FpBackend>(
    curve: &EcCurve<L>,
    basis: &EcBasis<L>,
) -> (EcCurve<L>, JacPoint<L>, JacPoint<L>) {
    let mut curve = curve.clone();
    let mut basis = basis.clone();
    let (p, q, ok) = lift_basis(&mut basis, &mut curve);
    assert!(bool::from(ok), "the basis lifts");
    curve.normalize_a24();
    (curve, p, q)
}

fn affine<L: HdLevel>(p: &JacPoint<L>) -> [Fp2<L>; 2] {
    let (x, y) = jac_to_affine(p);
    [x, y]
}

/// An isogeny `phi: E1 -> E2` of degree `q` with its action on `E1[2^r]`,
/// as explicit data: `E0 -> E1` is the isogeny of a small ideal `J`, as in
/// key generation, and `E0 -> E2` that of `J ∩ I` for a random ideal `I`
/// of norm `q`, so that the images of `E0`'s basis under the second are
/// the images under `phi` of its images under the first.
fn explicit_isogeny<L: HdLevel, const N: usize>(
    params: &Params<N>,
    e: u32,
    a1: &Ibz<N>,
    a2: &Ibz<N>,
    q: &Ibz<N>,
    rng: &mut ShakeRng,
) -> HdExplicit<L> {
    explicit_isogeny_with_top::<L, N>(params, e, a1, a2, q, rng).0
}

/// [`explicit_isogeny`] with the two points of `E2` of order `2^f` whose
/// multiples the images are.
fn explicit_isogeny_with_top<L: HdLevel, const N: usize>(
    params: &Params<N>,
    e: u32,
    a1: &Ibz<N>,
    a2: &Ibz<N>,
    q: &Ibz<N>,
    rng: &mut ShakeRng,
) -> (HdExplicit<L>, [[Fp2<L>; 2]; 2]) {
    let (alg, act) = (&params.alg, &params.act);
    let f = L::TWO_ADIC_EXPONENT;
    let r = e / 2 + 2;
    loop {
        let Some(i) = QuatIdeal::random_given_prime_norm(&params.sec_degree, alg, rng) else {
            continue;
        };
        let Some((_, j)) = i.small_equivalent_coprime(Some(&Ibz::zero()), alg, rng) else {
            continue;
        };
        if !q.gcd(&j.norm).is_one() {
            continue;
        }
        let Some((e1, b1)) = arbitrary_isogeny_evaluation::<L, N>(&j, alg, act, rng) else {
            continue;
        };
        let Some(iq) = QuatIdeal::random_given_prime_norm(q, alg, rng) else {
            continue;
        };
        let k = QuatIdeal::intersect_o0(&iq, &j, None);
        let Some((e2, b2)) = arbitrary_isogeny_evaluation::<L, N>(&k, alg, act, rng) else {
            continue;
        };
        let (e1, p1, q1) = lifted(&e1, &b1);
        let (e2, p2, q2) = lifted(&e2, &b2);
        let x = HdExplicit {
            a_dom: e1.a.clone(),
            a_cod: e2.a.clone(),
            e,
            q: U6(limbs(q)),
            squares: [W(limbs(a1)), W(limbs(a2))],
            basis: [
                affine::<L>(&double_times(&p1, f - r, &e1)),
                affine::<L>(&double_times(&q1, f - r, &e1)),
            ],
            images: [
                affine::<L>(&double_times(&p2, f - r, &e2)),
                affine::<L>(&double_times(&q2, f - r, &e2)),
            ],
            t: affine::<L>(&p1),
            t_s: Some(affine::<L>(&q1)),
        };
        return (x, [affine::<L>(&p2), affine::<L>(&q2)]);
    }
}

/// (2) at one level: every case accepted under every option, with and
/// without the tests on the points; the rejections on the first case.
fn built_isogenies<L: HdLevel, const N: usize>(
    params: &Params<N>,
    tag: &str,
    cases: &[(u32, u32, Sum)],
) {
    for (n, &(e, m, want)) in cases.iter().enumerate() {
        let label = format!("hd explicit built {tag} e={e} m={m} {want:?}");
        let mut rng = ShakeRng::new(label.as_bytes(), b"kat");
        let (a1, a2, q) = sample_squares::<N>(e, m, want, &mut rng);
        let x = explicit_isogeny::<L, N>(params, e, &a1, &a2, &q, &mut rng);
        assert_eq!(x.squares[1].trailing_zeros(), m, "{label}");
        for opts in all_options() {
            assert_eq!(explicit(&x, opts), Ok(()), "{label}: {opts:?}");
            assert_eq!(
                chain_only(&x, opts),
                Ok(()),
                "{label}: chain only, {opts:?}"
            );
        }
        assert_eq!(bound(&x, TWO_ONE), Ok(()), "{label}: bound");
        if n == 0 {
            rejections(&x, &label);
            bound_images(&x, &label);
        }
    }
}

#[test]
fn prime_composite_and_common_factor_sums_level1() {
    // e = 174 is the compact format's chain; the others are not
    let cases = [
        (174, 1, Sum::Composite),
        (174, 1, Sum::Prime),
        (174, 1, Sum::CommonFactor(3)),
        (174, 2, Sum::Composite),
        (174, 4, Sum::CommonFactor(15)),
        (194, 1, Sum::Composite),
        (194, 1, Sum::CommonFactor(3)),
        (194, 1, Sum::Prime),
        (194, 3, Sum::Composite),
        (194, 2, Sum::CommonFactor(7)),
        (128, 1, Sum::Composite),
        (240, 1, Sum::Composite),
    ];
    built_isogenies::<P324_3, N1>(&level1(), "I", &cases);
}

#[test]
fn composite_and_common_factor_sums_level3() {
    let cases = [(264, 1, Sum::Composite), (258, 1, Sum::CommonFactor(3))];
    built_isogenies::<P500_27, N3>(&level3(), "III", &cases);
}

#[test]
fn composite_and_common_factor_sums_level5() {
    let cases = [(346, 1, Sum::Composite), (322, 2, Sum::CommonFactor(5))];
    built_isogenies::<P664_17, N5>(&level5(), "V", &cases);
}

// (3) the option `light`

/// The cheapest checked combination and the default one.
const TWO_AND_DEFAULT: [HdVerifyOptions; 2] = [
    TWO_ONE,
    HdVerifyOptions {
        kernel_points: KernelPoints::Four,
        half_chains: HalfChains::Two,
        light: false,
        skip_primality: false,
    },
];

/// One isogeny with its second point, and changes of it: the valid data,
/// the changes the entry accepts, the changes it refuses before the chain,
/// in the chain and at the image, and points of an order that does not
/// divide `2^r`, which only a caller without the tests on the points can
/// pass in.
fn light_cases<L: HdLevel>(
    x: &HdExplicit<L>,
    top: &[[Fp2<L>; 2]; 2],
) -> Vec<(&'static str, HdExplicit<L>)> {
    let r = x.e / 2 + 2;
    let f = L::TWO_ADIC_EXPONENT;
    let mut out = vec![("valid", x.clone())];
    let mut push = |name: &'static str, change: &dyn Fn(&mut HdExplicit<L>)| {
        let mut y = x.clone();
        change(&mut y);
        out.push((name, y));
    };
    push("both images negated", &|y| {
        y.images = [negate(&x.images[0]), negate(&x.images[1])];
    });
    push("-T and -T_S", &|y| {
        y.t = negate(&x.t);
        y.t_s = x.t_s.as_ref().map(negate);
    });
    push("images times 1 + 2^(r-1)", &|y| {
        for k in 0..2 {
            y.images[k] = add_multiple::<L>(&x.a_cod, 1, &x.images[k], r - 1, &x.images[k]);
        }
    });
    push("first image negated", &|y| {
        y.images[0] = negate(&x.images[0]);
    });
    push("second image negated", &|y| {
        y.images[1] = negate(&x.images[1]);
    });
    push("images exchanged", &|y| y.images.swap(0, 1));
    push("basis exchanged", &|y| y.basis.swap(0, 1));
    push("second image moved by a point of order 2", &|y| {
        y.images[1] = add_multiple::<L>(&x.a_cod, 1, &x.images[1], r - 1, &x.images[0]);
    });
    push("first image moved by a point of order 4", &|y| {
        y.images[0] = add_multiple::<L>(&x.a_cod, 1, &x.images[0], r - 2, &x.images[1]);
    });
    push("first image doubled", &|y| {
        y.images[0] = add_multiple::<L>(&x.a_cod, 0, &x.images[0], 1, &x.images[0]);
    });
    push("first basis point tripled", &|y| {
        y.basis[0] = add_multiple::<L>(&x.a_dom, 1, &x.basis[0], 1, &x.basis[0]);
    });
    push("squares exchanged", &|y| y.squares.swap(0, 1));
    push("q + 4", &|y| y.q = x.q.wrapping_add(&U6::from_u64(4)));
    push("T and T_S exchanged", &|y| {
        y.t = x.t_s.clone().unwrap();
        y.t_s = Some(x.t.clone());
    });
    push("T of order 2^r", &|y| y.t = x.basis[0].clone());
    // Points whose order does not divide 2^r: [2^(f-r-1)] of a point of
    // order 2^f has order 2^(r+1), and its double is the basis point or
    // the image. The tests on the points refuse them; without the tests
    // the lighter forms must not be used on them.
    if f > r {
        push("first basis point of order 2^(r+1)", &|y| {
            y.basis[0] = add_multiple::<L>(&x.a_dom, 0, &x.t, f - r - 1, &x.t);
        });
        push("second image of order 2^(r+1)", &|y| {
            y.images[1] = add_multiple::<L>(&x.a_cod, 0, &top[1], f - r - 1, &top[1]);
        });
        push("both images of order 2^(r+1)", &|y| {
            for k in 0..2 {
                y.images[k] = add_multiple::<L>(&x.a_cod, 0, &top[k], f - r - 1, &top[k]);
            }
        });
    }
    // Points with a part of odd order: [2^r] of them is that part again,
    // not the identity.
    let (odd_dom, odd_cod) = (
        odd_order_point::<L>(&x.a_dom),
        odd_order_point::<L>(&x.a_cod),
    );
    push("first basis point plus a point of odd order", &|y| {
        y.basis[0] = add_multiple::<L>(&x.a_dom, 1, &x.basis[0], 0, &odd_dom);
    });
    push("second image plus a point of odd order", &|y| {
        y.images[1] = add_multiple::<L>(&x.a_cod, 1, &x.images[1], 0, &odd_cod);
    });
    push("both images plus a point of odd order", &|y| {
        for k in 0..2 {
            y.images[k] = add_multiple::<L>(&x.a_cod, 1, &x.images[k], 0, &odd_cod);
        }
    });
    out
}

/// A point of odd order, not the identity, on `y^2 = x^3 + a x^2 + x`:
/// `[2^f]` of the first point with a small `x` for which that is not the
/// identity. The curve's group over the field is two cyclic factors of
/// order `p + 1 = c 2^f` with `c` odd.
fn odd_order_point<L: HdLevel>(a: &Fp2<L>) -> [Fp2<L>; 2] {
    let mut curve = EcCurve::<L>::from_a(a).expect("a curve");
    curve.normalize_a24();
    for k in 2u64..200 {
        let x = Fp2::<L>::from_small(k);
        let rhs = x.sqr().add(&a.mul(&x)).add(&Fp2::one()).mul(&x);
        if !bool::from(rhs.is_square()) {
            continue;
        }
        let p = JacPoint::<L>::new(x, rhs.sqrt(), Fp2::one());
        let odd = double_times(&p, L::TWO_ADIC_EXPONENT, &curve);
        if !bool::from(odd.z.ct_is_zero()) {
            return affine::<L>(&odd);
        }
    }
    panic!("no point of odd order found");
}

/// (3) at one level: each case of [`light_cases`] under the given
/// combinations of kernel points and half-chains, with and without the
/// tests on the points and the comparison of the third component, without
/// and with `light`. [`both_ways`] asserts the equality; here the counts
/// are checked so that the comparison is known to have covered
/// acceptances and rejections of several kinds.
fn light_off_and_on<L: HdLevel, const N: usize>(
    params: &Params<N>,
    tag: &str,
    e: u32,
    m: u32,
    chains: &[HdVerifyOptions],
) {
    let label = format!("hd explicit light {tag} e={e} m={m}");
    let mut rng = ShakeRng::new(label.as_bytes(), b"kat");
    let (a1, a2, q) = sample_squares::<N>(e, m, Sum::Composite, &mut rng);
    let (x, top) = explicit_isogeny_with_top::<L, N>(params, e, &a1, &a2, &q, &mut rng);
    let mut verdicts = std::collections::BTreeMap::<String, usize>::new();
    let mut runs = 0usize;
    for (name, y) in light_cases(&x, &top) {
        for &chain in chains {
            for check_points in [true, false] {
                for bind_images in [false, true] {
                    let opts = HdExplicitOptions {
                        chain,
                        check_points,
                        bind_images,
                    };
                    let (verdict, _) = both_ways::<L>(&y, opts);
                    if name == "valid" {
                        assert_eq!(verdict, Ok(()), "{label}: valid data, {opts:?}");
                    }
                    *verdicts.entry(format!("{verdict:?}")).or_default() += 1;
                    runs += 1;
                }
            }
        }
    }
    println!("{label}: {runs} comparisons, light off against on, all equal: {verdicts:?}");
    assert!(verdicts["Ok(())"] > 0, "{label}: nothing accepted");
    assert!(
        verdicts.len() >= 4,
        "{label}: fewer than three kinds of rejection, {verdicts:?}"
    );
}

#[test]
fn light_gives_the_same_verdicts_level1() {
    light_off_and_on::<P324_3, N1>(&level1(), "I", 194, 1, &all_options());
    light_off_and_on::<P324_3, N1>(&level1(), "I", 174, 3, &all_options());
}

#[test]
fn light_gives_the_same_verdicts_level3() {
    light_off_and_on::<P500_27, N3>(&level3(), "III", 258, 1, &TWO_AND_DEFAULT);
}

#[test]
fn light_gives_the_same_verdicts_level5() {
    light_off_and_on::<P664_17, N5>(&level5(), "V", 322, 2, &TWO_AND_DEFAULT);
}

/// A wider draw at level I (ignored; `HD_EXPLICIT_SWEEP` cases, default
/// 60): composite sums and common factors over both chain lengths and
/// `v_2(a_2)` from 1 to 4, under two points and one half-chain and under
/// the default options. Prints the count and the fall-backs.
#[test]
#[ignore]
fn sweep_level1() {
    let count: usize = std::env::var("HD_EXPLICIT_SWEEP")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(60);
    let params = level1();
    let factors = [3u64, 5, 7, 9, 15, 21];
    let (mut composite, mut common, mut fell_back) = (0usize, 0usize, 0usize);
    for n in 0..count {
        let e = [174u32, 194][n % 2];
        let m = 1 + (n / 2 % 4) as u32;
        let want = if n % 3 == 0 {
            Sum::CommonFactor(factors[n / 3 % factors.len()])
        } else {
            Sum::Composite
        };
        let label = format!("hd explicit sweep {n}");
        let mut rng = ShakeRng::new(label.as_bytes(), b"kat");
        let (a1, a2, q) = sample_squares::<N1>(e, m, want, &mut rng);
        let x = explicit_isogeny::<P324_3, N1>(&params, e, &a1, &a2, &q, &mut rng);
        let (verdict, report) = both_ways::<P324_3>(
            &x,
            HdExplicitOptions {
                chain: TWO_ONE,
                check_points: true,
                bind_images: false,
            },
        );
        assert_eq!(verdict, Ok(()), "{label}: e={e} m={m} {want:?}");
        fell_back += report.fell_back[0] as usize;
        assert_eq!(
            explicit(&x, HdVerifyOptions::default()),
            Ok(()),
            "{label}: default"
        );
        match want {
            Sum::CommonFactor(_) => common += 1,
            _ => composite += 1,
        }
    }
    println!(
        "sweep: {count} isogenies accepted, {composite} with a composite sum and coprime squares, \
         {common} with a common factor, {fell_back} fall-backs to four points"
    );
}
