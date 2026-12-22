//! Lab (feature `masked`): a commitment reached from an ephemeral curve by a
//! secret 2-power walk, for the signcryption exploration with a masked
//! commitment (level I only in the tests; nothing here is constant time).
//!
//! The sender holds a scalar `x`, publishes the ephemeral curve
//! `E_e = E_0 / <[2^(f-k)] (P_0 + [x] Q_0)>` (a walk of `k` steps from
//! `E_0`, the shape of a MIKE key), and signs on the commitment
//! `E_com = E_e / <[2^(f-k)] (P_e + [w] Q_e)>`, with `(P_e, Q_e)` the hinted
//! basis of `E_e[2^f]` and `w` secret. The receiver, given `E_e` and `w`,
//! recomputes `E_com` with one walk of `k` steps.
//!
//! One ideal-to-isogeny conversion: with `a` a generator at 2 of the ideal
//! `I_x` of the first walk and `b` a generator at 2 of a random ideal of norm
//! `2^k`, the ideal of the two walks composed is `I = O_0 b a + O_0 2^(2k)`
//! (the second walk is the one of `a^-1 O_0 b a`). Its odd equivalent `J`
//! is converted, which gives `E_com` with the images of `E_0[2^f]`; the
//! kernel of the dual of the second walk is read off the connecting
//! endomorphism, the dual walk carries a point of `E_com` to a generator of
//! the kernel of the second walk on `E_e`, and a discrete logarithm on the
//! hinted basis gives `w`.
//!
//! `E_e` is published in the Montgomery model that the walk from `E_0`
//! produces, in which `(0, 0)` generates the kernel of the dual of the last
//! step. The second walk does not backtrack, so its kernel is never above
//! `(0, 0)` there and is `P_e + [w] Q_e` on the hinted basis (`Q_e` above
//! `(0, 0)`): no flag, and the receiver's chain routine applies as it is.

use sqisign_verify::ec::isogeny::{iso_isogeny_2chain_eval, iso_isogeny_2chain_from};
use sqisign_verify::ec::normalize::ec_apply_isomorphism;
use sqisign_verify::ec::point::{ec_biscalar_mul, ec_dbl_iter};
use sqisign_verify::ec::{EcBasis, EcChangeCoordMatrix, EcCurve, EcPoint, MAX_ORDER_WORDS};
use sqisign_verify::fp::Fp2;
use sqisign_verify::hd::HdLevel;

use crate::compact::{hinted_basis, Commitment};
use crate::id2iso::{
    arbitrary_isogeny_evaluation, change_of_basis_matrix_tate, e0_basis_even, e0_curve,
    endomorphism_action_matrix, kernel_dlogs_to_ideal_even,
};
use crate::mp::{Ibz, Rng};
use crate::quat::{Mat2x2, QuatAlg, QuatAlgElem, QuatIdeal, Vec2};
use crate::sqisign::Params;

/// Where the masking of a commitment stopped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MaskError {
    /// The entropy source failed.
    Entropy,
    /// The first walk's kernel gave no ideal or no curve.
    Ephemeral,
    /// No second walk without backtracking in the sampling budget.
    Walk,
    /// The ideal of the two walks has no odd equivalent or did not convert.
    Conversion,
    /// The connecting endomorphism gave no kernel for the dual walk.
    DualKernel,
    /// The dual walk failed (its kernel has the wrong order).
    DualWalk,
    /// The dual walk did not come back to the ephemeral curve.
    NotEphemeral,
    /// A basis or a discrete logarithm on the ephemeral curve failed.
    Dlog,
    /// The kernel of the second walk is above `(0, 0)` on the ephemeral curve.
    AboveZero,
}

/// The sender's ephemeral data: the curve `E_e`, the scalar of its walk and
/// a generator at 2 of the ideal of that walk.
#[derive(Clone)]
pub struct Ephemeral<L: HdLevel, const N: usize> {
    /// `E_e`, in the model the walk from `E_0` produces, `C = 1`.
    pub curve: EcCurve<L>,
    /// `x`: the walk's kernel is `[2^(f-k)] (P_0 + [x] Q_0)`.
    pub x: Ibz<N>,
    /// `a` in `I_x` with `n(a) = 2^k` times an odd number.
    pub gen: QuatAlgElem<N>,
    /// `k`, the length of each walk.
    pub k: u32,
}

/// A masked commitment: what the signer needs, and the walk for the receiver.
#[derive(Clone)]
pub struct Masked<L: HdLevel, const N: usize> {
    /// `E_com` in its canonical model, the basis images and the ideal.
    pub commitment: Commitment<L, N>,
    /// `w`, modulo `2^k`: the walk's kernel is `[2^(f-k)] (P_e + [w] Q_e)`.
    pub w: Ibz<N>,
    /// Whether the dual walk needed another model of `E_com` (its kernel
    /// above `(0, 0)` on the canonical one).
    pub shifted: bool,
    /// How many second walks were drawn (the first ones backtracked).
    pub draws: u32,
}

fn digits<const N: usize>(x: &Ibz<N>) -> [u64; MAX_ORDER_WORDS] {
    let mut d = [0u64; MAX_ORDER_WORDS];
    x.to_digits(&mut d);
    d
}

/// The 2-adic valuation of a positive integer.
fn val2<const N: usize>(x: &Ibz<N>) -> u32 {
    let mut x = *x;
    let mut v = 0;
    while !x.is_zero() && x.is_even() {
        x = x.div_2exp(1);
        v += 1;
    }
    v
}

/// A generator at 2 of an inert ideal of norm `2^e`: an element of the ideal
/// whose norm is `2^e` times an odd number.
fn local_generator<const N: usize>(
    ideal: &QuatIdeal<N>,
    e: u32,
    alg: &QuatAlg<N>,
) -> Option<QuatAlgElem<N>> {
    let lat = ideal.to_lattice();
    let g = ideal.odd_inert_gen();
    let zero = Ibz::<N>::zero();
    let ni = QuatAlgElem::from_ibz(&Ibz::one(), [&zero, &ideal.norm, &zero, &zero]);
    for cand in [g, g.add(&ni)] {
        let mut c = cand;
        c.normalize();
        let (n, d) = c.norm(alg);
        if d.is_one() && val2(&n) == e && lat.contains(&c).0 {
            return Some(c);
        }
    }
    None
}

/// `[2^(f-k)] ([s] P + [t] Q)` on a basis of `E[2^f]`. The chain routines
/// take a generator of order `2^(k+2)` for a walk of `k` steps: its two
/// extra bits fix the model of the codomain.
fn kernel_point<L: HdLevel, const N: usize>(
    basis: &EcBasis<L>,
    curve: &mut EcCurve<L>,
    s: &Ibz<N>,
    t: &Ibz<N>,
    k: u32,
) -> Option<EcPoint<L>> {
    let f = L::TWO_ADIC_EXPONENT;
    let w = L::ORDER_WORDS;
    curve.normalize_a24();
    let p = ec_biscalar_mul(&digits(s)[..w], &digits(t)[..w], f as usize, basis, curve)?;
    Some(ec_dbl_iter(&p, (f - k) as usize, curve))
}

/// The inverse of a change of coordinates, projectively.
fn invert<L: HdLevel>(m: &EcChangeCoordMatrix<L>) -> EcChangeCoordMatrix<L> {
    EcChangeCoordMatrix {
        a: m.d.clone(),
        b: m.b.neg(),
        c: m.c.neg(),
        d: m.a.clone(),
    }
}

/// The two roots of `x^2 + A x + 1`: the abscissas of the points of order 2
/// other than `(0, 0)`.
fn two_torsion_roots<L: HdLevel>(curve: &EcCurve<L>) -> Option<[Fp2<L>; 2]> {
    let a = &curve.a;
    let disc = a.sqr().sub(&Fp2::<L>::from_small(4));
    let root = disc.sqrt();
    if !bool::from(root.sqr().ct_equal(&disc)) {
        return None;
    }
    let alpha = root.sub(a).half();
    let other = alpha.inv();
    Some([alpha, other])
}

/// Another Montgomery model of the curve, with the 2-torsion point `(r, 0)`
/// moved to `(0, 0)`: `x -> (x - r) / beta`, with `r^2 + A r + 1 = 0` and
/// `beta^2 = r^2 - 1`; the new coefficient is `(2 r - 1/r) / beta`.
fn shift_model<L: HdLevel>(r: &Fp2<L>) -> Option<(EcCurve<L>, EcChangeCoordMatrix<L>)> {
    let b2 = r.sqr().sub(&Fp2::one());
    let beta = b2.sqrt();
    if !bool::from(beta.sqr().ct_equal(&b2)) || bool::from(beta.ct_is_zero()) {
        return None;
    }
    let new_a = r.add(r).sub(&r.inv()).mul(&beta.inv());
    let mut c = EcCurve::from_a(&new_a)?;
    c.normalize_curve_and_a24();
    // (X : Z) -> (X - r Z : beta Z)
    let m = EcChangeCoordMatrix {
        a: Fp2::one(),
        b: r.neg(),
        c: Fp2::zero(),
        d: beta,
    };
    Some((c, m))
}

/// The canonical Montgomery model of the curve (the largest of its six
/// coefficients under the `Fp2` ordering, as the chain routine returns it
/// for a codomain), with the change of coordinates onto it.
fn canonical_model<L: HdLevel>(curve: &EcCurve<L>) -> Option<(EcCurve<L>, EcChangeCoordMatrix<L>)> {
    let id = EcChangeCoordMatrix {
        a: Fp2::<L>::one(),
        b: Fp2::zero(),
        c: Fp2::zero(),
        d: Fp2::one(),
    };
    let mut start = EcCurve::from_a(&curve.a)?;
    start.normalize_curve_and_a24();
    let [r1, r2] = two_torsion_roots(&start)?;
    let mut best: Option<(EcCurve<L>, EcChangeCoordMatrix<L>)> = None;
    for cand in [Some((start, id)), shift_model(&r1), shift_model(&r2)] {
        let (c, m) = cand?;
        // the coefficient and its opposite (x -> -x)
        let mut neg = EcCurve::from_a(&c.a.neg())?;
        neg.normalize_curve_and_a24();
        let m_neg = EcChangeCoordMatrix {
            a: m.a.neg(),
            b: m.b.neg(),
            c: m.c.clone(),
            d: m.d.clone(),
        };
        for (c, m) in [(c, m), (neg, m_neg)] {
            let better = match &best {
                None => true,
                Some((b, _)) => bool::from(b.a.less_than(&c.a)),
            };
            if better {
                best = Some((c, m));
            }
        }
    }
    best
}

/// The ephemeral curve of a random scalar: a walk of `k` steps from `E_0`
/// (`k` even, at most `f`), with the generator of its ideal.
pub fn ephemeral<L: HdLevel, const N: usize>(
    params: &Params<N>,
    k: u32,
    rng: &mut impl Rng,
) -> Result<Ephemeral<L, N>, MaskError> {
    let alg = &params.alg;
    let act = &params.act;
    let two_k = Ibz::<N>::one().mul_2exp(k);
    let b0 = e0_basis_even::<L>();
    for _ in 0..16 {
        let x = Ibz::rand_interval(&Ibz::zero(), &two_k, rng).ok_or(MaskError::Entropy)?;
        let vec = Vec2([Ibz::one(), x]);
        let Some((ideal, split)) = kernel_dlogs_to_ideal_even(&vec, k, alg, act) else {
            continue;
        };
        // a kernel above (0, 0) starts with the endomorphism 1 + i
        let (sn, _) = split.norm(alg);
        if !sn.is_one() {
            continue;
        }
        let Some(gen) = local_generator(&ideal, k, alg) else {
            continue;
        };
        let mut e0 = e0_curve::<L>();
        let Some(ker) = kernel_point(&b0, &mut e0, &Ibz::one(), &x, k + 2) else {
            continue;
        };
        let Some(mut curve) = iso_isogeny_2chain_eval(&e0, &ker, k + 2, &mut []) else {
            continue;
        };
        curve.normalize();
        let curve = EcCurve::from_a(&curve.a).ok_or(MaskError::Ephemeral)?;
        return Ok(Ephemeral { curve, x, gen, k });
    }
    Err(MaskError::Ephemeral)
}

/// A commitment at the end of a random walk of `k` steps from the ephemeral
/// curve, with the scalar of that walk. One ideal-to-isogeny conversion.
pub fn mask_commitment<L: HdLevel, const N: usize>(
    params: &Params<N>,
    eph: &Ephemeral<L, N>,
    rng: &mut impl Rng,
) -> Result<Masked<L, N>, MaskError> {
    use MaskError as E;
    let alg = &params.alg;
    let act = &params.act;
    let f = L::TWO_ADIC_EXPONENT;
    let k = eph.k;
    let two_k = Ibz::<N>::one().mul_2exp(k);
    let two_f = Ibz::<N>::one().mul_2exp(f);
    let two_2k = Ibz::<N>::one().mul_2exp(2 * k);

    // the second walk, on the quaternion side: b of norm 2^k (times odd),
    // such that b a is primitive (no backtracking)
    let mut draws = 0u32;
    let ideal = loop {
        draws += 1;
        if draws > 64 {
            return Err(E::Walk);
        }
        let mut v = Vec2([
            Ibz::rand_interval(&Ibz::zero(), &two_k, rng).ok_or(E::Entropy)?,
            Ibz::rand_interval(&Ibz::zero(), &two_k, rng).ok_or(E::Entropy)?,
        ]);
        if v.0[0].is_even() && v.0[1].is_even() {
            v.0[0] = v.0[0].add(&Ibz::one());
        }
        let Some((l, split)) = kernel_dlogs_to_ideal_even(&v, k, alg, act) else {
            continue;
        };
        let e_l = val2(&l.norm);
        let Some(g) = local_generator(&l, e_l, alg) else {
            continue;
        };
        let b = if e_l == k { g } else { g.mul(&split, alg) };
        let mut gamma = b.mul(&eph.gen, alg);
        gamma.normalize();
        let (_, content) = gamma.make_primitive(&alg.o0);
        if content.is_even() {
            continue; // the second walk starts by undoing the first
        }
        let (n, d) = gamma.norm(alg);
        debug_assert!(d.is_one() && val2(&n) == 2 * k);
        let _ = (n, d);
        if let Some(i) = QuatIdeal::create_o0_pow_two(&gamma, &two_2k, alg) {
            break i;
        }
    };

    // one conversion: the odd equivalent and its isogeny
    let (beta, j_ideal) = ideal
        .small_equivalent_coprime(Some(&Ibz::two()), alg, rng)
        .ok_or(E::Conversion)?;
    let (mut e_com, mut b_com) =
        arbitrary_isogeny_evaluation::<L, N>(&j_ideal, alg, act, rng).ok_or(E::Conversion)?;

    // E_com in its canonical model, the basis moved along
    e_com.normalize_curve_and_a24();
    let (mut e_can, m) = canonical_model(&e_com).ok_or(E::Conversion)?;
    for pt in [&mut b_com.p, &mut b_com.q, &mut b_com.pmq] {
        ec_apply_isomorphism(pt, &m);
    }

    // the kernel of the dual of the second walk: the points of E_com[2^k]
    // that the dual of the composed walk kills, i.e. the image under the
    // isogeny of J of ker(theta) in E_0[2^k], theta = conj(beta)
    let theta = beta.conj();
    let a_th = endomorphism_action_matrix(&theta, f, alg, act);
    // columns of the adjugate
    let cols = [
        [a_th.0[1][1], a_th.0[1][0].neg().modulo(&two_f)],
        [a_th.0[0][1].neg().modulo(&two_f), a_th.0[0][0]],
    ];
    let v = cols
        .iter()
        .find(|c| c[0].is_odd() || c[1].is_odd())
        .ok_or(E::DualKernel)?;
    let chk = a_th.eval(&Vec2([v[0], v[1]]));
    if !chk.0[0].mod2exp(k).is_zero() || !chk.0[1].mod2exp(k).is_zero() {
        return Err(E::DualKernel);
    }
    let t = kernel_point(&b_com, &mut e_can, &v[0], &v[1], k + 2).ok_or(E::DualKernel)?;

    // the dual walk, carrying the basis of E_com[2^f]
    let mut pts = [b_com.p.clone(), b_com.q.clone(), b_com.pmq.clone()];
    let mut shifted = false;
    let mut e_back = match iso_isogeny_2chain_eval(&e_can, &t, k + 2, &mut pts) {
        Some(c) => c,
        None => {
            // kernel above (0, 0): another model of E_com for this walk
            shifted = true;
            let [r, _] = two_torsion_roots(&e_can).ok_or(E::DualWalk)?;
            let (e_sh, m_sh) = shift_model(&r).ok_or(E::DualWalk)?;
            let mut t_sh = t.clone();
            ec_apply_isomorphism(&mut t_sh, &m_sh);
            pts = [b_com.p.clone(), b_com.q.clone(), b_com.pmq.clone()];
            for pt in pts.iter_mut() {
                ec_apply_isomorphism(pt, &m_sh);
            }
            iso_isogeny_2chain_eval(&e_sh, &t_sh, k + 2, &mut pts).ok_or(E::DualWalk)?
        }
    };
    e_back.normalize_curve_and_a24();

    // the isomorphism from the end of the dual walk to E_e, through the
    // canonical model of both
    let mut e_e = eph.curve.clone();
    e_e.normalize_curve_and_a24();
    let (b_e, _, _) = hinted_basis::<L>(&e_e).ok_or(E::Dlog)?;
    let (can_e, m_e) = canonical_model(&e_e).ok_or(E::Dlog)?;
    let (can_back, m_back) = canonical_model(&e_back).ok_or(E::Dlog)?;
    if !bool::from(can_e.a.ct_equal(&can_back.a)) {
        return Err(E::NotEphemeral);
    }
    let m_e_inv = invert(&m_e);
    for pt in pts.iter_mut() {
        ec_apply_isomorphism(pt, &m_back);
        ec_apply_isomorphism(pt, &m_e_inv);
    }

    // w: the images generate (with 2^(f-k)) the kernel of the second walk
    let imgs = EcBasis::new(pts[0].clone(), pts[1].clone(), pts[2].clone());
    let mat: Mat2x2<N> =
        change_of_basis_matrix_tate::<L, N>(&imgs, &b_e, &mut e_e, f).ok_or(E::Dlog)?;
    let col = (0..2)
        .find(|&c| mat.0[0][c].is_odd() || mat.0[1][c].is_odd())
        .ok_or(E::Dlog)?;
    let (k0, k1) = (mat.0[0][col].mod2exp(k), mat.0[1][col].mod2exp(k));
    if k0.is_even() {
        return Err(E::AboveZero);
    }
    let w = k0.invmod(&two_k).ok_or(E::Dlog)?.mul(&k1).modulo(&two_k);

    Ok(Masked {
        commitment: Commitment {
            curve: e_can,
            basis: b_com,
            ideal: j_ideal,
        },
        w,
        shifted,
        draws,
    })
}

/// The receiver's side: the commitment curve (canonical model) from the
/// ephemeral curve and the walk's scalar. `None` on a curve without a hinted
/// basis or a kernel the chain rejects.
pub fn recompute_commitment<L: HdLevel, const N: usize>(
    a_e: &Fp2<L>,
    w: &Ibz<N>,
    k: u32,
) -> Option<EcCurve<L>> {
    let mut e_e = EcCurve::from_a(a_e)?;
    e_e.normalize_curve_and_a24();
    let (b_e, _, _) = hinted_basis::<L>(&e_e)?;
    let ker = kernel_point(&b_e, &mut e_e, &Ibz::one(), w, k + 2)?;
    iso_isogeny_2chain_from(&e_e, &ker, k + 2)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mp::ShakeRng;
    use crate::sqisign::level1;
    use sqisign_verify::P324_3;
    const N1: usize = crate::precomp::p324_3::IBZ_NLIMBS;

    /// `canonical_model` of the model the chain's formulas produce is the
    /// codomain the chain routine returns.
    #[test]
    fn canonical_model_matches_chain() {
        let params = level1();
        let mut rng = ShakeRng::new(b"canonical", b"tst");
        for _ in 0..4 {
            let eph = ephemeral::<P324_3, N1>(&params, 228, &mut rng).unwrap();
            let b0 = e0_basis_even::<P324_3>();
            let mut e0 = e0_curve::<P324_3>();
            let ker = kernel_point(&b0, &mut e0, &Ibz::<N1>::one(), &eph.x, 230).unwrap();
            let direct = iso_isogeny_2chain_from(&e0, &ker, 230).unwrap();
            let (can, _) = canonical_model(&eph.curve).unwrap();
            assert!(bool::from(can.a.ct_equal(&direct.a)));
            assert!(bool::from(can.j_inv().ct_equal(&eph.curve.j_inv())));
            // and the ideal of the walk converts to that curve
            let (alg, act) = (&params.alg, &params.act);
            let v = Vec2([Ibz::one(), eph.x]);
            let (ix, _) = kernel_dlogs_to_ideal_even(&v, 228, alg, act).unwrap();
            let (_, jx) = ix
                .small_equivalent_coprime(Some(&Ibz::two()), alg, &mut rng)
                .unwrap();
            let (c, _) =
                arbitrary_isogeny_evaluation::<P324_3, N1>(&jx, alg, act, &mut rng).unwrap();
            assert!(bool::from(c.j_inv().ct_equal(&eph.curve.j_inv())));
        }
    }
}
