//! Stage 2 of the compact verification: the challenge isogeny and the
//! rescaled basis of `E_chall` (the library's `recover_chal`).
//!
//! From the hinted basis `(P, Q)` of `E_pk[2^f]`: `B_rpl = 2^(f − λ − r)
//! (P, Q)` of order `2^(λ + r)`, `B_λ = 2^r B_rpl` of order `2^λ`; the
//! challenge isogeny `φ` has kernel `B_λ.P + [c] B_λ.Q` and degree `2^λ`
//! (computed from a generator of order `2^(λ+2)`, whose top four-torsion
//! fixes the codomain's Montgomery model, as the round-3 chain does);
//! `φ(B_rpl)` is lifted to full points, `φP` by the library's root and
//! `φQ` by Okeya-Sakurai from `φP` and `x(φ(P - Q))` (the point the sign
//! test `e(φP, φQ) = e(P, Q)^(2^λ)` selected before SECENG-2428); then
//! `P_resc = φP + [c] φQ`, `Q_resc = 2^λ
//! φQ`, of order `2^r` on `E_chall`, and `w_chall = e(P, Q)^(2^λ)` at
//! `2^(λ + r)`.

use crate::ec::isogeny::iso_isogeny_2chain_eval;
use crate::ec::jacobian::{jac_add, jac_dbl, jac_dbl_ws};
use crate::ec::pairing::weil;
use crate::ec::point::{ec_dbl_iter, ec_dbl_iter_basis, ec_ladder3pt, xdbladd};
use crate::ec::EcPoint;
use crate::ec::{EcBasis, EcCurve, JacPoint};
use crate::fp::{Fp2, FpBackend};

use super::basis::{hd_lift_q, hd_torsion_basis};
use super::params::HdLevel;
use super::profile::{NoProfiler, Profiler};

/// The challenge curve, its rescaled response basis and the pairing value
/// the response recovery divides by.
pub struct ChallengeRecovery<L: FpBackend> {
    pub e_chal: EcCurve<L>,
    pub w_chal: Fp2<L>,
    pub p_chal_resc: JacPoint<L>,
    pub q_chal_resc: JacPoint<L>,
}

/// The library's `sqrt_Fp2` (the FESTA formula: `a1 = a^((p−3)/4)`, `x0 =
/// a1 a`, `α = a1 x0`; `i x0` if `α = −1`, else `(1 + α)^((p−1)/2) x0`),
/// which its `KummerPoint.curve_point` uses to lift the challenge images;
/// a specific root, not the even-normalised one of the basis.
fn festa_sqrt<L: FpBackend>(a: &Fp2<L>) -> Fp2<L> {
    let (e34, e12) = festa_exponents::<L>();
    let a1 = a.pow_vartime(&e34);
    let x0 = a1.mul(a);
    let alpha = a1.mul(&x0);
    let neg_one = Fp2::<L>::one().neg();
    if bool::from(alpha.ct_equal(&neg_one)) {
        Fp2::<L>::i_element().mul(&x0)
    } else {
        Fp2::<L>::one().add(&alpha).pow_vartime(&e12).mul(&x0)
    }
}

/// `((p − 3)/4, (p − 1)/2)` as little-endian limbs, from the prime's bytes.
fn festa_exponents<L: FpBackend>() -> ([u64; 11], [u64; 11]) {
    let bytes = L::prime_le_bytes();
    let mut p = [0u64; 11];
    for (i, b) in bytes.iter().enumerate() {
        p[i / 8] |= (*b as u64) << (8 * (i % 8));
    }
    let sub_small = |mut x: [u64; 11], k: u64| {
        let (d, borrow) = x[0].overflowing_sub(k);
        x[0] = d;
        let mut i = 1;
        let mut b = borrow;
        while b && i < 11 {
            let (d, nb) = x[i].overflowing_sub(1);
            x[i] = d;
            b = nb;
            i += 1;
        }
        x
    };
    let shr = |mut x: [u64; 11], k: u32| {
        for _ in 0..k {
            let mut carry = 0u64;
            for w in x.iter_mut().rev() {
                let next = *w & 1;
                *w = (*w >> 1) | (carry << 63);
                carry = next;
            }
        }
        x
    };
    (shr(sub_small(p, 3), 2), shr(sub_small(p, 1), 1))
}

/// A full point above `x` on `y^2 = x^3 + A x^2 + x`, the library's lift.
pub(crate) fn curve_point_lift<L: FpBackend>(x: &Fp2<L>, a: &Fp2<L>) -> JacPoint<L> {
    let y2 = x.sqr().add(&a.mul(x)).add(&Fp2::one()).mul(x);
    JacPoint::new(x.clone(), festa_sqrt(&y2), Fp2::one())
}

/// `[k] P` on Jacobian points, double-and-add from the top set bit of `k`,
/// variable time (public data). The identity for `k = 0`.
pub(crate) fn jac_scalar_mul<L: FpBackend>(
    p: &JacPoint<L>,
    k: &[u64],
    curve: &EcCurve<L>,
) -> JacPoint<L> {
    let top = match k.iter().rposition(|w| *w != 0) {
        Some(i) => i * 64 + 63 - k[i].leading_zeros() as usize,
        None => return JacPoint::identity(),
    };
    let mut acc = p.clone();
    for i in (0..top).rev() {
        acc = jac_dbl(&acc, curve);
        if (k[i >> 6] >> (i & 63)) & 1 == 1 {
            acc = jac_add(&acc, p, curve);
        }
    }
    acc
}

/// `[2^n] P` on Jacobian points: the chain runs in modified Jacobian
/// coordinates on the short Weierstrass model of the curve (`to_ws`,
/// `jac_dbl_ws`, `from_ws`: 3M + 5S per doubling), the same point as `n`
/// Montgomery-form doublings.
pub(crate) fn jac_dbl_iter<L: FpBackend>(
    p: &JacPoint<L>,
    n: usize,
    curve: &EcCurve<L>,
) -> JacPoint<L> {
    if n == 0 {
        return p.clone();
    }
    let (mut acc, mut t, ao3) = p.to_ws(curve);
    for _ in 0..n {
        let (next, u) = jac_dbl_ws(&acc, &t);
        acc = next;
        t = u;
    }
    JacPoint::from_ws(&acc, &ao3, curve)
}

/// Recover the challenge from the public key and the challenge scalar
/// (`chal` little-endian limbs, `λ` bits).
pub fn recover_challenge<L: HdLevel>(
    a_pk: &Fp2<L>,
    hp: u32,
    hq: u32,
    chal: &[u64],
) -> Option<ChallengeRecovery<L>> {
    recover_challenge_prof::<L, NoProfiler>(a_pk, hp, hq, chal, &mut NoProfiler)
}

/// [`recover_challenge`] with a [`Profiler`]: sub-slots 0 to 5.
pub fn recover_challenge_prof<L: HdLevel, P: Profiler>(
    a_pk: &Fp2<L>,
    hp: u32,
    hq: u32,
    chal: &[u64],
    prof: &mut P,
) -> Option<ChallengeRecovery<L>> {
    let f = L::TWO_ADIC_EXPONENT;
    let rescale1 = (f - L::LAMBDA - L::R) as usize;
    let rescale2 = L::R as usize;
    let pairing_e = f - rescale1 as u32; // λ + r

    let mut e_pk = EcCurve::from_a(a_pk)?;
    e_pk.normalize_a24();

    let t = prof.now();
    let (p_pk, q_pk) = hd_torsion_basis::<L>(a_pk, hp, hq)?;
    prof.sub_add(0, prof.now() - t);
    let t = prof.now();
    let pmq = jac_add(&p_pk, &q_pk.neg(), &e_pk);
    let base = EcBasis::new(p_pk.to_xz(), q_pk.to_xz(), pmq.to_xz());

    let basis_rplamb = ec_dbl_iter_basis(&base, rescale1, &mut e_pk);
    // the kernel generator with the two extra torsion bits the chain uses
    // to fix the codomain's model: order 2^(λ + 2), [4] of it is P_λ + [c] Q_λ
    let basis_lamb2 = ec_dbl_iter_basis(&basis_rplamb, rescale2 - 2, &mut e_pk);

    // The challenge has lambda bits; the ladder walks every bit of the limbs
    // it is given, so only the limbs that hold the challenge are passed.
    let chal_limbs = (L::LAMBDA as usize).div_ceil(64);
    let chal = &chal[..chal_limbs.min(chal.len())];
    let kernel = ec_ladder3pt(
        chal,
        &basis_lamb2.p,
        &basis_lamb2.q,
        &basis_lamb2.pmq,
        &e_pk,
    )?;
    prof.sub_add(1, prof.now() - t);
    let t = prof.now();
    // P, Q and P - Q through the chain: phi(P - Q) = phi P - phi Q lifts phi Q
    // by Okeya-Sakurai from phi P, so no pairing is needed for its sign.
    let mut images = [
        basis_rplamb.p.clone(),
        basis_rplamb.q.clone(),
        basis_rplamb.pmq.clone(),
    ];
    let mut e_chal = iso_isogeny_2chain_eval(&e_pk, &kernel, L::LAMBDA + 2, &mut images)?;
    e_chal.normalize();
    e_chal.normalize_a24();
    prof.sub_add(2, prof.now() - t);
    let t = prof.now();

    let mut xp = images[0].clone();
    xp.normalize();
    let im_p = curve_point_lift(&xp.x, &e_chal.a);
    let im_q = hd_lift_q(&im_p.x, &im_p.y, &images[1], &images[2], &e_chal.a);
    prof.sub_add(3, prof.now() - t);
    let t = prof.now();

    let pair_e0 = weil(
        pairing_e,
        &basis_rplamb.p,
        &basis_rplamb.q,
        &basis_rplamb.pmq,
        &mut e_pk,
    );
    let mut w_chal = pair_e0;
    for _ in 0..L::LAMBDA {
        w_chal = w_chal.sqr();
    }

    prof.sub_add(4, prof.now() - t);
    let t = prof.now();
    let p_chal_resc = jac_add(&im_p, &jac_scalar_mul(&im_q, chal, &e_chal), &e_chal);
    let q_chal_resc = jac_dbl_iter(&im_q, L::LAMBDA as usize, &e_chal);
    prof.sub_add(5, prof.now() - t);

    Some(ChallengeRecovery {
        e_chal,
        w_chal,
        p_chal_resc,
        q_chal_resc,
    })
}

/// The three-point ladder with its whole final state, variable time (public
/// data): for `n` the number of bits of `m` walked, `(x(P + [m] Q),
/// x([2^n] Q), x(P + [m] Q - [2^n] Q))`. The ladder holds `X0 = [2^i] Q`,
/// `X1 = P + [m mod 2^i] Q` and `X2 = X1 - X0` after `i` bits, so the two
/// points it normally discards are the doubled `Q` and the difference that
/// lifts it.
fn ladder3pt_state<L: FpBackend>(
    m: &[u64],
    p: &EcPoint<L>,
    q: &EcPoint<L>,
    pq: &EcPoint<L>,
    e: &EcCurve<L>,
) -> Option<[EcPoint<L>; 3]> {
    if !e.is_a24_computed_and_normalized || !bool::from(e.a24.z.ct_is_one()) {
        return None;
    }
    if bool::from(pq.has_zero_coordinate()) {
        return None;
    }
    let (mut x0, mut x1, mut x2) = (q.clone(), p.clone(), pq.clone());
    for &word in m {
        for i in 0..64 {
            if (word >> i) & 1 == 1 {
                let (n0, n1) = xdbladd(&x0, &x1, &x2, &e.a24, true);
                x0 = n0;
                x1 = n1;
            } else {
                let (n0, n2) = xdbladd(&x0, &x2, &x1, &e.a24, true);
                x0 = n0;
                x2 = n2;
            }
        }
    }
    Some([x1, x0, x2])
}

/// [`recover_challenge_prof`] with less work (lab): the ladder runs on the
/// basis of order `2^(lambda + r)` and its final state gives `x(K)`,
/// `x(2^lambda Q)` and `x(K - 2^lambda Q)` for `K = P + [c] Q`. Their
/// images under the challenge isogeny are `x(P_resc)`, `x(Q_resc)` and
/// `x(P_resc - Q_resc)`: no scalar multiplication and no doubling on
/// `E_chall`, the pairing is taken there at order `2^r`, and only `K` is
/// doubled down to the kernel. The pair `(P_resc, Q_resc)` is that of
/// [`recover_challenge_prof`] up to a common sign (the root that lifts
/// `P_resc`), under which the pairing does not change.
pub fn recover_challenge_light_prof<L: HdLevel, P: Profiler>(
    a_pk: &Fp2<L>,
    hp: u32,
    hq: u32,
    chal: &[u64],
    prof: &mut P,
) -> Option<ChallengeRecovery<L>> {
    recover_challenge_light_with::<L, P>(a_pk, hp, hq, chal, None, prof)
}

/// [`recover_challenge_light_prof`] with the hinted basis of the
/// public-key curve when the caller has it already (from
/// [`hd_torsion_basis_canonical`](crate::hd::basis::hd_torsion_basis_canonical)).
pub(crate) fn recover_challenge_light_with<L: HdLevel, P: Profiler>(
    a_pk: &Fp2<L>,
    hp: u32,
    hq: u32,
    chal: &[u64],
    basis: Option<(JacPoint<L>, JacPoint<L>)>,
    prof: &mut P,
) -> Option<ChallengeRecovery<L>> {
    let f = L::TWO_ADIC_EXPONENT;
    let rescale1 = (f - L::LAMBDA - L::R) as usize;
    // the ladder walks whole limbs: its 2^n is 2^lambda only then
    if L::LAMBDA % 64 != 0 {
        return recover_challenge_prof::<L, P>(a_pk, hp, hq, chal, prof);
    }
    let mut e_pk = EcCurve::from_a(a_pk)?;
    e_pk.normalize_a24();

    let t = prof.now();
    let (p_pk, q_pk) = match basis {
        Some(b) => b,
        None => hd_torsion_basis::<L>(a_pk, hp, hq)?,
    };
    prof.sub_add(0, prof.now() - t);
    let t = prof.now();
    let pmq = jac_add(&p_pk, &q_pk.neg(), &e_pk);
    let base = EcBasis::new(p_pk.to_xz(), q_pk.to_xz(), pmq.to_xz());
    let basis_rplamb = ec_dbl_iter_basis(&base, rescale1, &mut e_pk);
    let chal_limbs = (L::LAMBDA as usize) / 64;
    if chal.len() < chal_limbs {
        return None;
    }
    let chal = &chal[..chal_limbs];
    let mut images = ladder3pt_state(
        chal,
        &basis_rplamb.p,
        &basis_rplamb.q,
        &basis_rplamb.pmq,
        &e_pk,
    )?;
    // order 2^(lambda + 2): [2^(r - 2)] K
    let kernel = ec_dbl_iter(&images[0], L::R as usize - 2, &mut e_pk);
    prof.sub_add(1, prof.now() - t);
    let t = prof.now();
    let mut e_chal = iso_isogeny_2chain_eval(&e_pk, &kernel, L::LAMBDA + 2, &mut images)?;
    e_chal.normalize();
    e_chal.normalize_a24();
    prof.sub_add(2, prof.now() - t);
    let t = prof.now();
    if images.iter().any(|x| bool::from(x.has_zero_coordinate())) {
        return None;
    }
    // P above the first image (X : Z), from one combined square root: with
    // u = X Z (X^2 + A X Z + Z^2) = y^2 Z^4, a root s of u Z^2 and its
    // inverse give 1/Z = u Z / (u Z^2) and y = s / Z^3. The root may be
    // the opposite of the library's (`curve_point_lift`); Q is lifted from
    // P below, so the pair changes by a common sign at most, under which
    // the verdict is the same. Where u Z^2 is no nonzero square, the
    // computation is the earlier one.
    let (ix, iz) = (&images[0].x, &images[0].z);
    let iz2 = iz.sqr();
    let u = ix
        .sqr()
        .add(&e_chal.a.mul(ix).mul(iz))
        .add(&iz2)
        .mul(ix)
        .mul(iz);
    let p_chal_resc = match u.mul(&iz2).sqrt_with_inverse() {
        Some((root, w_inv)) => {
            let z_inv = u.mul(iz).mul(&w_inv);
            JacPoint::new(
                ix.mul(&z_inv),
                root.mul(&z_inv.sqr().mul(&z_inv)),
                Fp2::one(),
            )
        }
        None => {
            let mut xp = images[0].clone();
            xp.normalize();
            curve_point_lift(&xp.x, &e_chal.a)
        }
    };
    let q_chal_resc = hd_lift_q(
        &p_chal_resc.x,
        &p_chal_resc.y,
        &images[1],
        &images[2],
        &e_chal.a,
    );
    prof.sub_add(3, prof.now() - t);
    let t = prof.now();
    let w_chal = weil(L::R, &images[0], &images[1], &images[2], &mut e_chal);
    prof.sub_add(4, prof.now() - t);
    Some(ChallengeRecovery {
        e_chal,
        w_chal,
        p_chal_resc,
        q_chal_resc,
    })
}

#[cfg(test)]
mod tests {
    use super::ladder3pt_state;
    use crate::ec::{EcCurve, EcPoint};
    use crate::{Fp2, P324_3 as P};

    /// The ladder of the lighter recovery refuses what `ec_ladder3pt`
    /// refuses: a difference point with a zero coordinate, and a curve
    /// whose `A24` is not normalised.
    #[test]
    fn ladder_state_refuses_a_zero_coordinate_in_the_difference() {
        let f = |v: u64| Fp2::<P>::from_small(v);
        let point = |x: u64, z: u64| EcPoint::<P> { x: f(x), z: f(z) };
        let mut e = EcCurve::<P>::from_a(&f(6)).unwrap();
        e.normalize_a24();
        let (p, q) = (point(5, 1), point(7, 1));
        assert!(ladder3pt_state(&[3], &p, &q, &point(9, 1), &e).is_some());
        for bad in [point(0, 1), point(9, 0), point(0, 0)] {
            assert!(ladder3pt_state(&[3], &p, &q, &bad, &e).is_none());
        }
        let raw = EcCurve::<P>::from_a(&f(6)).unwrap();
        assert!(ladder3pt_state(&[3], &p, &q, &point(9, 1), &raw).is_none());
    }
}
