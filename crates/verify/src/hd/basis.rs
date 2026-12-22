//! The SQIsignHD library's torsion basis from hints (`torsion_basis_2f_from_hint`
//! in its `Theta_dim4` package): `x(P)` is the `hp`-th entry of the
//! non-residue table (or `hp + i` past the table), `x(Q)` the `hq`-th entry of
//! the second table times `α = (−A + √(A² − 4)) / 2`, both cleared of the odd
//! cofactor, then lifted to full points. This convention differs from the
//! round-3 specification's `TorsionBasisFromHint`; it is kept so that the
//! library's Sage verifier is the oracle for the compact format.

use crate::ec::point::ec_mul;
use crate::ec::{EcCurve, EcPoint, JacPoint};
use crate::fp::{Fp2, FpBackend};

use super::params::HdLevel;

/// Whether `x` is the abscissa of a point of the curve: `x^3 + A x^2 + x`
/// is a square. Variable time (the verifier's hints are public).
fn is_on_curve<L: FpBackend>(x: &Fp2<L>, curve: &EcCurve<L>) -> bool {
    x.add(&curve.a).mul(x).add_one().mul(x).is_square_vartime()
}

// The library's square roots: `sqrt_Fp2_det` (the root with an even real
// part, or an even imaginary part when the real part is zero) for the
// basis, the difference point and `α`. The round-3 crate's `Fp2::sqrt`
// returns a different root; the compact format follows the library so the
// hinted basis is the oracle's, point for point.

/// `sqrt_Fp2_det`.
#[inline]
pub(crate) fn sqrt_det<L: FpBackend>(a: &Fp2<L>) -> Fp2<L> {
    a.sqrt_canonical_even()
}

/// The library's `difference_point`: `x(P − Q)` from `x(P)`, `x(Q)` (affine)
/// on `y^2 = x^3 + A x^2 + x`, as a projective `(X : Z)`.
fn hd_difference_point<L: FpBackend>(xp: &Fp2<L>, xq: &Fp2<L>, a: &Fp2<L>) -> EcPoint<L> {
    let zpq = xp.sub(xq);
    let t2 = xp.mul(xq);
    let t3 = t2.sub(&Fp2::one());
    let t0 = zpq.mul(&t3);
    let zpq = zpq.sqr();
    let t0 = t0.sqr();
    let t1 = t2.add(&Fp2::one());
    let t3 = xp.add(xq);
    let t1 = t1.mul(&t3);
    let t2 = t2.mul(a);
    let t2 = t2.add(&t2);
    let t1 = t1.add(&t2);
    let t2 = t1.sqr();
    let t0 = t2.sub(&t0);
    let t0 = sqrt_det(&t0);
    EcPoint::new(t0.add(&t1), zpq)
}

/// The library's `recover_y`: `sqrt_Fp2_det(x (x^2 + A x + 1))`.
fn hd_recover_y<L: FpBackend>(x: &Fp2<L>, a: &Fp2<L>) -> Fp2<L> {
    let y2 = x.sqr().add(&a.mul(x)).add(&Fp2::one()).mul(x);
    sqrt_det(&y2)
}

/// The library's `lift_basis`: `P = (x_P, recover_y(x_P))` and `Q` by
/// Okeya–Sakurai from `x(P)`, `(X : Z)(Q)` and `(X : Z)(P − Q)`.
fn hd_lift_basis<L: FpBackend>(
    xp: &Fp2<L>,
    kq: &EcPoint<L>,
    kpq: &EcPoint<L>,
    a: &Fp2<L>,
) -> (JacPoint<L>, JacPoint<L>) {
    let yp = hd_recover_y(xp, a);
    let p = JacPoint::new(xp.clone(), yp.clone(), Fp2::one());
    let q = hd_lift_q(xp, &yp, kq, kpq, a);
    (p, q)
}

/// The Okeya-Sakurai half of [`hd_lift_basis`]: `Q` as a full point from
/// the affine `P = (x_P, y_P)`, `(X : Z)(Q)` and `(X : Z)(P - Q)`, the sign
/// of `Q` being the one with `P - Q` above the given `x`.
pub(crate) fn hd_lift_q<L: FpBackend>(
    xp: &Fp2<L>,
    yp: &Fp2<L>,
    kq: &EcPoint<L>,
    kpq: &EcPoint<L>,
    a: &Fp2<L>,
) -> JacPoint<L> {
    let v1 = xp.mul(&kq.z);
    let v2 = kq.x.add(&v1);
    let v3 = kq.x.sub(&v1);
    let v3 = v3.sqr();
    let v3 = v3.mul(&kpq.x);
    let v1 = a.add(a);
    let v1 = v1.mul(&kq.z);
    let v2 = v2.add(&v1);
    let v4 = xp.mul(&kq.x);
    let v4 = v4.add(&kq.z);
    let v2 = v2.mul(&v4);
    let v1 = v1.mul(&kq.z);
    let v2 = v2.sub(&v1);
    let v2 = v2.mul(&kpq.z);
    let yq = v3.sub(&v2);
    let v1 = yp.add(yp);
    let v1 = v1.mul(&kq.z);
    let v1 = v1.mul(&kpq.z);
    let xq = kq.x.mul(&v1);
    let zq = kq.z.mul(&v1);
    // (xq : yq : zq) in projective (X : Y : Z) with x = X/Z, y = Y/Z, to
    // Jacobian (X Z : Y Z^2 : Z)
    let zq2 = zq.sqr();
    JacPoint::new(xq.mul(&zq), yq.mul(&zq2), zq)
}

/// Affine `(x, y)` of a Jacobian point (not the identity).
#[inline]
pub fn jac_to_affine<L: FpBackend>(j: &JacPoint<L>) -> (Fp2<L>, Fp2<L>) {
    // one inversion: 1/z, then 1/z^2 and 1/z^3
    let zi = j.z.inv();
    let zi2 = zi.sqr();
    (j.x.mul(&zi2), j.y.mul(&zi2.mul(&zi)))
}

/// The basis of `E_A[2^f]` (`f` the full 2-adic exponent) the hints
/// `(hp, hq)` select, as Jacobian points, exactly as the library's
/// `torsion_basis_2f_from_hint`; `None` on an invalid curve.
pub fn torsion_basis_2f_from_hint<L: FpBackend>(
    curve_a: &Fp2<L>,
    hp: u32,
    hq: u32,
    nqr_table: &[Fp2<L>],
    z_nqr_table: &[Fp2<L>],
    cofactor: &[u64],
    cofactor_bits: usize,
) -> Option<(JacPoint<L>, JacPoint<L>)> {
    let mut curve = EcCurve::from_a(curve_a)?;
    let i = Fp2::<L>::i_element();

    let xp = if (hp as usize) < nqr_table.len() {
        nqr_table[hp as usize].clone()
    } else {
        Fp2::<L>::from_small(hp as u64).add(&i)
    };

    let disc = curve_a.sqr().sub(&Fp2::<L>::from_small(4));
    let alpha = sqrt_det(&disc).sub(curve_a).half();

    let xq_base = if (hq as usize) < z_nqr_table.len() {
        z_nqr_table[hq as usize].clone()
    } else {
        Fp2::<L>::from_small(hq as u64).add(&i)
    };
    let xq = xq_base.mul(&alpha);

    let mut kp = ec_mul(
        &EcPoint::new(xp, Fp2::one()),
        cofactor,
        cofactor_bits,
        &mut curve,
    );
    let mut kq = ec_mul(
        &EcPoint::new(xq, Fp2::one()),
        cofactor,
        cofactor_bits,
        &mut curve,
    );
    kp.normalize();
    kq.normalize();

    let kpq = hd_difference_point(&kp.x, &kq.x, curve_a);
    Some(hd_lift_basis(&kp.x, &kq, &kpq, curve_a))
}

/// The library's canonical hints for a curve: the first table entries that
/// give points on the curve. `None` if no entry does (a crafted curve).
pub fn canonical_hints<L: HdLevel>(curve_a: &Fp2<L>) -> Option<(u32, u32)> {
    let curve = EcCurve::from_a(curve_a)?;
    let nqr = L::nqr_table();
    let z_nqr = L::z_nqr_table();

    let hp = (0..20).find(|&k| is_on_curve(&nqr[k], &curve))? as u32;

    let alpha = sqrt_det(&curve_a.sqr().sub(&Fp2::<L>::from_small(4)))
        .sub(curve_a)
        .half();
    let hq = (0..20).find(|&k| is_on_curve(&z_nqr[k].mul(&alpha), &curve))? as u32;

    Some((hp, hq))
}

/// The outcome of [`hd_torsion_basis_canonical`].
pub enum CanonicalBasis<L: FpBackend> {
    /// The hints are the canonical ones; the basis they select.
    Basis(JacPoint<L>, JacPoint<L>),
    /// The hints are not the canonical ones of the curve (or the
    /// coefficient is that of no curve).
    NonCanonical,
    /// A value that the combined computation divides by vanishes: the
    /// caller falls back on [`canonical_hints`] and [`hd_torsion_basis`].
    Degenerate,
}

/// One point of the basis: the cofactor multiple `(X : Z)` of the table
/// entry `x0`, its affine `x` and a `y` above it (either root), from one
/// combined square root. `Ok(None)`: `x0` is not on the curve. `Err`: a
/// degenerate case.
///
/// With `u = X Z (X^2 + A X Z + Z^2) = y^2 Z^4` and `w = u Z^2`, a square
/// root `s` of `w` and `1/w` give `1/Z = u Z / w` and `y = s / Z^3`; and `w`
/// is a square exactly when the multiple, hence `x0`, is on the curve: the
/// x-only ladder keeps the points of the curve and those of its twist
/// apart.
#[allow(clippy::type_complexity)]
fn lift_cleared<L: FpBackend>(
    x0: Fp2<L>,
    curve_a: &Fp2<L>,
    cofactor: &[u64],
    cofactor_bits: usize,
    curve: &mut EcCurve<L>,
) -> Result<Option<(Fp2<L>, Fp2<L>)>, ()> {
    let k = ec_mul(
        &EcPoint::new(x0, Fp2::one()),
        cofactor,
        cofactor_bits,
        curve,
    );
    let z2 = k.z.sqr();
    let u =
        k.x.sqr()
            .add(&curve_a.mul(&k.x).mul(&k.z))
            .add(&z2)
            .mul(&k.x)
            .mul(&k.z);
    if bool::from(u.ct_is_zero()) {
        return Err(());
    }
    let Some((s, w_inv)) = u.mul(&z2).sqrt_with_inverse() else {
        return Ok(None);
    };
    let z_inv = u.mul(&k.z).mul(&w_inv);
    let x = k.x.mul(&z_inv);
    let y = s.mul(&z_inv.sqr().mul(&z_inv));
    Ok(Some((x, y)))
}

/// [`canonical_hints`] and [`hd_torsion_basis`] in one computation: the
/// basis that the hints `(hp, hq)` select, if they are the canonical hints
/// of the curve. The same points as [`hd_torsion_basis`], `Q` in another
/// representation.
///
/// The table entries before each hint are tested as [`canonical_hints`]
/// tests them. The entry of each hint is tested by the square root that
/// lifts its point ([`lift_cleared`]), which also normalises it, so that
/// neither a Legendre symbol nor an inversion is spent on it. `Q` is
/// lifted directly, and its sign is the library's: with `x(P - Q) = (t1 +
/// t0) / (x_P - x_Q)^2` in the notation of the library's
/// `difference_point`, the library takes for `t0` the root of `t1^2 - ...`
/// with an even real part, and `Q` is the point for which `t0` is that
/// root. No square root is taken for it.
pub fn hd_torsion_basis_canonical<L: HdLevel>(
    curve_a: &Fp2<L>,
    hp: u32,
    hq: u32,
) -> CanonicalBasis<L> {
    let Some(mut curve) = EcCurve::from_a(curve_a) else {
        return CanonicalBasis::NonCanonical;
    };
    let nqr = L::nqr_table();
    let z_nqr = L::z_nqr_table();
    let (hp, hq) = (hp as usize, hq as usize);
    if hp >= nqr.len() || hq >= z_nqr.len() {
        return CanonicalBasis::NonCanonical;
    }
    if (0..hp).any(|k| is_on_curve(&nqr[k], &curve)) {
        return CanonicalBasis::NonCanonical;
    }
    let disc = curve_a.sqr().sub(&Fp2::<L>::from_small(4));
    let alpha = sqrt_det(&disc).sub(curve_a).half();
    if (0..hq).any(|k| is_on_curve(&z_nqr[k].mul(&alpha), &curve)) {
        return CanonicalBasis::NonCanonical;
    }
    let (cof, bits) = L::cofactor();
    let (xp, yp) = match lift_cleared(nqr[hp].clone(), curve_a, &cof, bits, &mut curve) {
        Ok(Some(v)) => v,
        Ok(None) => return CanonicalBasis::NonCanonical,
        Err(()) => return CanonicalBasis::Degenerate,
    };
    let yp = yp.canonical_even_sign();
    let (xq, yq) = match lift_cleared(z_nqr[hq].mul(&alpha), curve_a, &cof, bits, &mut curve) {
        Ok(Some(v)) => v,
        Ok(None) => return CanonicalBasis::NonCanonical,
        Err(()) => return CanonicalBasis::Degenerate,
    };
    // t1 and the square of t0, as in hd_difference_point
    let d = xp.sub(&xq);
    let zpq = d.sqr();
    let pq = xp.mul(&xq);
    let t0_sq = d.mul(&pq.sub(&Fp2::one())).sqr();
    let pqa = pq.mul(curve_a);
    let t1 = pq.add_one().mul(&xp.add(&xq)).add(&pqa.add(&pqa));
    let disc_pq = t1.sqr().sub(&t0_sq);
    // x(P - Q') (x_P - x_Q)^2 for Q' = (x_Q, y_Q), by the addition law
    let v = yp.add(&yq).sqr().sub(&curve_a.add(&xp).add(&xq).mul(&zpq));
    let t0 = v.sub(&t1);
    if bool::from(t0.ct_is_zero()) || !bool::from(t0.sqr().ct_equal(&disc_pq)) {
        return CanonicalBasis::Degenerate;
    }
    let yq = if bool::from(t0.ct_equal(&t0.canonical_even_sign())) {
        yq
    } else {
        yq.neg()
    };
    CanonicalBasis::Basis(
        JacPoint::new(xp, yp, Fp2::one()),
        JacPoint::new(xq, yq, Fp2::one()),
    )
}

/// The hinted basis of `E_A[2^f]` at this level's tables and cofactor.
pub fn hd_torsion_basis<L: HdLevel>(
    curve_a: &Fp2<L>,
    hp: u32,
    hq: u32,
) -> Option<(JacPoint<L>, JacPoint<L>)> {
    let nqr = L::nqr_table();
    let z_nqr = L::z_nqr_table();
    let (cof, bits) = L::cofactor();
    torsion_basis_2f_from_hint(curve_a, hp, hq, &nqr, &z_nqr, &cof, bits)
}
