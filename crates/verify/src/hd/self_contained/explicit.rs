//! The dimension-4 check on data the caller supplies in full.
//!
//! The compact verifier rebuilds its inputs from a signature: the two
//! curves, a basis of the first curve's `2^r`-torsion with its images, the
//! degree `q`, and then the two squares `a_1^2 + a_2^2 = 2^e - q`, which it
//! finds itself with Cornacchia's algorithm after testing that `2^e - q`
//! is prime. This entry runs the same chain when all of that is given:
//!
//! - two Montgomery curves `E1` and `E2` by their coefficients;
//! - a basis `(R, S)` of `E1[2^r]` and two points `(R', S')` of `E2`, as
//!   affine points, with `r = e/2 + 2`;
//! - a point `T` of `E1` of exact order `2^f`, `f` the level's power of
//!   two, for the image check (the compact verifier takes the point of
//!   that order whose multiple is `R`);
//! - `e` even with `e + 3 <= f`, `q` and `(a_1, a_2)` with `q + a_1^2 +
//!   a_2^2 = 2^e`, `a_1` odd and `a_2` even.
//!
//! It accepts when the chain of `e` steps defined by this data closes and
//! sends `(T, 0, 0, 0)` to `(±a_1 T, ±a_2 T, *, 0)`: the test the compact
//! verifier makes for `(R', S') = (phi R, phi S)` with `phi: E1 -> E2` an
//! isogeny of degree `q`. Nothing is asked of `a_1^2 + a_2^2` beyond the
//! equation: it may be composite, and `a_1` and `a_2` may share a factor.
//! The chain's shape depends on `m = v_2(a_2)`, bounded by
//! [`MAX_GLUING_M`].
//!
//! The checks on the points are those of the compact verifier's
//! reconstruction, made directly: every point on its curve, `[2^r]` of the
//! four basis and image points zero, `e(R, S)` of exact order `2^r` and
//! `e(R', S') = e(R, S)^q` ([`HdExplicitOptions::check_points`]; a caller
//! whose points satisfy them by construction may turn them off).
//!
//! The order of `T` is tested whatever the options. The image condition
//! compares two entries of the chain's endomorphism with `±a_1` and `±a_2`
//! on `T` alone: an entry has degree at most `2^e`, so its difference with
//! `±a_i` has degree below `2^(e+2)`, and vanishes on a point of order
//! `2^f` with `f >= e + 3` only if it is zero. On a point of small order
//! the condition would say little.
//!
//! `(R', S')` and `(-R', -S')` are both accepted, as the data of `phi` and
//! of `-phi`; so is every `T` of that order. So are `([c] R', [c] S')` for
//! `c = 1 + 2^(r-1)`, the other square root of 1 modulo `2^r` up to sign:
//! the chain's kernel is `[4]` of its generators, and the generators for
//! `c` are those of `phi` with `(c a_1, c a_2)`, which satisfy every
//! relation the chain tests modulo `2^r`. The conditions above therefore
//! say that an isogeny of degree `q` exists and agrees with the image
//! points on `E1[2^(r-1)]`; they do not fix the points themselves.
//!
//! [`HdExplicitOptions::bind_images`] fixes them. `F(P, 0, 0, 0)` has third
//! component `±phi(P)`, so with `T` above `±R` and a second point
//! [`HdExplicit::t_s`] of order `2^f` above `±S` the check also requires
//! `[2^(f-r)]` of the third component of `F(T)` and of `F(T_S)` to be
//! `±R'` and `±S'`: one more evaluation of `F`. With the pairing condition
//! of [`HdExplicitOptions::check_points`], which excludes opposite signs,
//! the accepted pairs are then `(phi R, phi S)` and `(-phi R, -phi S)` only.
//!
//! This is a check on an isogeny, not a signature verifier: what binds the
//! data to a message or a key, and what makes its encoding unique, is the
//! caller's.

use super::*;
use crate::ec::pairing::weil;
use crate::hd::challenge::jac_dbl_iter;

/// The largest `e` of [`hd_verify_explicit`]: `r = e/2 + 2` leaves one bit
/// of a [`W`] free, and `q + a_1^2 + a_2^2` fits a [`U6`].
pub const MAX_EXPLICIT_E: u32 = 2 * (super::super::wide::W_BITS - 3);

/// The smallest `e` of [`hd_verify_explicit`].
pub const MIN_EXPLICIT_E: u32 = 16;

/// The inputs of [`hd_verify_explicit`]. Points are affine `[x, y]` on
/// `y^2 = x^3 + A x^2 + x`.
#[derive(Clone, Debug)]
pub struct HdExplicit<L: FpBackend> {
    /// The Montgomery coefficient of `E1`.
    pub a_dom: Fp2<L>,
    /// The Montgomery coefficient of `E2`.
    pub a_cod: Fp2<L>,
    /// The length of the chain: `q + a_1^2 + a_2^2 = 2^e`, `e` even.
    pub e: u32,
    /// The degree.
    pub q: U6,
    /// `(a_1, a_2)`, `a_1` odd and `a_2` even.
    pub squares: [W; 2],
    /// `(R, S)`, a basis of `E1[2^r]` for `r = e/2 + 2`.
    pub basis: [[Fp2<L>; 2]; 2],
    /// `(R', S')` on `E2`.
    pub images: [[Fp2<L>; 2]; 2],
    /// `T` on `E1`, the point of the image check.
    pub t: [Fp2<L>; 2],
    /// `T_S` on `E1`, for [`HdExplicitOptions::bind_images`]: a point of
    /// order `2^f` with `[2^(f-r)] T_S = ±S`, where `T` then has
    /// `[2^(f-r)] T = ±R`. `None` without that option.
    pub t_s: Option<[Fp2<L>; 2]>,
}

/// The options of [`hd_verify_explicit`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct HdExplicitOptions {
    /// The kernel points and the half-chains, as for a compact signature.
    ///
    /// `light` selects the lighter forms of the fixed part, the ones the
    /// compact verifier runs with it: the kernel generators from two
    /// columns, orbit products in the dual steps and x-only ladders in the
    /// image condition. This entry recovers no challenge, so that part of
    /// the option has nothing to act on. The verdict and the report are
    /// the same with and without it, on every input: the paired generators
    /// are negatives taken modulo `2^r`, equal to the default ones exactly
    /// when the four points have order dividing `2^r`, and points of
    /// another order (possible only with
    /// [`HdExplicitOptions::check_points`] off) run the default forms.
    ///
    /// `skip_primality` is not read: this entry tests no degree.
    pub chain: HdVerifyOptions,
    /// Test the orders of the four points and the two pairings. `true` by
    /// default.
    pub check_points: bool,
    /// Compare the third component of the image with `(R', S')`: see the
    /// module. Needs [`HdExplicit::t_s`]. `false` by default, which is the
    /// compact verifier's image condition.
    pub bind_images: bool,
}

impl Default for HdExplicitOptions {
    fn default() -> Self {
        Self {
            chain: HdVerifyOptions::default(),
            check_points: true,
            bind_images: false,
        }
    }
}

/// The affine point on `y^2 = x (x^2 + A x + 1)`, or `None`.
fn affine_point<L: HdLevel>(p: &[Fp2<L>; 2], a: &Fp2<L>) -> Option<JacPoint<L>> {
    let [x, y] = p;
    let rhs = x.sqr().add(&a.mul(x)).add(&Fp2::one()).mul(x);
    bool::from(y.sqr().ct_equal(&rhs)).then(|| JacPoint {
        x: x.clone(),
        y: y.clone(),
        z: Fp2::one(),
    })
}

/// `q + a_1^2 + a_2^2 = 2^e` over the integers, with `a_1, a_2 < 2^(e/2)`
/// and `q < 2^e`, for `e <= MAX_EXPLICIT_E`.
fn norm_equation_holds(e: u32, q: &U6, a1: &W, a2: &W) -> bool {
    let half = e / 2;
    if a1.bits() > half || a2.bits() > half || !q.lt(&U6::pow2(e)) {
        return false;
    }
    // each square is below 2^e and e < 384 - 2: no carry out of a U6
    let sq = |a: &W| {
        let a = U6::from_w(a);
        let wide = a.mul_wide(&a);
        U6(core::array::from_fn(|i| wide[i]))
    };
    q.wrapping_add(&sq(a1)).wrapping_add(&sq(a2)) == U6::pow2(e)
}

/// The setup of the chain from explicit data: the checks of the module,
/// then the assembly the compact verifier ends its own setup with.
fn setup<L: HdLevel>(x: &HdExplicit<L>, opts: &HdExplicitOptions) -> Result<Setup<L>, HdReject> {
    let check_points = opts.check_points;
    let e = x.e;
    if e % 2 != 0 || !(MIN_EXPLICIT_E..=MAX_EXPLICIT_E).contains(&e) {
        return Err(HdReject::MalformedInput);
    }
    let (e1, r) = (e / 2, e / 2 + 2);
    let f = L::TWO_ADIC_EXPONENT;
    if e + 3 > f {
        return Err(HdReject::MalformedInput);
    }
    let [a1, a2] = x.squares;
    if !a1.is_odd() || a2.is_odd() || a2.is_zero() || !norm_equation_holds(e, &x.q, &a1, &a2) {
        return Err(HdReject::NormEquation);
    }
    let m = a2.trailing_zeros() as usize;
    if m > MAX_GLUING_M || m as u32 + 2 > e1 {
        return Err(HdReject::GluingBound);
    }

    let mut e_dom = EcCurve::<L>::from_a(&x.a_dom).ok_or(HdReject::BadCurve)?;
    e_dom.normalize_a24();
    let mut e_cod = EcCurve::<L>::from_a(&x.a_cod).ok_or(HdReject::BadCurve)?;
    e_cod.normalize_a24();
    let on_dom = |p: &[Fp2<L>; 2]| affine_point::<L>(p, &x.a_dom).ok_or(HdReject::MalformedInput);
    let on_cod = |p: &[Fp2<L>; 2]| affine_point::<L>(p, &x.a_cod).ok_or(HdReject::MalformedInput);
    let (rd, sd, t) = (on_dom(&x.basis[0])?, on_dom(&x.basis[1])?, on_dom(&x.t)?);
    let (rc, sc) = (on_cod(&x.images[0])?, on_cod(&x.images[1])?);
    let q4 = x.q.low_w();

    // T of exact order 2^f, whatever the options: see the module
    let top = jac_dbl_iter(&t, f as usize - 1, &e_dom);
    if bool::from(top.z.ct_is_zero()) || !bool::from(jac_dbl(&top, &e_dom).z.ct_is_zero()) {
        return Err(HdReject::MalformedInput);
    }

    if check_points {
        for (p, curve) in [(&rd, &e_dom), (&sd, &e_dom), (&rc, &e_cod), (&sc, &e_cod)] {
            let top = jac_dbl_iter(p, r as usize, curve);
            if !bool::from(top.z.ct_is_zero()) {
                return Err(HdReject::ResponseRecovery);
            }
        }
        // e(R, S) of exact order 2^r, and e(R', S') = e(R, S)^q, which
        // makes (R', S') a basis of E2[2^r] as well
        let diff = jac_add(&rd, &sd.neg(), &e_dom).to_xz();
        let w_dom = weil(r, &rd.to_xz(), &sd.to_xz(), &diff, &mut e_dom);
        let mut w = w_dom.clone();
        for _ in 0..r - 1 {
            w = w.sqr();
        }
        if !bool::from(w.ct_equal(&Fp2::<L>::one().neg())) {
            return Err(HdReject::PairingOrder);
        }
        let diff = jac_add(&rc, &sc.neg(), &e_cod).to_xz();
        let w_cod = weil(r, &rc.to_xz(), &sc.to_xz(), &diff, &mut e_cod);
        let qb = (q4 & W::mask(r)).to_le_bytes();
        let ql: [u64; crate::hd::wide::W_LIMBS] =
            core::array::from_fn(|i| u64::from_le_bytes(qb[8 * i..8 * i + 8].try_into().unwrap()));
        if !bool::from(w_cod.ct_equal(&w_dom.pow_vartime(&ql))) {
            return Err(HdReject::ResponseRecovery);
        }
    }

    // T and T_S of order 2^f above ±R and ±S, for the comparison of the
    // third component
    let bound = if opts.bind_images {
        let t_s = on_dom(x.t_s.as_ref().ok_or(HdReject::MalformedInput)?)?;
        let shift = (f - r) as usize;
        let above = |t: &JacPoint<L>, p: &JacPoint<L>| {
            let low = jac_dbl_iter(t, shift, &e_dom);
            // order 2^r exactly, which with the x-coordinate of a point of
            // that order is ±p of that order
            let top = jac_dbl_iter(&low, r as usize - 1, &e_dom);
            !bool::from(top.z.ct_is_zero())
                && bool::from(jac_dbl(&top, &e_dom).z.ct_is_zero())
                && same_x(&low, p)
        };
        if !above(&t, &rd) || !above(&t_s, &sd) {
            return Err(HdReject::MalformedInput);
        }
        Some(BoundImages {
            t_s,
            images: [rc.clone(), sc.clone()],
            shift,
        })
    } else {
        None
    };

    let mut s = assemble_setup(e_dom, e_cod, t, [&rd, &sd, &rc, &sc], q4, a1, a2, r, e1)?;
    s.bound = bound;
    s.light = opts.chain.light && (check_points || tables_end_at_identity(&s, r));
    Ok(s)
}

/// Whether `[2^r]` of each of the four points is the identity, read from
/// the last entry of their doubling chains. The lighter kernel generators
/// take the third and fourth from the first and second by a negation
/// modulo `2^r`, which is the default computation exactly for such points;
/// [`HdExplicitOptions::check_points`] tests the same thing before the
/// chains exist.
fn tables_end_at_identity<L: HdLevel>(s: &Setup<L>, r: u32) -> bool {
    s.tables.iter().all(|t| {
        t.pts
            .get(r as usize)
            .is_some_and(|top| bool::from(top.z.ct_is_zero()))
    })
}

/// Whether two points with `z != 0` have the same affine `x`.
fn same_x<L: HdLevel>(a: &JacPoint<L>, b: &JacPoint<L>) -> bool {
    if bool::from(a.z.ct_is_zero()) || bool::from(b.z.ct_is_zero()) {
        return false;
    }
    bool::from(a.x.mul(&b.z.sqr()).ct_equal(&b.x.mul(&a.z.sqr())))
}

/// The dimension-4 check on explicit data: see the module. The report is
/// that of [`hd_verify_with`].
pub fn hd_verify_explicit<L: HdLevel>(
    x: &HdExplicit<L>,
    opts: &HdExplicitOptions,
) -> (Result<(), HdReject>, HdVerifyReport) {
    let s = match setup(x, opts) {
        Ok(s) => s,
        Err(e) => return (Err(e), HdVerifyReport::default()),
    };
    self_derived_check(&s, &opts.chain, &mut NoProfiler)
}

/// The inputs of [`hd_verify_explicit`] that a compact signature stands
/// for: the commitment and challenge curves, the basis and the images its
/// verifier rebuilds, its `q` and the two squares its verifier finds.
/// `None` where the compact verifier rejects before its chain.
pub fn explicit_from_compact<L: HdLevel>(sig: &HdSignature<L>) -> Option<HdExplicit<L>> {
    use crate::hd::basis::jac_to_affine;
    use crate::hd::challenge::recover_challenge;
    use crate::hd::response::recover_response;
    let chal = recover_challenge::<L>(&sig.a_pk, sig.hint_pk_p, sig.hint_pk_q, sig.chal_limbs)?;
    let rsp = recover_response::<L>(
        &chal,
        &sig.a_com,
        sig.hint_com_p,
        sig.hint_com_q,
        ResponseScalars {
            a: sig.resp_a,
            b: sig.resp_b,
            c_or_d: sig.resp_c_or_d,
            q: sig.q.low_w(),
        },
    )?;
    let (a1, a2) = norm_equation_2f_minus_q(L::E_EMBED, &sig.q)?;
    let mut e_chal = chal.e_chal.clone();
    e_chal.normalize();
    let affine = |p: &JacPoint<L>| {
        let (x, y) = jac_to_affine(p);
        [x, y]
    };
    Some(HdExplicit {
        a_dom: sig.a_com.clone(),
        a_cod: e_chal.a.clone(),
        e: L::E_EMBED,
        q: sig.q,
        squares: [a1.low_w(), a2.low_w()],
        basis: [affine(&rsp.r_com), affine(&rsp.s_com)],
        images: [affine(&rsp.phi_rsp_r_com), affine(&rsp.phi_rsp_s_com)],
        t: affine(&rsp.p_com),
        t_s: None,
    })
}
