//! The compact verifier, end to end and self-contained: from the public
//! key, the commitment curve, the hints, the challenge scalar and the
//! response scalars to accept or reject, with no data beyond the
//! signature's.
//!
//! 1. the challenge isogeny and the rescaled basis of `E_chall`
//!    ([`recover_challenge`]) and the response images
//!    ([`recover_response`]);
//! 2. the norm equation `2^e − q = a_1^2 + a_2^2` ([`norm_equation_2f_minus_q`])
//!    and `m = v_2(a_2)`;
//! 3. the canonical four-torsion, the product theta null point, the starting
//!    symplectic matrices ([`starting_two_symplectic_matrices`]) and the
//!    gluing changes of basis;
//! 4. the two gluing chains ([`KaniGluingChainHalf`]) and the optimal-strategy
//!    chains ([`run_strategy_chain`]) on each half;
//! 5. the projective middle-codomain match ([`middle_codomain_matches`]) and
//!    the paper's image condition on `(P_com, 0, 0, 0)`.
//!
//! Level I parameters come from [`HdLevel`]; the layer is the round-2
//! compact verifier made generic over the prime.

use alloc::vec::Vec;

use crate::ec::jacobian::{jac_add, jac_dbl};
use crate::ec::pairing::{fp2_dlog_2e, weil};
use crate::ec::{EcCurve, JacPoint, MAX_ORDER_WORDS};
use crate::fp::{Fp2, FpBackend};

use super::params::HdLevel;
use super::uint::U6;
use super::wide::W;

use crate::hd::arith::{hadamard, pointwise_square};
use crate::hd::basis::{canonical_hints, CanonicalBasis};
use crate::hd::canonical::make_canonical;
use crate::hd::chain::middle_codomain_matches;
use crate::hd::challenge::{jac_dbl_iter, recover_challenge_light_with, recover_challenge_prof};
use crate::hd::field::inv_checked;
use crate::hd::gluing_chain::{
    jac_mul_w, point_matrix_product_k_fixed, point_matrix_product_k_fixed_paired, FixedBase,
    KaniGluingChainHalf, TuplePoint4,
};
use crate::hd::goodness::is_good_degree;
use crate::hd::hd_verify::HdReject;
use crate::hd::isogeny::apply_plain_image_checked;
use crate::hd::kani::{
    gluing_bc_dim4_f1, gluing_bc_dim4_f2, norm_equation_2f_minus_q, starting_symplectic_matrix_f1,
    starting_two_symplectic_matrices,
};
use crate::hd::point::ThetaPointDim4;
use crate::hd::product_theta::{product_theta_dim2, ThetaStructureDim1};
use crate::hd::profile::{
    CycleProfiler, NoProfiler, ProfileRecord, Profiler, SLOTS, SLOT_BASIS, SLOT_COMPARE,
    SLOT_GLUING, SLOT_IMAGE, SLOT_SETUP, SUB_SLOTS,
};
use crate::hd::response::{recover_response_with, ResponseError, ResponseScalars};
use crate::hd::strategy::{run_strategy_chain_prof, StrategyChain};
use crate::hd::structure::ThetaStructureDim4;
use crate::hd::two_point::{
    run_strategy_chain_two_point_checked_prof, run_strategy_chain_two_point_prof,
};
use crate::hd::zero_trace;

/// Upper bound on `m = v_2(a_2)` accepted by [`build_setup`]: the gluing base
/// change reduces values mod `2^(m+2)` and multiplies them as `i128`, with
/// the largest products about `2^(3m+5)`; `m ≤ 40` keeps them in range, and
/// stays far below the `r − 3` cap the half-chain step counts need. A
/// legitimate response has a tiny `m` (`v_2` of a random even number), so
/// this rejects only a crafted `q`.
pub const MAX_GLUING_M: usize = 40;

/// How many kernel points the plain chain of each half-chain carries from
/// the gluing codomain on (SECENG-2421).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum KernelPoints {
    /// The four generators `g0` to `g3`, as before the two-point variant
    /// existed: the default, and the path [`hd_verify`] runs.
    #[default]
    Four,
    /// `g0` and `g1` only, with `g2` and `g3` formed by the permutation
    /// [`PI`](crate::hd::two_point::PI) at every step, after a check at the
    /// gluing: the gluing images of `g2` and `g3` are compared projectively
    /// with `PI` of those of `g0` and `g1`, and a half-chain whose images do
    /// not match runs with four points (reported by
    /// [`HdVerifyReport::fell_back`]).
    TwoWithImageCheck,
    /// `g0` and `g1` only, with `g2` and `g3` formed by `PI` at every step,
    /// without the check at the gluing.
    TwoWithoutImageCheck,
}

/// The options of [`hd_verify_with`]. The default is the four-point
/// verifier.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct HdVerifyOptions {
    /// The kernel points carried after the gluing.
    pub kernel_points: KernelPoints,
    /// The half-chains computed.
    pub half_chains: HalfChains,
    /// The lighter forms of the computations outside the chain: the
    /// challenge recovery from the ladder's final state, the kernel
    /// generators from two of them, x-only ladders and orbit constants in
    /// the image check. The accepted set does not change: `(P, Q)` on the
    /// challenge curve is determined up to a common sign, under which the
    /// verdict is the same. `false` is the verifier as first measured.
    /// [`explicit::hd_verify_explicit`] reads it for the forms that apply
    /// there.
    pub light: bool,
    /// Leave the primality of `2^e - q` to the signer: the verifier keeps
    /// `q < 2^e` and `2^e - q = 1 mod 4`, and Cornacchia's algorithm checks
    /// `a1^2 + a2^2 = 2^e - q` on its output. Beyond what the verifier with
    /// the test accepts, this accepts only signatures with a composite
    /// `2^e - q` on which Cornacchia's algorithm still succeeds.
    pub skip_primality: bool,
}

/// What the verifier does with the image of `(P_com, 0, 0, 0)` once the
/// middle test has passed.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ImageRule {
    /// Compare its first two components with `a1 P_com` and `a2 P_com`: the
    /// compact format.
    Check,
    /// Do not compute it: the fast verifier of the aggressive format.
    Skip,
    /// Recover from it the integers `(b1, b2)` of the response and compare:
    /// the strict verifier of the aggressive format.
    Recover,
}

/// How many half-chains the verifier computes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum HalfChains {
    /// `F1` and `F2_dual`, compared in the middle: the default.
    #[default]
    Two,
    /// `F1` only. The second half-chain is the first one read in another
    /// theta structure, so the middle comparison becomes a test on the one
    /// middle null point and `F2` is evaluated with the data of `F1` (see
    /// [`VARPI`]). The report's second fall-back flag is `false`.
    One,
}

/// What [`hd_verify_with`] reports beside the verdict.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct HdVerifyReport {
    /// Per half-chain (`F1`, then `F2_dual`): `true` when the half ran with
    /// four points because the check of [`KernelPoints::TwoWithImageCheck`]
    /// failed. Both `false` in the other modes, and for a signature rejected
    /// before its half-chains.
    pub fell_back: [bool; 2],
}

/// The codomain null points of both half-chains, from [`hd_codomains`].
#[derive(Clone, Debug)]
pub struct HdCodomains<L: FpBackend> {
    /// The gluing codomain of `F1` and of `F2_dual`.
    pub gluing: [ThetaPointDim4<L>; 2],
    /// The plain steps' codomains of `F1` and of `F2_dual`, in chain order.
    pub plain: [Vec<ThetaPointDim4<L>>; 2],
    /// The gluing images of the four full-order generators `g0` to `g3` of
    /// `F1` and of `F2_dual`: the points the plain chains start from.
    pub gluing_images: [[ThetaPointDim4<L>; 4]; 2],
    /// As in [`HdVerifyReport`].
    pub fell_back: [bool; 2],
}

/// Signature-derived inputs to [`hd_verify`] (everything comes from the wire
/// signature + recovered public-key/commitment curves; no oracle data).
/// A parsed compact signature with its public key: what [`hd_verify`]
/// consumes. `chal_limbs` is the recomputed challenge, `λ` bits.
pub struct HdSignature<'a, L: FpBackend> {
    /// Public-key curve Montgomery `A` (stage 1).
    pub a_pk: Fp2<L>,
    /// Commitment curve Montgomery `A` (stage 1).
    pub a_com: Fp2<L>,
    /// Public-key `2^f`-torsion basis hints.
    pub hint_pk_p: u32,
    pub hint_pk_q: u32,
    /// Commitment `2^f`-torsion basis hints.
    pub hint_com_p: u32,
    pub hint_com_q: u32,
    /// The signed message.
    /// The signature's challenge, little-endian limbs (≥ `hd_challenge_len` bytes).
    pub chal_limbs: &'a [u64],
    /// The signature's challenge as little-endian bytes (for the binding check).
    /// Response scalars `(a, b, c_or_d)`.
    pub resp_a: W,
    pub resp_b: W,
    pub resp_c_or_d: W,
    /// The response degree, `q < 2^e`.
    pub q: U6,
}

// small helpers (mirroring the validated tests)

fn m0_from_canon(mt: &[[u8; 2]; 2], mu: &[[u8; 2]; 2]) -> [[u8; 4]; 4] {
    [
        [mt[0][0], 0, mt[1][0], 0],
        [0, mu[0][0], 0, mu[1][0]],
        [mt[0][1], 0, mt[1][1], 0],
        [0, mu[0][1], 0, mu[1][1]],
    ]
}

/// The dimension-1 null point from a point of order 4; `None` for a point
/// with `z = 0`, which has no affine `x` (its inverse would be taken of
/// zero).
fn dim1_null<L: HdLevel>(u1: &JacPoint<L>) -> Option<[Fp2<L>; 2]> {
    if bool::from(u1.z.ct_is_zero()) {
        return None;
    }
    // the affine x alone: one inversion
    let x = u1.x.mul(&u1.z.sqr().inv());
    Some(
        ThetaStructureDim1::<L>::from_torsion(&x, &Fp2::<L>::one())
            .null()
            .clone(),
    )
}

// Low 128 bits of a `U256`. Byte-oriented so it does not depend on the
// `crypto-bigint` word size (u64 on 64-bit, u32 on 32-bit/`no_std` targets).

/// The self-derived gluing-chain inputs (all completion-independent).
struct Setup<L: FpBackend> {
    e_com: EcCurve<L>,
    e_chal: EcCurve<L>,
    points_m: [JacPoint<L>; 4],
    /// The full `2^e`-torsion commitment basis point `P_com` (stage-6 input `T`).
    p_com: JacPoint<L>,
    /// `lambda = q^-1 mod 2^r`.
    lambda: W,
    /// The doubling chains of `R_com`, `S_com`, `phi R` and `phi S`, the
    /// base points of the kernel generators, computed once.
    tables: [FixedBase<L>; 4],
    zero12: [Fp2<L>; 4],
    m0: [[u8; 4]; 4],
    e4: Fp2<L>,
    a1: W,
    a2: W,
    q4: W,
    m: usize,
    /// `r`, the torsion of the half-chains: `L::R` for a compact signature,
    /// `e/2 + 2` for the caller's `e` on the explicit path.
    r: u32,
    /// The length of the first half-chain: `L::E1`, or `e/2`.
    e1: u32,
    /// The image points the third component of `F` is compared with: the
    /// explicit path's option, `None` elsewhere.
    bound: Option<BoundImages<L>>,
    /// `S_com = 2^(f - r) Q_com` and `e(R_com, S_com)`, for the strict
    /// verifier of the aggressive format: set on the compact path, `None`
    /// elsewhere.
    strict: Option<(JacPoint<L>, Fp2<L>)>,
    /// The lighter forms of the setup computations (lab).
    light: bool,
}

/// The data of the comparison of `F`'s third component with the image
/// points `(R', S')`: see [`bound_images_match`].
struct BoundImages<L: FpBackend> {
    /// A point of `E1` of order `2^f` above `±S`.
    t_s: JacPoint<L>,
    /// `(R', S')` on `E2`.
    images: [JacPoint<L>; 2],
    /// `f - r`: the doublings from order `2^f` to order `2^r`.
    shift: usize,
}

/// `B_Kpp = kernel_basis(M, e1, R_com, S_com, φR, lamb·φS)` (modulus `2^(e1+2)=2^70`).
fn b_kpp<L: HdLevel>(s: &Setup<L>, m_full: &[[W; 8]; 8]) -> [TuplePoint4<L>; 4] {
    let mask = W::mask(s.r);
    if s.light {
        return point_matrix_product_k_fixed_paired(
            m_full, &s.tables, s.lambda, mask, &s.e_com, &s.e_chal,
        );
    }
    point_matrix_product_k_fixed(m_full, &s.tables, s.lambda, mask, &s.e_com, &s.e_chal)
}

/// One self-derived half-chain: the gluing chain plus the optimal-strategy plain
/// chain (kernels + codomains). Returns `None` if any step is uncomputable.
/// The third value is `true` when `kernel_points` was
/// [`KernelPoints::TwoWithImageCheck`] and the half ran with four points.
fn run_half<L: HdLevel, P: Profiler>(
    s: &Setup<L>,
    m_full: &[[W; 8]; 8],
    m_glue: &[[i64; 8]; 8],
    dual: bool,
    kernel_points: KernelPoints,
    prof: &mut P,
) -> Option<(KaniGluingChainHalf<L>, StrategyChain<L>, bool)> {
    let chain = KaniGluingChainHalf::new_prof(
        &s.points_m,
        &s.zero12,
        &s.m0,
        &s.e4,
        s.a1,
        s.a2,
        s.q4,
        s.m,
        m_full,
        m_glue,
        dual,
        &s.e_com,
        &s.e_chal,
        prof,
    )?;
    let t0 = prof.now();
    let basis = b_kpp(s, m_full);
    let tb = prof.now();
    prof.sub_add(14, tb - t0);
    let start = ThetaStructureDim4::<L>::new(chain.codomain_null().clone());
    let n_plain = (s.e1 - s.m as u32 - 1) as usize;
    let t1 = prof.now();
    prof.sub_add(15, t1 - tb);
    prof.add(SLOT_SETUP, t1 - t0);
    match kernel_points {
        KernelPoints::Four => {
            let post: [ThetaPointDim4<L>; 4] = chain.evaluate4(&basis)?;
            prof.add(SLOT_GLUING, prof.now() - t1);
            let sc = run_strategy_chain_prof(&start, &post, n_plain, prof)?;
            Some((chain, sc, false))
        }
        KernelPoints::TwoWithImageCheck => {
            let post: [ThetaPointDim4<L>; 4] = chain.evaluate4(&basis)?;
            prof.add(SLOT_GLUING, prof.now() - t1);
            let (sc, fell_back) =
                run_strategy_chain_two_point_checked_prof(&start, &post, n_plain, prof)?;
            Some((chain, sc, fell_back))
        }
        KernelPoints::TwoWithoutImageCheck => {
            let pair = [chain.evaluate(&basis[0])?, chain.evaluate(&basis[1])?];
            prof.add(SLOT_GLUING, prof.now() - t1);
            let sc = run_strategy_chain_two_point_prof(&start, &pair, n_plain, prof)?;
            Some((chain, sc, false))
        }
    }
}

/// Projective equality of the affine `x`-coordinates of two Jacobian points
/// (`x(A) = x(B) ⟺ A = ±B`): `A.x·B.z² = B.x·A.z²`, for two affine points.
/// `false` when either has `z = 0`: the identity has no affine `x`, and for
/// the triple `(0, y, 0)` the cross-multiplication would hold against every
/// point.
fn x_eq<L: HdLevel>(a: &JacPoint<L>, b: &JacPoint<L>) -> bool {
    let zero = |c: &Fp2<L>| bool::from(c.ct_is_zero());
    zero_trace::flag(zero_trace::XEQ_LEFT_Z0, zero(&a.z));
    zero_trace::flag(zero_trace::XEQ_LEFT_00, zero(&a.z) && zero(&a.x));
    zero_trace::flag(zero_trace::XEQ_RIGHT_Z0, zero(&b.z));
    zero_trace::flag(zero_trace::XEQ_RIGHT_00, zero(&b.z) && zero(&b.x));
    if zero(&a.z) || zero(&b.z) {
        return false;
    }
    let (az2, bz2) = (a.z.sqr(), b.z.sqr());
    bool::from(a.x.mul(&bz2).ct_equal(&b.x.mul(&az2)))
}

/// Evaluate a dim-4 theta point on `C1 = Hadamard(C2)` through `F2 =
/// F2_dual.dual()`: the dim-4 dual plain steps (reverse order, each
/// `precomp = inv(C_{i-1})`, `hadamard=true`) then the splitting (dual gluing).
///
/// `weights[k]`, where present, is the inverse of the domain null point of
/// plain step `k` up to a scalar, as the chain computed it for its
/// doublings; it is used in place of a second computation. With `xonly`
/// the components come back as `x`-only triples (`splitting_eval_with`).
fn eval_f2_dual<L: HdLevel>(
    chain2: &KaniGluingChainHalf<L>,
    codomains2: &[ThetaPointDim4<L>],
    y: &ThetaPointDim4<L>,
    light: bool,
    weights: Option<&[Option<[Fp2<L>; 16]>]>,
    xonly: bool,
) -> Option<TuplePoint4<L>> {
    let n = codomains2.len() + 1; // total F2_dual dim-4 steps (1 gluing + n-1 plain)
    let mut coords: [Fp2<L>; 16] = y.coords().clone();
    for i in (1..n).rev() {
        // Dual of forward step i (C_{i-1} → C_i); precomp = inv(C_{i-1}).
        let k = i - 1;
        let cprev = if k == 0 {
            chain2.codomain_null().coords()
        } else {
            codomains2[k - 1].coords()
        };
        if cprev.iter().any(|x| bool::from(x.ct_is_zero())) {
            return None;
        }
        // The dual-step weights as products of the other coordinates of the
        // codomain null (1/C up to a common scalar), no inversion.
        let inv: [Fp2<L>; 16] = match weights.and_then(|w| w.get(k)).and_then(|w| w.as_ref()) {
            Some(w) => w.clone(),
            None => light
                .then(|| crate::hd::field::products_of_others_pi(cprev))
                .flatten()
                .unwrap_or_else(|| crate::hd::field::products_of_others(cprev)),
        };
        let hs = hadamard(&pointwise_square(&coords));
        let prod: [Fp2<L>; 16] = core::array::from_fn(|t| hs[t].mul(&inv[t]));
        coords = hadamard(&prod); // hadamard = true
        zero_trace::vector(zero_trace::D4_DUAL_PLAIN, &coords);
    }
    chain2.splitting_eval_with(&ThetaPointDim4::new(coords), xonly)
}

/// `F(t, 0, 0, 0)` for a point `t` of `E_com` through `F = F2 ∘ F1`, up
/// to the sign of each component.
fn two_half_image_of<L: HdLevel>(
    t: &JacPoint<L>,
    chain1: &KaniGluingChainHalf<L>,
    sc1: &StrategyChain<L>,
    chain2: &KaniGluingChainHalf<L>,
    sc2: &StrategyChain<L>,
    light: bool,
) -> Option<TuplePoint4<L>> {
    let id = JacPoint::<L>::identity();
    let t4 = TuplePoint4::new(t.clone(), id.clone(), id.clone(), id);

    // F1: gluing chain, then the plain (2,2,2,2) steps. The strategy loop
    // already built each isogeny; reuse its stored image precomputation `1/O`
    // (`apply_plain_image`) instead of rebuilding the isogenies via from_kernel.
    let mut pt = chain1.evaluate(&t4)?;
    for inv in &sc1.image_precomp {
        pt = apply_plain_image_checked(inv, &pt)?;
    }
    // F2 = F2_dual.dual(): pt is on C1 = Hadamard(C2).
    eval_f2_dual(chain2, &sc2.codomains, &pt, light, None, false)
}

/// The image condition `F(T) = (±i1·P_com, ±i2·P_com, *, 0_{E_chal})` for
/// two integers below `2^r`; `xonly` computes their multiples of `P_com`
/// with x-only ladders.
fn image_has_integers<L: HdLevel>(
    s: &Setup<L>,
    ft: &TuplePoint4<L>,
    i1: &W,
    i2: &W,
    xonly: bool,
) -> bool {
    let (a1p, a2p) = if xonly {
        // The image condition compares x-coordinates only: x-only ladders,
        // returned as Jacobian triples (X Z : 1 : Z) with the same affine x.
        let mut e = s.e_com.clone();
        let base = s.p_com.to_xz();
        let lift = |k: &W, e: &mut EcCurve<L>| {
            let p = crate::ec::point::ec_mul(&base, &k.0, s.r as usize, e);
            JacPoint::new(p.x.mul(&p.z), Fp2::<L>::one(), p.z)
        };
        (lift(i1, &mut e), lift(i2, &mut e))
    } else {
        (
            jac_mul_w(&s.p_com, i1, &s.e_com),
            jac_mul_w(&s.p_com, i2, &s.e_com),
        )
    };
    image_matches(ft, &a1p, &a2p)
}

/// The integers of the strict verifier of the aggressive format, from the
/// image `F(T)` of `T = (P_com, 0, 0, 0)` and the label `c = s.a2`.
///
/// An honest image is `(±b1·P_com, ±b2·P_com, *, 0)` with `b1` odd,
/// `b1² + b2² < 2^e` and `b2 ≡ ±c·b1 (mod 2^(r−1))`. So `b1` is read modulo
/// `2^r`, up to its sign, from one pairing: with `R = 2^(f−r) P_com` and
/// `S = 2^(f−r) Q_com`, `e(2^(f−r) F(T)_0, S) = e(R, S)^(±b1)`. Both
/// integers are below `2^(r−2)` in absolute value, so the residues fix them;
/// the image condition is then tested with them, at the full order `2^f`.
/// `None` when no such integers exist, and on a setup without `S` and the
/// pairing (any path but the compact one).
fn recover_integers<L: HdLevel>(s: &Setup<L>, ft: &TuplePoint4<L>, xonly: bool) -> Option<(W, W)> {
    let r = L::R;
    let (s_com, w_com) = s.strict.as_ref()?;
    let zero = |c: &Fp2<L>| bool::from(c.ct_is_zero());
    let mut e_com = s.e_com.clone();
    let t = jac_dbl_iter(&ft.c[0], (L::TWO_ADIC_EXPONENT - r) as usize, &e_com);
    if zero(&t.z) {
        return None;
    }
    let diff = jac_add(&t, &s_com.neg(), &e_com);
    if zero(&diff.z) {
        return None;
    }
    let w = weil(r, &t.to_xz(), &s_com.to_xz(), &diff.to_xz(), &mut e_com);
    let w_com_inv = inv_checked(w_com)?;
    let mut scal = [0u64; MAX_ORDER_WORDS];
    fp2_dlog_2e(&mut scal[..L::ORDER_WORDS], &w, &w_com_inv, r)?;
    let mask = W::mask(r);
    let x = W::from_limbs(&scal[..L::ORDER_WORDS]) & mask;
    // the representatives of least absolute value, made nonnegative
    let b1 = if x.bit(r as usize - 1) {
        x.wrapping_neg() & mask
    } else {
        x
    };
    if !b1.is_odd() {
        return None;
    }
    let half = W::mask(r - 1);
    let y = s.a2.wrapping_mul(b1) & half;
    let b2 = if y.bit(r as usize - 2) {
        y.wrapping_neg() & half
    } else {
        y
    };
    // b1² + b2² < 2^e
    let (u1, u2) = (U6::from_w(&b1), U6::from_w(&b2));
    let n = u1.wrapping_mul(&u1).wrapping_add(&u2.wrapping_mul(&u2));
    if b1.bits() > r - 2 || b2.bits() > r - 2 || n.bits() > L::E_EMBED {
        return None;
    }
    image_has_integers(s, ft, &b1, &b2, xonly).then_some((b1, b2))
}

/// The last test of a verifier, after the middle test: what `rule` asks of
/// the image `ft` of `(P_com, 0, 0, 0)` (`None` when it could not be
/// computed; not read under [`ImageRule::Skip`]). `Ok(Some(b1, b2))` for
/// [`ImageRule::Recover`].
fn apply_image_rule<L: HdLevel>(
    s: &Setup<L>,
    rule: ImageRule,
    ft: Option<&TuplePoint4<L>>,
    xonly: bool,
) -> Result<Option<(W, W)>, HdReject> {
    match rule {
        ImageRule::Skip => Ok(None),
        ImageRule::Check => match ft {
            Some(ft) if image_has_integers(s, ft, &s.a1, &s.a2, xonly) => Ok(None),
            _ => Err(HdReject::HdImageMismatch),
        },
        ImageRule::Recover => ft
            .and_then(|ft| recover_integers(s, ft, xonly))
            .map(Some)
            .ok_or(HdReject::HdImageMismatch),
    }
}

/// After [`apply_image_rule`]: the bound image points, where the setup
/// carries them (the explicit path, which runs under [`ImageRule::Check`]
/// and so has the image `ft`).
fn then_bound_images<L: HdLevel>(
    s: &Setup<L>,
    verdict: Result<Option<(W, W)>, HdReject>,
    ft: Option<&TuplePoint4<L>>,
    image_of: impl Fn(&JacPoint<L>) -> Option<TuplePoint4<L>>,
) -> Result<Option<(W, W)>, HdReject> {
    let found = verdict?;
    if s.bound.is_none() {
        return Ok(found);
    }
    match ft {
        Some(ft) if bound_images_match(s, ft, image_of) => Ok(found),
        _ => Err(HdReject::HdImageMismatch),
    }
}

/// The comparison of `F`'s third component with the image points, where
/// the setup carries them ([`BoundImages`]); `true` where it does not.
///
/// `F(P, 0, 0, 0)` has third component `±phi(P)`. With `T` and `T_S` of
/// order `2^f` above `±R` and `±S`, the test is `[2^(f-r)]` of the third
/// component of `F(T)` against `±R'`, and the same for `T_S` against
/// `±S'`, with the fourth component of `F(T_S)` the identity as for `T`.
/// `ft` is `F(T)`, already computed for the image condition.
fn bound_images_match<L: HdLevel>(
    s: &Setup<L>,
    ft: &TuplePoint4<L>,
    image_of: impl Fn(&JacPoint<L>) -> Option<TuplePoint4<L>>,
) -> bool {
    let Some(b) = &s.bound else {
        return true;
    };
    let down = |p: &JacPoint<L>| jac_dbl_iter(p, b.shift, &s.e_chal);
    if !x_eq(&down(&ft.c[2]), &b.images[0]) {
        return false;
    }
    match image_of(&b.t_s) {
        Some(fs) => is_identity(&fs.c[3]) && x_eq(&down(&fs.c[2]), &b.images[1]),
        None => false,
    }
}

/// Whether a Jacobian triple is the identity in a well-formed
/// representation: `z = 0` with `x` and `y` not zero (the point at infinity
/// is `(t² : t³ : 0)`). The triples `(0, y, 0)` and `(x, 0, 0)`, the
/// all-zero one among them, are no point.
fn is_identity<L: HdLevel>(p: &JacPoint<L>) -> bool {
    let zero = |c: &Fp2<L>| bool::from(c.ct_is_zero());
    zero(&p.z) && !zero(&p.x) && !zero(&p.y)
}

/// The image condition on `F(T)`: its first two components are
/// `±a₁·P_com` and `±a₂·P_com`, compared as affine points, and its fourth
/// is the identity of `E_chal`, well formed.
fn image_matches<L: HdLevel>(ft: &TuplePoint4<L>, a1p: &JacPoint<L>, a2p: &JacPoint<L>) -> bool {
    let ok0 = x_eq(&ft.c[0], a1p);
    let ok1 = x_eq(&ft.c[1], a2p);
    let ok3 = is_identity(&ft.c[3]); // FT[3] = 0_{E_chal}
    zero_trace::flag(zero_trace::IMAGE_C3_NOT_ID, !ok3);
    zero_trace::flag(
        zero_trace::IMAGE_C3_00,
        bool::from(ft.c[3].z.ct_is_zero()) && bool::from(ft.c[3].x.ct_is_zero()),
    );
    ok0 && ok1 && ok3
}

/// Recover the response basis and assemble the completion-independent setup.
/// Returns `None` if challenge/response recovery fails or the norm equation has
/// no solution (a malformed/forged `q`).
fn build_setup<L: HdLevel>(sig: &HdSignature<L>) -> Result<Setup<L>, HdReject> {
    build_setup_prof(sig, true, false, false, None, &mut NoProfiler)
}

/// [`build_setup`] with a [`Profiler`]: the challenge and response recovery
/// and the commitment basis to `SLOT_BASIS`, the norm equation, the
/// canonical torsion, the product null point and the chain points to
/// `SLOT_SETUP`.
fn build_setup_prof<L: HdLevel, P: Profiler>(
    sig: &HdSignature<L>,
    check_hints: bool,
    light: bool,
    skip_primality: bool,
    label: Option<W>,
    prof: &mut P,
) -> Result<Setup<L>, HdReject> {
    let t0 = prof.now();
    // The hints must be the canonical ones of their curves: any other pair
    // that gives a basis would be a second encoding of the same signature.
    // (`check_hints` is `false` only in the measurement entry of the
    // `instrument` feature.)
    // With the lighter setup the check and the basis are one computation
    // (`hd_torsion_basis_canonical`): the same points, and the same refusal.
    let mut bases: [Option<(JacPoint<L>, JacPoint<L>)>; 2] = [None, None];
    for (i, (a, hp, hq)) in [
        (&sig.a_pk, sig.hint_pk_p, sig.hint_pk_q),
        (&sig.a_com, sig.hint_com_p, sig.hint_com_q),
    ]
    .into_iter()
    .enumerate()
    {
        if !check_hints {
            continue;
        }
        if light {
            match crate::hd::basis::hd_torsion_basis_canonical::<L>(a, hp, hq) {
                CanonicalBasis::Basis(p, q) => {
                    bases[i] = Some((p, q));
                    continue;
                }
                CanonicalBasis::NonCanonical => return Err(HdReject::NonCanonicalHint),
                CanonicalBasis::Degenerate => {}
            }
        }
        if canonical_hints::<L>(a) != Some((hp, hq)) {
            return Err(HdReject::NonCanonicalHint);
        }
    }
    let [basis_pk, basis_com] = bases;
    prof.sub_add(16, prof.now() - t0);
    let chal = if light {
        recover_challenge_light_with::<L, P>(
            &sig.a_pk,
            sig.hint_pk_p,
            sig.hint_pk_q,
            sig.chal_limbs,
            basis_pk,
            prof,
        )
    } else {
        recover_challenge_prof::<L, P>(
            &sig.a_pk,
            sig.hint_pk_p,
            sig.hint_pk_q,
            sig.chal_limbs,
            prof,
        )
    }
    .ok_or(HdReject::ChallengeRecovery)?;
    // e(P, Q) of exact order 2^r: its 2^(r-1)-th power is -1.
    let tp = prof.now();
    let mut w = chal.w_chal.clone();
    for _ in 0..L::R - 1 {
        w = w.sqr();
    }
    if !bool::from(w.ct_equal(&Fp2::<L>::one().neg())) {
        return Err(HdReject::PairingOrder);
    }
    prof.sub_add(16, prof.now() - tp);
    // Compact format: of the four multiples of the response matrix by 1,
    // -1, 1 + 2^(r-1) and -1 - 2^(r-1), which the chain does not tell
    // apart, the signature carries one (the aggressive decoder makes this
    // test for its own scalars).
    if label.is_none()
        && !crate::hd::aggressive::scalars_are_canonical(
            sig.resp_a,
            sig.resp_b,
            sig.resp_c_or_d,
            L::R,
        )
    {
        return Err(HdReject::NonCanonicalResponse);
    }
    // The degree as a residue modulo 2^r: the stated one, or, in the
    // aggressive format, -(1 + c^2) for the label c (`sig.q` is not read).
    let q4 = match label {
        Some(c) => W::ONE.wrapping_add(c.wrapping_mul(c)).wrapping_neg() & W::mask(L::R),
        None => sig.q.low_w(),
    };
    let rsp = recover_response_with::<L, P>(
        &chal,
        &sig.a_com,
        sig.hint_com_p,
        sig.hint_com_q,
        ResponseScalars {
            a: sig.resp_a,
            b: sig.resp_b,
            c_or_d: sig.resp_c_or_d,
            q: q4,
        },
        basis_com,
        prof,
    )
    .map_err(|e| match e {
        ResponseError::PairingOrder => HdReject::PairingOrder,
        ResponseError::Other => HdReject::ResponseRecovery,
    })?;
    let t1 = prof.now();
    prof.add(SLOT_BASIS, t1 - t0);

    // 5b.4: norm equation 2^e - q = a1² + a2² (a1 odd, a2 even); m = v₂(a2).
    // The goodness test, before Cornacchia: q < 2^e and 2^e - q a probable
    // prime congruent to 1 modulo 4.
    let ts = prof.now();
    let (a1, a2) = match label {
        // The aggressive format: a1 = 1 and a2 = c, an even nonzero
        // integer below 2^(r-1). No degree is stated, so there is no
        // goodness test and no sum of two squares.
        Some(c) => {
            if c.is_zero() || c.is_odd() || c.bits() > L::R - 1 {
                return Err(HdReject::MalformedInput);
            }
            (W::ONE, c)
        }
        None => {
            let good = if skip_primality {
                crate::hd::goodness::is_admissible_degree(L::E_EMBED, &sig.q)
            } else {
                is_good_degree(L::E_EMBED, &sig.q)
            };
            if !good {
                return Err(HdReject::DegreeNotGood);
            }
            let tg = prof.now();
            prof.sub_add(17, tg - ts);
            // Without the primality test the norm equation is the goodness
            // test: a degree for which Cornacchia's algorithm finds no a1,
            // a2 is not good.
            let (a1u, a2u) =
                norm_equation_2f_minus_q(L::E_EMBED, &sig.q).ok_or(if skip_primality {
                    HdReject::DegreeNotGood
                } else {
                    HdReject::NormEquation
                })?;
            prof.sub_add(11, prof.now() - tg);
            (a1u.low_w(), a2u.low_w())
        }
    };
    let m = a2.trailing_zeros() as usize;
    // `m = v₂(a2)` must lie in the protocol's small range. Out-of-range values
    // would otherwise drive the dim-4 gluing base change's `i128` products past
    // `i128::MAX` (overflow / panic) and the half-chain step counts (`67 - m`)
    // below into a `u32` underflow. See [`MAX_GLUING_M`]. An integer a2 below
    // 2^(e/2) has m <= r - 3 by its size; a label has not, so the cap of the
    // step counts is tested as well.
    if m > MAX_GLUING_M || m as u32 + 3 > L::R {
        return Err(HdReject::GluingBound);
    }

    let mut e_com = EcCurve::<L>::from_a(&sig.a_com).ok_or(HdReject::BadCurve)?;
    e_com.normalize_a24();
    let mut e_chal = chal.e_chal.clone();
    e_chal.normalize_a24();

    // P_com, the stage-6 input, is the first point of the basis recover_response
    // derived (the same hinted basis was computed a second time here before
    // SECENG-2428).
    let p_com = rsp.p_com.clone();
    let t3 = prof.now();
    prof.add(SLOT_SETUP, t3 - t1);

    let mut setup = assemble_setup(
        e_com,
        e_chal,
        p_com,
        [
            &rsp.r_com,
            &rsp.s_com,
            &rsp.phi_rsp_r_com,
            &rsp.phi_rsp_s_com,
        ],
        q4,
        a1,
        a2,
        L::R,
        L::E1,
    )?;
    setup.light = light;
    setup.strict = Some((rsp.s_com.clone(), rsp.w_com.clone()));
    let t4 = prof.now();
    prof.add(SLOT_SETUP, t4 - t3);
    prof.sub_add(12, t4 - t3);
    Ok(setup)
}

/// The setup of the chain from its data: the two curves, the point `T` of
/// the image check, the basis `(R, S)` of the first curve's `2^r`-torsion
/// with its images on the second (`points`, in the order `R, S, phi R, phi
/// S`), `q` reduced to a [`W`], the two squares, `r` and the length `e1`
/// of the first half-chain. The caller has checked `m = v_2(a_2)` against
/// [`MAX_GLUING_M`] and against `r`.
#[allow(clippy::too_many_arguments)]
fn assemble_setup<L: HdLevel>(
    mut e_com: EcCurve<L>,
    mut e_chal: EcCurve<L>,
    p_com: JacPoint<L>,
    points: [&JacPoint<L>; 4],
    q4: W,
    a1: W,
    a2: W,
    r: u32,
    e1: u32,
) -> Result<Setup<L>, HdReject> {
    let m = a2.trailing_zeros() as usize;
    let lamb4 = q4.low_u64() & 3;
    // The doubling chains of the four base points, once (SECENG-2429): the
    // 4-torsion points, points_m and every kernel generator read them.
    let lambda = q4.inv_odd() & W::mask(r);
    // one entry past the scalars' width, for the top digit of a non-adjacent form
    let bits = r as usize + 1;
    let tables = [
        FixedBase::new(points[0], bits, &e_com),
        FixedBase::new(points[1], bits, &e_com),
        FixedBase::new(points[2], bits, &e_chal),
        FixedBase::new(points[3], bits, &e_chal),
    ];
    let to4 = (r - 2) as usize;
    let p1_4 = tables[0].pts[to4].clone();
    let q1_4 = tables[1].pts[to4].clone();
    let (t1, t2, mt) = make_canonical(&p1_4, &q1_4, &mut e_com).ok_or(HdReject::CanonicalCom)?;
    let r2_4 = tables[2].pts[to4].clone();
    let mut s2_4 = tables[3].pts[to4].clone();
    if lamb4 == 3 {
        s2_4 = jac_add(&jac_dbl(&s2_4, &e_chal), &s2_4, &e_chal); // 3·S2_4
    }
    let (u1, _u2, mu) = make_canonical(&r2_4, &s2_4, &mut e_chal).ok_or(HdReject::CanonicalChal)?;

    // e_4(T1, T2) is inverted: a vanishing value is no pairing of a basis
    // 1 / e_4(T1, T2) from the pairing as a fraction: one inversion, and a
    // vanishing numerator or denominator is no pairing of a basis
    let (w_num, w_den) = crate::hd::canonical::weil4(&t1, &t2, &mut e_com);
    if bool::from(w_den.ct_is_zero()) {
        return Err(HdReject::CanonicalCom);
    }
    let e4 = inv_checked(&w_num)
        .ok_or(HdReject::CanonicalCom)?
        .mul(&w_den);
    let zero12 = product_theta_dim2(
        &dim1_null(&t1).ok_or(HdReject::CanonicalCom)?,
        &dim1_null(&u1).ok_or(HdReject::CanonicalChal)?,
    );
    let m0 = m0_from_canon(&mt, &mu);

    let k = (r - 3 - m as u32) as usize;
    let points_m: [JacPoint<L>; 4] = core::array::from_fn(|i| tables[i].pts[k].clone());

    Ok(Setup {
        e_com,
        e_chal,
        points_m,
        p_com,
        lambda,
        tables,
        zero12,
        m0,
        e4,
        a1,
        a2,
        q4,
        m,
        r,
        e1,
        bound: None,
        strict: None,
        light: false,
    })
}

/// The output of one half-chain: its gluing chain plus the strategy-derived
/// plain chain, and whether it fell back to four points.
type HalfResult<L> = (KaniGluingChainHalf<L>, StrategyChain<L>, bool);

/// Run both independent half-chains (F1, F2_dual). Serial by default; with the
/// `parallel` feature, on two threads (see below). Either way the results are
/// bit-identical - the halves do not interact until the middle-codomain match.
fn run_both_halves<L: HdLevel, P: Profiler>(
    s: &Setup<L>,
    m1: &[[W; 8]; 8],
    mg1: &[[i64; 8]; 8],
    m2: &[[W; 8]; 8],
    mg2: &[[i64; 8]; 8],
    kernel_points: KernelPoints,
    prof: &mut P,
) -> Option<(HalfResult<L>, HalfResult<L>)> {
    let r1 = run_half(s, m1, mg1, false, kernel_points, prof)?;
    let r2 = run_half(s, m2, mg2, true, kernel_points, prof)?;
    Some((r1, r2))
}

/// Self-derive both half-chains, then run stages 5 (middle-codomain match) and
/// 6 (HD-image). Accept only if BOTH pass.
fn self_derived_check<L: HdLevel, P: Profiler>(
    s: &Setup<L>,
    opts: &HdVerifyOptions,
    prof: &mut P,
) -> (Result<(), HdReject>, HdVerifyReport) {
    let (verdict, report) = self_derived_check_rule(s, opts, ImageRule::Check, prof);
    (verdict.map(|_| ()), report)
}

/// [`self_derived_check`] with the rule for the image: the verdict carries
/// the integers recovered under [`ImageRule::Recover`].
fn self_derived_check_rule<L: HdLevel, P: Profiler>(
    s: &Setup<L>,
    opts: &HdVerifyOptions,
    rule: ImageRule,
    prof: &mut P,
) -> (Result<Option<(W, W)>, HdReject>, HdVerifyReport) {
    if opts.half_chains == HalfChains::One {
        return one_half_check(s, opts, rule, prof);
    }
    let none = HdVerifyReport::default();
    let t0 = prof.now();
    let mask = W::mask(s.r);
    let (m1, m2) = match starting_two_symplectic_matrices(s.a1, s.a2, s.q4, mask) {
        Some(m) => m,
        None => return (Err(HdReject::ChainFailed), none),
    };
    let mg1 = gluing_bc_dim4_f1(s.a1, s.a2, s.q4, s.m, &m1);
    let mg2 = gluing_bc_dim4_f2(s.a1, s.a2, s.q4, s.m, &m2);
    let t1 = prof.now();
    prof.add(SLOT_SETUP, t1 - t0);
    prof.sub_add(13, t1 - t0);

    let ((chain1, sc1, fb1), (chain2, sc2, fb2)) =
        match run_both_halves(s, &m1, &mg1, &m2, &mg2, opts.kernel_points, prof) {
            Some(r) => r,
            None => return (Err(HdReject::ChainFailed), none),
        };
    // From here on the report carries the halves' fall-back flags, whatever
    // the verdict.
    let report = HdVerifyReport {
        fell_back: [fb1, fb2],
    };

    // Stage 5: the projective middle-codomain match.
    let t1 = prof.now();
    let (c1, c2) = match (sc1.last_codomain(), sc2.last_codomain()) {
        (Some(c1), Some(c2)) => (c1, c2),
        _ => return (Err(HdReject::ChainFailed), report),
    };
    let matches = middle_codomain_matches(c1, c2);
    let t2 = prof.now();
    prof.add(SLOT_COMPARE, t2 - t1);
    if !matches {
        return (Err(HdReject::MiddleCodomainMismatch), report);
    }

    // Stage 6: the HD-image condition F(T) = (±a₁P, ±a₂P, *, 0), or what
    // the rule puts in its place; then the bound image points if the setup
    // carries them.
    let image_of = |t: &JacPoint<L>| two_half_image_of(t, &chain1, &sc1, &chain2, &sc2, s.light);
    let ft = match rule {
        ImageRule::Skip => None,
        _ => image_of(&s.p_com),
    };
    let verdict = apply_image_rule(s, rule, ft.as_ref(), false);
    let verdict = then_bound_images(s, verdict, ft.as_ref(), image_of);
    prof.add(SLOT_IMAGE, prof.now() - t2);
    (verdict, report)
}

/// Run the end-to-end self-contained Level-1 verification (all 6 FastVerify
/// stages).
///
/// Performs (0/1) the challenge binding, then self-derives stages 2-4 from the
/// signature, and checks (5) the dim-4 middle-codomain match and (6) the
/// HD-image condition. Returns `Ok(())` on accept or the rejection reason. No
/// oracle data is consulted. This is [`hd_verify_with`] at the default
/// options, the four-point verifier.
pub fn hd_verify<L: HdLevel>(sig: &HdSignature<L>) -> Result<(), HdReject> {
    hd_verify_with::<L>(sig, &HdVerifyOptions::default()).0
}

/// [`hd_verify`] with options: the verdict, and the report of the run. The
/// report's fall-back flags are those of the half-chains whatever the
/// verdict once both half-chains have run; a signature rejected before or
/// while they run reports no fall-back.
pub fn hd_verify_with<L: HdLevel>(
    sig: &HdSignature<L>,
    opts: &HdVerifyOptions,
) -> (Result<(), HdReject>, HdVerifyReport) {
    hd_verify_prof(sig, opts, &mut NoProfiler)
}

fn hd_verify_prof<L: HdLevel, P: Profiler>(
    sig: &HdSignature<L>,
    opts: &HdVerifyOptions,
    prof: &mut P,
) -> (Result<(), HdReject>, HdVerifyReport) {
    let (verdict, report) = hd_verify_rule(sig, opts, None, ImageRule::Check, prof);
    (verdict.map(|_| ()), report)
}

/// The verifier with a label in place of the degree (`label`, the
/// aggressive format; `sig.q` is then not read) and with a rule for the
/// image. `hd_verify_prof` is `(None, ImageRule::Check)`.
pub(crate) fn hd_verify_rule<L: HdLevel, P: Profiler>(
    sig: &HdSignature<L>,
    opts: &HdVerifyOptions,
    label: Option<W>,
    rule: ImageRule,
    prof: &mut P,
) -> (Result<Option<(W, W)>, HdReject>, HdVerifyReport) {
    let setup = match build_setup_prof(sig, true, opts.light, opts.skip_primality, label, prof) {
        Ok(s) => s,
        Err(e) => return (Err(e), HdVerifyReport::default()),
    };
    self_derived_check_rule(&setup, opts, rule, prof)
}

/// [`hd_verify_with`] without the canonical-hint check. Measurement only
/// (feature `instrument`): it counts the hint pairs that would give a
/// second encoding of a signature if the verifier did not check them. Not
/// a verifier.
#[cfg(feature = "instrument")]
pub fn hd_verify_without_hint_check<L: HdLevel>(
    sig: &HdSignature<L>,
    opts: &HdVerifyOptions,
) -> Result<(), HdReject> {
    let setup = build_setup_prof(
        sig,
        false,
        opts.light,
        opts.skip_primality,
        None,
        &mut NoProfiler,
    )?;
    self_derived_check(&setup, opts, &mut NoProfiler).0
}

/// [`hd_verify_with`] timed per phase with the caller's cycle counter
/// `clock` (SECENG-2424): the verdict, the report, and the cycles of each
/// slot of [`crate::hd::profile`] (both half-chains added), in the order of
/// `SLOT_NAMES`. The timing calls sit on the phase boundaries of the
/// shipped code; the computation is the same. Decoding the wire format is
/// the caller's and is not in the slots.
pub fn hd_verify_profiled<L: HdLevel>(
    sig: &HdSignature<L>,
    opts: &HdVerifyOptions,
    clock: &dyn Fn() -> u64,
) -> (Result<(), HdReject>, HdVerifyReport, [u64; SLOTS]) {
    let (verdict, report, slots, _) = hd_verify_profiled_full::<L>(sig, opts, clock);
    (verdict, report, slots)
}

/// [`hd_verify_profiled`] with the sub-slots of [`crate::hd::profile::SUB_NAMES`]
/// as a fourth value (SECENG-2428); the slots are the same.
#[allow(clippy::type_complexity)] // the verdict, the report, the slots and the sub-slots.
pub fn hd_verify_profiled_full<L: HdLevel>(
    sig: &HdSignature<L>,
    opts: &HdVerifyOptions,
    clock: &dyn Fn() -> u64,
) -> (
    Result<(), HdReject>,
    HdVerifyReport,
    [u64; SLOTS],
    [u64; SUB_SLOTS],
) {
    let mut prof = CycleProfiler::new(clock);
    let (verdict, report) = hd_verify_prof(sig, opts, &mut prof);
    (verdict, report, prof.slots, prof.subs)
}

/// [`hd_verify_profiled_full`] with the whole [`ProfileRecord`]: the slots,
/// the sub-slots and, with the cargo feature `op-counters`, the `Fp2`
/// operation counts of each (SECENG-2434).
pub fn hd_verify_profiled_record<L: HdLevel>(
    sig: &HdSignature<L>,
    opts: &HdVerifyOptions,
    clock: &dyn Fn() -> u64,
) -> (Result<(), HdReject>, HdVerifyReport, ProfileRecord) {
    let mut prof = CycleProfiler::new(clock);
    let (verdict, report) = hd_verify_prof(sig, opts, &mut prof);
    (verdict, report, prof.record())
}

/// Convenience: `true` iff the signature verifies (self-contained).
#[inline]
pub fn hd_verify_bool<L: HdLevel>(sig: &HdSignature<L>) -> bool {
    hd_verify::<L>(sig).is_ok()
}

/// Diagnostic: the stage-6 HD-image `F(T)` for `T = (P_com, 0, 0, 0)`, together
/// with the self-derived `a₁·P_com` and `a₂·P_com` it is checked against.
/// Returns `None` if the chain is uncomputable. Exposed for oracle validation;
/// the verify path uses the internal boolean check.
#[allow(clippy::type_complexity)]
pub fn hd_image<L: HdLevel>(
    sig: &HdSignature<L>,
) -> Option<(TuplePoint4<L>, JacPoint<L>, JacPoint<L>)> {
    let s = build_setup(sig).ok()?;
    let mask = W::mask(s.r);
    let (m1, m2) = starting_two_symplectic_matrices(s.a1, s.a2, s.q4, mask)?;
    let mg1 = gluing_bc_dim4_f1(s.a1, s.a2, s.q4, s.m, &m1);
    let mg2 = gluing_bc_dim4_f2(s.a1, s.a2, s.q4, s.m, &m2);
    let (chain1, sc1, _) = run_half(&s, &m1, &mg1, false, KernelPoints::Four, &mut NoProfiler)?;
    let (chain2, sc2, _) = run_half(&s, &m2, &mg2, true, KernelPoints::Four, &mut NoProfiler)?;

    let id = JacPoint::<L>::identity();
    let t4 = TuplePoint4::new(s.p_com.clone(), id.clone(), id.clone(), id);
    let mut pt = chain1.evaluate(&t4)?;
    for inv in &sc1.image_precomp {
        pt = apply_plain_image_checked(inv, &pt)?;
    }
    let ft = eval_f2_dual(&chain2, &sc2.codomains, &pt, s.light, None, false)?;
    let a1p = jac_mul_w(&s.p_com, &s.a1, &s.e_com);
    let a2p = jac_mul_w(&s.p_com, &s.a2, &s.e_com);
    Some((ft, a1p, a2p))
}

// Verification from the first half-chain alone.
//
// The automorphism Gamma(X1, X2, Y1, Y2) = (X1, -X2, -Y1, Y2) of
// E_com^2 x E_chl^2 satisfies Gamma F Gamma = F^ (Lin, Zhao, Zheng, ePrint
// 2026/2983), so the kernel of the second half-chain is Gamma of the kernel
// of the first, and the second half-chain is the first one read in another
// theta structure. In this verifier's structures the two readings differ, at
// every codomain from the gluing on, by the permutation VARPI of the
// coordinates that exchanges index bits 0 <-> 1 and 2 <-> 3. Hence:
//   * the middle check `C1 ~ H(C2)` is `C1 ~ H(VARPI(C1))`;
//   * `F2 = dual(F2_dual)` is evaluated with the first half-chain's own
//     data, on VARPI of the point.

/// The permutation of the sixteen theta coordinates that exchanges index
/// bits 0 and 1, and index bits 2 and 3.
pub const VARPI: [usize; 16] = [0, 2, 1, 3, 8, 10, 9, 11, 4, 6, 5, 7, 12, 14, 13, 15];

/// [`VARPI`] applied to a theta point.
pub fn permute_varpi<L: FpBackend>(p: &ThetaPointDim4<L>) -> ThetaPointDim4<L> {
    let c = p.coords();
    ThetaPointDim4::new(core::array::from_fn(|i| c[VARPI[i]].clone()))
}

/// The middle check of the verifier with one half-chain: `C ~ H(VARPI(C))`,
/// projectively.
pub fn middle_fixed_by_involution<L: FpBackend>(c: &ThetaPointDim4<L>) -> bool {
    middle_codomain_matches(c, &permute_varpi(c))
}

/// [`self_derived_check`] with the first half-chain only
/// ([`HalfChains::One`]).
fn one_half_check<L: HdLevel, P: Profiler>(
    s: &Setup<L>,
    opts: &HdVerifyOptions,
    rule: ImageRule,
    prof: &mut P,
) -> (Result<Option<(W, W)>, HdReject>, HdVerifyReport) {
    let none = HdVerifyReport::default();
    let t0 = prof.now();
    let mask = W::mask(s.r);
    let m1 = match starting_symplectic_matrix_f1(s.a1, s.a2, s.q4, mask) {
        Some(m) => m,
        None => return (Err(HdReject::ChainFailed), none),
    };
    let mg1 = gluing_bc_dim4_f1(s.a1, s.a2, s.q4, s.m, &m1);
    let t1 = prof.now();
    prof.add(SLOT_SETUP, t1 - t0);
    prof.sub_add(13, t1 - t0);
    let (chain1, sc1, fb1) = match run_half(s, &m1, &mg1, false, opts.kernel_points, prof) {
        Some(r) => r,
        None => return (Err(HdReject::ChainFailed), none),
    };
    let report = HdVerifyReport {
        fell_back: [fb1, false],
    };
    let t1 = prof.now();
    let c1 = match sc1.last_codomain() {
        Some(c) => c,
        None => return (Err(HdReject::ChainFailed), report),
    };
    let matches = middle_fixed_by_involution(c1);
    let t2 = prof.now();
    prof.add(SLOT_COMPARE, t2 - t1);
    if !matches {
        return (Err(HdReject::MiddleCodomainMismatch), report);
    }
    let ft = match rule {
        ImageRule::Skip => None,
        _ => {
            // x-only components where the image is compared by its
            // x-coordinates alone: the compact format's check under the
            // lighter setup. The strict verifier pairs the first component
            // and the bound image points double the third, so both take
            // full points.
            let xonly = s.light && rule == ImageRule::Check && s.bound.is_none();
            one_half_image_of(&s.p_com, &chain1, &sc1, s.light, xonly, prof)
        }
    };
    let u = prof.now();
    let verdict = apply_image_rule(s, rule, ft.as_ref(), s.light);
    prof.sub_add(21, prof.now() - u);
    let verdict = then_bound_images(s, verdict, ft.as_ref(), |t| {
        one_half_image_of(t, &chain1, &sc1, s.light, false, &mut NoProfiler)
    });
    prof.add(SLOT_IMAGE, prof.now() - t2);
    (verdict, report)
}

/// `F(t, 0, 0, 0)` for a point `t` of `E_com` from the first half-chain
/// alone: the point through `F1`, [`VARPI`], then the dual of `F1` (its
/// plain steps in reverse, then its splitting). The result is `F` of the
/// point up to the sign of each component; with `xonly`, each component as
/// an `x`-only triple (see `eval_f2_dual`). Under `light` the dual steps
/// take their weights from the chain's doubling constants.
fn one_half_image_of<L: HdLevel, P: Profiler>(
    t: &JacPoint<L>,
    chain1: &KaniGluingChainHalf<L>,
    sc1: &StrategyChain<L>,
    light: bool,
    xonly: bool,
    prof: &mut P,
) -> Option<TuplePoint4<L>> {
    let id = JacPoint::<L>::identity();
    let t4 = TuplePoint4::new(t.clone(), id.clone(), id.clone(), id);
    let t = prof.now();
    let mut pt = chain1.evaluate(&t4)?;
    let u = prof.now();
    prof.sub_add(18, u - t);
    for inv in &sc1.image_precomp {
        pt = apply_plain_image_checked(inv, &pt)?;
    }
    let t = prof.now();
    prof.sub_add(19, t - u);
    let weights = light.then_some(sc1.domain_inverse.as_slice());
    let ft = eval_f2_dual(
        chain1,
        &sc1.codomains,
        &permute_varpi(&pt),
        light,
        weights,
        xonly,
    )?;
    prof.sub_add(20, prof.now() - t);
    Some(ft)
}

/// [`one_half_image_of`] on `T = (P_com, 0, 0, 0)`, with `[a_1] P_com` and
/// `[a_2] P_com`.
#[allow(clippy::type_complexity)]
fn one_half_image<L: HdLevel>(
    s: &Setup<L>,
    chain1: &KaniGluingChainHalf<L>,
    sc1: &StrategyChain<L>,
) -> Option<(TuplePoint4<L>, JacPoint<L>, JacPoint<L>)> {
    let ft = one_half_image_of(&s.p_com, chain1, sc1, s.light, false, &mut NoProfiler)?;
    let a1p = jac_mul_w(&s.p_com, &s.a1, &s.e_com);
    let a2p = jac_mul_w(&s.p_com, &s.a2, &s.e_com);
    Some((ft, a1p, a2p))
}

/// Diagnostic: [`hd_image`] as the verifier with one half-chain computes it.
#[allow(clippy::type_complexity)]
pub fn hd_image_one_half<L: HdLevel>(
    sig: &HdSignature<L>,
) -> Option<(TuplePoint4<L>, JacPoint<L>, JacPoint<L>)> {
    let s = build_setup(sig).ok()?;
    let mask = W::mask(s.r);
    let m1 = starting_symplectic_matrix_f1(s.a1, s.a2, s.q4, mask)?;
    let mg1 = gluing_bc_dim4_f1(s.a1, s.a2, s.q4, s.m, &m1);
    let (chain1, sc1, _) = run_half(&s, &m1, &mg1, false, KernelPoints::Four, &mut NoProfiler)?;
    one_half_image(&s, &chain1, &sc1)
}

/// Diagnostic: a vector `y` on the middle codomain through the second half
/// of the image check, both ways: with the second half-chain's data (the
/// verifier with two half-chains), and with the first half-chain's data on
/// [`VARPI`] of `y` (the verifier with one). The outer `None` where the
/// setup or a half-chain is not computable; an inner `None` where that dual
/// rejects the vector. For comparing the two verifiers on vectors other
/// than the image of `T`, the zero vector among them.
#[allow(clippy::type_complexity)]
pub fn hd_dual_images<L: HdLevel>(
    sig: &HdSignature<L>,
    y: &ThetaPointDim4<L>,
) -> Option<(Option<TuplePoint4<L>>, Option<TuplePoint4<L>>)> {
    let s = build_setup(sig).ok()?;
    let mask = W::mask(s.r);
    let (m1, m2) = starting_two_symplectic_matrices(s.a1, s.a2, s.q4, mask)?;
    let mg1 = gluing_bc_dim4_f1(s.a1, s.a2, s.q4, s.m, &m1);
    let mg2 = gluing_bc_dim4_f2(s.a1, s.a2, s.q4, s.m, &m2);
    let (chain1, sc1, _) = run_half(&s, &m1, &mg1, false, KernelPoints::Four, &mut NoProfiler)?;
    let (chain2, sc2, _) = run_half(&s, &m2, &mg2, true, KernelPoints::Four, &mut NoProfiler)?;
    Some((
        eval_f2_dual(&chain2, &sc2.codomains, y, s.light, None, false),
        eval_f2_dual(
            &chain1,
            &sc1.codomains,
            &permute_varpi(y),
            s.light,
            None,
            false,
        ),
    ))
}

/// Diagnostic: the codomain null points of both half-chains under `opts`,
/// for comparing the two-point and four-point chains step by step. Returns
/// `None` if the setup or a half-chain is not computable. The verdict is not
/// evaluated here; [`hd_verify_with`] does that.
pub fn hd_codomains<L: HdLevel>(
    sig: &HdSignature<L>,
    opts: &HdVerifyOptions,
) -> Option<HdCodomains<L>> {
    let s = build_setup(sig).ok()?;
    let mask = W::mask(s.r);
    let (m1, m2) = starting_two_symplectic_matrices(s.a1, s.a2, s.q4, mask)?;
    let mg1 = gluing_bc_dim4_f1(s.a1, s.a2, s.q4, s.m, &m1);
    let mg2 = gluing_bc_dim4_f2(s.a1, s.a2, s.q4, s.m, &m2);
    let ((chain1, sc1, fb1), (chain2, sc2, fb2)) = run_both_halves(
        &s,
        &m1,
        &mg1,
        &m2,
        &mg2,
        opts.kernel_points,
        &mut NoProfiler,
    )?;
    let basis1 = b_kpp(&s, &m1);
    let basis2 = b_kpp(&s, &m2);
    Some(HdCodomains {
        gluing: [
            chain1.codomain_null().clone(),
            chain2.codomain_null().clone(),
        ],
        plain: [sc1.codomains, sc2.codomains],
        gluing_images: [chain1.evaluate4(&basis1)?, chain2.evaluate4(&basis2)?],
        fell_back: [fb1, fb2],
    })
}

/// The setup's derived integers and points (SECENG-2429): what the kernel
/// generators are built from, and the generators themselves. For the record
/// and the tests; not on the verification path.
pub struct HdKernelSetup<L: FpBackend> {
    /// The norm equation's `a1` (odd) and `a2`, and `m = v2(a2)`.
    pub a1: W,
    pub a2: W,
    pub m: usize,
    /// `lambda = q^-1 mod 2^r`.
    pub lambda: W,
    /// `[P1_m, Q1_m, R2_m, S2_m]` of order `2^(m+3)`.
    pub points_m: [JacPoint<L>; 4],
    /// The product null point, the dimension-2 base-change matrix over
    /// `Z/4` and `e_4(T1, T2)^-1`.
    pub zero12: [Fp2<L>; 4],
    pub m0: [[u8; 4]; 4],
    pub e4: Fp2<L>,
    /// The four full-order generators of `F1` and of `F2_dual` (`b_kpp` of
    /// `M1` and of `M2`).
    pub generators: [[TuplePoint4<L>; 4]; 2],
}

/// [`HdKernelSetup`] of a signature; `None` where the verifier rejects
/// before the kernel points.
pub fn hd_kernel_setup<L: HdLevel>(sig: &HdSignature<L>) -> Option<HdKernelSetup<L>> {
    let s = build_setup(sig).ok()?;
    let mask = W::mask(s.r);
    let (m1, m2) = starting_two_symplectic_matrices(s.a1, s.a2, s.q4, mask)?;
    let generators = [b_kpp(&s, &m1), b_kpp(&s, &m2)];
    Some(HdKernelSetup {
        a1: s.a1,
        a2: s.a2,
        m: s.m,
        lambda: s.lambda,
        points_m: s.points_m.clone(),
        zero12: s.zero12.clone(),
        m0: s.m0,
        e4: s.e4.clone(),
        generators,
    })
}

/// The verifier on an uncompressed signature, for the paper's bench only
/// (cargo feature `uncompressed`): a child module so that it reads the
/// private setup of this file without any change to it.
#[cfg(feature = "uncompressed")]
#[doc(hidden)]
pub mod uncompressed;

// The same chain on data the caller supplies in full (documented in the
// module).
pub mod explicit;

/// Unit costs behind the profile of the main verifier (two kernel points,
/// one half-chain, the lighter setup), in the unit of the caller's clock.
/// A diagnostic for the `verify_breakdown` tool of the paper's bench; not
/// on the verification path, and it changes nothing there.
#[derive(Clone, Copy, Debug, Default)]
pub struct HdUnitCosts {
    /// The plain steps of the half-chain, `e/2 - m - 1`.
    pub plain_steps: u32,
    /// `b_kpp`: the pair of kernel generators from the fixed-base chains.
    pub generators: u64,
    /// One point of the product through the dimension-2 steps and the
    /// gluing (`KaniGluingChainHalf::evaluate`).
    pub gluing_eval_point: u64,
    /// One doubling of a point of the product of the four curves.
    pub product_double_point: u64,
    /// The doubling constants of the gluing codomain (`precompute`).
    pub dim4_precompute: u64,
    /// One doubling of the pair of kernel points in dimension 4.
    pub dim4_double_pair: u64,
    /// The strategy of the plain steps: all its doublings of the pair,
    /// those made on the gluing codomain (the left edge of the strategy:
    /// multiples of the generators, which exist on the product too), the
    /// pairs that these leave on the stack, and all its images of a pair.
    pub doublings: u32,
    pub edge_doublings: u32,
    pub edge_nodes: u32,
    pub images: u32,
    /// The weights of one dual step of the image check: the inverse of a
    /// codomain's null point up to a scalar (`products_of_others_pi`).
    pub null_inverse: u64,
    /// The fourfolds of the plain steps on which the strategy doubles, the
    /// gluing codomain included: for these the chain has already computed
    /// that inverse, as a doubling constant.
    pub codomains_doubled_on: u32,
}

/// [`HdUnitCosts`] of a signature; `None` where the verifier rejects
/// before its plain steps.
pub fn hd_unit_costs<L: HdLevel>(
    sig: &HdSignature<L>,
    clock: &dyn Fn() -> u64,
) -> Option<HdUnitCosts> {
    let s = build_setup_prof(sig, true, true, true, None, &mut NoProfiler).ok()?;
    let mask = W::mask(L::R);
    let m1 = starting_symplectic_matrix_f1(s.a1, s.a2, s.q4, mask)?;
    let mg1 = gluing_bc_dim4_f1(s.a1, s.a2, s.q4, s.m, &m1);
    let chain = KaniGluingChainHalf::new(
        &s.points_m,
        &s.zero12,
        &s.m0,
        &s.e4,
        s.a1,
        s.a2,
        s.q4,
        s.m,
        &m1,
        &mg1,
        false,
        &s.e_com,
        &s.e_chal,
    )?;
    let mut out = HdUnitCosts::default();
    // Each unit is timed after one untimed run of the same code, and the
    // doublings in their steady state: a first run can carry the cost of
    // memory touched for the first time, which is no cost of the unit.
    core::hint::black_box(b_kpp(&s, &m1));
    let t = clock();
    let basis = b_kpp(&s, &m1);
    out.generators = clock() - t;
    let g0 = chain.evaluate(&basis[0])?;
    let t = clock();
    let g1 = chain.evaluate(&basis[1])?;
    out.gluing_eval_point = clock() - t;
    const REPS: u32 = 32;
    let mut d = basis[0].double(&s.e_com, &s.e_chal);
    let t = clock();
    for _ in 0..REPS {
        d = d.double(&s.e_com, &s.e_chal);
    }
    out.product_double_point = (clock() - t) / REPS as u64;
    core::hint::black_box(&d);
    let mut start = ThetaStructureDim4::<L>::new(chain.codomain_null().clone());
    let t = clock();
    if !start.precompute() {
        return None;
    }
    out.dim4_precompute = clock() - t;
    let mut pair = [g0, g1];
    for pt in pair.iter_mut() {
        start.double_iter_assign(pt, 8);
    }
    out.dim4_double_pair = u64::MAX;
    for _ in 0..4 {
        let t = clock();
        for pt in pair.iter_mut() {
            start.double_iter_assign(pt, REPS);
        }
        out.dim4_double_pair = out.dim4_double_pair.min((clock() - t) / REPS as u64);
    }
    core::hint::black_box(&pair);
    // the weights of a dual step, as eval_f2_dual computes them
    let null = chain.codomain_null().coords();
    core::hint::black_box(crate::hd::field::products_of_others_pi(null));
    let t = clock();
    for _ in 0..REPS {
        core::hint::black_box(crate::hd::field::products_of_others_pi(
            core::hint::black_box(null),
        ));
    }
    out.null_inverse = (clock() - t) / REPS as u64;

    // the walk of run_strategy_chain_two_point_prof, counted
    let l = (L::E1 - s.m as u32 - 1) as usize;
    out.plain_steps = l as u32;
    if l > 0 {
        let strategy =
            crate::hd::strategy::optimised_strategy(l, crate::hd::strategy::STRATEGY_MUL_C);
        let (mut idx, mut level) = (0usize, alloc::vec![0u32]);
        for k in 0..l {
            let mut prev: u32 = level.iter().sum();
            let target = (l - 1 - k) as u32;
            if prev != target {
                out.codomains_doubled_on += 1;
            }
            while prev != target {
                let st = strategy[idx];
                level.push(st);
                prev += st;
                out.doublings += st;
                if k == 0 {
                    out.edge_doublings += st;
                    out.edge_nodes += 1;
                }
                idx += 1;
            }
            level.pop();
            out.images += level.len() as u32;
        }
    }
    Some(out)
}

#[cfg(test)]
mod zero_divisor_tests {
    use super::*;
    use crate::P324_3 as P;

    /// The inversion of `e_4(T1, T2)` in the setup: a vanishing pairing
    /// value is a reject, not an inversion of zero.
    /// `x_eq` compares two affine points: a point with `z = 0`, the
    /// all-zero triple among them, equals nothing, on either side.
    #[test]
    fn x_eq_rejects_z_zero_on_either_side() {
        let f = |v: u64| Fp2::<P>::from_small(v);
        let p = JacPoint::<P>::new(f(5), f(11), f(3));
        // the same affine x: (5 * 4 : y : 3 * 2)
        let same = JacPoint::<P>::new(f(20), f(1), f(6));
        let other = JacPoint::<P>::new(f(6), f(11), f(3));
        assert!(x_eq(&p, &same) && x_eq(&same, &p) && x_eq(&p, &p.neg()));
        assert!(!x_eq(&p, &other));
        let zero = JacPoint::<P>::new(f(0), f(0), f(0));
        let x0 = JacPoint::<P>::new(f(0), f(1), f(0));
        let id = JacPoint::<P>::identity();
        for bad in [&zero, &x0, &id] {
            assert!(!x_eq(bad, &p), "z = 0 on the left");
            assert!(!x_eq(&p, bad), "z = 0 on the right");
            for bad2 in [&zero, &x0, &id] {
                assert!(!x_eq(bad, bad2), "z = 0 on both sides");
            }
        }
    }

    /// The image condition: the fourth component must be the identity,
    /// well formed, and the first two affine points equal to their targets
    /// up to sign. All-zero triples pass nowhere, on either side.
    #[test]
    fn image_condition_rejects_malformed_components() {
        let f = |v: u64| Fp2::<P>::from_small(v);
        let a1p = JacPoint::<P>::new(f(5), f(11), f(3));
        let a2p = JacPoint::<P>::new(f(9), f(2), f(7));
        let id = JacPoint::<P>::identity();
        let zero = JacPoint::<P>::new(f(0), f(0), f(0));
        let x0 = JacPoint::<P>::new(f(0), f(1), f(0));
        let y0 = JacPoint::<P>::new(f(1), f(0), f(0));
        assert!(is_identity(&id));
        for bad in [&zero, &x0, &y0, &a1p] {
            assert!(!is_identity(bad));
        }
        let ft = |c0: &JacPoint<P>, c1: &JacPoint<P>, c3: &JacPoint<P>| {
            TuplePoint4::new(c0.clone(), c1.clone(), a2p.clone(), c3.clone())
        };
        assert!(image_matches(&ft(&a1p, &a2p, &id), &a1p, &a2p));
        assert!(image_matches(&ft(&a1p.neg(), &a2p, &id), &a1p, &a2p));
        // the fourth component: z = 0 alone is not enough
        for c3 in [&zero, &x0, &y0, &a1p] {
            assert!(!image_matches(&ft(&a1p, &a2p, c3), &a1p, &a2p));
        }
        // the first two: nothing with z = 0, and on the target side neither
        for bad in [&zero, &x0, &id] {
            assert!(!image_matches(&ft(bad, &a2p, &id), &a1p, &a2p));
            assert!(!image_matches(&ft(&a1p, bad, &id), &a1p, &a2p));
            assert!(!image_matches(&ft(bad, bad, &id), bad, bad));
            assert!(!image_matches(&ft(&a1p, &a2p, &id), bad, &a2p));
            assert!(!image_matches(&ft(&a1p, &a2p, &id), &a1p, bad));
        }
        assert!(!image_matches(&ft(&zero, &zero, &zero), &zero, &zero));
    }

    /// The middle test of the verifier with one half-chain goes through
    /// the projective comparison: it holds on a vector fixed by
    /// `H . VARPI` up to a scalar and fails on the zero vector, which
    /// `VARPI` and the Hadamard transform both fix.
    #[test]
    fn involution_test_rejects_the_zero_vector() {
        let v = ThetaPointDim4::<P>::new(core::array::from_fn(|k| {
            Fp2::from_small(7 * k as u64 * k as u64 + 3)
        }));
        // c = 4 v + H(VARPI(v)): then H(VARPI(c)) = 4 c
        let h = hadamard(permute_varpi(&v).coords());
        let four = Fp2::<P>::from_small(4);
        let c = ThetaPointDim4::<P>::new(core::array::from_fn(|k| {
            v.coords()[k].mul(&four).add(&h[k])
        }));
        assert!(middle_fixed_by_involution(&c));
        assert!(!middle_fixed_by_involution(&v));
        let zero = ThetaPointDim4::<P>::new(core::array::from_fn(|_| Fp2::zero()));
        assert!(permute_varpi(&zero).is_zero());
        assert!(!middle_fixed_by_involution(&zero));
    }

    /// `VARPI` is an involution of the sixteen indices and exchanges index
    /// bits 0 and 1, and 2 and 3.
    #[test]
    fn varpi_exchanges_the_index_bits() {
        for (i, &j) in VARPI.iter().enumerate() {
            assert_eq!(VARPI[j], i);
            let swap = |b: usize| ((b & 1) << 1) | ((b >> 1) & 1);
            assert_eq!(j, swap(i & 3) | (swap(i >> 2) << 2));
        }
    }

    /// The dimension-1 null point needs an affine point.
    #[test]
    fn dim1_null_rejects_z_zero() {
        let f = |v: u64| Fp2::<P>::from_small(v);
        assert!(dim1_null(&JacPoint::<P>::new(f(5), f(11), f(3))).is_some());
        assert!(dim1_null(&JacPoint::<P>::identity()).is_none());
        assert!(dim1_null(&JacPoint::<P>::new(f(0), f(0), f(0))).is_none());
    }

    #[test]
    fn a_vanishing_pairing_value_is_a_reject() {
        let r: Result<Fp2<P>, HdReject> =
            inv_checked(&Fp2::<P>::zero()).ok_or(HdReject::CanonicalCom);
        assert_eq!(r.err(), Some(HdReject::CanonicalCom));
        assert!(inv_checked(&Fp2::<P>::one()).is_some());
    }
}
