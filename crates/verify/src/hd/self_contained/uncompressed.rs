//! The dimension-4 verifier on an uncompressed signature `(E_com, q, R1,
//! R2)`, the format of ePrint 2026/2983: measurement builds only (cargo
//! feature `uncompressed`), not part of the public interface and not a
//! format of this crate.
//!
//! `R1` and `R2` are the images on `E_chl` of the basis `(P1, P2)` of
//! `E_com[2^r]` the compact verifier derives (the hinted basis of
//! `E_com[2^f]` doubled `f - r` times). The compact signature sends three
//! scalars and two hints in their place, and its verifier rebuilds the two
//! points: it pushes a basis through the challenge isogeny, lifts it,
//! computes a pairing on the key's curve, a discrete logarithm and two
//! double scalar multiplications. Here the points arrive, and the verifier
//! runs the input checks of Appendix A.1 of 2026/2983 on them instead:
//!
//! - `[2^r] R1 = [2^r] R2 = 0` (and both on `E_chl`);
//! - `e(R1, R2) = e(P1, P2)^q` by Weil pairings of order `2^r`, with
//!   `e(P1, P2)` of exact order `2^r`.
//!
//! Everything after that is the compact verifier's own code: the test on
//! `q`, the two squares, the kernel setup and
//! [`self_derived_check`](super::self_derived_check). The second half of
//! [`setup`] repeats the second half of `build_setup_prof` line for line,
//! so that the compact verifier is not touched by this module.
//!
//! The key is the compact key (`A_pk` and its two hints, checked as the
//! compact verifier checks them). The signature has no hints: the verifier
//! finds the canonical hints of `E_com` itself.
//!
//! Wire layout assumed for the size and for the entry from bytes, one bit
//! string, least significant bit first, padded to a whole byte, as the
//! compact layout:
//!
//! ```text
//! Re(A_com) | Im(A_com) | (q - 3)/4 | x(R1)      | x(R2)      | s1 | s2
//!  log2 p     log2 p      e - 2       2 log2 p     2 log2 p     1    1   bits
//! ```
//!
//! `s_i` is the sign of `y(R_i)`: the low bit of its real part, or of its
//! imaginary part when the real part is zero.

use alloc::vec;
use alloc::vec::Vec;

use super::*;
use crate::ec::isogeny::iso_isogeny_2chain_eval;
use crate::ec::pairing::weil;
use crate::ec::point::{ec_dbl_iter_basis, ec_ladder3pt};
use crate::ec::EcBasis;
use crate::hd::basis::{hd_torsion_basis, jac_to_affine};
use crate::hd::challenge::{jac_dbl_iter, recover_challenge};
use crate::hd::hd_verify::{hd_challenge, hd_challenge_len, MAX_CHAL_BYTES};
use crate::hd::params::{MAX_FP2_BYTES, MAX_PK_WIRE_BYTES};
use crate::hd::response::recover_response;
use crate::hd::uint::NL;
use crate::hd::wire::{
    challenge_limbs, encode_public_key, parse_public_key, ParsedPublicKey, ParsedSignature,
};

/// What the sub-slots of [`crate::hd::profile`] hold on this path.
pub const UNCOMPRESSED_SUB_NAMES: [&str; SUB_SLOTS] = [
    "chal: hd_torsion_basis on E_pk",
    "chal: x-only doublings of the basis and ec_ladder3pt",
    "chal: the challenge isogeny chain, no image points",
    "points: R1 and R2 on E_chl (the curve equation, or the square root of a point sent as x and a sign)",
    "unused on this path",
    "unused on this path",
    "basis: hd_torsion_basis on E_com",
    "basis: the (f - r) doublings to P1 and P2",
    "A.1: the two Weil pairings at 2^r, e(P1, P2)^q and the order of e(P1, P2)",
    "A.1: [2^r] R1 and [2^r] R2",
    "unused on this path",
    "setup: norm_equation_2f_minus_q (Cornacchia)",
    "setup: the four fixed-base doubling chains, the 4-torsion points, make_canonical x2, weil4, the nulls, points_m",
    "matrices: the starting symplectic matrix and the gluing base change",
    "b_kpp: the kernel generators from the fixed-base chains",
    "ThetaStructureDim4::new of the start",
    "checks: the canonical hints of the key's curve, and the search of those of E_com",
    "checks: the goodness test on q (forty Miller-Rabin rounds)",
    "image: T through the dimension-2 steps and the gluing",
    "image: T through the plain steps",
    "image: the dual plain steps and the splitting",
    "image: [a1] P_com and [a2] P_com",
];

/// One of the two image points as it arrives.
#[derive(Clone, Debug)]
pub enum ImagePoint<L: FpBackend> {
    /// Affine `(x, y)`.
    Affine(Fp2<L>, Fp2<L>),
    /// `x` and the sign of `y` (the wire layout of the module).
    Compressed(Fp2<L>, bool),
}

/// An uncompressed signature.
#[derive(Clone, Debug)]
pub struct UncompressedSignature<L: FpBackend> {
    pub a_com: Fp2<L>,
    pub q: U6,
    pub r1: ImagePoint<L>,
    pub r2: ImagePoint<L>,
}

/// The bits of the wire layout: `6 log2 p + (e - 2) + 2`.
pub const fn uncompressed_bits<L: HdLevel>() -> usize {
    (6 * L::P_BITS + (L::E_EMBED - 2) + 2) as usize
}

/// The bytes of the wire layout.
pub const fn uncompressed_bytes<L: HdLevel>() -> usize {
    uncompressed_bits::<L>().div_ceil(8)
}

/// The sign of `y`: the low bit of its real part, or of its imaginary part
/// when the real part is zero.
fn sign<L: HdLevel>(y: &Fp2<L>) -> bool {
    let e = y.encode();
    let fp = L::FP2_BYTES / 2;
    if e[..fp].iter().any(|b| *b != 0) {
        e[0] & 1 == 1
    } else {
        e[fp] & 1 == 1
    }
}

fn put_bits(dst: &mut [u8], pos: &mut usize, n: usize, src: &[u8]) {
    for i in 0..n {
        let bit = (src[i >> 3] >> (i & 7)) & 1;
        dst[*pos >> 3] |= bit << (*pos & 7);
        *pos += 1;
    }
}

fn get_bits(src: &[u8], pos: &mut usize, n: usize, dst: &mut [u8]) {
    for i in 0..n {
        let bit = (src[*pos >> 3] >> (*pos & 7)) & 1;
        dst[i >> 3] |= bit << (i & 7);
        *pos += 1;
    }
}

/// The uncompressed signature of a compact one: the points its verifier
/// rebuilds, as affine points. `None` when the compact signature does not
/// decode that far.
pub fn uncompressed_from_compact<L: HdLevel>(
    sig: &ParsedSignature<L>,
    pk: &ParsedPublicKey<L>,
    message: &[u8],
) -> Option<UncompressedSignature<L>> {
    let chal = challenge_limbs::<L>(sig, pk, message)?;
    let c = recover_challenge::<L>(&pk.a_pk, pk.hint_pk_p, pk.hint_pk_q, &chal)?;
    let rsp = recover_response::<L>(
        &c,
        &sig.a_com,
        sig.hint_com_p,
        sig.hint_com_q,
        ResponseScalars {
            a: sig.a,
            b: sig.b,
            c_or_d: sig.c_or_d,
            q: sig.q.low_w(),
        },
    )?;
    let (x1, y1) = jac_to_affine(&rsp.phi_rsp_r_com);
    let (x2, y2) = jac_to_affine(&rsp.phi_rsp_s_com);
    Some(UncompressedSignature {
        a_com: sig.a_com.clone(),
        q: sig.q,
        r1: ImagePoint::Affine(x1, y1),
        r2: ImagePoint::Affine(x2, y2),
    })
}

/// The wire layout of a signature whose points are affine.
pub fn encode_uncompressed<L: HdLevel>(sig: &UncompressedSignature<L>) -> Option<Vec<u8>> {
    let fp = L::FP2_BYTES / 2;
    let p_bits = L::P_BITS as usize;
    let mut out = vec![0u8; uncompressed_bytes::<L>()];
    let mut pos = 0usize;
    let fp2 = |x: &Fp2<L>, pos: &mut usize, out: &mut [u8]| {
        let e = x.encode();
        put_bits(out, pos, p_bits, &e[..fp]);
        put_bits(out, pos, p_bits, &e[fp..2 * fp]);
    };
    fp2(&sig.a_com, &mut pos, &mut out);
    let q = sig.q.shr(2).to_le_bytes();
    put_bits(&mut out, &mut pos, (L::E_EMBED - 2) as usize, &q);
    let mut signs = [0u8; 1];
    for (k, r) in [&sig.r1, &sig.r2].into_iter().enumerate() {
        let (x, s) = match r {
            ImagePoint::Affine(x, y) => (x, sign::<L>(y)),
            ImagePoint::Compressed(x, s) => (x, *s),
        };
        fp2(x, &mut pos, &mut out);
        signs[0] |= (s as u8) << k;
    }
    put_bits(&mut out, &mut pos, 2, &signs);
    (pos == uncompressed_bits::<L>()).then_some(out)
}

/// Decode the wire layout (strict): the points come out as `x` and a sign.
pub fn parse_uncompressed<L: HdLevel>(bytes: &[u8]) -> Result<UncompressedSignature<L>, HdReject> {
    if bytes.len() != uncompressed_bytes::<L>() {
        return Err(HdReject::MalformedInput);
    }
    let fp = L::FP2_BYTES / 2;
    let p_bits = L::P_BITS as usize;
    let mut pos = 0usize;
    let fp2 = |pos: &mut usize| {
        let mut enc = [0u8; MAX_FP2_BYTES];
        get_bits(bytes, pos, p_bits, &mut enc[..fp]);
        get_bits(bytes, pos, p_bits, &mut enc[fp..2 * fp]);
        Fp2::<L>::decode(&enc[..2 * fp]).ok_or(HdReject::MalformedInput)
    };
    let a_com = fp2(&mut pos)?;
    let mut buf = [0u8; 8 * NL];
    get_bits(bytes, &mut pos, (L::E_EMBED - 2) as usize, &mut buf);
    let q = U6::from_le_bytes(&buf)
        .shl(2)
        .wrapping_add(&U6::from_u64(3));
    let x1 = fp2(&mut pos)?;
    let x2 = fp2(&mut pos)?;
    let mut signs = [0u8; 1];
    get_bits(bytes, &mut pos, 2, &mut signs);
    let last = bytes[bytes.len() - 1];
    if pos % 8 != 0 && last >> (pos % 8) != 0 {
        return Err(HdReject::MalformedInput);
    }
    Ok(UncompressedSignature {
        a_com,
        q,
        r1: ImagePoint::Compressed(x1, signs[0] & 1 == 1),
        r2: ImagePoint::Compressed(x2, signs[0] & 2 == 2),
    })
}

/// The challenge of a signature under a key, as the compact verifier
/// computes it: the hash of the key's bytes, `A_com` and the message.
pub fn uncompressed_challenge<L: HdLevel>(
    a_com: &Fp2<L>,
    pk: &ParsedPublicKey<L>,
    message: &[u8],
) -> Option<[u64; 4]> {
    let mut pkb = [0u8; MAX_PK_WIRE_BYTES];
    let n = encode_public_key::<L>(&pk.a_pk, pk.hint_pk_p, pk.hint_pk_q, &mut pkb)?;
    let len = hd_challenge_len::<L>();
    let mut chal = [0u8; MAX_CHAL_BYTES];
    hd_challenge::<L>(&pkb[..n], a_com, message, &mut chal[..len]);
    let mut limbs = [0u64; 4];
    for (i, limb) in limbs.iter_mut().enumerate() {
        *limb = u64::from_le_bytes(chal[i * 8..i * 8 + 8].try_into().unwrap());
    }
    Some(limbs)
}

/// The challenge curve alone: the first half of `recover_challenge_prof`
/// without the image points, the lifts, the pairing and the rescaled basis.
/// Sub-slots 0 to 2.
fn challenge_curve<L: HdLevel, P: Profiler>(
    a_pk: &Fp2<L>,
    hp: u32,
    hq: u32,
    chal: &[u64],
    prof: &mut P,
) -> Option<EcCurve<L>> {
    let f = L::TWO_ADIC_EXPONENT;
    let to_kernel = (f - L::LAMBDA - 2) as usize;
    let mut e_pk = EcCurve::from_a(a_pk)?;
    e_pk.normalize_a24();

    let t = prof.now();
    let (p_pk, q_pk) = hd_torsion_basis::<L>(a_pk, hp, hq)?;
    prof.sub_add(0, prof.now() - t);
    let t = prof.now();
    let pmq = jac_add(&p_pk, &q_pk.neg(), &e_pk);
    let base = EcBasis::new(p_pk.to_xz(), q_pk.to_xz(), pmq.to_xz());
    // the kernel generator of order 2^(lambda + 2), as the compact verifier
    let basis_lamb2 = ec_dbl_iter_basis(&base, to_kernel, &mut e_pk);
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
    let mut e_chal = iso_isogeny_2chain_eval(&e_pk, &kernel, L::LAMBDA + 2, &mut [])?;
    e_chal.normalize();
    e_chal.normalize_a24();
    prof.sub_add(2, prof.now() - t);
    Some(e_chal)
}

/// The point on `E_chl: y^2 = x (x^2 + A x + 1)`, or `None`.
fn image_point<L: HdLevel>(r: &ImagePoint<L>, a: &Fp2<L>) -> Option<JacPoint<L>> {
    let rhs = |x: &Fp2<L>| x.sqr().add(&a.mul(x)).add(&Fp2::one()).mul(x);
    let (x, y) = match r {
        ImagePoint::Affine(x, y) => {
            if !bool::from(y.sqr().ct_equal(&rhs(x))) {
                return None;
            }
            (x.clone(), y.clone())
        }
        ImagePoint::Compressed(x, s) => {
            let y2 = rhs(x);
            let y = y2.sqrt();
            if !bool::from(y.sqr().ct_equal(&y2)) {
                return None;
            }
            let y = if sign::<L>(&y) == *s { y } else { y.neg() };
            (x.clone(), y)
        }
    };
    Some(JacPoint {
        x,
        y,
        z: Fp2::one(),
    })
}

/// The setup of the chain from an uncompressed signature: the challenge
/// curve, the basis of `E_com`, the checks of Appendix A.1, then the
/// second half of `build_setup_prof` as it stands.
fn setup<L: HdLevel, P: Profiler>(
    sig: &UncompressedSignature<L>,
    pk: &ParsedPublicKey<L>,
    chal: &[u64],
    light: bool,
    skip_primality: bool,
    prof: &mut P,
) -> Result<Setup<L>, HdReject> {
    let t0 = prof.now();
    // The key's hints are checked as in the compact verifier; E_com comes
    // without hints, and the verifier finds the canonical ones.
    if canonical_hints::<L>(&pk.a_pk) != Some((pk.hint_pk_p, pk.hint_pk_q)) {
        return Err(HdReject::NonCanonicalHint);
    }
    let (hcp, hcq) = canonical_hints::<L>(&sig.a_com).ok_or(HdReject::BadCurve)?;
    prof.sub_add(16, prof.now() - t0);

    let mut e_chal = challenge_curve::<L, P>(&pk.a_pk, pk.hint_pk_p, pk.hint_pk_q, chal, prof)
        .ok_or(HdReject::ChallengeRecovery)?;

    let r = L::R;
    let t = prof.now();
    let (p_com, q_com) =
        hd_torsion_basis::<L>(&sig.a_com, hcp, hcq).ok_or(HdReject::ResponseRecovery)?;
    prof.sub_add(6, prof.now() - t);
    let t = prof.now();
    let mut e_com = EcCurve::<L>::from_a(&sig.a_com).ok_or(HdReject::BadCurve)?;
    e_com.normalize_a24();
    let rescale = (L::TWO_ADIC_EXPONENT - r) as usize;
    let r_com = jac_dbl_iter(&p_com, rescale, &e_com);
    let s_com = jac_dbl_iter(&q_com, rescale, &e_com);
    prof.sub_add(7, prof.now() - t);

    // R1 and R2 as points of E_chl
    let t = prof.now();
    let r1 = image_point::<L>(&sig.r1, &e_chal.a).ok_or(HdReject::MalformedInput)?;
    let r2 = image_point::<L>(&sig.r2, &e_chal.a).ok_or(HdReject::MalformedInput)?;
    prof.sub_add(3, prof.now() - t);

    // A.1, first check: [2^r] R1 = [2^r] R2 = 0
    let t = prof.now();
    for p in [&r1, &r2] {
        let top = jac_dbl_iter(p, r as usize, &e_chal);
        if !bool::from(top.z.ct_is_zero()) {
            return Err(HdReject::ResponseRecovery);
        }
    }
    prof.sub_add(9, prof.now() - t);

    // A.1, second check: e(R1, R2) = e(P1, P2)^q with e(P1, P2) of exact
    // order 2^r, which gives R1 and R2 a basis of E_chl[2^r] as well.
    let t = prof.now();
    let rms = jac_add(&r_com, &s_com.neg(), &e_com).to_xz();
    let w_com = weil(r, &r_com.to_xz(), &s_com.to_xz(), &rms, &mut e_com);
    let mut w = w_com.clone();
    for _ in 0..r - 1 {
        w = w.sqr();
    }
    if !bool::from(w.ct_equal(&Fp2::<L>::one().neg())) {
        return Err(HdReject::PairingOrder);
    }
    let r12 = jac_add(&r1, &r2.neg(), &e_chal).to_xz();
    let w_chl = weil(r, &r1.to_xz(), &r2.to_xz(), &r12, &mut e_chal);
    let q4 = sig.q.low_w();
    let qb = (q4 & W::mask(r)).to_le_bytes();
    let mut ql = [0u64; 8];
    for (i, c) in qb.chunks_exact(8).enumerate().take(8) {
        ql[i] = u64::from_le_bytes(c.try_into().unwrap());
    }
    if !bool::from(w_chl.ct_equal(&w_com.pow_vartime(&ql))) {
        return Err(HdReject::ResponseRecovery);
    }
    prof.sub_add(8, prof.now() - t);
    let t1 = prof.now();
    prof.add(SLOT_BASIS, t1 - t0);

    // From here on: build_setup_prof after its response recovery, with
    // R1 and R2 in the place of the rebuilt images.
    let ts = prof.now();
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
    let (a1u, a2u) = norm_equation_2f_minus_q(L::E_EMBED, &sig.q).ok_or(if skip_primality {
        HdReject::DegreeNotGood
    } else {
        HdReject::NormEquation
    })?;
    prof.sub_add(11, prof.now() - tg);
    let a1 = a1u.low_w();
    let a2 = a2u.low_w();
    let m = a2.trailing_zeros() as usize;
    if m > MAX_GLUING_M {
        return Err(HdReject::GluingBound);
    }
    let lamb4 = q4.low_u64() & 3;
    let t3 = prof.now();
    prof.add(SLOT_SETUP, t3 - t1);

    let lambda = q4.inv_odd() & W::mask(L::R);
    let bits = L::R as usize + 1;
    let tables = [
        FixedBase::new(&r_com, bits, &e_com),
        FixedBase::new(&s_com, bits, &e_com),
        FixedBase::new(&r1, bits, &e_chal),
        FixedBase::new(&r2, bits, &e_chal),
    ];
    let to4 = (L::R - 2) as usize;
    let p1_4 = tables[0].pts[to4].clone();
    let q1_4 = tables[1].pts[to4].clone();
    let (t1, t2, mt) = make_canonical(&p1_4, &q1_4, &mut e_com).ok_or(HdReject::CanonicalCom)?;
    let r2_4 = tables[2].pts[to4].clone();
    let mut s2_4 = tables[3].pts[to4].clone();
    if lamb4 == 3 {
        s2_4 = jac_add(&jac_dbl(&s2_4, &e_chal), &s2_4, &e_chal);
    }
    let (u1, _u2, mu) = make_canonical(&r2_4, &s2_4, &mut e_chal).ok_or(HdReject::CanonicalChal)?;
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
    let k = (L::R - 3 - m as u32) as usize;
    let points_m: [JacPoint<L>; 4] = core::array::from_fn(|i| tables[i].pts[k].clone());
    let t4 = prof.now();
    prof.add(SLOT_SETUP, t4 - t3);
    prof.sub_add(12, t4 - t3);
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
        r: L::R,
        e1: L::E1,
        bound: None,
        strict: None,
        light,
    })
}

fn verify_prof<L: HdLevel, P: Profiler>(
    sig: &UncompressedSignature<L>,
    pk: &ParsedPublicKey<L>,
    chal: &[u64],
    opts: &HdVerifyOptions,
    prof: &mut P,
) -> (Result<(), HdReject>, HdVerifyReport) {
    let s = match setup(sig, pk, chal, opts.light, opts.skip_primality, prof) {
        Ok(s) => s,
        Err(e) => return (Err(e), HdVerifyReport::default()),
    };
    self_derived_check(&s, opts, prof)
}

/// Verify an uncompressed signature under a compact key: the challenge
/// hash, the checks of the module and the compact verifier's chain.
pub fn hd_verify_uncompressed<L: HdLevel>(
    sig: &UncompressedSignature<L>,
    pk: &ParsedPublicKey<L>,
    message: &[u8],
    opts: &HdVerifyOptions,
) -> (Result<(), HdReject>, HdVerifyReport) {
    let chal = match uncompressed_challenge::<L>(&sig.a_com, pk, message) {
        Some(c) => c,
        None => return (Err(HdReject::BadCurve), HdVerifyReport::default()),
    };
    verify_prof(sig, pk, &chal, opts, &mut NoProfiler)
}

/// [`hd_verify_uncompressed`] from the wire layout of the module and the
/// compact key's bytes.
pub fn hd_verify_uncompressed_bytes<L: HdLevel>(
    signature: &[u8],
    public_key: &[u8],
    message: &[u8],
    opts: &HdVerifyOptions,
) -> (Result<(), HdReject>, HdVerifyReport) {
    let sig = match parse_uncompressed::<L>(signature) {
        Ok(s) => s,
        Err(e) => return (Err(e), HdVerifyReport::default()),
    };
    let pk = match parse_public_key::<L>(public_key) {
        Ok(p) => p,
        Err(e) => return (Err(e), HdVerifyReport::default()),
    };
    hd_verify_uncompressed(&sig, &pk, message, opts)
}

/// The verification after the challenge hash, timed per phase with the
/// caller's counter: the verdict, the slots of [`crate::hd::profile`] and
/// the sub-slots in the meaning of [`UNCOMPRESSED_SUB_NAMES`].
#[allow(clippy::type_complexity)]
pub fn hd_verify_uncompressed_profiled<L: HdLevel>(
    sig: &UncompressedSignature<L>,
    pk: &ParsedPublicKey<L>,
    chal: &[u64],
    opts: &HdVerifyOptions,
    clock: &dyn Fn() -> u64,
) -> (Result<(), HdReject>, [u64; SLOTS], [u64; SUB_SLOTS]) {
    let mut prof = CycleProfiler::new(clock);
    let (verdict, _) = verify_prof(sig, pk, chal, opts, &mut prof);
    (verdict, prof.slots, prof.subs)
}
