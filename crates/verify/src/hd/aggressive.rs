//! The aggressive format: a label in place of the degree, and no image
//! check.
//!
//! The chain of the verifier depends on the integers `(a1, a2)` of the Kani
//! matrices, on the degree `q` and on the response matrix only through
//! their residues modulo `2^r`, and only up to a common odd factor. The
//! aggressive signature therefore carries the class of a compact signature
//! under that scaling, by its member with `a1 = 1`:
//!
//! ```text
//! Re(A_com) | Im(A_com) | c / 2 | a | b | c_or_d | hint_com_P | hint_com_Q
//!  ⌈log2 p⌉   ⌈log2 p⌉    r − 2   r   r     r          8            8      bits
//! ```
//!
//! `2 ⌈log2 p⌉ + (r − 2) + 3 r + 16` bits: 1022, 1560 and 2052 bits, that
//! is 128, 195 and 257 bytes at levels I, III and V. Here `c = a2 / a1`
//! modulo `2^(r−1)`, an even residue, and the scalars are those of the
//! compact signature divided by `a1` modulo `2^r`. The verifier sets
//! `a1 = 1`, `a2 = c` and `q = −(1 + c²) mod 2^r`.
//!
//! Three verifiers read the format:
//!
//! * the **fast** one ([`aggressive_verify_bytes`]) accepts when the middle
//!   test passes: no sum of two squares, no primality test, no image;
//! * the **strict** one ([`aggressive_verify_strict_bytes`]) also evaluates
//!   the image of `(P_com, 0, 0, 0)`, recovers from it the integers
//!   `(b1, b2)` of the response and with them its degree
//!   `2^e − b1² − b2²`;
//! * [`aggressive_to_compact`] is the strict one followed by the
//!   conversion to the compact format.
//!
//! # Canonical form
//!
//! Four changes of an accepted signature are known to be accepted too.
//! The decoder rejects all but one member of each family:
//!
//! 1. *The top bit of `c`*: `c` and `c + 2^(r−1)` give the same chain. It
//!    is not transmitted.
//! 2. *The sign of `c`*: `c` and `−c` are both accepted with the same
//!    scalars (the Kani endomorphism of the conjugate of `a1 + a2 i`).
//!    Rule: the odd part of `c` is 1 modulo 4, that is, bit `v2(c) + 1` of
//!    `c` is zero.
//! 3. *The sign of the scalars*: `(a, b, c_or_d)` and its negative. Rule:
//!    bit 1 of the first odd scalar among `a` and `b` is zero.
//! 4. *The top bits of the odd scalars*: the response matrix times
//!    `1 + 2^(r−1)`, which flips the bit of weight `2^(r−1)` of every odd
//!    scalar and of no even one. (It is one bit when one transmitted
//!    scalar is odd, two or three otherwise.) Rule: the top bit of the
//!    first odd scalar among `a` and `b` is zero.
//!
//! Rules 3 and 4 together: of the four multiples of the response matrix by
//! `±1` and `±(1 + 2^(r−1))`, the format carries the one whose first odd
//! scalar among `a` and `b` has bits 1 and `r − 1` zero.
//!
//! [`canonical_label`] and [`canonical_scalars`] apply the rules;
//! [`compact_to_aggressive`] is the encoder.

use crate::fp::{Fp2, FpBackend};

use super::hd_verify::HdReject;
use super::kani::norm_equation_2f_minus_q;
use super::params::{HdLevel, MAX_FP2_BYTES};
use super::profile::NoProfiler;
use super::self_contained::{
    hd_verify_rule, HalfChains, HdSignature, HdVerifyOptions, HdVerifyReport, ImageRule,
    KernelPoints,
};
use super::uint::U6;
use super::wide::{W, W_LIMBS};
use super::wire::{
    challenge_limbs_of, get_bits, parse_public_key, parse_signature, put_bits, ParsedPublicKey,
    ParsedSignature,
};

/// A decoded aggressive signature.
#[derive(Clone, Debug)]
pub struct ParsedAggressive<L: FpBackend> {
    pub a_com: Fp2<L>,
    /// The label: even, nonzero, below `2^(r−1)`.
    pub c: W,
    pub a: W,
    pub b: W,
    pub c_or_d: W,
    pub hint_com_p: u32,
    pub hint_com_q: u32,
}

/// The options of the verifiers of this module unless others are given:
/// two kernel points, one half-chain, the lighter computations.
pub const AGGRESSIVE_OPTIONS: HdVerifyOptions = HdVerifyOptions {
    kernel_points: KernelPoints::TwoWithImageCheck,
    half_chains: HalfChains::One,
    light: true,
    skip_primality: true,
};

/// The bits of an aggressive signature: `2 ⌈log2 p⌉ + (r − 2) + 3 r + 16`.
pub const fn aggressive_wire_bits<L: HdLevel>() -> usize {
    (2 * L::P_BITS + (L::R - 2) + 3 * L::R + 16) as usize
}

/// The bytes of an aggressive signature.
pub const fn aggressive_wire_bytes<L: HdLevel>() -> usize {
    aggressive_wire_bits::<L>().div_ceil(8)
}

/// The label of rule 2: `c` or `−c` modulo `2^(r−1)`, the one whose odd
/// part is 1 modulo 4. `c` is even and nonzero modulo `2^(r−1)`.
pub fn canonical_label(c: W, r: u32) -> W {
    let half = W::mask(r - 1);
    let c = c & half;
    if label_is_canonical(c, r) {
        c
    } else {
        c.wrapping_neg() & half
    }
}

/// Rule 2 for a label below `2^(r−1)`.
pub fn label_is_canonical(c: W, r: u32) -> bool {
    let m = c.trailing_zeros();
    // bit m + 1 of c, if the label has one: a label with v2(c) = r − 2 is
    // its own negative, and the verifier rejects it for its valuation
    m + 1 >= r - 1 || !c.bit(m as usize + 1)
}

/// The scalars of rules 3 and 4, modulo `2^r`.
pub fn canonical_scalars(a: W, b: W, c_or_d: W, r: u32) -> (W, W, W) {
    let mask = W::mask(r);
    let (mut a, mut b, mut t) = (a & mask, b & mask, c_or_d & mask);
    // rule 3: the sign
    let first_odd = if a.is_odd() { a } else { b };
    if first_odd.is_odd() && first_odd.bit(1) {
        a = a.wrapping_neg() & mask;
        b = b.wrapping_neg() & mask;
        t = t.wrapping_neg() & mask;
    }
    // rule 4: the top bits of the odd scalars
    let first_odd = if a.is_odd() { a } else { b };
    if first_odd.is_odd() && first_odd.bit(r as usize - 1) {
        let top = W::pow2(r - 1);
        let flip = |x: W| if x.is_odd() { x ^ top } else { x };
        a = flip(a);
        b = flip(b);
        t = flip(t);
    }
    (a, b, t)
}

/// Rules 3 and 4 for scalars below `2^r`.
pub fn scalars_are_canonical(a: W, b: W, c_or_d: W, r: u32) -> bool {
    canonical_scalars(a, b, c_or_d, r) == (a, b, c_or_d)
}

/// Decode an aggressive signature (strict): the length, the coordinates
/// below `p`, the padding, the label not zero, and the canonical form.
pub fn parse_aggressive<L: HdLevel>(bytes: &[u8]) -> Result<ParsedAggressive<L>, HdReject> {
    if bytes.len() != aggressive_wire_bytes::<L>() {
        return Err(HdReject::MalformedInput);
    }
    let fp = L::FP2_BYTES / 2;
    let p_bits = L::P_BITS as usize;
    let r = L::R;
    let mut pos = 0usize;

    let mut enc = [0u8; MAX_FP2_BYTES];
    get_bits(bytes, &mut pos, p_bits, &mut enc[..fp]);
    get_bits(bytes, &mut pos, p_bits, &mut enc[fp..2 * fp]);
    let a_com = Fp2::<L>::decode(&enc[..2 * fp]).ok_or(HdReject::MalformedInput)?;

    // c / 2 in r − 2 bits
    let mut buf = [0u8; 8 * W_LIMBS];
    get_bits(bytes, &mut pos, (r - 2) as usize, &mut buf);
    let c = W::from_le_bytes(&buf) << 1;

    let mut scalar = || {
        let mut buf = [0u8; 8 * W_LIMBS];
        get_bits(bytes, &mut pos, r as usize, &mut buf);
        W::from_le_bytes(&buf)
    };
    let a = scalar();
    let b = scalar();
    let c_or_d = scalar();

    let mut h = [0u8; 2];
    get_bits(bytes, &mut pos, 16, &mut h);

    debug_assert_eq!(pos, aggressive_wire_bits::<L>());
    let last = bytes[bytes.len() - 1];
    if pos % 8 != 0 && last >> (pos % 8) != 0 {
        return Err(HdReject::MalformedInput);
    }
    if c.is_zero() || !label_is_canonical(c, r) || !scalars_are_canonical(a, b, c_or_d, r) {
        return Err(HdReject::MalformedInput);
    }
    Ok(ParsedAggressive {
        a_com,
        c,
        a,
        b,
        c_or_d,
        hint_com_p: h[0] as u32,
        hint_com_q: h[1] as u32,
    })
}

/// Encode an aggressive signature into `out` (at least
/// [`aggressive_wire_bytes`] long); returns the length. `None` if the
/// label is odd, zero or not below `2^(r−1)`, or a hint exceeds a byte. The
/// fields are written as given: [`parse_aggressive`] reads the result back
/// only if they are in canonical form.
pub fn encode_aggressive<L: HdLevel>(sig: &ParsedAggressive<L>, out: &mut [u8]) -> Option<usize> {
    let n = aggressive_wire_bytes::<L>();
    let r = L::R;
    if out.len() < n || sig.hint_com_p > 255 || sig.hint_com_q > 255 {
        return None;
    }
    if sig.c.is_zero() || sig.c.is_odd() || sig.c.bits() > r - 1 {
        return None;
    }
    let fp = L::FP2_BYTES / 2;
    let p_bits = L::P_BITS as usize;
    out[..n].iter_mut().for_each(|b| *b = 0);
    let mut pos = 0usize;
    let enc = sig.a_com.encode();
    let enc: &[u8] = enc.as_ref();
    put_bits(out, &mut pos, p_bits, &enc[..fp]);
    put_bits(out, &mut pos, p_bits, &enc[fp..2 * fp]);
    put_bits(out, &mut pos, (r - 2) as usize, &(sig.c >> 1).to_le_bytes());
    let mask = W::mask(r);
    for s in [sig.a, sig.b, sig.c_or_d] {
        put_bits(out, &mut pos, r as usize, &(s & mask).to_le_bytes());
    }
    put_bits(
        out,
        &mut pos,
        16,
        &[sig.hint_com_p as u8, sig.hint_com_q as u8],
    );
    debug_assert_eq!(pos, aggressive_wire_bits::<L>());
    Some(n)
}

/// The aggressive form of a compact signature: with `(b1, b2)` the
/// integers of its degree, the label `b2 / b1` and the scalars divided by
/// `b1`, in canonical form. Anyone can compute it. `None` if the degree is
/// not one the compact verifier would take integers from.
pub fn compact_to_aggressive<L: HdLevel>(sig: &ParsedSignature<L>) -> Option<ParsedAggressive<L>> {
    let r = L::R;
    let mask = W::mask(r);
    let (b1, b2) = norm_equation_2f_minus_q(L::E_EMBED, &sig.q)?;
    let (b1, b2) = (b1.low_w(), b2.low_w());
    if !b1.is_odd() || b2.is_zero() || b2.is_odd() {
        return None;
    }
    let lam = b1.inv_odd() & mask;
    let c = canonical_label(lam.wrapping_mul(b2), r);
    let (a, b, c_or_d) = canonical_scalars(
        lam.wrapping_mul(sig.a),
        lam.wrapping_mul(sig.b),
        lam.wrapping_mul(sig.c_or_d),
        r,
    );
    Some(ParsedAggressive {
        a_com: sig.a_com.clone(),
        c,
        a,
        b,
        c_or_d,
        hint_com_p: sig.hint_com_p,
        hint_com_q: sig.hint_com_q,
    })
}

/// [`compact_to_aggressive`] on bytes: the aggressive signature into `out`,
/// its length returned.
pub fn compact_to_aggressive_bytes<L: HdLevel>(
    compact: &[u8],
    out: &mut [u8],
) -> Result<usize, HdReject> {
    let sig = parse_signature::<L>(compact)?;
    let agg = compact_to_aggressive::<L>(&sig).ok_or(HdReject::DegreeNotGood)?;
    encode_aggressive::<L>(&agg, out).ok_or(HdReject::MalformedInput)
}

fn run<L: HdLevel>(
    sig: &ParsedAggressive<L>,
    pk: &ParsedPublicKey<L>,
    message: &[u8],
    opts: &HdVerifyOptions,
    rule: ImageRule,
) -> (Result<Option<(W, W)>, HdReject>, HdVerifyReport) {
    match challenge_limbs_of::<L>(&sig.a_com, pk, message) {
        Some(chal) => run_transcript(sig, pk, &chal, opts, rule),
        None => (Err(HdReject::BadCurve), HdVerifyReport::default()),
    }
}

fn run_transcript<L: HdLevel>(
    sig: &ParsedAggressive<L>,
    pk: &ParsedPublicKey<L>,
    chal: &[u64; 4],
    opts: &HdVerifyOptions,
    rule: ImageRule,
) -> (Result<Option<(W, W)>, HdReject>, HdVerifyReport) {
    let hdsig = HdSignature {
        a_pk: pk.a_pk.clone(),
        a_com: sig.a_com.clone(),
        hint_pk_p: pk.hint_pk_p,
        hint_pk_q: pk.hint_pk_q,
        hint_com_p: sig.hint_com_p,
        hint_com_q: sig.hint_com_q,
        chal_limbs: chal,
        resp_a: sig.a,
        resp_b: sig.b,
        resp_c_or_d: sig.c_or_d,
        // not read: the label stands for the degree
        q: U6::ZERO,
    };
    hd_verify_rule::<L, _>(&hdsig, opts, Some(sig.c), rule, &mut NoProfiler)
}

/// The fast verifier on a transcript of the identification protocol: the
/// challenge is given, not recomputed from a message. For tests that build
/// transcripts directly.
pub fn aggressive_verify_transcript_with<L: HdLevel>(
    sig: &ParsedAggressive<L>,
    pk: &ParsedPublicKey<L>,
    chal: &[u64; 4],
    opts: &HdVerifyOptions,
) -> Result<(), HdReject> {
    run_transcript(sig, pk, chal, opts, ImageRule::Skip)
        .0
        .map(|_| ())
}

/// The strict verifier on a transcript, as
/// [`aggressive_verify_transcript_with`].
pub fn aggressive_verify_strict_transcript_with<L: HdLevel>(
    sig: &ParsedAggressive<L>,
    pk: &ParsedPublicKey<L>,
    chal: &[u64; 4],
    opts: &HdVerifyOptions,
) -> Result<(W, W), HdReject> {
    run_transcript(sig, pk, chal, opts, ImageRule::Recover)
        .0
        .and_then(|b| b.ok_or(HdReject::HdImageMismatch))
}

/// The fast verifier on a parsed signature, with options (`skip_primality`
/// is not read: there is no degree to test). The fields are taken as
/// given; the canonical form is the decoder's test.
pub fn aggressive_verify_parsed_with<L: HdLevel>(
    sig: &ParsedAggressive<L>,
    pk: &ParsedPublicKey<L>,
    message: &[u8],
    opts: &HdVerifyOptions,
) -> (Result<(), HdReject>, HdVerifyReport) {
    let (verdict, report) = run(sig, pk, message, opts, ImageRule::Skip);
    (verdict.map(|_| ()), report)
}

/// The strict verifier on a parsed signature, with options: on acceptance,
/// the nonnegative integers `(b1, b2)` of the response, whose degree is
/// `2^e − b1² − b2²`.
pub fn aggressive_verify_strict_parsed_with<L: HdLevel>(
    sig: &ParsedAggressive<L>,
    pk: &ParsedPublicKey<L>,
    message: &[u8],
    opts: &HdVerifyOptions,
) -> (Result<(W, W), HdReject>, HdVerifyReport) {
    let (verdict, report) = run(sig, pk, message, opts, ImageRule::Recover);
    (
        verdict.and_then(|b| b.ok_or(HdReject::HdImageMismatch)),
        report,
    )
}

/// The fast verifier from bytes, with [`AGGRESSIVE_OPTIONS`].
pub fn aggressive_verify_bytes<L: HdLevel>(
    signature: &[u8],
    public_key: &[u8],
    message: &[u8],
) -> Result<(), HdReject> {
    aggressive_verify_bytes_with::<L>(signature, public_key, message, &AGGRESSIVE_OPTIONS)
}

/// The fast verifier from bytes, with options.
pub fn aggressive_verify_bytes_with<L: HdLevel>(
    signature: &[u8],
    public_key: &[u8],
    message: &[u8],
    opts: &HdVerifyOptions,
) -> Result<(), HdReject> {
    let sig = parse_aggressive::<L>(signature)?;
    let pk = parse_public_key::<L>(public_key)?;
    aggressive_verify_parsed_with(&sig, &pk, message, opts).0
}

/// The strict verifier from bytes, with [`AGGRESSIVE_OPTIONS`]: on
/// acceptance, the integers `(b1, b2)`.
pub fn aggressive_verify_strict_bytes<L: HdLevel>(
    signature: &[u8],
    public_key: &[u8],
    message: &[u8],
) -> Result<(W, W), HdReject> {
    aggressive_verify_strict_bytes_with::<L>(signature, public_key, message, &AGGRESSIVE_OPTIONS)
}

/// The strict verifier from bytes, with options.
pub fn aggressive_verify_strict_bytes_with<L: HdLevel>(
    signature: &[u8],
    public_key: &[u8],
    message: &[u8],
    opts: &HdVerifyOptions,
) -> Result<(W, W), HdReject> {
    let sig = parse_aggressive::<L>(signature)?;
    let pk = parse_public_key::<L>(public_key)?;
    aggressive_verify_strict_parsed_with(&sig, &pk, message, opts).0
}

/// The degree `2^e − b1² − b2²` of the integers that the strict verifier
/// returns.
pub fn degree_of_integers<L: HdLevel>(b1: W, b2: W) -> U6 {
    let (u1, u2) = (U6::from_w(&b1), U6::from_w(&b2));
    U6::pow2(L::E_EMBED)
        .wrapping_sub(&u1.wrapping_mul(&u1))
        .wrapping_sub(&u2.wrapping_mul(&u2))
}

/// The compact form of an aggressive signature that the strict verifier
/// accepts: the degree `q = 2^e − b1² − b2²` and the scalars multiplied by
/// `b1`. `NormEquation` if the compact verifier would not compute
/// `(b1, b2)` from `q` (it then has no compact form).
pub fn aggressive_to_compact<L: HdLevel>(
    sig: &ParsedAggressive<L>,
    pk: &ParsedPublicKey<L>,
    message: &[u8],
    opts: &HdVerifyOptions,
) -> Result<ParsedSignature<L>, HdReject> {
    let (b1, b2) = aggressive_verify_strict_parsed_with(sig, pk, message, opts).0?;
    let q = degree_of_integers::<L>(b1, b2);
    match norm_equation_2f_minus_q(L::E_EMBED, &q) {
        Some((x, y)) if x.low_w() == b1 && y.low_w() == b2 => {}
        _ => return Err(HdReject::NormEquation),
    }
    // the compact format has its own canonical multiple of the scalars
    let (a, b, c_or_d) = canonical_scalars(
        b1.wrapping_mul(sig.a),
        b1.wrapping_mul(sig.b),
        b1.wrapping_mul(sig.c_or_d),
        L::R,
    );
    Ok(ParsedSignature {
        a_com: sig.a_com.clone(),
        a,
        b,
        c_or_d,
        q,
        hint_com_p: sig.hint_com_p,
        hint_com_q: sig.hint_com_q,
    })
}

const _: () = assert!(aggressive_wire_bytes::<crate::params::P324_3>() == 128);
const _: () = assert!(aggressive_wire_bytes::<crate::params::P500_27>() == 195);
const _: () = assert!(aggressive_wire_bytes::<crate::params::P664_17>() == 257);
