//! MIKE key compatibility, the signer's side ("one key, both roles"),
//! experimental (feature `rk`): the SQIsign signing key of a MIKE key pair,
//! derived from the MIKE secret alone. MIKE is the key exchange of the MIKE
//! paper and its reference implementations (github.com/tensor-MIKE/mike_rs,
//! mike_py).
//!
//! Not audited, and the derivation is not constant time. The joint security
//! of one curve used for signing and for key agreement is not analysed.
//!
//! A MIKE secret at a set `(p, e, E_0, P_0, Q_0)` is an integer `s`; the
//! public key is `E_A = E_0 / <[4] K>` with `K = P_0 + [s] Q_0` on MIKE's
//! basis of `E_0[2^(e+2)]`, a `2^e`-walk from `E_0`, published in MIKE's
//! canonical form (`sqisign_verify::mike`). MIKE's `E_0` (`j =
//! 1728`, the Montgomery model with `A = -3 / sqrt 2`) and basis are
//! constants of the set and define what a secret means;
//! [`crate::mike::params`] carries them verbatim for the set SQIsign
//! shares, the level-I prime `3 * 2^324 - 1` with `e = 228`, with their
//! provenance and a digest. The published crate holds these public
//! constants and nothing else of MIKE.
//!
//! The derivation: the walk's codomain is recomputed from `s` on
//! MIKE's model ([`crate::mike::walk_codomain`]), MIKE's rule says whether the published
//! curve is that codomain or its Frobenius conjugate, and the target is the
//! published curve in SQIsign's canonical model; the basis is brought onto
//! SQIsign's `E_0: y^2 = x^3 + x` ([`crate::mike::onto_e0`]), the kernel's coordinates
//! on the precomputed basis are read by two discrete logarithms
//! ([`crate::mike::kernel_coordinates`]), conjugated by the action of `j` (Frobenius)
//! when the published curve is the conjugate, and handed to
//! [`crate::rk::secret_key_from_walk`]: the kernel's `O_0`-ideal of norm
//! `2^e` (a factor `1 + i` the generator carries is dropped, an
//! endomorphism of degree 2 that leaves the class and the codomain
//! unchanged), its prime-norm equivalent as key generation reduces
//! `D_mix`, `IdealToIsogeny` onto the target with the basis images, then
//! the hint and `M_sk`. One hop, no secret ideal: the hop-to-ideal step of
//! `RandSK` for a hop of length `e`. Deterministic in `s`: the randomness
//! of the ideal reduction and the translation is
//! `SHAKE256("sqisign-rs-mike-sk-v1" || s)` (the domain string is
//! provisional). The result's public key is
//! [`sqisign_verify::mike::public_key_from_mike`] of MIKE's encoding, which
//! the tests behind `mike-compat` check against the vendored mike_rs.

use crate::id2iso::{change_of_basis_matrix_tate, e0_basis_even, e0_curve};
use crate::mp::{Ibz, ShakeRng};
use crate::quat::{Mat2x2, Vec2};
use crate::rk::secret_key_from_walk;
use crate::sqisign::{Params, SecretKey};
use sha3::{Digest, Sha3_256};
use sqisign_verify::ec::basis::is_on_curve;
use sqisign_verify::ec::isogeny::iso_isogeny_2chain_from;
use sqisign_verify::ec::normalize::ec_apply_isomorphism;
use sqisign_verify::ec::point::{ec_dbl_iter, ec_ladder3pt};
use sqisign_verify::ec::{EcBasis, EcChangeCoordMatrix, EcCurve, EcPoint, MAX_ORDER_WORDS};
use sqisign_verify::fp::{Fp2, FpBackend};
use sqisign_verify::mike::{canonical_model, mike_canonical};
use sqisign_verify::params::Prime;
use sqisign_verify::precomp::PrimePrecomp;
use sqisign_verify::sqisign::PublicKey;
use zeroize::Zeroizing;

pub mod params;
pub use params::{MIKE_P324_3, MIKE_P324_3_SHA3_256, SETS};

/// Domain separator of the derivation's randomness (provisional).
pub const SK_DS: &[u8] = b"sqisign-rs-mike-sk-v1";

/// A MIKE parameter set as the derivation needs it: the prime, the length
/// of the walk, and MIKE's starting curve with its basis, in the crate's
/// `Fp2` encoding (`re || im`, little-endian; the same as mike_rs's).
#[derive(Clone, Copy, Debug)]
pub struct MikeSet {
    /// `f`, the two-adic exponent of `p + 1`.
    pub f: u32,
    /// `c`, the odd cofactor of `p = c 2^f - 1`.
    pub c: u64,
    /// `e`, the length of the walk; the kernel has order `2^e`.
    pub e: u32,
    /// Bytes of a MIKE secret, `ceil(e / 8)`.
    pub secret_bytes: usize,
    /// `A` of MIKE's Montgomery model of `E_0`.
    pub e0_a: &'static [u8],
    /// `x(P_0)` of MIKE's basis of `E_0[2^(e+2)]`.
    pub xp0: &'static [u8],
    /// `x(Q_0)`.
    pub xq0: &'static [u8],
    /// `x(P_0 - Q_0)`.
    pub xpq0: &'static [u8],
}

impl MikeSet {
    /// The set on the prime `L`, if the table has one.
    pub fn for_prime<L: Prime>() -> Option<&'static MikeSet> {
        SETS.iter()
            .copied()
            .find(|s| s.f == L::TWO_ADIC_EXPONENT && s.c == L::COFACTOR)
    }

    /// Whether `s` has the length and range of a secret of this set
    /// (`secret_bytes` bytes, below `2^e`).
    pub fn secret_in_range(&self, s: &[u8]) -> bool {
        if s.len() != self.secret_bytes {
            return false;
        }
        let spare = (8 * self.secret_bytes) as u32 - self.e;
        spare == 0 || s[self.secret_bytes - 1] >> (8 - spare) == 0
    }

    /// Fingerprint of the set: `SHA3-256` over a tag, `f`, `c`, `e` and the
    /// four length-prefixed byte strings. The generator records it next to
    /// the table and the crate's tests recompute it.
    pub fn digest(&self) -> [u8; 32] {
        let mut h = Sha3_256::new();
        h.update(b"sqisign-rs MIKE set v1");
        h.update(self.f.to_le_bytes());
        h.update(self.c.to_le_bytes());
        h.update(self.e.to_le_bytes());
        for b in [self.e0_a, self.xp0, self.xq0, self.xpq0] {
            h.update((b.len() as u32).to_le_bytes());
            h.update(b);
        }
        h.finalize().into()
    }

    /// MIKE's model of `E_0` and its basis on the crate's prime `L`.
    /// `None` if the set is not on this prime or the bytes do not decode.
    pub fn e0<L: FpBackend>(&self) -> Option<(EcCurve<L>, EcBasis<L>)> {
        if self.f != L::TWO_ADIC_EXPONENT || self.c != L::COFACTOR {
            return None;
        }
        let curve = EcCurve::<L>::from_a(&Fp2::<L>::decode(self.e0_a)?)?;
        let basis = EcBasis::new(
            EcPoint::from_x(Fp2::<L>::decode(self.xp0)?),
            EcPoint::from_x(Fp2::<L>::decode(self.xq0)?),
            EcPoint::from_x(Fp2::<L>::decode(self.xpq0)?),
        );
        Some((curve, basis))
    }
}

/// The isomorphism from MIKE's model of `E_0` (`j = 1728`, two-torsion at
/// `x = 0`, `sqrt 2` and `1 / sqrt 2`) onto `E_0: y^2 = x^3 + x`: `x ->
/// lambda (x - r)` with `r` the two-torsion abscissa with `2 r^2 = 1` and
/// `lambda^2 = -2`, determined up to the automorphism `x -> -x` of `E_0`
/// (the endomorphism `i`, which does not change the codomain of a walk).
/// `basis` spans `E_0[2^(e+2)]`. Returns the basis carried onto `E_0`;
/// `None` if the model is not the expected one or an image is off the
/// curve.
pub fn onto_e0<L: FpBackend>(curve: &EcCurve<L>, basis: &EcBasis<L>, e: u32) -> Option<EcBasis<L>> {
    let mut c = curve.clone();
    let mut r = None;
    for pt in [&basis.p, &basis.q, &basis.pmq] {
        let t2 = ec_dbl_iter(pt, (e + 1) as usize, &mut c);
        if bool::from(t2.z.ct_is_zero()) {
            return None;
        }
        let x = t2.x.mul(&t2.z.inv());
        let two_x2 = x.sqr().add(&x.sqr());
        if bool::from(two_x2.ct_is_one()) {
            r = Some(x);
        }
    }
    let r = r?;
    let lambda = Fp2::<L>::from_small(2).neg().sqrt();
    let m = EcChangeCoordMatrix {
        a: lambda.clone(),
        b: lambda.mul(&r).neg(),
        c: Fp2::zero(),
        d: Fp2::one(),
    };
    let mut b = basis.clone();
    ec_apply_isomorphism(&mut b.p, &m);
    ec_apply_isomorphism(&mut b.q, &m);
    ec_apply_isomorphism(&mut b.pmq, &m);
    let e0 = e0_curve::<L>();
    for pt in [&b.p, &b.q, &b.pmq] {
        if !bool::from(is_on_curve(&pt.x.mul(&pt.z.inv()), &e0)) {
            return None;
        }
    }
    Some(b)
}

/// `s` as a scalar in the curve layer's words, little-endian.
fn scalar_words(s: &[u8]) -> Zeroizing<[u64; MAX_ORDER_WORDS]> {
    let mut m = Zeroizing::new([0u64; MAX_ORDER_WORDS]);
    for (i, b) in s.iter().enumerate() {
        m[i / 8] |= (*b as u64) << (8 * (i % 8));
    }
    m
}

/// The codomain of the MIKE walk of the secret `s`: `E_0 / <[4] K>`, `K =
/// P_0 + [s] Q_0` on MIKE's model and basis, computed as MIKE computes it
/// (the three-point ladder, then the chain of 4-isogenies whose last
/// 4-torsion point gives the codomain), in SQIsign's canonical model.
/// `None` if the set is not on this prime, `s` is out of range, or the
/// kernel has the wrong order.
pub fn walk_codomain<L: FpBackend>(set: &MikeSet, s: &[u8]) -> Option<EcCurve<L>> {
    if !set.secret_in_range(s) {
        return None;
    }
    let (mut e0m, bm) = set.e0::<L>()?;
    e0m.normalize_curve_and_a24();
    let m = scalar_words(s);
    let k = Zeroizing::new(ec_ladder3pt(
        &m[..L::ORDER_WORDS],
        &bm.p,
        &bm.q,
        &bm.pmq,
        &e0m,
    )?);
    iso_isogeny_2chain_from(&e0m, &k, set.e + 2)
}

/// Coordinates of the MIKE kernel `[4] K`, `K = P_0 + [s] Q_0`, on the basis
/// `[2^(f-e)] (P_0, Q_0)` of `E_0[2^e]` (the precomputed basis doubled
/// down), from MIKE's basis of `E_0[2^(e+2)]` brought onto `E_0` by
/// [`onto_e0`]: two Tate-pairing discrete logarithms, then `mat (1, s)`
/// reduced modulo `2^e`. `s` is little-endian.
pub fn kernel_coordinates<L: FpBackend + PrimePrecomp, const N: usize>(
    basis0: &EcBasis<L>,
    s: &[u8],
    e: u32,
) -> Option<Vec2<N>> {
    let mut e0 = e0_curve::<L>();
    let b0: EcBasis<L> = e0_basis_even::<L>();
    let mat: Mat2x2<N> = change_of_basis_matrix_tate(basis0, &b0, &mut e0, e + 2)?;
    let s_int = Zeroizing::new(Ibz::<N>::from_le_bytes(s));
    let v = Zeroizing::new(mat.eval(&Vec2([Ibz::one(), *s_int])));
    let two_e = Ibz::<N>::one().mul_2exp(e);
    Some(Vec2([v.0[0].modulo(&two_e), v.0[1].modulo(&two_e)]))
}

/// The SQIsign key pair of the MIKE key pair with secret `s` (its
/// `secret_bytes`, little-endian, as MIKE encodes it), and whether MIKE's
/// canonical form publishes the Frobenius conjugate of the walk's codomain
/// (the kernel was then conjugated to reach it). The public key is
/// [`sqisign_verify::mike::public_key_from_mike`] of the MIKE public key.
/// Deterministic in `s`. `None` if the set is not on the level's prime, `s`
/// is out of range, or a translation fails.
#[allow(clippy::type_complexity)]
pub fn secret_key_from_mike<L: FpBackend + PrimePrecomp, const N: usize>(
    params: &Params<N>,
    set: &MikeSet,
    s: &[u8],
) -> Option<((PublicKey<L>, SecretKey<L, N>), bool)> {
    let codomain = walk_codomain::<L>(set, s)?;
    let (published, conjugate) = mike_canonical::<L>(&codomain.a)?;
    let target = canonical_model::<L>(&published)?;
    let (e0m, bm) = set.e0::<L>()?;
    let basis0 = onto_e0(&e0m, &bm, set.e)?;
    let c = Zeroizing::new(kernel_coordinates::<L, N>(&basis0, s, set.e)?);
    let two_e = Ibz::<N>::one().mul_2exp(set.e);
    let k = Zeroizing::new(if conjugate {
        let v = Zeroizing::new(params.act.action_j.eval(&c));
        Vec2([v.0[0].modulo(&two_e), v.0[1].modulo(&two_e)])
    } else {
        *c
    });
    let mut rng = ShakeRng::from_parts(&[SK_DS, s]);
    let pair = secret_key_from_walk::<L, N>(params, set.e, &k, &target, &mut rng)?;
    Some((pair, conjugate))
}

#[cfg(test)]
mod tests {
    use super::*;
    use sqisign_verify::params::{P324_3, P500_27};

    /// The table's digest is the one the generator recorded; the set is on
    /// the level-I prime; MIKE's `E_0` decodes and has `j = 1728`.
    #[test]
    fn table_is_as_generated() {
        assert_eq!(MIKE_P324_3.digest(), MIKE_P324_3_SHA3_256);
        assert!(MikeSet::for_prime::<P500_27>().is_none());
        let set = MikeSet::for_prime::<P324_3>().expect("the shared set");
        assert_eq!((set.f, set.c, set.e, set.secret_bytes), (324, 3, 228, 29));
        let (mut e0m, bm) = set.e0::<P324_3>().expect("E_0 decodes");
        assert!(bool::from(
            e0m.j_inv().ct_equal(&Fp2::<P324_3>::from_small(1728))
        ));
        assert!(onto_e0(&e0m, &bm, set.e).is_some());
        e0m.normalize_curve_and_a24();
        let s = [3u8; 29];
        assert!(set.secret_in_range(&s));
        assert!(!set.secret_in_range(&[0xffu8; 29]));
        assert!(!set.secret_in_range(&[3u8; 28]));
    }
}
