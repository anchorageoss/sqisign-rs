//! Public-key re-randomisation (`RandPK`), experimental (feature `rk`): a
//! deterministic, secret-free walk from `E_pk` of two `2^(f-2)`-isogenies
//! whose kernels are read off `H_path(A(E_pk), rho)`, ending in a public key
//! of the same form as a fresh one. A verifier can derive a child public key
//! with this module alone; the matching secret-key transfer is
//! `sqisign_rs::rk::rand_sk`. The technique is PRISM-RK's (ePrint
//! 2026/1169), shown here on SQIsign keys; the profiles of [`hd`] follow the
//! checklist of conduition.io/cryptography/isogenies-intro ("Rerandomizable
//! Public Keys").
//!
//! Not audited. SQIsign signatures are not strongly unforgeable, so this is
//! key management shown on SQIsign keys and not a proposal to put SQIsign
//! signatures on a chain.
//!
//! `H_path`: `SHAKE256("sqisign-rs-rk-path-v1" || A(E_pk) || rho)` squeezed
//! into one index per hop, an integer `u` uniform in `[0, 3 2^(f-3))`,
//! drawn by rejection ([`draw_index`]): `f - 1` bits per draw
//! (`ceil((f-1)/8)` bytes, the bits above `f - 1` masked), accepted unless
//! `u >= 3 2^(f-3)`, i.e. unless bits `f-2` and `f-3` are both set. A draw
//! is accepted with probability `3/4`, so a hop costs `4/3` draws on average
//! and the index is unbiased. Hop `i` starts from the deterministic basis
//! `(P_i, Q_i)` of `E_{i-1}[2^f]` ([`ec_curve_to_basis_2f_to_hint`], the
//! basis convention `[2^(f-1)] Q_i = (0, 0)`) and takes the kernel point
//! `K_i = P_i + [u] Q_i` when `u < 2^(f-2)`, and `K_i = [s] P_i + Q_i` with
//! `s = 2 (u - 2^(f-2))` otherwise ([`hop_coefficients`]). `K_i` has order
//! `2^f`, and `<[4] K_i>` runs once through every cyclic subgroup of order
//! `2^(f-2)` as `u` runs through its range: the first `2^(f-2)` values give
//! the subgroups whose 2-torsion point is not `(0, 0)`, the other `2^(f-3)`
//! those above `(0, 0)`, `3 2^(f-3)` in all. The hop is the
//! `2^(f-2)`-isogeny with kernel `<[4] K_i>`, computed by the chain of
//! 4-isogenies of [`iso_isogeny_2chain_from`] (as SQIsign's challenge is:
//! a `2^(f-2)`-isogeny from a kernel point of order `2^f`), which reads the
//! codomain's canonical Montgomery model off the last 4-torsion point. That
//! chain takes a kernel point whose 2-torsion point is not `(0, 0)`; when
//! `K_i` lies above `(0, 0)` the hop first changes to the Montgomery model
//! of the same curve in which `[2^(f-1)] P_i` sits at `(0, 0)`
//! ([`hop_from_kernel`], [`model_with_origin_at`]), a change of
//! coordinates only. The hop degree is
//! `2^(f-2)` (322 / 498 / 662 bits) and the walk `2^(2f-4)` (644 / 996 /
//! 1324 bits). Each hop recomputes the deterministic basis on its own start
//! curve; the second hop may undo steps of the first.
//!
//! The endpoint's hint is `TorsionBasisToHint` at `2^t`, the torsion a
//! SQIsign public key carries its hint at (`lambda + 2`, [`key_torsion`]),
//! so `RandPK` takes `t`; the walk itself does not depend on it. The domain
//! string is provisional.

use crate::ec::basis::ec_curve_to_basis_2f_to_hint;
use crate::ec::isogeny::iso_isogeny_2chain_from;
use crate::ec::normalize::ec_apply_isomorphism;
use crate::ec::point::{ec_dbl, ec_dbl_iter, ec_ladder3pt};
use crate::ec::{EcBasis, EcChangeCoordMatrix, EcCurve, EcPoint, MAX_ORDER_WORDS};
use crate::fp::{Fp2, FpBackend};
use crate::precomp::{PrimePrecomp, EXTRA_TORSION};
use crate::rng::{Rng, ShakeRng};
use crate::sqisign::{public_key_to_bytes, PublicKey, VerifyParams, MAX_PUBLICKEY_BYTES};

pub mod hd;

/// Domain separator of `H_path` (provisional).
pub const PATH_DS: &[u8] = b"sqisign-rs-rk-path-v1";

/// Hops of the walk (`2^(f-2)` each).
pub const HOPS: usize = 2;

/// The walk's hop indices: `HOPS` little-endian integers in `[0, 3 2^(f-3))`.
pub type PathScalars = [[u64; MAX_ORDER_WORDS]; HOPS];

/// The torsion `2^t` a public key carries its hint at: `lambda + 2`, as key
/// generation computes it.
#[inline]
pub const fn key_torsion(params: &VerifyParams) -> u32 {
    params.challenge_bits + EXTRA_TORSION
}

/// Bit `i` of a little-endian word array.
#[inline]
fn bit(w: &[u64; MAX_ORDER_WORDS], i: usize) -> bool {
    (w[i / 64] >> (i % 64)) & 1 == 1
}

/// One hop index from the stream `xof` by rejection (the module
/// documentation): `f - 1` bits per draw, accepted when below `3 2^(f-3)`.
/// Returns the index and the number of draws it took.
pub fn draw_index<L: FpBackend>(xof: &mut impl Rng) -> ([u64; MAX_ORDER_WORDS], u32) {
    let f = L::TWO_ADIC_EXPONENT as usize;
    let bits = f - 1;
    let nbytes = bits.div_ceil(8);
    let mut draws = 0u32;
    loop {
        let mut buf = [0u8; 8 * MAX_ORDER_WORDS];
        xof.fill(&mut buf[..nbytes]);
        draws += 1;
        let mut u = [0u64; MAX_ORDER_WORDS];
        for (i, w) in u.iter_mut().enumerate() {
            *w = u64::from_le_bytes(buf[8 * i..8 * i + 8].try_into().unwrap());
        }
        if bits % 64 != 0 {
            u[bits / 64] &= (1u64 << (bits % 64)) - 1;
        }
        // u < 3 2^(f-3): not both of the two top bits of the f-1 drawn
        if !(bit(&u, f - 2) && bit(&u, f - 3)) {
            return (u, draws);
        }
    }
}

/// `H_path(A(E_pk), rho)`: the hop indices of the walk. `a_bytes` is the
/// encoded Montgomery coefficient of `E_pk` (the public key bytes without
/// the hint), `rho` the randomiser.
pub fn h_path<L: FpBackend>(a_bytes: &[u8], rho: &[u8]) -> PathScalars {
    let mut xof = ShakeRng::from_parts(&[PATH_DS, a_bytes, rho]);
    let mut out = [[0u64; MAX_ORDER_WORDS]; HOPS];
    for u in out.iter_mut() {
        *u = draw_index::<L>(&mut xof).0;
    }
    out
}

/// The kernel point of the hop with index `u` as `(a, b)` with `K = [a] P +
/// [b] Q` on the deterministic basis: `(1, u)` for `u < 2^(f-2)`, else
/// `(2 (u - 2^(f-2)), 1)`, an even `a` below `2^(f-2)`.
pub fn hop_coefficients<L: FpBackend>(
    u: &[u64; MAX_ORDER_WORDS],
) -> ([u64; MAX_ORDER_WORDS], [u64; MAX_ORDER_WORDS]) {
    let f = L::TWO_ADIC_EXPONENT as usize;
    let mut one = [0u64; MAX_ORDER_WORDS];
    one[0] = 1;
    if !bit(u, f - 2) {
        return (one, *u);
    }
    let mut s = *u;
    s[(f - 2) / 64] &= !(1u64 << ((f - 2) % 64));
    let mut carry = 0u64;
    for w in s.iter_mut() {
        let top = *w >> 63;
        *w = (*w << 1) | carry;
        carry = top;
    }
    (s, one)
}

/// The kernel point `[a] P + [b] Q` of the hop with index `u`
/// ([`hop_coefficients`]) on `basis`, by one three-point ladder: `P + [u] Q`
/// in the first branch, `Q + [s] P` in the second (`x(Q - P) = x(P - Q)`).
/// `curve` must be the basis's curve with `A24` normalised.
pub fn hop_kernel<L: FpBackend>(
    basis: &EcBasis<L>,
    u: &[u64; MAX_ORDER_WORDS],
    curve: &EcCurve<L>,
) -> Option<EcPoint<L>> {
    let f = L::TWO_ADIC_EXPONENT as usize;
    let w = L::ORDER_WORDS;
    let (a, b) = hop_coefficients::<L>(u);
    if bit(u, f - 2) {
        ec_ladder3pt(&a[..w], &basis.q, &basis.p, &basis.pmq, curve)
    } else {
        ec_ladder3pt(&b[..w], &basis.p, &basis.q, &basis.pmq, curve)
    }
}

/// The Montgomery model of `curve` (normalised, `A = a`) in which the
/// 2-torsion point `[2] t4` sits at `(0, 0)`, from a point `t4` of order 4
/// not above `(0, 0)`, and the x-line map onto it. With `alpha = x([2]
/// t4)`, a root of `x^2 + A x + 1`, and `lambda = x(t4) - alpha`, so that
/// `lambda^2 = alpha^2 - 1` (the 4-torsion points above `alpha` are the
/// ones at `x = +-1` of the new model), the map is `x -> (x - alpha) /
/// lambda`, i.e. `(X : Z) -> (X - alpha Z : lambda Z)`, and the coefficient
/// `A' = (2 alpha - 1/alpha) / lambda`: `y^2 = x (x - alpha)(x - 1/alpha)`
/// becomes `lambda^3 x' (x' + alpha/lambda)(x' + (alpha - 1/alpha)/lambda)`.
/// The model is the curve or its quadratic twist, which the x-only
/// arithmetic does not distinguish. `None` if `t4` is not such a point.
pub fn model_with_origin_at<L: FpBackend>(
    curve: &EcCurve<L>,
    t4: &EcPoint<L>,
) -> Option<(EcCurve<L>, EcChangeCoordMatrix<L>)> {
    let mut c = curve.clone();
    c.normalize_curve_and_a24();
    let mut t2 = ec_dbl(t4, &c);
    if !bool::from(t2.is_two_torsion(&c)) || bool::from(t2.x.ct_is_zero()) {
        return None;
    }
    t2.normalize();
    let alpha = t2.x.clone();
    let mut t = t4.clone();
    t.normalize();
    let lambda = t.x.sub(&alpha);
    if bool::from(lambda.ct_is_zero()) {
        return None;
    }
    let alpha_inv = alpha.inv();
    let a = alpha.add(&alpha).sub(&alpha_inv).mul(&lambda.inv());
    let mut model = EcCurve::<L>::init();
    model.a = a;
    model.normalize_curve_and_a24();
    let m = EcChangeCoordMatrix {
        a: Fp2::one(),
        b: alpha.neg(),
        c: Fp2::zero(),
        d: lambda,
    };
    Some((model, m))
}

/// The `2^(f-2)`-isogeny from `curve` with kernel `<[4] K>` for a kernel
/// point `K` of order `2^f`, whichever 2-torsion point it lies above; its
/// codomain in canonical form. `aux` is a point of order 4 of `curve` not
/// above `(0, 0)` (the walk takes `[2^(f-2)] P` of the deterministic
/// basis), used only when `K` lies above `(0, 0)`: the chain's formulas
/// want the kernel's 2-torsion point away from `(0, 0)`, so the hop then
/// changes to the Montgomery model of the curve with `[2] aux` at `(0, 0)`
/// ([`model_with_origin_at`]), carrying `K` along; the codomain's canonical
/// form does not depend on the domain's model. `None` if `K` does not have
/// order `2^f` or a chain step fails.
pub fn hop_from_kernel<L: FpBackend>(
    curve: &EcCurve<L>,
    kernel: &EcPoint<L>,
    aux: &EcPoint<L>,
) -> Option<EcCurve<L>> {
    let f = L::TWO_ADIC_EXPONENT as usize;
    let mut c = curve.clone();
    c.normalize_curve_and_a24();
    let t2 = ec_dbl_iter(kernel, f - 1, &mut c);
    if !bool::from(t2.is_two_torsion(&c)) {
        return None;
    }
    if !bool::from(t2.x.ct_is_zero()) {
        return iso_isogeny_2chain_from(&c, kernel, f as u32);
    }
    let (model, m) = model_with_origin_at(&c, aux)?;
    let mut k = kernel.clone();
    ec_apply_isomorphism(&mut k, &m);
    iso_isogeny_2chain_from(&model, &k, f as u32)
}

/// One hop: the `2^(f-2)`-isogeny from `curve` with the kernel of index `u`
/// on the deterministic basis of `curve[2^f]`; its codomain in canonical
/// form. `curve` is normalised in place (its basis is what a caller pulling
/// the kernel back needs; [`ec_curve_to_basis_2f_to_hint`] recomputes it).
pub fn walk_hop<L: FpBackend + PrimePrecomp>(
    curve: &mut EcCurve<L>,
    u: &[u64; MAX_ORDER_WORDS],
) -> Option<EcCurve<L>> {
    let f = L::TWO_ADIC_EXPONENT;
    let (basis, _) = ec_curve_to_basis_2f_to_hint(curve, f, 0)?;
    let kernel = hop_kernel::<L>(&basis, u, curve)?;
    let aux = ec_dbl_iter(&basis.p, (f - 2) as usize, curve);
    hop_from_kernel(curve, &kernel, &aux)
}

/// The whole walk from `curve`: the endpoint `E'_pk` in canonical form.
pub fn walk<L: FpBackend + PrimePrecomp>(
    curve: &EcCurve<L>,
    indices: &PathScalars,
) -> Option<EcCurve<L>> {
    let mut e = curve.clone();
    for u in indices.iter() {
        e = walk_hop(&mut e, u)?;
    }
    Some(e)
}

/// The public key `(E, hint)` with the hint at `2^t`, as key generation
/// emits it; `None` if the bounded basis search fails on the curve.
pub fn public_key_at<L: FpBackend + PrimePrecomp>(
    mut curve: EcCurve<L>,
    t: u32,
) -> Option<PublicKey<L>> {
    let (_, hint_pk) = ec_curve_to_basis_2f_to_hint(&mut curve, t, 0)?;
    curve.is_a24_computed_and_normalized = false;
    Some(PublicKey { curve, hint_pk })
}

/// `RandPK(pk, rho)` with the hint at `2^t`: the derived public key, in the
/// encoding of a fresh one. Deterministic in `(pk, rho)`. `None` only if a
/// hop's chain fails, which a valid public key never causes.
pub fn rand_pk<L: FpBackend + PrimePrecomp>(
    t: u32,
    pk: &PublicKey<L>,
    rho: &[u8],
) -> Option<PublicKey<L>> {
    let mut buf = [0u8; MAX_PUBLICKEY_BYTES];
    let n = public_key_to_bytes(pk, &mut buf);
    let indices = h_path::<L>(&buf[..n - 1], rho);
    let e = walk(&pk.curve, &indices)?;
    public_key_at(e, t)
}

impl<L: crate::types::Level> crate::types::PublicKey<L> {
    /// `RandPK(pk, rho)` ([`rand_pk`]): the derived public key, from public
    /// data alone. Experimental.
    pub fn randomise(&self, rho: &[u8]) -> Option<Self> {
        rand_pk::<L>(key_torsion(&L::PARAMS), self.inner(), rho).map(Self::from_inner)
    }
}

/// `RandPK` on a compact (dimension-4) public key: the same walk from the
/// same curve, so a standard key and a compact key of one curve derive the
/// same child curve, with the compact format's two hints recomputed on the
/// endpoint ([`crate::hd::canonical_hints`]). Returns the endpoint's
/// coefficient and hints. `None` if the coefficient is singular or a hop
/// fails.
#[cfg(feature = "compact")]
pub fn rand_pk_compact<L: crate::hd::HdLevel>(
    a_pk: &Fp2<L>,
    rho: &[u8],
) -> Option<(Fp2<L>, u32, u32)> {
    let curve = EcCurve::<L>::from_a(a_pk)?;
    let indices = h_path::<L>(&a_pk.encode(), rho);
    let mut e = walk(&curve, &indices)?;
    e.normalize();
    let (hp, hq) = crate::hd::canonical_hints::<L>(&e.a)?;
    Some((e.a, hp, hq))
}

#[cfg(feature = "compact")]
impl<L: crate::compact::CompactLevel> crate::compact::CompactPublicKey<L> {
    /// `RandPK(pk, rho)` on a compact public key ([`rand_pk_compact`]).
    /// Experimental.
    pub fn randomise(&self, rho: &[u8]) -> Option<Self> {
        let pk = crate::hd::parse_public_key::<L>(self.as_bytes()).ok()?;
        let (a, hp, hq) = rand_pk_compact::<L>(&pk.a_pk, rho)?;
        let mut out = [0u8; crate::hd::MAX_PK_WIRE_BYTES];
        let n = crate::hd::encode_public_key::<L>(&a, hp, hq, &mut out)?;
        Self::from_bytes(&out[..n]).ok()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::{Prime, P324_3 as L};

    /// The public key of the first level I known-answer vector.
    fn start_curve() -> EcCurve<L> {
        let pk = include_bytes!("../../fuzz/fuzz_targets/l1_pk.bin");
        let a = Fp2::<L>::decode(&pk[..82]).expect("field element");
        EcCurve::<L>::from_a(&a).expect("curve")
    }

    fn index(words: &[(usize, u64)]) -> [u64; MAX_ORDER_WORDS] {
        let mut u = [0u64; MAX_ORDER_WORDS];
        for (i, w) in words {
            u[*i] = *w;
        }
        u
    }

    /// Every index is in `[0, 3 2^(f-3))`, the stream is the documented
    /// one, about a quarter of the draws are rejected and two thirds of
    /// the indices fall in the first branch.
    #[test]
    fn rejection_draw_stays_in_range() {
        let f = L::TWO_ADIC_EXPONENT as usize;
        let (mut draws, mut accepted, mut first) = (0u64, 0u64, 0u64);
        for i in 0u32..4096 {
            let rho = i.to_le_bytes();
            let idx = h_path::<L>(b"a key", &rho);
            let mut xof = ShakeRng::from_parts(&[PATH_DS, b"a key", &rho]);
            for u in idx.iter() {
                assert!(!(bit(u, f - 2) && bit(u, f - 3)));
                assert!((f - 1..64 * MAX_ORDER_WORDS).all(|k| !bit(u, k)));
                let (v, d) = draw_index::<L>(&mut xof);
                assert_eq!(v, *u);
                draws += d as u64;
                accepted += 1;
                first += !bit(u, f - 2) as u64;
            }
        }
        let rejected = (draws - accepted) as f64 / draws as f64;
        assert!((rejected - 0.25).abs() < 0.03, "rejection rate {rejected}");
        let share = first as f64 / accepted as f64;
        assert!((share - 2.0 / 3.0).abs() < 0.03, "first branch {share}");
    }

    /// Both branches: the kernel point has order `2^f`, lies above `(0, 0)`
    /// exactly in the second branch, and `walk_hop` is the hop of its index.
    #[test]
    fn walk_hop_is_the_hop_of_its_index() {
        let f = L::TWO_ADIC_EXPONENT as usize;
        let top = (f - 2) / 64;
        let top_bit = 1u64 << ((f - 2) % 64);
        let mut curve = start_curve();
        let (basis, _) = ec_curve_to_basis_2f_to_hint(&mut curve, f as u32, 0).expect("basis");
        let aux = ec_dbl_iter(&basis.p, f - 2, &mut curve);
        let mut seen = [0usize; 2];
        for u in [
            index(&[]),
            index(&[(0, 1)]),
            index(&[(0, 0x1234_5678_9abc_def1), (3, 77)]),
            index(&[(top, top_bit - 1)]),
            index(&[(top, top_bit)]),
            index(&[(0, 1), (top, top_bit)]),
            index(&[(0, 0xfeed), (2, 5), (top, top_bit)]),
        ] {
            let (a, b) = hop_coefficients::<L>(&u);
            let is_one = |w: &[u64; MAX_ORDER_WORDS]| w[0] == 1 && w[1..].iter().all(|&x| x == 0);
            assert!(is_one(&a) || is_one(&b));
            let kp = hop_kernel::<L>(&basis, &u, &curve).expect("kernel");
            let t2 = ec_dbl_iter(&kp, f - 1, &mut curve);
            assert!(bool::from(t2.is_two_torsion(&curve)), "order 2^f");
            let above = bool::from(t2.x.ct_is_zero());
            assert_eq!(above, bit(&u, f - 2), "the branch and the 2-torsion point");
            seen[above as usize] += 1;
            let direct = hop_from_kernel(&curve, &kp, &aux).expect("hop");
            let mut c = curve.clone();
            let hop = walk_hop(&mut c, &u).expect("walk_hop");
            assert!(bool::from(direct.a.ct_equal(&hop.a)));
            assert!(!bool::from(hop.j_inv().ct_equal(&curve.j_inv())));
        }
        assert_eq!(seen, [4, 3]);
    }
}
