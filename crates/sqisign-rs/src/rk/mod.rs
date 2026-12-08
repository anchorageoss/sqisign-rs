//! Secret-key re-randomisation (`RandSK`) and the key-pair check `VerKey`,
//! experimental (feature `rk`). The public side, `RandPK`, is
//! [`sqisign_verify::rk`]. The technique is PRISM-RK's (ePrint 2026/1169,
//! where `VerKey` is Definition 3), shown here on SQIsign keys.
//!
//! Not audited, and `RandSK` is not constant time. SQIsign signatures are
//! not strongly unforgeable, so this is key management shown on SQIsign
//! keys and not a proposal to put SQIsign signatures on a chain.
//!
//! `RandSK(sk, rho)` follows the public walk hop by hop and transfers the
//! secret ideal along it. With the running prime-norm ideal `I` (`phi_I :
//! E_0 -> E_{i-1}`, images of `(P_0, Q_0)` at `2^f`) and the walk's kernel
//! point `K_i = [a_i] P_i + [b_i] Q_i` on the deterministic basis of
//! `E_{i-1}[2^f]` (`(a_i, b_i)` from the hop's index, `(1, u)` or `(s, 1)`
//! with `s` even, [`sqisign_verify::rk::hop_coefficients`]; the hop is the
//! `2^(f-2)`-isogeny with kernel `<[4] K_i>`, [`sqisign_verify::rk`]):
//!
//! 1. `M` = change of basis from `(phi_I(P_0), phi_I(Q_0))` to `(P_i, Q_i)`
//!    (Tate pairings, as key generation computes `M_sk`), so `[4] K_i =
//!    phi_I(G_i)` with `G_i = [4] (c_1 P_0 + c_2 Q_0)`, `(c_1, c_2) = M
//!    (a_i, b_i)`, i.e. the coordinates `(c_1, c_2) mod 2^(f-2)` on the
//!    basis of `E_0[2^(f-2)]`;
//! 2. the `O_0`-ideal of `<G_i>` (KernelDecomposedToIdeal, norm `2^(f-2)`,
//!    with its `1 + i` split when `G_i`'s generator has one);
//! 3. the intersection with `I` (the ideal of `psi_i ∘ phi_I`, as SQIsign's
//!    response composes the challenge ideal with the secret one);
//! 4. its small equivalent ideal of prime norm (the reduction key generation
//!    applies to `D_mix`), so that `IdealToIsogeny` gives an odd-degree
//!    `phi_J : E_0 -> E_i` with images spanning `E_i[2^f]`;
//! 5. `IdealToIsogeny(J)`, whose codomain must be the walk's `E_i` in the
//!    same canonical model (the translation lands on it; if it ever lands
//!    on another Montgomery model of the curve, the images are moved along
//!    the x-line map between the two); this is the point where `RandSK`
//!    checks itself against `RandPK`.
//!
//! After two hops the endpoint is `E'_pk`, and the key is finished as key
//! generation finishes one (`key_from_images` of [`crate::sqisign`]: the
//! hint and `M'_sk` at `2^(lambda + 2)`, reduced and normalised). `M_sk` is
//! stored modulo `2^lambda < 2^f`, so hop 1 first regains the images at
//! `2^f` with one `IdealToIsogeny(I_sk)` (three translations in all). Every
//! random choice inside (the prime-norm enumeration, Qlapoty) is drawn from
//! `SHAKE256("sqisign-rs-rk-sk-v1" || sk || rho)`, so `RandSK` is a function
//! of `(sk, rho)`. The domain string is provisional.
//!
//! `VerKey(pk, sk)`: `IdealToIsogeny(I_sk)` lands on `E_pk` (same canonical
//! coefficient), the hint is the curve's, and `M_sk` is the change of basis
//! the images give (normalised, so the common sign the x-only discrete
//! logarithm cannot see is fixed).
//!
//! Compact (dimension-4) keys (feature `compact`): the same walk and the
//! same transfer; the key is finished as compact key generation finishes
//! one (the two hints and `M_sk` at `2^f` on the hinted basis).

use crate::id2iso::{
    arbitrary_isogeny_evaluation, change_of_basis_matrix_tate, kernel_dlogs_to_ideal_even,
    E0Actions,
};
use crate::mp::{Ibz, Rng, ShakeRng};
use crate::quat::{Mat2x2, QuatAlg, QuatIdeal, Vec2};
use crate::sqisign::{key_from_images, secret_key_to_bytes, Params, SecretKey};
use sqisign_verify::ec::basis::ec_curve_to_basis_2f_to_hint;
use sqisign_verify::ec::normalize::ec_apply_isomorphism;
use sqisign_verify::ec::point::ec_dbl_iter;
use sqisign_verify::ec::{EcBasis, EcChangeCoordMatrix, EcCurve};
use sqisign_verify::fp::{Fp2, FpBackend};
use sqisign_verify::precomp::PrimePrecomp;
use sqisign_verify::rk::{h_path, hop_coefficients, model_with_origin_at, walk_hop, PathScalars};
use sqisign_verify::sqisign::{public_key_to_bytes, PublicKey, MAX_PUBLICKEY_BYTES};
use zeroize::Zeroizing;

pub mod hd;

/// Domain separator of `RandSK`'s randomness (provisional).
pub const SK_DS: &[u8] = b"sqisign-rs-rk-sk-v1";

/// Domain separator of `RandSK`'s randomness on a compact key
/// (provisional).
#[cfg(feature = "compact")]
pub const SK_COMPACT_DS: &[u8] = b"sqisign-rs-rk-sk-compact-v1";

/// If `model` is the Montgomery model `want` names, move `curve` onto it
/// and `images` along the x-line map `m`.
fn take_model<L: FpBackend>(
    curve: &mut EcCurve<L>,
    images: &mut EcBasis<L>,
    model: &EcCurve<L>,
    m: &EcChangeCoordMatrix<L>,
    want: &Fp2<L>,
) -> bool {
    let mut c = model.clone();
    c.normalize();
    if !bool::from(c.a.ct_equal(want)) {
        return false;
    }
    for pt in [&mut images.p, &mut images.q, &mut images.pmq] {
        ec_apply_isomorphism(pt, m);
    }
    c.is_a24_computed_and_normalized = false;
    *curve = c;
    true
}

/// The Montgomery model with the coefficient `a`.
fn model_of<L: FpBackend>(a: Fp2<L>) -> EcCurve<L> {
    let mut c = EcCurve::<L>::init();
    c.a = a;
    c
}

/// Bring `curve` (with `images` on it, a basis of the `2^f`-torsion) onto
/// the model of `target`: `None` if the curves are not isomorphic. The
/// translation's codomain is already the canonical model in practice, and
/// the first comparison settles it. Otherwise `target` is one of the five
/// other Montgomery models of the curve, each with its map on the x-line:
/// the same 2-torsion point at `(0, 0)` and the other sign (`x -> -x`, `A
/// -> -A`), or another 2-torsion point at `(0, 0)`
/// ([`model_with_origin_at`] from a 4-torsion point of the images) with
/// either sign.
fn align<L: FpBackend + PrimePrecomp>(
    curve: &mut EcCurve<L>,
    images: &mut EcBasis<L>,
    target: &EcCurve<L>,
) -> Option<()> {
    let f = L::TWO_ADIC_EXPONENT as usize;
    curve.normalize();
    curve.is_a24_computed_and_normalized = false;
    let mut t = target.clone();
    t.normalize();
    if bool::from(curve.a.ct_equal(&t.a)) {
        return Some(());
    }
    if !bool::from(curve.j_inv().ct_equal(&t.j_inv())) {
        return None;
    }
    let flip = EcChangeCoordMatrix {
        a: Fp2::<L>::one().neg(),
        b: Fp2::zero(),
        c: Fp2::zero(),
        d: Fp2::one(),
    };
    let negated = model_of(curve.a.neg());
    if take_model(curve, images, &negated, &flip, &t.a) {
        return Some(());
    }
    let pts = Zeroizing::new(images.clone());
    for pt in [&pts.p, &pts.q, &pts.pmq] {
        let t4 = Zeroizing::new(ec_dbl_iter(pt, f - 2, curve));
        // `None` for the point above `(0, 0)`, whose models are the two above
        let Some((model, m)) = model_with_origin_at(curve, &t4) else {
            continue;
        };
        if take_model(curve, images, &model, &m, &t.a) {
            return Some(());
        }
        let mut c = model.clone();
        c.normalize();
        let negated = model_of(c.a.neg());
        let m_neg = EcChangeCoordMatrix {
            a: m.a.clone(),
            b: m.b.clone(),
            c: m.c.clone(),
            d: m.d.neg(),
        };
        if take_model(curve, images, &negated, &m_neg, &t.a) {
            return Some(());
        }
    }
    None
}

/// `IdealToIsogeny` of `ideal` aligned onto `target`.
fn translate_onto<L: FpBackend + PrimePrecomp, const N: usize>(
    ideal: &QuatIdeal<N>,
    target: &EcCurve<L>,
    alg: &QuatAlg<N>,
    act: &E0Actions<N>,
    rng: &mut impl Rng,
) -> Option<(EcCurve<L>, Zeroizing<EcBasis<L>>)> {
    let (mut curve, images) = arbitrary_isogeny_evaluation::<L, N>(ideal, alg, act, rng)?;
    let mut images = Zeroizing::new(images);
    align(&mut curve, &mut images, target)?;
    Some((curve, images))
}

/// What [`transfer`] returns: the endpoint, the images of `E_0`'s basis on
/// it and the ideal of the isogeny from `E_0`.
type Transferred<L, const N: usize> = (EcCurve<L>, Zeroizing<EcBasis<L>>, Zeroizing<QuatIdeal<N>>);

/// The secret ideal transferred along the walk `rr` from `start` (the
/// module documentation, steps 1 to 5 per hop): the endpoint in its
/// canonical model, the images of `E_0`'s basis at `2^f` on it, and the
/// prime-norm ideal of the isogeny from `E_0`. `None` on a translation
/// failure or if a transferred ideal does not land on the walk's curve.
fn transfer<L: FpBackend + PrimePrecomp, const N: usize>(
    params: &Params<N>,
    start: &EcCurve<L>,
    secret_ideal: &QuatIdeal<N>,
    rr: &PathScalars,
    rng: &mut impl Rng,
) -> Option<Transferred<L, N>> {
    let alg = &params.alg;
    let act = &params.act;
    let f = L::TWO_ADIC_EXPONENT;
    let w = L::ORDER_WORDS;
    // the images of (P0, Q0) at 2^f on E_pk
    let mut ideal = Zeroizing::new(*secret_ideal);
    let (mut curve, mut images) = translate_onto(&ideal, start, alg, act, rng)?;
    // the hop's degree 2^h, h = f - 2: the kernel is <[4] K_i>
    let h = f - 2;
    let two_h = Ibz::<N>::one().mul_2exp(h);
    for r in rr.iter() {
        // [4] K_i = [4] ([a] P_i + [b] Q_i) = phi_I([4] (c1 P0 + c2 Q0))
        let (basis, _) = ec_curve_to_basis_2f_to_hint(&mut curve, f, 0)?;
        let m: Zeroizing<Mat2x2<N>> =
            Zeroizing::new(change_of_basis_matrix_tate(&basis, &images, &mut curve, f)?);
        let (a, b) = hop_coefficients::<L>(r);
        let mut a_i = Ibz::<N>::from_digits(&a[..w]);
        a_i.set_bound(f as i32 + 1);
        let mut b_i = Ibz::<N>::from_digits(&b[..w]);
        b_i.set_bound(f as i32 + 1);
        let mut c = Zeroizing::new(m.eval(&Vec2([a_i, b_i])));
        for x in c.0.iter_mut() {
            *x = x.modulo(&two_h);
        }
        let (ideal_k, split) = kernel_dlogs_to_ideal_even(&c, h, alg, act)?;
        let (ideal_k, split) = (Zeroizing::new(ideal_k), Zeroizing::new(split));
        // I <- I ∩ I_K, then its prime-norm equivalent
        let inter = Zeroizing::new(QuatIdeal::intersect_o0(&ideal_k, &ideal, Some(&split)));
        let (beta, next) = inter.small_equivalent_coprime(Some(&Ibz::zero()), alg, rng)?;
        drop(Zeroizing::new(beta));
        let mut next = Zeroizing::new(next);
        if next.norm.bitsize() > params.equiv_norm_bits as i32 {
            return None;
        }
        next.norm.set_bound(params.equiv_norm_bits as i32 + 1);
        // the walk's E_i, and phi_J onto it
        let target = walk_hop(&mut curve, r)?;
        let (c2, im2) = translate_onto(&next, &target, alg, act, rng)?;
        ideal = next;
        curve = c2;
        images = im2;
    }
    Some((curve, images, ideal))
}

/// `RandSK(sk, rho)`: the derived key pair, whose public key is
/// byte-identical to `RandPK(pk, rho)`'s. `pk` is the public key of `sk`.
/// `None` on a translation failure or if the transferred ideal does not
/// land on the walk's curve (neither happens for a key from key
/// generation).
pub fn rand_sk<L: FpBackend + PrimePrecomp, const N: usize>(
    params: &Params<N>,
    pk: &PublicKey<L>,
    sk: &SecretKey<L, N>,
    rho: &[u8],
) -> Option<(PublicKey<L>, SecretKey<L, N>)> {
    let skb = secret_key_to_bytes(params, sk, pk);
    let mut rng = ShakeRng::from_parts(&[SK_DS, &skb, rho]);
    let mut pkbuf = [0u8; MAX_PUBLICKEY_BYTES];
    let n = public_key_to_bytes(pk, &mut pkbuf);
    let rr = h_path::<L>(&pkbuf[..n - 1], rho);
    let (curve, images, ideal) = transfer(params, &pk.curve, &sk.secret_ideal, &rr, &mut rng)?;
    // finish as key generation does: hint and M at 2^(lambda + 2)
    key_from_images(&params.verify, curve, &images, ideal)
}

/// `VerKey(pk, sk)`: whether `sk` is a secret key for `pk`
/// (`IdealToIsogeny(I_sk)` lands on `E_pk`, the hint is the curve's, `M_sk`
/// is the images' change of basis). `rng` feeds the translation.
pub fn ver_key<L: FpBackend + PrimePrecomp, const N: usize>(
    params: &Params<N>,
    pk: &PublicKey<L>,
    sk: &SecretKey<L, N>,
    rng: &mut impl Rng,
) -> bool {
    let mut skc = sk.curve.clone();
    skc.normalize();
    let mut pkc = pk.curve.clone();
    pkc.normalize();
    if !bool::from(skc.a.ct_equal(&pkc.a)) {
        return false;
    }
    let Some((curve, images)) =
        translate_onto(&sk.secret_ideal, &pk.curve, &params.alg, &params.act, rng)
    else {
        return false;
    };
    let ideal = Zeroizing::new(sk.secret_ideal);
    let Some((pk2, sk2)) = key_from_images::<L, N>(&params.verify, curve, &images, ideal) else {
        return false;
    };
    pk2.hint_pk == pk.hint_pk && sk2.mat_bacan_to_ba0_two == sk.mat_bacan_to_ba0_two
}

/// A key pair for the codomain of a known `2^e`-isogeny from `E_0`: the
/// hop-to-ideal step of `RandSK` with the trivial secret ideal, for one
/// hop of any length `e <= f`. `kernel` holds the coordinates of the
/// kernel generator on the basis `[2^(f-e)] (P_0, Q_0)` of `E_0[2^e]`; its
/// `O_0`-ideal is taken (KernelToIdeal; a factor `1 + i` the generator may
/// carry is an endomorphism of `E_0` of degree 2 and leaves the ideal
/// class, hence the codomain, unchanged, so it is dropped), reduced to a
/// prime-norm equivalent as key generation reduces `D_mix`, and translated
/// onto `target`, the codomain in its canonical model; the key is then
/// finished as key generation finishes one. `None` if the translation does
/// not land on `target` (the kernel is not the walk's, or `target` is the
/// Frobenius conjugate of the codomain), on a translation failure, or if
/// the reduced norm exceeds `EQUIV_NORM_BITS`. `rng` feeds the enumeration
/// and the translation, so the key is a function of `(kernel, target,
/// rng)`.
pub fn secret_key_from_walk<L: FpBackend + PrimePrecomp, const N: usize>(
    params: &Params<N>,
    e: u32,
    kernel: &Vec2<N>,
    target: &EcCurve<L>,
    rng: &mut impl Rng,
) -> Option<(PublicKey<L>, SecretKey<L, N>)> {
    debug_assert!(e <= L::TWO_ADIC_EXPONENT);
    let alg = &params.alg;
    let act = &params.act;
    let two_e = Ibz::<N>::one().mul_2exp(e);
    let mut c = Zeroizing::new(*kernel);
    for x in c.0.iter_mut() {
        *x = x.modulo(&two_e);
    }
    let (ideal_k, split) = kernel_dlogs_to_ideal_even(&c, e, alg, act)?;
    let ideal_k = Zeroizing::new(ideal_k);
    drop(Zeroizing::new(split));
    let (beta, ideal) = ideal_k.small_equivalent_coprime(Some(&Ibz::zero()), alg, rng)?;
    drop(Zeroizing::new(beta));
    let mut ideal = Zeroizing::new(ideal);
    if ideal.norm.bitsize() > params.equiv_norm_bits as i32 {
        return None;
    }
    ideal.norm.set_bound(params.equiv_norm_bits as i32 + 1);
    let (curve, images) = translate_onto(&ideal, target, alg, act, rng)?;
    key_from_images(&params.verify, curve, &images, ideal)
}

#[cfg(feature = "compact")]
mod compact {
    use super::*;
    use crate::compact::{compact_key_from_images, CompactPublicKey, CompactSecretKey};
    use sqisign_verify::hd::HdLevel;

    /// The bytes of a secret ideal, as the randomness of `RandSK` on a
    /// compact key absorbs them: the norm, `x` and `y`, `fp_bytes` each,
    /// little-endian.
    fn ideal_bytes<const N: usize>(
        ideal: &QuatIdeal<N>,
        fp_bytes: usize,
    ) -> Zeroizing<alloc::vec::Vec<u8>> {
        let mut out = Zeroizing::new(alloc::vec![0u8; 3 * fp_bytes]);
        for (x, chunk) in [&ideal.norm, &ideal.x, &ideal.y]
            .into_iter()
            .zip(out.chunks_mut(fp_bytes))
        {
            x.to_le_bytes(chunk);
        }
        out
    }

    /// `RandSK(sk, rho)` on a compact key: the derived key pair, whose
    /// public key is `rand_pk_compact(pk, rho)`'s
    /// ([`sqisign_verify::rk::rand_pk_compact`]). The walk is the standard
    /// key's, from the same curve; the randomness is
    /// `SHAKE256("sqisign-rs-rk-sk-compact-v1" || A_pk || I_sk || rho)`.
    /// `None` on a translation failure.
    pub fn rand_sk_compact<L: HdLevel, const N: usize>(
        params: &Params<N>,
        pk: &CompactPublicKey<L>,
        sk: &CompactSecretKey<L, N>,
        rho: &[u8],
    ) -> Option<(CompactPublicKey<L>, CompactSecretKey<L, N>)> {
        let a_bytes = pk.a_pk.encode();
        let ib = ideal_bytes(sk.secret_ideal(), params.verify.fp_encoded_bytes);
        let mut rng = ShakeRng::from_parts(&[SK_COMPACT_DS, &a_bytes, &ib, rho]);
        let rr = h_path::<L>(&a_bytes, rho);
        let start = EcCurve::<L>::from_a(&pk.a_pk)?;
        let (curve, images, ideal) = transfer(params, &start, sk.secret_ideal(), &rr, &mut rng)?;
        compact_key_from_images(curve, &images, ideal)
    }

    /// `VerKey(pk, sk)` on a compact key: `IdealToIsogeny(I_sk)` lands on
    /// `E_pk`, the hints are the curve's, and `M_sk` is the images' change
    /// of basis modulo `2^f`, up to the common sign the x-only discrete
    /// logarithm cannot see. `rng` feeds the translation.
    pub fn ver_key_compact<L: HdLevel, const N: usize>(
        params: &Params<N>,
        pk: &CompactPublicKey<L>,
        sk: &CompactSecretKey<L, N>,
        rng: &mut impl Rng,
    ) -> bool {
        let Some(target) = EcCurve::<L>::from_a(&pk.a_pk) else {
            return false;
        };
        let Some((curve, images)) =
            translate_onto(sk.secret_ideal(), &target, &params.alg, &params.act, rng)
        else {
            return false;
        };
        let ideal = Zeroizing::new(*sk.secret_ideal());
        let Some((pk2, sk2)) = compact_key_from_images::<L, N>(curve, &images, ideal) else {
            return false;
        };
        if !bool::from(pk2.a_pk.ct_equal(&pk.a_pk))
            || pk2.hint_p != pk.hint_p
            || pk2.hint_q != pk.hint_q
        {
            return false;
        }
        let two_f = Ibz::<N>::one().mul_2exp(L::TWO_ADIC_EXPONENT);
        let (m, want) = (sk2.matrix(), sk.matrix());
        let same = |sign: bool| {
            (0..2).all(|i| {
                (0..2).all(|j| {
                    let x = if sign {
                        m.0[i][j].neg().modulo(&two_f)
                    } else {
                        m.0[i][j].modulo(&two_f)
                    };
                    x == want.0[i][j].modulo(&two_f)
                })
            })
        };
        same(false) || same(true)
    }
}

#[cfg(feature = "compact")]
pub use compact::{rand_sk_compact, ver_key_compact};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sqisign::{keygen, level1};
    use sqisign_verify::params::{Prime, P324_3 as L};

    const N: usize = crate::precomp::p324_3::IBZ_NLIMBS;

    /// The second branch of `align`: a basis on each of the five other
    /// Montgomery models of a key's curve comes back onto the canonical
    /// model, point for point. The translations land on the canonical
    /// model, so the derivations do not reach this branch; the test
    /// reaches it directly.
    #[test]
    fn align_brings_every_other_model_back() {
        let params = level1();
        let mut rng = ShakeRng::new(b"align", b"tst");
        let (pk, _sk) = keygen::<L, N>(&params, &mut rng).expect("keygen");
        let f = L::TWO_ADIC_EXPONENT;
        let mut canonical = pk.curve.clone();
        canonical.normalize();
        let (basis, _) = ec_curve_to_basis_2f_to_hint(&mut canonical, f, 0).expect("basis");

        // the five other models, each with the map from the canonical one
        let flip = EcChangeCoordMatrix {
            a: Fp2::<L>::one().neg(),
            b: Fp2::zero(),
            c: Fp2::zero(),
            d: Fp2::one(),
        };
        let mut models = vec![(model_of(canonical.a.neg()), flip)];
        for origin in [&basis.p, &basis.q, &basis.pmq] {
            let t4 = ec_dbl_iter(origin, (f - 2) as usize, &mut canonical);
            let Some((mut model, m)) = model_with_origin_at(&canonical, &t4) else {
                continue;
            };
            model.normalize();
            let m_neg = EcChangeCoordMatrix {
                a: m.a.clone(),
                b: m.b.clone(),
                c: m.c.clone(),
                d: m.d.neg(),
            };
            models.push((model_of(model.a.neg()), m_neg));
            models.push((model, m));
        }
        assert_eq!(models.len(), 5);

        for (i, (model, m)) in models.iter().enumerate() {
            let mut model = model.clone();
            model.normalize();
            assert!(
                !bool::from(model.a.ct_equal(&canonical.a)),
                "model {i} is not the canonical one"
            );
            let mut moved = basis.clone();
            for pt in [&mut moved.p, &mut moved.q, &mut moved.pmq] {
                ec_apply_isomorphism(pt, m);
            }
            align(&mut model, &mut moved, &canonical).expect("the same curve");
            assert!(bool::from(model.a.ct_equal(&canonical.a)), "model {i}");
            for (got, was) in [
                (&moved.p, &basis.p),
                (&moved.q, &basis.q),
                (&moved.pmq, &basis.pmq),
            ] {
                assert!(
                    bool::from(got.x.mul(&was.z).ct_equal(&was.x.mul(&got.z))),
                    "model {i}: the basis is carried along"
                );
            }
        }

        // another curve is refused
        let (other, _) = keygen::<L, N>(&params, &mut rng).expect("keygen");
        let mut c = canonical.clone();
        let mut b = basis.clone();
        assert!(align(&mut c, &mut b, &other.curve).is_none());
    }
}
