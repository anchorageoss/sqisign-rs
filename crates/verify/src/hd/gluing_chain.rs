//! Phase 5b.6 (front half) - the dim-4 gluing chain `F_{m+1}∘…∘F_1`
//! (`isogenies/Kani_gluing_isogeny_chain_dim4.py::KaniGluingIsogenyChainDim4Half`).
//!
//! This is the assembly that produces the *gluing output* the strategy loop
//! (5b.6 back half) consumes: the gluing-chain codomain (a dim-4 theta structure)
//! and - via [`KaniGluingChainHalf::evaluate`] - the post-gluing kernel basis.
//! It glues `m+1` levels: an `m`-step dim-2 `(2,2)`-isogeny chain
//! ([`crate::hd::IsogenyChainDim2`]) on each of the two `E1×E2` factors, then one
//! dim-4 gluing ([`crate::hd::GluingIsogenyDim4`], Phase 4) of the resulting product
//! `Am²` into `B`.
//!
//! # Completion dependence
//!
//! The dim-4 base change `N_dim4 = base_change_theta_dim4(M_gluing_dim4, e4)` is
//! built from the dim-4 symplectic matrix `M_gluing_dim4`, which derives from the
//! *completed* starting matrix `M1`/`M2` (`bloc_decomposition(M1)`). The
//! symplectic completion is non-unique (5b.4); a different completion yields a
//! different `N_dim4` and hence a different (but isomorphic) gluing codomain in a
//! different theta coordinate system. The completion-*independent* inner data
//! (the dim-2 codomain) matches the oracle exactly; the completion-*dependent*
//! gluing output need only yield the invariant middle-codomain match (the F1/F2
//! meet-in-the-middle), which it does because `M1` and `M2` share one completion
//! propagated through the closed-form `matrix_F`/`matrix_F_dual`.

use alloc::vec::Vec;

use crate::ec::jacobian::{jac_add, jac_dbl, jac_dbl_ws};
use crate::ec::{EcCurve, JacPoint};
use crate::{Fp2, FpBackend};

use crate::hd::arith::{hadamard, pointwise_square};
use crate::hd::dim2::{hadamard2, IsogenyChainDim2, TuplePoint};
use crate::hd::dim4::{
    apply_base_change_theta_dim4, base_change_theta_dim4, product_to_theta_points_dim4_dim2,
    BaseChangeDim4,
};
use crate::hd::gluing::{GluingIsogenyDim4, GLUING_KERNEL_DIRS};
use crate::hd::kani::{gluing_dim2_f1, gluing_dim2_f2};
use crate::hd::point::ThetaPointDim4;
use crate::hd::product_theta::product_theta_dim2to4;
use crate::hd::profile::{NoProfiler, Profiler, SLOT_DIM2, SLOT_GLUING};
use crate::hd::wide::W;
use crate::hd::zero_trace;

/// `[k]·P` on a Montgomery/Weierstrass curve for an arbitrary `u128` scalar,
/// MSB-first double-and-add. `jac_add`/`jac_dbl` handle identity / `P=±Q`.
pub fn jac_mul_u128<L: FpBackend>(p: &JacPoint<L>, k: u128, curve: &EcCurve<L>) -> JacPoint<L> {
    if k == 0 {
        return JacPoint::identity();
    }
    let top = 127 - k.leading_zeros();
    let mut acc = p.clone();
    for i in (0..top).rev() {
        acc = jac_dbl(&acc, curve);
        if (k >> i) & 1 == 1 {
            acc = jac_add(&acc, p, curve);
        }
    }
    acc
}

/// `[k] P` for a [`W`] scalar, MSB-first double-and-add.
pub fn jac_mul_w<L: FpBackend>(p: &JacPoint<L>, k: &W, curve: &EcCurve<L>) -> JacPoint<L> {
    crate::hd::challenge::jac_scalar_mul(p, &k.0, curve)
}

/// The doubling chain of a base point `B`: `2^i B` for `i` below `bits`,
/// computed once (the doublings on the short Weierstrass model, 3M + 5S),
/// so that every multiple `[k] B` is a sum over the set bits of `k`.
pub struct FixedBase<L: FpBackend> {
    /// `pts[i] = 2^i B`.
    pub pts: Vec<JacPoint<L>>,
}

impl<L: FpBackend> FixedBase<L> {
    /// The chain of `b` on `curve`, `bits` entries.
    pub fn new(b: &JacPoint<L>, bits: usize, curve: &EcCurve<L>) -> Self {
        let mut pts = Vec::with_capacity(bits);
        pts.push(b.clone());
        let (mut acc, mut t, ao3) = b.to_ws(curve);
        for _ in 1..bits {
            let (next, u) = jac_dbl_ws(&acc, &t);
            acc = next;
            t = u;
            pts.push(JacPoint::from_ws(&acc, &ao3, curve));
        }
        Self { pts }
    }

    /// `[k] B` by additions and subtractions of the stored multiples over
    /// the non-adjacent form of `k` (`k` below `2^bits`), about one third of
    /// the positions nonzero against one half for the binary form; the
    /// binary form when the non-adjacent form would need `2^bits B`, which
    /// the table does not hold. The identity for `k = 0` and `B` itself for
    /// `k = 1`, as `jac_mul_u128`.
    pub fn mul(&self, k: W, curve: &EcCurve<L>) -> JacPoint<L> {
        if k.is_zero() {
            return JacPoint::identity();
        }
        if k == W::ONE {
            return self.pts[0].clone();
        }
        let top = k.bits() as usize - 1;
        debug_assert!(top < self.pts.len());
        // digits d_i in {-1, 0, 1}, no two adjacent nonzero; the form of a
        // number of `top + 1` bits has at most `top + 2` digits
        let mut acc: Option<JacPoint<L>> = None;
        let mut rest = k;
        let mut i = 0usize;
        while !rest.is_zero() {
            if rest.is_odd() {
                if i >= self.pts.len() {
                    return self.mul_binary(k, curve);
                }
                let term = if rest.low_u64() & 3 == 3 {
                    rest = rest.wrapping_add(W::ONE);
                    self.pts[i].neg()
                } else {
                    rest = rest.wrapping_sub(W::ONE);
                    self.pts[i].clone()
                };
                acc = Some(match acc {
                    None => term,
                    Some(a) => jac_add(&a, &term, curve),
                });
            }
            rest = rest >> 1;
            i += 1;
        }
        acc.unwrap_or_else(JacPoint::identity)
    }

    /// `[k] B` over the set bits of `k`.
    fn mul_binary(&self, k: W, curve: &EcCurve<L>) -> JacPoint<L> {
        let top = k.bits() as usize - 1;
        let mut acc = self.pts[top].clone();
        for i in (0..top).rev() {
            if k.bit(i) {
                acc = jac_add(&acc, &self.pts[i], curve);
            }
        }
        acc
    }
}

/// [`point_matrix_product_k`] from the fixed-base chains of the four base
/// points `(P1, P2, R1, S)` with `R2 = [lambda] S`: an entry `w` on `R2`
/// is the multiple `w lambda mod 2^r` of `S`, the same point since `S`
/// has order dividing `2^r`.
#[allow(clippy::too_many_arguments)]
pub fn point_matrix_product_k_fixed<L: FpBackend>(
    m: &[[W; 8]; 8],
    tables: &[FixedBase<L>; 4],
    lambda: W,
    mask: W,
    e1: &EcCurve<L>,
    e2: &EcCurve<L>,
) -> [TuplePoint4<L>; 4] {
    let on_s = |w: W| w.wrapping_mul(lambda) & mask;
    // [a] P + [b] Q with no addition when a scalar is zero (most entries are)
    let sum = |ta: &FixedBase<L>, a: W, tb: &FixedBase<L>, b: W, e: &EcCurve<L>| {
        if a.is_zero() {
            tb.mul(b, e)
        } else if b.is_zero() {
            ta.mul(a, e)
        } else {
            jac_add(&ta.mul(a, e), &tb.mul(b, e), e)
        }
    };
    core::array::from_fn(|jj| {
        let j = 4 + jj;
        let comp0 = sum(&tables[0], m[0][j] & mask, &tables[1], m[4][j] & mask, e1);
        let comp1 = sum(&tables[0], m[1][j] & mask, &tables[1], m[5][j] & mask, e1);
        let comp2 = sum(
            &tables[2],
            m[2][j] & mask,
            &tables[3],
            on_s(m[6][j] & mask),
            e2,
        );
        let comp3 = sum(
            &tables[2],
            m[3][j] & mask,
            &tables[3],
            on_s(m[7][j] & mask),
            e2,
        );
        TuplePoint4::new(comp0, comp1, comp2, comp3)
    })
}

/// [`point_matrix_product_k_fixed`] for a kernel block whose columns are
/// paired by the automorphism `D(v0, v1, v2, v3) = (v1, -v0, v3, -v2)`:
/// the third and fourth generators are `-D` of the first and second, so
/// only two columns are multiplied out (lab). The pairing holds exactly for
/// both starting matrices, whatever the completion.
pub fn point_matrix_product_k_fixed_paired<L: FpBackend>(
    m: &[[W; 8]; 8],
    tables: &[FixedBase<L>; 4],
    lambda: W,
    mask: W,
    e1: &EcCurve<L>,
    e2: &EcCurve<L>,
) -> [TuplePoint4<L>; 4] {
    let on_s = |w: W| w.wrapping_mul(lambda) & mask;
    let sum = |ta: &FixedBase<L>, a: W, tb: &FixedBase<L>, b: W, e: &EcCurve<L>| {
        if a.is_zero() {
            tb.mul(b, e)
        } else if b.is_zero() {
            ta.mul(a, e)
        } else {
            jac_add(&ta.mul(a, e), &tb.mul(b, e), e)
        }
    };
    let col = |j: usize| -> [JacPoint<L>; 4] {
        [
            sum(&tables[0], m[0][j] & mask, &tables[1], m[4][j] & mask, e1),
            sum(&tables[0], m[1][j] & mask, &tables[1], m[5][j] & mask, e1),
            sum(
                &tables[2],
                m[2][j] & mask,
                &tables[3],
                on_s(m[6][j] & mask),
                e2,
            ),
            sum(
                &tables[2],
                m[3][j] & mask,
                &tables[3],
                on_s(m[7][j] & mask),
                e2,
            ),
        ]
    };
    // -D(c0, c1, c2, c3) = (-c1, c0, -c3, c2)
    let minus_d =
        |c: &[JacPoint<L>; 4]| TuplePoint4::new(c[1].neg(), c[0].clone(), c[3].neg(), c[2].clone());
    let (g0, g1) = (col(4), col(5));
    let (g2, g3) = (minus_d(&g0), minus_d(&g1));
    let [a0, a1, a2, a3] = g0;
    let [b0, b1, b2, b3] = g1;
    [
        TuplePoint4::new(a0, a1, a2, a3),
        TuplePoint4::new(b0, b1, b2, b3),
        g2,
        g3,
    ]
}

/// A point on the product fourfold `E1² × E2²` (components `[E1, E1, E2, E2]`).
#[derive(Clone, Debug)]
pub struct TuplePoint4<L: FpBackend> {
    pub c: [JacPoint<L>; 4],
}

impl<L: FpBackend> TuplePoint4<L> {
    #[inline]
    pub fn new(c0: JacPoint<L>, c1: JacPoint<L>, c2: JacPoint<L>, c3: JacPoint<L>) -> Self {
        Self {
            c: [c0, c1, c2, c3],
        }
    }
    #[inline]
    pub fn add(&self, o: &Self, e1: &EcCurve<L>, e2: &EcCurve<L>) -> Self {
        Self {
            c: [
                jac_add(&self.c[0], &o.c[0], e1),
                jac_add(&self.c[1], &o.c[1], e1),
                jac_add(&self.c[2], &o.c[2], e2),
                jac_add(&self.c[3], &o.c[3], e2),
            ],
        }
    }
    #[inline]
    pub fn double(&self, e1: &EcCurve<L>, e2: &EcCurve<L>) -> Self {
        Self {
            c: [
                jac_dbl(&self.c[0], e1),
                jac_dbl(&self.c[1], e1),
                jac_dbl(&self.c[2], e2),
                jac_dbl(&self.c[3], e2),
            ],
        }
    }
}

/// `point_matrix_product(M, [P1,P2,R1,R2], [4,5,6,7], modulus)`
/// (`basis_change/kani_base_change.py`): the four kernel `TuplePoint4`s read
/// off columns 4..7 of an `8×8` matrix `M` (entries reduced mod `mask+1`), where
/// the rows act on `(P1,0,0,0),(0,P1,0,0),(0,0,R1,0),(0,0,0,R1),(P2,…),…`.
#[allow(clippy::too_many_arguments)]
pub fn point_matrix_product_k<L: FpBackend>(
    m: &[[W; 8]; 8],
    p1: &JacPoint<L>,
    p2: &JacPoint<L>,
    r1: &JacPoint<L>,
    r2: &JacPoint<L>,
    mask: u128,
    e1: &EcCurve<L>,
    e2: &EcCurve<L>,
) -> [TuplePoint4<L>; 4] {
    core::array::from_fn(|jj| {
        let j = 4 + jj;
        let comp0 = jac_add(
            &jac_mul_u128(p1, m[0][j].low_u128() & mask, e1),
            &jac_mul_u128(p2, m[4][j].low_u128() & mask, e1),
            e1,
        );
        let comp1 = jac_add(
            &jac_mul_u128(p1, m[1][j].low_u128() & mask, e1),
            &jac_mul_u128(p2, m[5][j].low_u128() & mask, e1),
            e1,
        );
        let comp2 = jac_add(
            &jac_mul_u128(r1, m[2][j].low_u128() & mask, e2),
            &jac_mul_u128(r2, m[6][j].low_u128() & mask, e2),
            e2,
        );
        let comp3 = jac_add(
            &jac_mul_u128(r1, m[3][j].low_u128() & mask, e2),
            &jac_mul_u128(r2, m[7][j].low_u128() & mask, e2),
            e2,
        );
        TuplePoint4::new(comp0, comp1, comp2, comp3)
    })
}

/// `4×4 · 4×4` over `Z/4`, returned as `i64` (for the dim-2 base change).
fn m4_mul(a: &[[u8; 4]; 4], b: &[[u8; 4]; 4]) -> [[i64; 4]; 4] {
    core::array::from_fn(|i| {
        core::array::from_fn(|j| {
            let mut s = 0u32;
            for k in 0..4 {
                s += (a[i][k] as u32) * (b[k][j] as u32);
            }
            (s % 4) as i64
        })
    })
}

/// A computed dim-4 gluing chain (one half-chain), with the data needed to
/// evaluate it on the full kernel basis.
pub struct KaniGluingChainHalf<L: FpBackend> {
    isogenies_dim2: IsogenyChainDim2<L>,
    n_dim4: BaseChangeDim4<L>,
    gluing_dim4: GluingIsogenyDim4<L>,
    l_trans: [TuplePoint4<L>; 2],
    l_trans_ind: [usize; 2],
    e1: EcCurve<L>,
    e2: EcCurve<L>,
}

impl<L: FpBackend> KaniGluingChainHalf<L> {
    /// Build the gluing chain.
    ///
    /// * `points_m = [P1_m, Q1_m, R2_m, S2_m]` of order `2^{m+3}`.
    /// * `zero12`: the product dim-2 theta null (domain of the dim-2 chain).
    /// * `m0`: `M_product_dim2` (`4×4` over `Z/4`, from the canonical bases).
    /// * `e4`: `e₄(T1,T2)` (PARI convention).
    /// * `m1_full`: the starting symplectic matrix `M1`/`M2` (`8×8` over `Z/2^f`),
    ///   used for the dim-4 kernel basis `B_K_dim4`.
    /// * `m_gluing_dim4`: the dim-4 gluing change of basis (`8×8`, entries mod 4).
    /// * `dual`: `false` for F1, `true` for F2_dual.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        points_m: &[JacPoint<L>; 4],
        zero12: &[Fp2<L>; 4],
        m0: &[[u8; 4]; 4],
        e4: &Fp2<L>,
        a1: W,
        a2: W,
        q: W,
        m: usize,
        m1_full: &[[W; 8]; 8],
        m_gluing_dim4: &[[i64; 8]; 8],
        dual: bool,
        e1: &EcCurve<L>,
        e2: &EcCurve<L>,
    ) -> Option<Self> {
        Self::new_prof(
            points_m,
            zero12,
            m0,
            e4,
            a1,
            a2,
            q,
            m,
            m1_full,
            m_gluing_dim4,
            dual,
            e1,
            e2,
            &mut NoProfiler,
        )
    }

    /// [`Self::new`] with a [`Profiler`]: the dimension-2 chain
    /// (`IsogenyChainDim2::new`) goes to `SLOT_DIM2`, everything else of the
    /// construction (the base changes, the kernel points, the gluing step)
    /// to `SLOT_GLUING`.
    #[allow(clippy::too_many_arguments)]
    pub fn new_prof<P: Profiler>(
        points_m: &[JacPoint<L>; 4],
        zero12: &[Fp2<L>; 4],
        m0: &[[u8; 4]; 4],
        e4: &Fp2<L>,
        a1: W,
        a2: W,
        q: W,
        m: usize,
        m1_full: &[[W; 8]; 8],
        m_gluing_dim4: &[[i64; 8]; 8],
        dual: bool,
        e1: &EcCurve<L>,
        e2: &EcCurve<L>,
        prof: &mut P,
    ) -> Option<Self> {
        let t0 = prof.now();
        let [p1_m, q1_m, r2_m, s2_m] = points_m;

        // dim-2 gluing base change: N_dim2 = base_change(M0·M1_glue, e4)
        let m1_glue = if !dual {
            gluing_dim2_f1(a1, a2, q)
        } else {
            gluing_dim2_f2(a1, a2, q)
        };
        let m10 = m4_mul(m0, &m1_glue);
        let n_dim2 = crate::hd::dim2::base_change_theta_dim2(&m10, e4);

        // dim-4 gluing base change
        let n_dim4 = BaseChangeDim4::new(base_change_theta_dim4(m_gluing_dim4, e4), e4);

        // the dim-2 (2,2)-isogeny chain kernel B_K_dim2
        let two_mp2 = 1u128 << (m + 2);
        let a1r = a1.low_u128() % two_mp2;
        let a2r = a2.low_u128() % two_mp2;
        let (s1c, s2c) = (2 * a1r, 2 * a2r);
        let s1p = jac_mul_u128(p1_m, s1c, e1);
        let s2p = jac_mul_u128(p1_m, s2c, e1);
        let s1q = jac_mul_u128(q1_m, s1c, e1);
        let s2q = jac_mul_u128(q1_m, s2c, e1);
        let two_r2 = jac_dbl(r2_m, e2);
        let two_s2 = jac_dbl(s2_m, e2);
        let (tp0, tp1) = if !dual {
            (
                TuplePoint::new(jac_add(&s1p, &s2q.neg(), e1), two_r2.clone()),
                TuplePoint::new(jac_add(&s1q, &s2p, e1), two_s2.clone()),
            )
        } else {
            (
                TuplePoint::new(jac_add(&s1p, &s2q, e1), two_r2.neg()),
                TuplePoint::new(jac_add(&s1q, &s2p.neg(), e1), two_s2.neg()),
            )
        };
        let t1 = prof.now();
        prof.add(SLOT_GLUING, t1 - t0);
        let isogenies_dim2 = IsogenyChainDim2::new(&tp0, &tp1, zero12, &n_dim2, m, e1, e2)?;
        let t2 = prof.now();
        prof.add(SLOT_DIM2, t2 - t1);

        // the dim-4 gluing kernel B_K_dim4 = kernel_basis(M1, m+1, …)
        let two_mp3 = 1u128 << (m + 3);
        let mask_mp3 = two_mp3 - 1;
        let lamb = q.inv_odd().low_u128() & mask_mp3; // inverse_mod(q, 2^{m+3})
        let lamb_s2 = jac_mul_u128(s2_m, lamb, e2);
        let b_k_dim4 =
            point_matrix_product_k(m1_full, p1_m, q1_m, r2_m, &lamb_s2, mask_mp3, e1, e2);

        // L_K_dim4 = B_K_dim4 + [B_K_dim4[0] + B_K_dim4[1]] (5 kernel directions).
        let mut l_k: Vec<TuplePoint4<L>> = b_k_dim4.to_vec();
        l_k.push(b_k_dim4[0].add(&b_k_dim4[1], e1, e2));

        // Push each through the two dim-2 chains, product, base change → dim-4.
        let mut k8: Vec<ThetaPointDim4<L>> = Vec::with_capacity(5);
        for t in &l_k {
            k8.push(self_eval_to_dim4(&isogenies_dim2, &n_dim4, t, e1, e2)?);
        }
        let k8_arr: [ThetaPointDim4<L>; 5] = core::array::from_fn(|i| k8[i].clone());
        let gluing_dim4 = GluingIsogenyDim4::from_kernel(&k8_arr, &GLUING_KERNEL_DIRS)?;

        // Translates for special_image: 2·B_K_dim4[0], 2·B_K_dim4[1], indices 1,2.
        let l_trans = [b_k_dim4[0].double(e1, e2), b_k_dim4[1].double(e1, e2)];
        prof.add(SLOT_GLUING, prof.now() - t2);

        Some(Self {
            isogenies_dim2,
            n_dim4,
            gluing_dim4,
            l_trans,
            l_trans_ind: [1, 2],
            e1: e1.clone(),
            e2: e2.clone(),
        })
    }

    /// The gluing-chain codomain theta null point (`glue_codomain_null`).
    #[inline]
    pub fn codomain_null(&self) -> &ThetaPointDim4<L> {
        self.gluing_dim4.codomain_null()
    }

    /// The inner dim-2 isogeny chain (used by the dual/splitting evaluation).
    #[inline]
    pub fn dim2_chain(&self) -> &IsogenyChainDim2<L> {
        &self.isogenies_dim2
    }

    /// The splitting (dual gluing): a dim-4 theta point on `C₀.hadamard()` back
    /// to a `TuplePoint4` on `E1²×E2²` (`KaniSplittingIsogenyChainDim4`). Used by
    /// the dual chain `F2 = F2_dual.dual()` for the stage-6 HD-image check.
    ///
    /// `gluing_dim4.dual()` is `DualIsogenyDim4(C₀, domain_base_change,
    /// hadamard=false)`: image `= H(S(P)) ⊙ inv(domain_base_change null)`. Then
    /// `N_dim4⁻¹` maps to the product `Am²`, the product is split into two dim-2
    /// theta points, each Hadamard'd and pushed through the dim-2 dual chain.
    pub fn splitting_eval(&self, y: &ThetaPointDim4<L>) -> Option<TuplePoint4<L>> {
        self.splitting_eval_with(y, false)
    }

    /// [`Self::splitting_eval`], the components as `x`-only triples when
    /// `xonly` (see the dimension-2 `dual_eval_with`).
    pub fn splitting_eval_with(
        &self,
        y: &ThetaPointDim4<L>,
        xonly: bool,
    ) -> Option<TuplePoint4<L>> {
        // domain_base_change null = N_dim4 · (dim2_cod ⊗ dim2_cod).
        let dim2_cod = self.isogenies_dim2.codomain_null();
        let product_null = product_theta_dim2to4(dim2_cod, dim2_cod);
        let dbc_null = self.n_dim4.apply(&product_null);
        if dbc_null.iter().any(|x| bool::from(x.ct_is_zero())) {
            return None;
        }
        // 1 / dbc_null up to a common factor; the split below normalises by its pivot.
        let inv_dbc: [Fp2<L>; 16] = crate::hd::field::products_of_others(&dbc_null);
        let hs = hadamard(&pointwise_square(y.coords()));
        let q: [Fp2<L>; 16] = core::array::from_fn(|i| hs[i].mul(&inv_dbc[i])); // hadamard=false
        zero_trace::vector(zero_trace::D4_SPLIT_PRE, &q);

        // product Am^2 coords, up to a scalar
        let q = match self.n_dim4.apply_inverse_scaled(&q) {
            Some(v) => v,
            None => {
                let n_inv = crate::hd::dim2::mat_inverse(self.n_dim4.dense())?;
                apply_base_change_theta_dim4(&n_inv, &q)
            }
        };

        zero_trace::vector(zero_trace::D4_SPLIT_PRODUCT, &q);
        let (q1, q2) = product_to_theta_points_dim4_dim2(&q)?;
        zero_trace::vector(zero_trace::D4_SPLIT_FACTOR, &q1);
        zero_trace::vector(zero_trace::D4_SPLIT_FACTOR, &q2);
        let q1h = hadamard2(&q1);
        let q2h = hadamard2(&q2);
        let tp1 = self.isogenies_dim2.dual_eval_with(&q1h, xonly)?;
        let tp2 = self.isogenies_dim2.dual_eval_with(&q2h, xonly)?;
        Some(TuplePoint4::new(tp1.p1, tp2.p1, tp1.p2, tp2.p2))
    }

    /// The gluing-chain codomain theta structure.
    #[inline]
    pub fn codomain(&self) -> &crate::hd::structure::ThetaStructureDim4<L> {
        self.gluing_dim4.codomain()
    }

    /// Evaluate the gluing chain on a `TuplePoint4` of the domain `E1²×E2²`,
    /// returning the dim-4 theta image on the codomain. `None` when a step
    /// of the evaluation would divide by a vanishing value.
    pub fn evaluate(&self, p: &TuplePoint4<L>) -> Option<ThetaPointDim4<L>> {
        let eval_p = self.split_eval(p)?;
        let q0 = p.add(&self.l_trans[0], &self.e1, &self.e2);
        let q1 = p.add(&self.l_trans[1], &self.e1, &self.e2);
        let l_p_trans: [ThetaPointDim4<L>; 2] = [self.split_eval(&q0)?, self.split_eval(&q1)?];
        self.gluing_dim4
            .special_image(&eval_p, &l_p_trans, &self.l_trans_ind)
    }

    /// dim4 → (dim2 × dim2) split, push through the dim-2 chain, product, base change.
    /// [`Self::evaluate`] on four points, in order.
    pub fn evaluate4(&self, p: &[TuplePoint4<L>; 4]) -> Option<[ThetaPointDim4<L>; 4]> {
        Some([
            self.evaluate(&p[0])?,
            self.evaluate(&p[1])?,
            self.evaluate(&p[2])?,
            self.evaluate(&p[3])?,
        ])
    }

    fn split_eval(&self, p: &TuplePoint4<L>) -> Option<ThetaPointDim4<L>> {
        self_eval_to_dim4(&self.isogenies_dim2, &self.n_dim4, p, &self.e1, &self.e2)
    }
}

/// Shared splitting/evaluation: `TuplePoint4 → [Φ(P0,P2), Φ(P1,P3)] → product →
/// N_dim4 base change`, where `Φ` is the dim-2 chain.
fn self_eval_to_dim4<L: FpBackend>(
    chain: &IsogenyChainDim2<L>,
    n_dim4: &BaseChangeDim4<L>,
    p: &TuplePoint4<L>,
    _e1: &EcCurve<L>,
    _e2: &EcCurve<L>,
) -> Option<ThetaPointDim4<L>> {
    let a = TuplePoint::new(p.c[0].clone(), p.c[2].clone());
    let b = TuplePoint::new(p.c[1].clone(), p.c[3].clone());
    let ta = chain.eval(&a)?;
    let tb = chain.eval(&b)?;
    let prod = product_theta_dim2to4(&ta, &tb);
    let image = n_dim4.apply(&prod);
    zero_trace::vector(zero_trace::D4_SPLIT_EVAL, &image);
    Some(ThetaPointDim4::new(image))
}
