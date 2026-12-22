//! Phase 5b.6 (front half) - the dimension-2 `(2,2)`-isogeny chain in the theta
//! model, the gluing chain's inner engine.
//!
//! Ported from the SQIsignHD reference (`isogenies_dim2/` and
//! `basis_change/base_change_dim2.py`), which is the ThetaIsogenies/
//! two-isogenies library - the same object as `sqisign-verify::theta`. But that
//! crate's dim-2 theta is built over **elliptic products** with its own
//! theta-null convention, whereas HD works over a **product theta structure**
//! keyed to a canonical 4-torsion basis with an explicit symplectic→theta base
//! change `N` (5b.5 found these conventions differ). So this is a fresh port in
//! the dim-4 theta idiom; the reuse is `Fp2`, the EC Jacobian arithmetic (for the
//! `TuplePoint`s on `E1×E2`), and [`crate::hd::optimised_strategy`].
//!
//! The chain is short at Level 1 (`m ≤ 6` steps): one gluing
//! ([`GluingThetaIsogenyDim2`], elliptic product → theta) then `m-1` plain
//! steps ([`ThetaIsogenyDim2`]). Everything is projective (4 coords).

use alloc::vec;
use alloc::vec::Vec;

use crate::ec::jacobian::{jac_add, jac_dbl};
use crate::ec::{EcCurve, JacPoint};
use crate::{Fp2, FpBackend};

use crate::hd::field::any_zero;
use crate::hd::strategy::optimised_strategy;
use crate::hd::zero_trace;

/// A pair of dim-2 theta points (two kernel generators living on one codomain).
type ThetaPair<L> = ([Fp2<L>; 4], [Fp2<L>; 4]);

/// Inverse of an `N×N` matrix over `Fp2` by Gauss-Jordan elimination with
/// pivoting. Returns `None` if singular. Used for the dual base changes `N⁻¹`
/// (4×4 dim-2 gluing split, 16×16 dim-4 split).
pub fn mat_inverse<L: FpBackend, const N: usize>(m: &[[Fp2<L>; N]; N]) -> Option<[[Fp2<L>; N]; N]> {
    let mut a: [[Fp2<L>; N]; N] =
        core::array::from_fn(|i| core::array::from_fn(|j| m[i][j].clone()));
    let mut inv: [[Fp2<L>; N]; N] = core::array::from_fn(|i| {
        core::array::from_fn(|j| if i == j { Fp2::one() } else { Fp2::zero() })
    });
    for col in 0..N {
        // Find a nonzero pivot in this column at or below `col`.
        let piv = (col..N).find(|&r| !bool::from(a[r][col].ct_is_zero()))?;
        a.swap(col, piv);
        inv.swap(col, piv);
        let s = crate::hd::field::inv(&a[col][col]);
        for j in 0..N {
            a[col][j] = a[col][j].mul(&s);
            inv[col][j] = inv[col][j].mul(&s);
        }
        for r in 0..N {
            if r != col && !bool::from(a[r][col].ct_is_zero()) {
                let f = a[r][col].clone();
                for j in 0..N {
                    a[r][j] = a[r][j].sub(&f.mul(&a[col][j]));
                    inv[r][j] = inv[r][j].sub(&f.mul(&inv[col][j]));
                }
            }
        }
    }
    Some(inv)
}

/// Lift a Montgomery `(X : Z)` Kummer coordinate to a Jacobian point on
/// `y² = x³ + A x² + x`. The `y`-sign is arbitrary (the HD-image check compares
/// only `x`, i.e. up to `±`). `(X : 0)` with `X` not zero is the identity;
/// `(0 : 0)` is no point: `None`.
fn lift_kummer<L: FpBackend>(curve: &EcCurve<L>, x: &Fp2<L>, z: &Fp2<L>) -> Option<JacPoint<L>> {
    if bool::from(z.ct_is_zero()) {
        if bool::from(x.ct_is_zero()) {
            return None;
        }
        return Some(JacPoint::identity());
    }
    let xa = if bool::from(z.ct_equal(&Fp2::one())) {
        x.clone()
    } else {
        x.mul(&crate::hd::field::inv(z))
    };
    let y2 = xa.mul(&xa.sqr().add(&curve.a.mul(&xa)).add(&Fp2::one()));
    Some(JacPoint::new(xa, y2.sqrt(), Fp2::one()))
}

// 4-coordinate theta arithmetic.

/// Hadamard transform of 4 coordinates (`ThetaPointDim2.to_hadamard`):
/// `(a+b+c+d, a-b+c-d, a+b-c-d, a-b-c+d)`.
#[inline]
pub fn hadamard2<L: FpBackend>(c: &[Fp2<L>; 4]) -> [Fp2<L>; 4] {
    let x00 = c[0].add(&c[1]);
    let x10 = c[0].sub(&c[1]);
    let x01 = c[2].add(&c[3]);
    let x11 = c[2].sub(&c[3]);
    [x00.add(&x01), x10.add(&x11), x00.sub(&x01), x10.sub(&x11)]
}

/// Squared-theta transform: Hadamard of the squared coordinates.
#[inline]
pub fn squared_theta2<L: FpBackend>(c: &[Fp2<L>; 4]) -> [Fp2<L>; 4] {
    let sq: [Fp2<L>; 4] = core::array::from_fn(|i| c[i].sqr());
    hadamard2(&sq)
}

/// A dim-2 theta structure: its 4-coordinate null point and the 6 precomputed
/// arithmetic constants `(y0,z0,t0, Y0,Z0,T0)` used by [`Self::double`].
#[derive(Clone, Debug)]
pub struct ThetaStructureDim2<L: FpBackend> {
    null: [Fp2<L>; 4],
    prec: Option<[Fp2<L>; 6]>,
}

impl<L: FpBackend> ThetaStructureDim2<L> {
    #[inline]
    pub fn new(null: [Fp2<L>; 4]) -> Self {
        Self { null, prec: None }
    }

    #[inline]
    pub fn null(&self) -> &[Fp2<L>; 4] {
        &self.null
    }

    /// Precompute `y0=a/b, z0=a/c, t0=a/d, Y0=AA/BB, Z0=AA/CC, T0=AA/DD`
    /// (`ThetaStructureDim2._arithmetic_precomputation`), where `(AA,BB,CC,DD)`
    /// is the squared-theta of the null. Idempotent. Returns `false`, and
    /// precomputes nothing, when one of the six divisors vanishes; the
    /// structure cannot be doubled on then.
    pub fn precompute(&mut self) -> bool {
        if self.prec.is_some() {
            return true;
        }
        let [a, b, c, d] = &self.null;
        let st = squared_theta2(&self.null);
        if any_zero(&[b, c, d, &st[1], &st[2], &st[3]]) {
            return false;
        }
        // One batched inversion of (b, c, d, BB, CC, DD) instead of six.
        let mut inv = [
            b.clone(),
            c.clone(),
            d.clone(),
            st[1].clone(),
            st[2].clone(),
            st[3].clone(),
        ];
        let mut t1: [Fp2<L>; 6] = core::array::from_fn(|_| Fp2::zero());
        let mut t2: [Fp2<L>; 6] = core::array::from_fn(|_| Fp2::zero());
        crate::hd::field::batched_inv(&mut inv, &mut t1, &mut t2);
        let y0 = a.mul(&inv[0]);
        let z0 = a.mul(&inv[1]);
        let t0 = a.mul(&inv[2]);
        let big_y0 = st[0].mul(&inv[3]);
        let big_z0 = st[0].mul(&inv[4]);
        let big_t0 = st[0].mul(&inv[5]);
        self.prec = Some([y0, z0, t0, big_y0, big_z0, big_t0]);
        true
    }

    /// `2·P` (`ThetaPointDim2.double`); requires [`Self::precompute`].
    pub fn double(&self, p: &[Fp2<L>; 4]) -> [Fp2<L>; 4] {
        let [y0, z0, t0, big_y0, big_z0, big_t0] = self
            .prec
            .as_ref()
            .expect("ThetaStructureDim2::double needs precompute()");
        let st = squared_theta2(p);
        let xp = st[0].sqr();
        let yp = big_y0.mul(&st[1].sqr());
        let zp = big_z0.mul(&st[2].sqr());
        let tp = big_t0.mul(&st[3].sqr());
        let h = hadamard2(&[xp, yp, zp, tp]);
        let doubled = [h[0].clone(), y0.mul(&h[1]), z0.mul(&h[2]), t0.mul(&h[3])];
        zero_trace::vector(zero_trace::D2_DOUBLE, &doubled);
        doubled
    }

    /// `2ⁿ·P`.
    pub fn double_iter(&self, p: &[Fp2<L>; 4], n: u32) -> [Fp2<L>; 4] {
        let mut acc = p.clone();
        for _ in 0..n {
            acc = self.double(&acc);
        }
        acc
    }
}

// Symplectic → theta base change.

/// `base_change_theta_dim2(M, zeta)`: the `4×4` theta-coordinate change `N`
/// induced by a symplectic `M ∈ Sp₄(Z/4)`, with `zeta` a primitive 4th root of
/// unity (`e₄` of the symplectic basis). `M` is the four `2×2` blocks
/// `[[A,C],[B,D]]` stored as a `4×4` array of `i64` (entries mod 4).
pub fn base_change_theta_dim2<L: FpBackend>(m: &[[i64; 4]; 4], zeta: &Fp2<L>) -> [[Fp2<L>; 4]; 4] {
    // Powers zeta^e for e mod 4.
    let zpow = |e: i64| -> Fp2<L> {
        match e.rem_euclid(4) {
            0 => Fp2::<L>::one(),
            1 => zeta.clone(),
            2 => zeta.sqr(),
            _ => zeta.sqr().mul(zeta),
        }
    };
    // Blocks: A = M[0..2][0..2], B = M[2..4][0..2], C = M[0..2][2..4], D = M[2..4][2..4].
    let a = [[m[0][0], m[0][1]], [m[1][0], m[1][1]]];
    let b = [[m[2][0], m[2][1]], [m[3][0], m[3][1]]];
    let c = [[m[0][2], m[0][3]], [m[1][2], m[1][3]]];
    let d = [[m[2][2], m[2][3]], [m[3][2], m[3][3]]];

    // choose_non_vanishing_index over (ir0, ir1).
    let mut chosen = (0i64, 0i64);
    'outer: for ir0 in 0..2i64 {
        for ir1 in 0..2i64 {
            let mut l = [Fp2::<L>::zero(), Fp2::zero(), Fp2::zero(), Fp2::zero()];
            for j0 in 0..2i64 {
                for j1 in 0..2i64 {
                    let k0 = c[0][0] * j0 + c[0][1] * j1;
                    let k1 = c[1][0] * j0 + c[1][1] * j1;
                    let l0 = d[0][0] * j0 + d[0][1] * j1;
                    let l1 = d[1][0] * j0 + d[1][1] * j1;
                    let e = -(k0 + 2 * ir0) * l0 - (k1 + 2 * ir1) * l1;
                    let idx = (((k0 + ir0) % 2 + 2) % 2 + 2 * (((k1 + ir1) % 2 + 2) % 2)) as usize;
                    l[idx] = l[idx].add(&zpow(e));
                }
            }
            if l.iter().any(|x| !bool::from(x.ct_is_zero())) {
                chosen = (ir0, ir1);
                break 'outer;
            }
        }
    }
    let (ir0, ir1) = chosen;

    let mut n: [[Fp2<L>; 4]; 4] = core::array::from_fn(|_| core::array::from_fn(|_| Fp2::zero()));
    for i0 in 0..2i64 {
        for i1 in 0..2i64 {
            for j0 in 0..2i64 {
                for j1 in 0..2i64 {
                    let k0 = a[0][0] * i0 + a[0][1] * i1 + c[0][0] * j0 + c[0][1] * j1;
                    let k1 = a[1][0] * i0 + a[1][1] * i1 + c[1][0] * j0 + c[1][1] * j1;
                    let l0 = b[0][0] * i0 + b[0][1] * i1 + d[0][0] * j0 + d[0][1] * j1;
                    let l1 = b[1][0] * i0 + b[1][1] * i1 + d[1][0] * j0 + d[1][1] * j1;
                    let e = i0 * j0 + i1 * j1 - (k0 + 2 * ir0) * l0 - (k1 + 2 * ir1) * l1;
                    let row = (i0 + 2 * i1) as usize;
                    let col = (((k0 + ir0) % 2 + 2) % 2 + 2 * (((k1 + ir1) % 2 + 2) % 2)) as usize;
                    n[row][col] = n[row][col].add(&zpow(e));
                }
            }
        }
    }
    n
}

/// Apply a `4×4` matrix to a 4-vector.
#[inline]
pub fn apply_mat4<L: FpBackend>(n: &[[Fp2<L>; 4]; 4], p: &[Fp2<L>; 4]) -> [Fp2<L>; 4] {
    core::array::from_fn(|i| {
        let mut acc = n[i][0].mul(&p[0]);
        for j in 1..4 {
            acc = acc.add(&n[i][j].mul(&p[j]));
        }
        acc
    })
}

/// The product-to-theta base change `M2 = (N diag(zero12)) S^T` applied through
/// its factors when every entry of `N` is a small multiple (1, 2 or 4) of a
/// fourth root of unity: `S^T v` is a Hadamard, `diag(zero12)` four products,
/// and `N` sums of signed or `i`-twisted terms; 4 M in place of 16.
pub struct FoldedBaseChangeDim2<L: FpBackend> {
    zero12: [Fp2<L>; 4],
    // 1 / zero12 up to the common factor (products_of_others), for the inverse
    inv_zero12_scaled: [Fp2<L>; 4],
    // per row of N: (column, negative, imaginary, doublings); 4 unused columns
    // are marked with column 255
    rows: [[(u8, bool, bool, u8); 4]; 4],
    // N N^* is a scalar (checked on the entries at construction)
    unitary: bool,
}

impl<L: FpBackend> FoldedBaseChangeDim2<L> {
    /// `None` when some entry of `n` is not `c e4^k` with `c` in 1, 2, 4.
    pub fn new(zero12: &[Fp2<L>; 4], n: &[[Fp2<L>; 4]; 4]) -> Option<Self> {
        // the twelve admissible entries: c, -c, c i, -c i for c = 1, 2, 4
        let consts: [[Fp2<L>; 4]; 3] = core::array::from_fn(|d| {
            let c = Fp2::<L>::one().mul_small(1 << d);
            let ci = c.mul_by_i(subtle::Choice::from(1));
            [c.clone(), c.neg(), ci.clone(), ci.neg()]
        });
        let mut rows = [[(255u8, false, false, 0u8); 4]; 4];
        for (i, row) in n.iter().enumerate() {
            let mut slot = 0usize;
            for (j, x) in row.iter().enumerate() {
                if bool::from(x.ct_is_zero()) {
                    continue;
                }
                let mut found = None;
                for (d, cs) in consts.iter().enumerate() {
                    for (v, c) in cs.iter().enumerate() {
                        if bool::from(x.ct_equal(c)) {
                            found = Some((v & 1 == 1, v >= 2, d as u8));
                        }
                    }
                }
                let (neg, imag, d) = found?;
                rows[i][slot] = (j as u8, neg, imag, d);
                slot += 1;
            }
        }
        // N N^*: for rows i != j the shared columns contribute
        // c_i c_j e4^(k_i - k_j); zero iff the weights of the exponent
        // differences 0 and 2, and 1 and 3, agree.
        let expo = |neg: bool, imag: bool| -> i32 { (imag as i32) + 2 * (neg as i32) };
        let mut unitary = true;
        'rows: for i in 0..4 {
            for j in (i + 1)..4 {
                let mut w = [0i32; 4];
                for &(ci, ni, ii, di) in rows[i].iter() {
                    for &(cj, nj, ij, dj) in rows[j].iter() {
                        if ci != 255 && ci == cj {
                            let d = (expo(ni, ii) - expo(nj, ij)).rem_euclid(4) as usize;
                            w[d] += 1 << (di + dj);
                        }
                    }
                }
                if w[0] != w[2] || w[1] != w[3] {
                    unitary = false;
                    break 'rows;
                }
            }
        }
        // the inverse divides by every coordinate of zero12: with a zero
        // among them there is none in this form (the dense path decides)
        let invertible = !zero12.iter().any(|x| bool::from(x.ct_is_zero()));
        Some(Self {
            zero12: zero12.clone(),
            inv_zero12_scaled: crate::hd::field::products_of_others(zero12),
            rows,
            unitary: unitary && invertible,
        })
    }

    /// `M2^{-1} v` up to a scalar: `S (zero12^{-1} (N^* v))` with `S^{-T} = S / 4`,
    /// `zero12^{-1}` as products of the others and `N^{-1}` the conjugate
    /// transpose; `None` when `N N^*` is not a scalar or a coordinate of
    /// `zero12` is zero.
    pub fn apply_inverse_scaled(&self, v: &[Fp2<L>; 4]) -> Option<[Fp2<L>; 4]> {
        if !self.unitary {
            return None;
        }
        let mut u: [Fp2<L>; 4] = core::array::from_fn(|_| Fp2::zero());
        for (i, row) in self.rows.iter().enumerate() {
            for &(j, neg, imag, d) in row.iter() {
                if j == 255 {
                    break;
                }
                // conj: +i becomes -i and -i becomes +i
                let mut t = if imag {
                    v[i].mul_by_i(subtle::Choice::from(neg as u8))
                } else if neg {
                    v[i].neg()
                } else {
                    v[i].clone()
                };
                for _ in 0..d {
                    t = t.add(&t);
                }
                u[j as usize] = u[j as usize].add(&t);
            }
        }
        let u: [Fp2<L>; 4] = core::array::from_fn(|j| u[j].mul(&self.inv_zero12_scaled[j]));
        // S u from the Hadamard of u: rows (+ + + +), (- - + +), (- + - +), (+ - - +)
        let h = hadamard2(&u);
        Some([h[0].clone(), h[2].neg(), h[1].neg(), h[3].clone()])
    }

    /// `M2 v`.
    pub fn apply(&self, v: &[Fp2<L>; 4]) -> [Fp2<L>; 4] {
        // S^T v is the Hadamard of v with its rows reordered.
        let h = hadamard2(v);
        let u = [
            h[3].mul(&self.zero12[0]),
            h[1].mul(&self.zero12[1]),
            h[2].mul(&self.zero12[2]),
            h[0].mul(&self.zero12[3]),
        ];
        core::array::from_fn(|i| {
            let mut acc = Fp2::<L>::zero();
            for &(j, neg, imag, d) in self.rows[i].iter() {
                if j == 255 {
                    break;
                }
                let mut t = if imag {
                    // +i when not negated, -i when negated
                    u[j as usize].mul_by_i(subtle::Choice::from(!neg as u8))
                } else if neg {
                    u[j as usize].neg()
                } else {
                    u[j as usize].clone()
                };
                for _ in 0..d {
                    t = t.add(&t);
                }
                acc = acc.add(&t);
            }
            acc
        })
    }
}

/// `montgomery_to_theta_matrix_dim2(zero12, N)`: the matrix mapping product
/// Montgomery coordinates `(X1X2, X1Z2, Z1X2, Z1Z2)` to theta coordinates under
/// the base change `N`, and the resulting theta null point. `zero12` is the
/// product theta-null of `E1×E2[2]`.
pub fn montgomery_to_theta_matrix_dim2<L: FpBackend>(
    zero12: &[Fp2<L>; 4],
    n: &[[Fp2<L>; 4]; 4],
) -> ([[Fp2<L>; 4]; 4], [Fp2<L>; 4]) {
    // M[i,j] = N[i,j] * zero12[j]
    let mm: [[Fp2<L>; 4]; 4] =
        core::array::from_fn(|i| core::array::from_fn(|j| n[i][j].mul(&zero12[j])));
    // M2[i] = (m0+m1+m2+m3, -m0-m1+m2+m3, -m0+m1-m2+m3, m0-m1-m2+m3)
    let m2: [[Fp2<L>; 4]; 4] = core::array::from_fn(|i| {
        let r = &mm[i];
        [
            r[0].add(&r[1]).add(&r[2]).add(&r[3]),
            r[2].add(&r[3]).sub(&r[0]).sub(&r[1]),
            r[1].add(&r[3]).sub(&r[0]).sub(&r[2]),
            r[0].add(&r[3]).sub(&r[1]).sub(&r[2]),
        ]
    });
    let null: [Fp2<L>; 4] =
        core::array::from_fn(|i| mm[i][0].add(&mm[i][1]).add(&mm[i][2]).add(&mm[i][3]));
    (m2, null)
}

// TuplePoint on E1 × E2.

/// A point on the product `E1 × E2` (a pair of Jacobian points).
#[derive(Clone, Debug)]
pub struct TuplePoint<L: FpBackend> {
    pub p1: JacPoint<L>,
    pub p2: JacPoint<L>,
}

impl<L: FpBackend> TuplePoint<L> {
    #[inline]
    pub fn new(p1: JacPoint<L>, p2: JacPoint<L>) -> Self {
        Self { p1, p2 }
    }
    #[inline]
    pub fn double(&self, e1: &EcCurve<L>, e2: &EcCurve<L>) -> Self {
        Self::new(jac_dbl(&self.p1, e1), jac_dbl(&self.p2, e2))
    }
    #[inline]
    pub fn double_iter(&self, n: u32, e1: &EcCurve<L>, e2: &EcCurve<L>) -> Self {
        let mut acc = self.clone();
        for _ in 0..n {
            acc = acc.double(e1, e2);
        }
        acc
    }
    #[inline]
    pub fn add(&self, other: &Self, e1: &EcCurve<L>, e2: &EcCurve<L>) -> Self {
        Self::new(
            jac_add(&self.p1, &other.p1, e1),
            jac_add(&self.p2, &other.p2, e2),
        )
    }
}

/// `(X1·X2, X1·Z2, Z1·X2, Z1·Z2)` of a `TuplePoint`
/// (`GluingThetaIsogenyDim2.base_change`'s prelude). `None` when a
/// component is a Jacobian triple `(0, y, 0)`: its Kummer coordinates are
/// `(0 : 0)`, which is no point and is not read as the identity here (the
/// identity is `(X : Y : 0)` with `X` not zero).
fn tuple_product_xz<L: FpBackend>(p: &TuplePoint<L>) -> Option<[Fp2<L>; 4]> {
    // (X : Z) of each component, from Jacobian (X : Y : Z) → (X/Z² : 1) - but we
    // only need projective (X:Z), and to_xz gives (X : Z²).
    let q1 = p.p1.to_xz();
    let q2 = p.p2.to_xz();
    let (x1, z1) = (q1.x, q1.z);
    let (x2, z2) = (q2.x, q2.z);
    // `to_xz` sends a Jacobian `(0 : y : 0)` to `(1 : 0)`: the test is on
    // the Jacobian coordinates.
    let zero = |c: &Fp2<L>| bool::from(c.ct_is_zero());
    let bad1 = zero(&p.p1.x) && zero(&p.p1.z);
    let bad2 = zero(&p.p2.x) && zero(&p.p2.z);
    zero_trace::flag(zero_trace::D2_KUMMER_00, bad1);
    zero_trace::flag(zero_trace::D2_KUMMER_00, bad2);
    if bad1 || bad2 {
        return None;
    }
    Some([x1.mul(&x2), x1.mul(&z2), z1.mul(&x2), z1.mul(&z2)])
}

// The (2,2)-isogeny gluing step (elliptic product → theta).

/// A computed dim-2 gluing isogeny (`GluingThetaIsogenyDim2`).
pub struct GluingThetaIsogenyDim2<L: FpBackend> {
    base_change_matrix: [[Fp2<L>; 4]; 4],
    folded: Option<FoldedBaseChangeDim2<L>>,
    /// The product theta-null after the base change `N` (`domain_bc` null); kept
    /// for the dual (splitting) evaluation.
    null_bc: [Fp2<L>; 4],
    codomain: ThetaStructureDim2<L>,
    precomp: [Fp2<L>; 4],
    zero_idx: usize,
    t_shift: TuplePoint<L>,
    e1: EcCurve<L>,
    e2: EcCurve<L>,
}

impl<L: FpBackend> GluingThetaIsogenyDim2<L> {
    /// Build the gluing from the 8-torsion `(k1_8, k2_8)` above the kernel, the
    /// product structure null `zero12`, and the theta base change `n`.
    pub fn new(
        k1_8: &TuplePoint<L>,
        k2_8: &TuplePoint<L>,
        zero12: &[Fp2<L>; 4],
        n: &[[Fp2<L>; 4]; 4],
        e1: &EcCurve<L>,
        e2: &EcCurve<L>,
    ) -> Option<Self> {
        let (base_change_matrix, null_bc) = montgomery_to_theta_matrix_dim2(zero12, n);
        let folded = FoldedBaseChangeDim2::new(zero12, n);
        let bc = |v: &[Fp2<L>; 4]| match &folded {
            Some(f) => f.apply(v),
            None => apply_mat4(&base_change_matrix, v),
        };
        let t_shift = k1_8.double(e1, e2); // 2·K1_8 (4-torsion shift)
        let t1 = bc(&tuple_product_xz(k1_8)?);
        let t2 = bc(&tuple_product_xz(k2_8)?);
        zero_trace::vector(zero_trace::D2_BASE_CHANGE, &t1);
        zero_trace::vector(zero_trace::D2_BASE_CHANGE, &t2);
        let (codomain, precomp, zero_idx) = Self::special_compute_codomain(&t1, &t2)?;
        Some(Self {
            base_change_matrix,
            folded,
            null_bc,
            codomain,
            precomp,
            zero_idx,
            t_shift,
            e1: e1.clone(),
            e2: e2.clone(),
        })
    }

    pub fn codomain(&self) -> &ThetaStructureDim2<L> {
        &self.codomain
    }

    // The `i ^ zero_idx` index permutation mirrors the reference exactly; the
    // `0 ^ zero_idx` term is kept for that visual symmetry.
    #[allow(clippy::identity_op)]
    fn special_compute_codomain(
        t1: &[Fp2<L>; 4],
        t2: &[Fp2<L>; 4],
    ) -> Option<(ThetaStructureDim2<L>, [Fp2<L>; 4], usize)> {
        let xa = squared_theta2(t1);
        let za = squared_theta2(t2);
        // The product-point gluing kernel has a vanishing squared-theta
        // coordinate; treat its absence as a rejection rather than a panic.
        let zero_idx = xa.iter().position(|x| bool::from(x.ct_is_zero()))?;

        let num1 = za[1 ^ zero_idx].clone();
        let num2 = xa[2 ^ zero_idx].clone();
        let num3 = za[3 ^ zero_idx].clone();
        let num4 = xa[3 ^ zero_idx].clone();
        // the four divisors of the codomain and of the image weights
        if any_zero(&[&num1, &num2, &num3, &num4]) {
            return None;
        }
        let den1 = crate::hd::field::inv(&num1);
        let den2 = crate::hd::field::inv(&num2);
        let den3 = crate::hd::field::inv(&num3);
        let den4 = crate::hd::field::inv(&num4);

        let mut abcd = [Fp2::<L>::zero(), Fp2::zero(), Fp2::zero(), Fp2::zero()];
        abcd[0 ^ zero_idx] = Fp2::zero();
        abcd[1 ^ zero_idx] = num1.mul(&den3);
        abcd[2 ^ zero_idx] = num2.mul(&den4);
        abcd[3 ^ zero_idx] = Fp2::one();

        let mut precomp = [Fp2::<L>::zero(), Fp2::zero(), Fp2::zero(), Fp2::zero()];
        precomp[0 ^ zero_idx] = Fp2::zero();
        precomp[1 ^ zero_idx] = den1.mul(&num3);
        precomp[2 ^ zero_idx] = den2.mul(&num4);
        precomp[3 ^ zero_idx] = Fp2::one();

        let null = hadamard2(&abcd);
        zero_trace::vector(zero_trace::D2_GLUING_NULL, &null);
        Some((ThetaStructureDim2::new(null), precomp, zero_idx))
    }

    #[allow(clippy::identity_op)] // `0 ^ z0` kept for symmetry with `i ^ z0`.
    fn special_image(&self, p: &[Fp2<L>; 4], translate: &[Fp2<L>; 4]) -> Option<[Fp2<L>; 4]> {
        let axby = squared_theta2(p);
        let aybx = squared_theta2(translate);
        let z0 = self.zero_idx;

        let y = axby[1 ^ z0].mul(&self.precomp[1 ^ z0]);
        let z = axby[2 ^ z0].mul(&self.precomp[2 ^ z0]);
        let t = axby[3 ^ z0].clone();
        let xb = aybx[1 ^ z0].mul(&self.precomp[1 ^ z0]);

        // lambda = z / zb (or t / tb) is carried projectively: x = xb * num and the
        // other three coordinates scaled by den, no inversion.
        let (num, den) = if !bool::from(z.ct_is_zero()) {
            (z.clone(), aybx[3 ^ z0].clone())
        } else {
            (t.clone(), aybx[2 ^ z0].mul(&self.precomp[2 ^ z0]))
        };
        // lambda = num / den: undefined when either vanishes
        if any_zero(&[&num, &den]) {
            return None;
        }

        let mut xyzt = [Fp2::<L>::zero(), Fp2::zero(), Fp2::zero(), Fp2::zero()];
        xyzt[0 ^ z0] = xb.mul(&num);
        xyzt[1 ^ z0] = y.mul(&den);
        xyzt[2 ^ z0] = z.mul(&den);
        xyzt[3 ^ z0] = t.mul(&den);
        let image = hadamard2(&xyzt);
        zero_trace::vector(zero_trace::D2_GLUING_IMAGE, &image);
        Some(image)
    }

    /// Evaluate on a `TuplePoint` → codomain theta point. `None` when the
    /// projective factor of the translate is undefined, or a component of
    /// the point or of its translate is the triple `(0, y, 0)`.
    pub fn eval(&self, p: &TuplePoint<L>) -> Option<[Fp2<L>; 4]> {
        let p_sum = p.add(&self.t_shift, &self.e1, &self.e2);
        let iso_p = self.base_change(&tuple_product_xz(p)?);
        let iso_p_sum = self.base_change(&tuple_product_xz(&p_sum)?);
        zero_trace::vector(zero_trace::D2_BASE_CHANGE, &iso_p);
        zero_trace::vector(zero_trace::D2_BASE_CHANGE, &iso_p_sum);
        self.special_image(&iso_p, &iso_p_sum)
    }

    /// `M2 v`, through the folded form when the base change has one.
    #[inline]
    fn base_change(&self, v: &[Fp2<L>; 4]) -> [Fp2<L>; 4] {
        match &self.folded {
            Some(f) => f.apply(v),
            None => apply_mat4(&self.base_change_matrix, v),
        }
    }

    /// Dual (splitting) evaluation (`DualGluingThetaIsogenyDim2`): a dim-2 theta
    /// point on the codomain back to a `TuplePoint` on `E1 × E2`, via the inverse
    /// base change and a Kummer lift. The `precomputation` is the inverse of the
    /// `domain_bc` null (`inv(codomain_bc.null_dual)` up to the global Hadamard
    /// scalar, which cancels in the Kummer ratios).
    pub fn dual_eval(&self, coords: &[Fp2<L>; 4]) -> Option<TuplePoint<L>> {
        self.dual_eval_with(coords, false)
    }

    /// [`Self::dual_eval`]; with `xonly`, each point that is not the
    /// identity is returned as the triple `(X Z : 1 : Z)`, which has the
    /// affine `x` of the point and no `y`: for a caller that compares
    /// `x`-coordinates only, this spares an inversion and the square roots
    /// of the lifts. `None` in the same cases.
    pub fn dual_eval_with(&self, coords: &[Fp2<L>; 4], xonly: bool) -> Option<TuplePoint<L>> {
        // 1 / null_bc up to a common factor; the Kummer ratios below cancel it.
        if self.null_bc.iter().any(|x| bool::from(x.ct_is_zero())) {
            return None;
        }
        let inv_bc = crate::hd::field::products_of_others(&self.null_bc);
        let st = squared_theta2(coords);
        let img: [Fp2<L>; 4] = core::array::from_fn(|k| st[k].mul(&inv_bc[k]));
        // (X1X2, X1Z2, Z1X2, Z1Z2) up to a scalar
        let bc = match self
            .folded
            .as_ref()
            .and_then(|f| f.apply_inverse_scaled(&img))
        {
            Some(v) => v,
            None => apply_mat4(&mat_inverse(&self.base_change_matrix)?, &img),
        };
        let (x1x2, x1z2, z1x2, z1z2) = (bc[0].clone(), bc[1].clone(), bc[2].clone(), bc[3].clone());
        zero_trace::vector(zero_trace::D2_DUAL_PRODUCT, &bc);
        {
            // a product point has x1x2 * z1z2 = x1z2 * z1x2
            let product = bool::from(x1x2.mul(&z1z2).ct_equal(&x1z2.mul(&z1x2)));
            zero_trace::flag(zero_trace::D2_DUAL_NOT_PRODUCT, !product);
        }

        if xonly {
            let zero = |c: &Fp2<L>| bool::from(c.ct_is_zero());
            let xz = |x: &Fp2<L>, z: &Fp2<L>| JacPoint::new(x.mul(z), Fp2::one(), z.clone());
            let (p1, p2) = if !zero(&z1z2) {
                (xz(&x1z2, &z1z2), xz(&z1x2, &z1z2))
            } else if zero(&z1x2) && !zero(&x1z2) {
                (JacPoint::identity(), xz(&x1x2, &x1z2))
            } else if !zero(&z1x2) && zero(&x1z2) {
                (xz(&x1x2, &z1x2), JacPoint::identity())
            } else if zero(&z1x2) && zero(&x1z2) && !zero(&x1x2) {
                (JacPoint::identity(), JacPoint::identity())
            } else {
                return None;
            };
            return Some(TuplePoint::new(p1, p2));
        }
        let (p1, p2) = if !bool::from(z1z2.ct_is_zero()) {
            let z2_inv = crate::hd::field::inv(&z1z2);
            let x2 = z1x2.mul(&z2_inv);
            let x1 = x1z2.mul(&z2_inv);
            (
                lift_kummer(&self.e1, &x1, &Fp2::one())?,
                lift_kummer(&self.e2, &x2, &Fp2::one())?,
            )
        } else if bool::from(z1x2.ct_is_zero()) && !bool::from(x1z2.ct_is_zero()) {
            let x2 = x1x2.mul(&crate::hd::field::inv(&x1z2));
            (
                JacPoint::identity(),
                lift_kummer(&self.e2, &x2, &Fp2::one())?,
            )
        } else if !bool::from(z1x2.ct_is_zero()) && bool::from(x1z2.ct_is_zero()) {
            let x1 = x1x2.mul(&crate::hd::field::inv(&z1x2));
            (
                lift_kummer(&self.e1, &x1, &Fp2::one())?,
                JacPoint::identity(),
            )
        } else if bool::from(z1x2.ct_is_zero())
            && bool::from(x1z2.ct_is_zero())
            && !bool::from(x1x2.ct_is_zero())
        {
            // (X1 X2 : 0 : 0 : 0) with X1 X2 not zero: both are the identity
            (JacPoint::identity(), JacPoint::identity())
        } else {
            // the zero vector, or Z1 Z2 = 0 with X1 Z2 and Z1 X2 both not
            // zero: the product coordinates of no pair of points
            return None;
        };
        Some(TuplePoint::new(p1, p2))
    }
}

// The plain (2,2)-isogeny step (theta → theta), hadamard = (false, true).

/// A computed plain dim-2 `(2,2)`-isogeny (`ThetaIsogenyDim2`, the default
/// `hadamard=(False, True)` mode used throughout the chain).
pub struct ThetaIsogenyDim2<L: FpBackend> {
    codomain: ThetaStructureDim2<L>,
    precomp: [Fp2<L>; 3], // (B_inv, C_inv, D_inv)
}

impl<L: FpBackend> ThetaIsogenyDim2<L> {
    /// Build from the 8-torsion `(t1_8, t2_8)` above the kernel. Uses the full
    /// inversion path (image precomp `1/B,1/C,1/D`), which is independent of any
    /// domain precomputation. `None` when one of the six divisors vanishes.
    pub fn new(t1_8: &[Fp2<L>; 4], t2_8: &[Fp2<L>; 4]) -> Option<Self> {
        let st1 = squared_theta2(t1_8);
        let st2 = squared_theta2(t2_8);
        let (xa, xb) = (st1[0].clone(), st1[1].clone());
        let (za, tb, zc, td) = (
            st2[0].clone(),
            st2[1].clone(),
            st2[2].clone(),
            st2[3].clone(),
        );

        if any_zero(&[&xa, &za, &tb, &xb, &zc, &td]) {
            return None;
        }
        // One batched inversion of (xA, zA, tB, xB, zC, tD) instead of six.
        let mut inv = [
            xa.clone(),
            za.clone(),
            tb.clone(),
            xb.clone(),
            zc.clone(),
            td.clone(),
        ];
        let mut s1: [Fp2<L>; 6] = core::array::from_fn(|_| Fp2::zero());
        let mut s2: [Fp2<L>; 6] = core::array::from_fn(|_| Fp2::zero());
        crate::hd::field::batched_inv(&mut inv, &mut s1, &mut s2);
        let (xa_inv, za_inv, tb_inv, xb_inv, zc_inv, td_inv) = (
            inv[0].clone(),
            inv[1].clone(),
            inv[2].clone(),
            inv[3].clone(),
            inv[4].clone(),
            inv[5].clone(),
        );

        let big_b = xb.mul(&xa_inv);
        let big_c = zc.mul(&za_inv);
        let big_d = td.mul(&tb_inv).mul(&big_b);
        let b_inv = xb_inv.mul(&xa);
        let c_inv = zc_inv.mul(&za);
        let d_inv = td_inv.mul(&tb).mul(&b_inv);

        // codomain dual null (A,B,C,D) with A=1, then Hadamard to standard.
        let abcd = [Fp2::<L>::one(), big_b, big_c, big_d];
        let null = hadamard2(&abcd);
        zero_trace::vector(zero_trace::D2_PLAIN_NULL, &null);
        Some(Self {
            codomain: ThetaStructureDim2::new(null),
            precomp: [b_inv, c_inv, d_inv],
        })
    }

    pub fn codomain(&self) -> &ThetaStructureDim2<L> {
        &self.codomain
    }

    /// Evaluate on a theta point.
    pub fn eval(&self, p: &[Fp2<L>; 4]) -> [Fp2<L>; 4] {
        let st = squared_theta2(p);
        let img = [
            st[0].clone(),
            st[1].mul(&self.precomp[0]),
            st[2].mul(&self.precomp[1]),
            st[3].mul(&self.precomp[2]),
        ];
        let image = hadamard2(&img);
        zero_trace::vector(zero_trace::D2_PLAIN_IMAGE, &image);
        image
    }
}

// The chain.

/// A computed dim-2 `(2,2)`-isogeny chain of `m` steps (`IsogenyChainDim2`):
/// gluing then `m-1` plain steps, via the optimal strategy. Evaluates
/// `TuplePoint`s on `E1×E2` to theta points on the codomain.
pub struct IsogenyChainDim2<L: FpBackend> {
    gluing: GluingThetaIsogenyDim2<L>,
    plain: Vec<ThetaIsogenyDim2<L>>,
    codomain_null: [Fp2<L>; 4],
}

impl<L: FpBackend> IsogenyChainDim2<L> {
    /// Build the chain from the kernel `(tp1, tp2)` (order `2^{m+2}`
    /// `TuplePoint`s), the product null `zero12`, the theta base change `n`, and
    /// the length `m ≥ 1`.
    pub fn new(
        tp1: &TuplePoint<L>,
        tp2: &TuplePoint<L>,
        zero12: &[Fp2<L>; 4],
        n: &[[Fp2<L>; 4]; 4],
        m: usize,
        e1: &EcCurve<L>,
        e2: &EcCurve<L>,
    ) -> Option<Self> {
        let strategy = optimised_strategy(m, 1.0);
        let mut plain: Vec<ThetaIsogenyDim2<L>> = Vec::with_capacity(m.saturating_sub(1));

        let mut strat_idx = 0usize;
        let mut level: Vec<u32> = vec![0];
        // Before the gluing, kernel elements are TuplePoints; after, they are
        // theta points. We keep one active stack and switch at the gluing.
        let mut tuple_stack: Vec<(TuplePoint<L>, TuplePoint<L>)> = vec![(tp1.clone(), tp2.clone())];
        let mut theta_stack: Vec<ThetaPair<L>> = Vec::new();
        let mut gluing: Option<GluingThetaIsogenyDim2<L>> = None;
        let mut cur: Option<ThetaStructureDim2<L>> = None;
        let mut codomain_null = zero12.clone();
        // whether the doubling constants of `cur` could be formed
        let mut cur_ready = false;

        for k in 0..m {
            let mut prev: u32 = level.iter().sum();
            let target = (m - 1 - k) as u32;
            while prev != target {
                let s = strategy[strat_idx];
                level.push(s);
                prev += s;
                if gluing.is_none() {
                    let last = tuple_stack.last().unwrap();
                    let nx = (last.0.double_iter(s, e1, e2), last.1.double_iter(s, e1, e2));
                    tuple_stack.push(nx);
                } else {
                    // a doubling needs the constants of the current codomain
                    if !cur_ready {
                        return None;
                    }
                    let c = cur.as_ref().unwrap();
                    let last = theta_stack.last().unwrap();
                    theta_stack.push((c.double_iter(&last.0, s), c.double_iter(&last.1, s)));
                }
                strat_idx += 1;
            }

            if k == 0 {
                let (a, b) = tuple_stack.last().unwrap().clone();
                let g = GluingThetaIsogenyDim2::new(&a, &b, zero12, n, e1, e2)?;
                let mut cc = g.codomain().clone();
                cur_ready = cc.precompute();
                codomain_null = cc.null().clone();
                tuple_stack.pop();
                level.pop();
                theta_stack = tuple_stack
                    .iter()
                    .map(|(x, y)| Some((g.eval(x)?, g.eval(y)?)))
                    .collect::<Option<Vec<_>>>()?;
                cur = Some(cc);
                gluing = Some(g);
            } else {
                let (a, b) = theta_stack.last().unwrap().clone();
                let iso = ThetaIsogenyDim2::new(&a, &b)?;
                let mut cc = iso.codomain().clone();
                cur_ready = cc.precompute();
                codomain_null = cc.null().clone();
                theta_stack.pop();
                level.pop();
                theta_stack = theta_stack
                    .iter()
                    .map(|(x, y)| (iso.eval(x), iso.eval(y)))
                    .collect();
                cur = Some(cc);
                plain.push(iso);
            }
        }

        Some(IsogenyChainDim2 {
            // m ≥ 1, so the gluing step (k=0) always runs; `?` avoids an unwrap.
            gluing: gluing?,
            plain,
            codomain_null,
        })
    }

    pub fn codomain_null(&self) -> &[Fp2<L>; 4] {
        &self.codomain_null
    }

    /// Evaluate a `TuplePoint` through the whole chain → codomain theta point.
    /// `None` when the gluing's image is undefined at `p`.
    pub fn eval(&self, p: &TuplePoint<L>) -> Option<[Fp2<L>; 4]> {
        let mut cur = self.gluing.eval(p)?;
        for iso in &self.plain {
            cur = iso.eval(&cur);
        }
        Some(cur)
    }

    /// Dual evaluation (`DualIsogenyChainDim2`): a dim-2 theta point on the chain
    /// codomain back to a `TuplePoint` on `E1 × E2`. Applies the plain duals
    /// (reverse order, each `precomp = inv(domain null)`) then the gluing dual.
    pub fn dual_eval(&self, coords: &[Fp2<L>; 4]) -> Option<TuplePoint<L>> {
        self.dual_eval_with(coords, false)
    }

    /// [`Self::dual_eval`], the points as `x`-only triples when `xonly`
    /// (see the gluing's `dual_eval_with`).
    pub fn dual_eval_with(&self, coords: &[Fp2<L>; 4], xonly: bool) -> Option<TuplePoint<L>> {
        let mut cur = coords.clone();
        for j in (0..self.plain.len()).rev() {
            // Forward plain[j] maps D_j -> D_{j+1}; its dual uses precomp = inv(D_j).
            let dj = if j == 0 {
                self.gluing.codomain().null()
            } else {
                self.plain[j - 1].codomain().null()
            };
            // 1 / D_j up to a common factor: the point is projective.
            if dj.iter().any(|x| bool::from(x.ct_is_zero())) {
                return None;
            }
            let inv = crate::hd::field::products_of_others(dj);
            let st = squared_theta2(&cur);
            let prod: [Fp2<L>; 4] = core::array::from_fn(|k| st[k].mul(&inv[k]));
            cur = hadamard2(&prod);
            zero_trace::vector(zero_trace::D2_DUAL_PLAIN, &cur);
        }
        self.gluing.dual_eval_with(&cur, xonly)
    }
}

#[cfg(test)]
mod zero_divisor_tests {
    //! Each division of the dimension-2 chain rejects a vanishing divisor
    //! with `None` or `false`; none panics and none divides.
    use super::*;
    use crate::P324_3 as P;

    fn v(c: [u8; 4]) -> [Fp2<P>; 4] {
        c.map(|x| if x == 0 { Fp2::zero() } else { Fp2::one() })
    }

    #[test]
    fn precompute_reports_a_vanishing_divisor() {
        assert!(!ThetaStructureDim2::<P>::new(v([1, 0, 1, 1])).precompute());
        assert!(!ThetaStructureDim2::<P>::new(v([0, 0, 0, 0])).precompute());
    }

    #[test]
    fn gluing_codomain_rejects_a_vanishing_divisor() {
        // the squared-theta of (1, 1, 0, 0) has a zero, as a gluing kernel
        // point must; the second point gives four zero divisors
        let t1 = v([1, 1, 0, 0]);
        assert!(squared_theta2(&t1)
            .iter()
            .any(|x| bool::from(x.ct_is_zero())));
        assert!(
            GluingThetaIsogenyDim2::<P>::special_compute_codomain(&t1, &v([0, 0, 0, 0])).is_none()
        );
    }

    #[test]
    fn gluing_image_rejects_an_undefined_factor() {
        let id = || JacPoint::<P>::identity();
        let e = EcCurve::<P>::from_a(&Fp2::zero()).unwrap();
        let one4 = || v([1, 1, 1, 1]);
        let g = GluingThetaIsogenyDim2::<P> {
            base_change_matrix: core::array::from_fn(|_| one4()),
            folded: None,
            null_bc: one4(),
            codomain: ThetaStructureDim2::new(one4()),
            precomp: one4(),
            zero_idx: 0,
            t_shift: TuplePoint::new(id(), id()),
            e1: e.clone(),
            e2: e,
        };
        assert!(g
            .special_image(&v([0, 0, 0, 0]), &v([0, 0, 0, 0]))
            .is_none());
    }

    fn gluing_with(null_bc: [Fp2<P>; 4]) -> GluingThetaIsogenyDim2<P> {
        let id = || JacPoint::<P>::identity();
        let e = EcCurve::<P>::from_a(&Fp2::from_small(6)).unwrap();
        // an invertible base change: the Hadamard matrix
        let h: [[Fp2<P>; 4]; 4] = core::array::from_fn(|i| {
            core::array::from_fn(|j| {
                if (i & j).count_ones() % 2 == 0 {
                    Fp2::one()
                } else {
                    Fp2::one().neg()
                }
            })
        });
        GluingThetaIsogenyDim2::<P> {
            base_change_matrix: h,
            folded: None,
            null_bc,
            codomain: ThetaStructureDim2::new(v([1, 1, 1, 1])),
            precomp: v([1, 1, 1, 1]),
            zero_idx: 0,
            t_shift: TuplePoint::new(id(), id()),
            e1: e.clone(),
            e2: e,
        }
    }

    /// The splitting of the zero vector is no pair of points: `None`, not
    /// the pair of identities.
    #[test]
    fn dual_gluing_rejects_the_zero_vector() {
        let g = gluing_with(v([1, 1, 1, 1]));
        assert!(g.dual_eval(&v([0, 0, 0, 0])).is_none());
    }

    /// The four cases of the splitting on product coordinates
    /// `(X1X2, X1Z2, Z1X2, Z1Z2)`, through an identity base change: two
    /// affine points, one identity on either side, two identities, and the
    /// vectors that are the coordinates of no pair.
    #[test]
    fn dual_gluing_reads_only_product_coordinates() {
        let mut g = gluing_with(v([1, 1, 1, 1]));
        g.base_change_matrix = core::array::from_fn(|i| {
            core::array::from_fn(|j| if i == j { Fp2::one() } else { Fp2::zero() })
        });
        // dual_eval squares through the Hadamard first: feed it the vector
        // whose squared-theta is the wanted one, the wanted one being a
        // Hadamard image of squares
        let through = |want: [u8; 4]| -> Option<TuplePoint<P>> {
            // squared_theta2(c) = H(c^2); with c in {0, 1} c^2 = c, so
            // H(c) = want up to 4 when c = H(want) / 4 has entries 0 or 1
            let h = hadamard2(&v(want));
            let c: [Fp2<P>; 4] = core::array::from_fn(|k| {
                if bool::from(h[k].ct_is_zero()) {
                    Fp2::zero()
                } else {
                    Fp2::one()
                }
            });
            let st = squared_theta2(&c);
            let nonzero = |x: &Fp2<P>| !bool::from(x.ct_is_zero());
            assert_eq!(
                core::array::from_fn::<bool, 4, _>(|k| nonzero(&st[k])),
                want.map(|x| x != 0),
                "the test vector has the wanted zero pattern"
            );
            g.dual_eval(&c)
        };
        let is_id = |p: &JacPoint<P>| bool::from(p.z.ct_is_zero());
        // (1, 0, 0, 0): both identities
        let both = through([1, 0, 0, 0]).expect("two identities");
        assert!(is_id(&both.p1) && is_id(&both.p2));
        // (1, 1, 1, 1): two affine points
        let aff = through([1, 1, 1, 1]).expect("two affine points");
        assert!(!is_id(&aff.p1) && !is_id(&aff.p2));
        // (0, 0, 0, 0): no pair
        assert!(through([0, 0, 0, 0]).is_none());
    }

    /// `(0 : 0)` lifts to nothing; `(X : 0)` to the identity.
    #[test]
    fn kummer_lift_rejects_zero_zero() {
        let e = EcCurve::<P>::from_a(&Fp2::from_small(6)).unwrap();
        assert!(lift_kummer(&e, &Fp2::zero(), &Fp2::zero()).is_none());
        let id = lift_kummer(&e, &Fp2::one(), &Fp2::zero()).unwrap();
        assert!(bool::from(id.z.ct_is_zero()) && !bool::from(id.x.ct_is_zero()));
        assert!(lift_kummer(&e, &Fp2::from_small(3), &Fp2::one()).is_some());
    }

    /// A Jacobian triple `(0, y, 0)`, the all-zero one among them, has
    /// Kummer coordinates `(0 : 0)`: no product coordinates, on either
    /// component, and no image under the gluing.
    #[test]
    fn product_coordinates_reject_zero_zero() {
        let f = |x: u64| Fp2::<P>::from_small(x);
        let good = JacPoint::<P>::new(f(5), f(7), f(3));
        let id = JacPoint::<P>::identity();
        assert!(tuple_product_xz(&TuplePoint::new(good.clone(), id.clone())).is_some());
        for bad in [
            JacPoint::<P>::new(f(0), f(1), f(0)),
            JacPoint::<P>::new(f(0), f(0), f(0)),
        ] {
            assert!(tuple_product_xz(&TuplePoint::new(bad.clone(), good.clone())).is_none());
            assert!(tuple_product_xz(&TuplePoint::new(good.clone(), bad.clone())).is_none());
            assert!(tuple_product_xz(&TuplePoint::new(bad.clone(), bad.clone())).is_none());
            let g = gluing_with(v([1, 1, 1, 1]));
            assert!(g
                .eval(&TuplePoint::new(bad.clone(), good.clone()))
                .is_none());
            assert!(g.eval(&TuplePoint::new(good.clone(), bad)).is_none());
        }
    }

    /// The folded base change has no inverse in its form when a coordinate
    /// of `zero12` is zero: `None`, and the dense path decides.
    #[test]
    fn folded_inverse_rejects_a_zero_of_zero12() {
        let n: [[Fp2<P>; 4]; 4] = core::array::from_fn(|i| {
            core::array::from_fn(|j| if i == j { Fp2::one() } else { Fp2::zero() })
        });
        let ok = FoldedBaseChangeDim2::<P>::new(&v([1, 1, 1, 1]), &n).unwrap();
        assert!(ok.apply_inverse_scaled(&v([1, 1, 1, 1])).is_some());
        for zero12 in [[1, 0, 1, 1], [0, 0, 0, 0]] {
            let f = FoldedBaseChangeDim2::<P>::new(&v(zero12), &n).unwrap();
            assert!(f.apply_inverse_scaled(&v([1, 1, 1, 1])).is_none());
        }
    }

    #[test]
    fn plain_step_rejects_a_vanishing_divisor() {
        assert!(ThetaIsogenyDim2::<P>::new(&v([0, 0, 0, 0]), &v([0, 0, 0, 0])).is_none());
        assert!(ThetaIsogenyDim2::<P>::new(&v([1, 1, 0, 0]), &v([1, 1, 1, 1])).is_none());
    }
}
