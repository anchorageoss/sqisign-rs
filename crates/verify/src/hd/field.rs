//! Field helpers of the dimension-4 layer: inversions, over the crate's
//! constant-time `Fp2` (the round-2 layer carried a variable-time level-1
//! path here; the round-3 kernels do not need one).

use crate::fp::{Fp2, FpBackend};

/// Invert every element of `x` in place with two scratch slices of the same
/// length (Montgomery's trick, one inversion).
#[inline]
pub fn batched_inv<L: FpBackend>(x: &mut [Fp2<L>], t1: &mut [Fp2<L>], t2: &mut [Fp2<L>]) {
    Fp2::batched_inv(x, t1, t2)
}

/// Whether one of `xs` is zero: the test before a division by them.
#[inline]
pub fn any_zero<L: FpBackend>(xs: &[&Fp2<L>]) -> bool {
    xs.iter().any(|x| bool::from(x.ct_is_zero()))
}

/// `1 / x`, or `None` for `x = 0`.
#[inline]
pub fn inv_checked<L: FpBackend>(x: &Fp2<L>) -> Option<Fp2<L>> {
    if bool::from(x.ct_is_zero()) {
        None
    } else {
        Some(x.inv())
    }
}

/// `1 / x` (`0` for `x = 0`).
#[inline]
pub fn inv<L: FpBackend>(x: &Fp2<L>) -> Fp2<L> {
    x.inv()
}

/// `out[i] = prod_{j != i} x[j]`: `1 / x` up to the common factor `prod_j x[j]`, with no
/// inversion: the prefix products in place, then the running suffix (`3n - 6` products).
#[inline]
pub fn products_of_others<L: FpBackend, const N: usize>(x: &[Fp2<L>; N]) -> [Fp2<L>; N] {
    let mut out: [Fp2<L>; N] = core::array::from_fn(|_| Fp2::one());
    if N < 2 {
        return out;
    }
    out[1] = x[0].clone();
    for i in 2..N {
        out[i] = out[i - 1].mul(&x[i - 1]);
    }
    let mut suf = x[N - 1].clone();
    for i in (1..N - 1).rev() {
        out[i].mul_assign(&suf);
        suf.mul_assign(&x[i]);
    }
    out[0] = suf;
    out
}

/// [`products_of_others`] for a vector of sixteen coordinates that is fixed
/// by the permutation `PI` of the two-point chain (its coordinates are equal
/// in pairs): the products run over one index of each of the ten orbits, so
/// the result is again `1 / x` up to one common factor, in `24` products
/// instead of `42`. `None` when the vector is not fixed, coordinate by
/// coordinate.
#[inline]
pub fn products_of_others_pi<L: FpBackend>(x: &[Fp2<L>; 16]) -> Option<[Fp2<L>; 16]> {
    const PAIRS: [(usize, usize); 6] = [(1, 4), (2, 8), (3, 12), (6, 9), (7, 13), (11, 14)];
    const REPS: [usize; 10] = [0, 5, 10, 15, 1, 2, 3, 6, 7, 11];
    if !PAIRS.iter().all(|&(a, b)| bool::from(x[a].ct_equal(&x[b]))) {
        return None;
    }
    let reps: [Fp2<L>; 10] = core::array::from_fn(|i| x[REPS[i]].clone());
    let inv = products_of_others(&reps);
    let mut out: [Fp2<L>; 16] = core::array::from_fn(|_| Fp2::one());
    for (i, &r) in REPS.iter().enumerate() {
        out[r] = inv[i].clone();
    }
    for &(a, b) in PAIRS.iter() {
        out[b] = out[a].clone();
    }
    Some(out)
}
