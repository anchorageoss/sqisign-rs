//! A toy prime, `p = 3795552069 · 2^23 − 1` (55 bits), for exhaustive
//! tests of the dimension-4 verifiers (feature `toy`; nothing here is a
//! parameter set). The cofactor `3 · 23 · 47 · 59 · 83 · 239` carries
//! points of the odd orders that the toy levels use as response degrees.
//!
//! One limb, fully reduced, no Montgomery form: plain `u128` arithmetic,
//! variable time.

use crate::fp::{Choice, FpBackend};
use crate::params::Prime;
use hybrid_array::sizes::{U1, U14, U7};
use hybrid_array::Array;

/// The toy prime.
pub const P: u64 = 3795552069 * (1 << 23) - 1;
/// Its odd cofactor.
pub const COFACTOR: u64 = 3795552069;
/// Its two-adic exponent.
pub const TWO_ADIC: u32 = 23;
/// `p`, little-endian, seven bytes.
pub const PRIME_LE_BYTES: [u8; 7] = {
    let b = P.to_le_bytes();
    [b[0], b[1], b[2], b[3], b[4], b[5], b[6]]
};

type Limbs = Array<u64, U1>;

#[inline]
fn mulm(a: u64, b: u64) -> u64 {
    ((a as u128 * b as u128) % P as u128) as u64
}
fn powm(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1u64;
    while e > 0 {
        if e & 1 == 1 {
            r = mulm(r, a);
        }
        a = mulm(a, a);
        e >>= 1;
    }
    r
}

macro_rules! toy_prime {
    ($(#[$doc:meta])* $name:ident) => {
        $(#[$doc])*
        #[derive(Default, Clone, Debug)]
        pub struct $name;

        impl Prime for $name {
            type FpLimbs = U1;
            type FpEncodedBytes = U7;
            type Fp2EncodedBytes = U14;
            const COFACTOR: u64 = COFACTOR;
            const TWO_ADIC_EXPONENT: u32 = TWO_ADIC;
            const COFACTOR_BITLENGTH: usize = (64 - COFACTOR.leading_zeros()) as usize;
            const ORDER_WORDS: usize = 1;
            fn prime_le_bytes() -> &'static [u8] {
                &PRIME_LE_BYTES
            }
        }

        impl FpBackend for $name {
            fn set_zero(out: &mut Limbs) {
                out[0] = 0;
            }
            fn set_one(out: &mut Limbs) {
                out[0] = 1;
            }
            fn set_small(out: &mut Limbs, val: u64) {
                out[0] = val % P;
            }
            fn is_equal(a: &Limbs, b: &Limbs) -> Choice {
                Choice::from((a[0] == b[0]) as u8)
            }
            fn is_zero(a: &Limbs) -> Choice {
                Choice::from((a[0] == 0) as u8)
            }
            fn copy(out: &mut Limbs, a: &Limbs) {
                out[0] = a[0];
            }
            fn add(out: &mut Limbs, a: &Limbs, b: &Limbs) {
                let s = a[0] + b[0];
                out[0] = if s >= P { s - P } else { s };
            }
            fn sub(out: &mut Limbs, a: &Limbs, b: &Limbs) {
                out[0] = if a[0] >= b[0] { a[0] - b[0] } else { a[0] + P - b[0] };
            }
            fn neg(out: &mut Limbs, a: &Limbs) {
                out[0] = if a[0] == 0 { 0 } else { P - a[0] };
            }
            fn mul(out: &mut Limbs, a: &Limbs, b: &Limbs) {
                out[0] = mulm(a[0], b[0]);
            }
            fn sqr(out: &mut Limbs, a: &Limbs) {
                out[0] = mulm(a[0], a[0]);
            }
            fn inv(out: &mut Limbs, a: &Limbs) {
                out[0] = powm(a[0], P - 2);
            }
            fn sqrt(out: &mut Limbs, a: &Limbs) {
                out[0] = powm(a[0], (P + 1) / 4);
            }
            fn is_square(a: &Limbs) -> Choice {
                Choice::from((a[0] == 0 || powm(a[0], (P - 1) / 2) == 1) as u8)
            }
            fn half(out: &mut Limbs, a: &Limbs) {
                out[0] = if a[0] & 1 == 0 { a[0] / 2 } else { (a[0] + P) / 2 };
            }
            fn div3(out: &mut Limbs, a: &Limbs) {
                out[0] = mulm(a[0], powm(3, P - 2));
            }
            fn exp3div4(out: &mut Limbs, a: &Limbs) {
                out[0] = powm(a[0], (P - 3) / 4);
            }
            fn mul_small(out: &mut Limbs, a: &Limbs, val: u32) {
                out[0] = mulm(a[0], val as u64 % P);
            }
            fn encode(out: &mut [u8], a: &Limbs) {
                out[..7].copy_from_slice(&a[0].to_le_bytes()[..7]);
            }
            fn decode(out: &mut Limbs, bytes: &[u8]) -> Choice {
                let mut b = [0u8; 8];
                b[..7].copy_from_slice(&bytes[..7]);
                let v = u64::from_le_bytes(b);
                if v < P {
                    out[0] = v;
                    Choice::from(1)
                } else {
                    out[0] = 0;
                    Choice::from(0)
                }
            }
            fn decode_reduce(out: &mut Limbs, bytes: &[u8]) {
                let mut acc = 0u64;
                for &byte in bytes.iter().rev() {
                    acc = ((((acc as u128) << 8) | byte as u128) % P as u128) as u64;
                }
                out[0] = acc;
            }
            fn cswap(a: &mut Limbs, b: &mut Limbs, ctl: Choice) {
                if bool::from(ctl) {
                    core::mem::swap(&mut a[0], &mut b[0]);
                }
            }
            fn select(out: &mut Limbs, a0: &Limbs, a1: &Limbs, ctl: Choice) {
                out[0] = if bool::from(ctl) { a1[0] } else { a0[0] };
            }
        }

        impl crate::precomp::PrimePrecomp for $name {
            fn e0_basis_px() -> &'static [u8] {
                &[]
            }
            fn e0_basis_qx() -> &'static [u8] {
                &[]
            }
            fn e0_basis_pmqx() -> &'static [u8] {
                &[]
            }
        }
    };
}

toy_prime!(
    /// The toy prime with `e = 6`.
    Toy6
);
toy_prime!(
    /// The toy prime with `e = 8`.
    Toy8
);
toy_prime!(
    /// The toy prime with `e = 10`.
    Toy10
);
toy_prime!(
    /// The toy prime with `e = 12`.
    Toy12
);
toy_prime!(
    /// The toy prime with `e = 14`.
    Toy14
);
toy_prime!(
    /// The toy prime with `e = 16`.
    Toy16
);
toy_prime!(
    /// The toy prime with `e = 18`.
    Toy18
);
toy_prime!(
    /// The toy prime with `e = 20`.
    Toy20
);
toy_prime!(
    /// The toy prime with `e = 22`.
    Toy22
);
toy_prime!(
    /// The toy prime with `e = 24`.
    Toy24
);
toy_prime!(
    /// The toy prime with `e = 26`.
    Toy26
);
