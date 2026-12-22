//! Modular inversion by division steps (Bernstein and Yang, "Fast
//! constant-time gcd computation and modular inversion", TCHES 2019(3)), in
//! batches of 62 steps on signed limbs of 62 bits, as in libsecp256k1's
//! `modinv64`. The number of steps depends on the bit length of the modulus
//! only, every step is branch-free in the source, and the limb count is
//! that of the modulus.
//!
//! Lab only (feature `divstep-inv`, off by default), and not to be used
//! where operands are secret. That the source has no branch on the value
//! inverted does not bind the compiler: on x86-64 the masks of the final
//! normalisation in [`inv_mod`] compiled to a branch, and dudect gave `|t|`
//! from 10 to 47. With the masks behind [`core::hint::black_box`] it gave
//! below 2.9 (at most 3.4 in three later runs of the committed code on a
//! busier machine), and below 3.3 for the exponentiation. `black_box` is a
//! hint, not a guarantee, and another compiler or target has to be
//! measured again. The runs are in
//! `paper-dim4/bench/sessions/2026-12-08-light/review`, under `inversion`
//! and `rebased`.

/// Signed limbs of 62 bits; twelve hold 744 bits, enough for the level-V
/// prime with the two spare bits the algorithm needs.
const N: usize = 12;
const M62: u64 = u64::MAX >> 2;

fn to_limbs(bytes: &[u8]) -> [i64; N] {
    let mut out = [0i64; N];
    for (i, b) in bytes.iter().enumerate() {
        let bit = 8 * i;
        let (l, s) = (bit / 62, bit % 62);
        out[l] |= (((*b as u64) << s) & M62) as i64;
        if s > 54 {
            out[l + 1] |= ((*b as u64) >> (62 - s)) as i64;
        }
    }
    out
}

fn to_bytes(v: &[i64; N], out: &mut [u8]) {
    for (i, o) in out.iter_mut().enumerate() {
        let bit = 8 * i;
        let (l, s) = (bit / 62, bit % 62);
        let mut b = (v[l] as u64) >> s;
        if s > 54 && l + 1 < N {
            b |= (v[l + 1] as u64) << (62 - s);
        }
        *o = b as u8;
    }
}

/// 62 division steps on the low limbs, branch-free: the new `eta = -delta`
/// and the transition matrix `(u, v; q, r)`, scaled by `2^62`. A step maps
/// `(delta, f, g)` to `(1 - delta, g, (g - f) / 2)` when `delta > 0` and
/// `g` is odd, and to `(1 + delta, f, (g + (g mod 2) f) / 2)` otherwise.
#[inline]
fn divsteps_62(mut eta: i64, f0: u64, g0: u64) -> (i64, [i64; 4]) {
    let (mut u, mut v, mut q, mut r) = (1u64, 0u64, 0u64, 1u64);
    let (mut f, mut g) = (f0, g0);
    for _ in 0..62 {
        // c1: delta > 0; c2: g odd
        let mut c1 = (eta >> 63) as u64;
        let c2 = (g & 1).wrapping_neg();
        // -f, -u, -v when delta > 0
        let x = (f ^ c1).wrapping_sub(c1);
        let y = (u ^ c1).wrapping_sub(c1);
        let z = (v ^ c1).wrapping_sub(c1);
        g = g.wrapping_add(x & c2);
        q = q.wrapping_add(y & c2);
        r = r.wrapping_add(z & c2);
        // the swap, when both hold
        c1 &= c2;
        eta = (eta ^ c1 as i64).wrapping_sub((c1 as i64).wrapping_add(1));
        f = f.wrapping_add(g & c1);
        u = u.wrapping_add(q & c1);
        v = v.wrapping_add(r & c1);
        g >>= 1;
        u <<= 1;
        v <<= 1;
    }
    (eta, [u as i64, v as i64, q as i64, r as i64])
}

/// `(d, e) <- (u d + v e, q d + r e) / 2^62` modulo `m`, with `d` and `e`
/// kept in `(-2m, m)`.
#[inline]
fn update_de(d: &mut [i64; N], e: &mut [i64; N], t: &[i64; 4], m: &[i64; N], m_inv: u64, n: usize) {
    let (u, v, q, r) = (t[0], t[1], t[2], t[3]);
    let (sd, se) = (d[n - 1] >> 63, e[n - 1] >> 63);
    let mut md = (u & sd) + (v & se);
    let mut me = (q & sd) + (r & se);
    let mut cd = (u as i128) * (d[0] as i128) + (v as i128) * (e[0] as i128);
    let mut ce = (q as i128) * (d[0] as i128) + (r as i128) * (e[0] as i128);
    md -= ((m_inv.wrapping_mul(cd as u64).wrapping_add(md as u64)) & M62) as i64;
    me -= ((m_inv.wrapping_mul(ce as u64).wrapping_add(me as u64)) & M62) as i64;
    cd += (m[0] as i128) * (md as i128);
    ce += (m[0] as i128) * (me as i128);
    cd >>= 62;
    ce >>= 62;
    for i in 1..n {
        cd += (u as i128) * (d[i] as i128)
            + (v as i128) * (e[i] as i128)
            + (m[i] as i128) * (md as i128);
        ce += (q as i128) * (d[i] as i128)
            + (r as i128) * (e[i] as i128)
            + (m[i] as i128) * (me as i128);
        d[i - 1] = ((cd as u64) & M62) as i64;
        e[i - 1] = ((ce as u64) & M62) as i64;
        cd >>= 62;
        ce >>= 62;
    }
    d[n - 1] = cd as i64;
    e[n - 1] = ce as i64;
}

/// `(f, g) <- (u f + v g, q f + r g) / 2^62`, exactly.
#[inline]
fn update_fg(f: &mut [i64; N], g: &mut [i64; N], t: &[i64; 4], n: usize) {
    let (u, v, q, r) = (t[0], t[1], t[2], t[3]);
    let mut cf = (u as i128) * (f[0] as i128) + (v as i128) * (g[0] as i128);
    let mut cg = (q as i128) * (f[0] as i128) + (r as i128) * (g[0] as i128);
    cf >>= 62;
    cg >>= 62;
    for i in 1..n {
        cf += (u as i128) * (f[i] as i128) + (v as i128) * (g[i] as i128);
        cg += (q as i128) * (f[i] as i128) + (r as i128) * (g[i] as i128);
        f[i - 1] = ((cf as u64) & M62) as i64;
        g[i - 1] = ((cg as u64) & M62) as i64;
        cf >>= 62;
        cg >>= 62;
    }
    f[n - 1] = cf as i64;
    g[n - 1] = cg as i64;
}

/// The bit length the inversion takes for the modulus `p` (little-endian
/// bytes): that of its bytes without the leading zero bytes, so at most
/// seven bits above the true one. A longer length only adds steps.
fn modulus_bits(p: &[u8]) -> usize {
    8 * p.len() - p.iter().rev().take_while(|b| **b == 0).count() * 8
}

/// The batches of 62 division steps for a modulus of `bits` bits:
/// `(49 bits + 57) / 17` steps (Theorem 11.2 of the paper), rounded up to
/// whole batches.
const fn batches(bits: usize) -> usize {
    ((49 * bits + 57) / 17).div_ceil(62)
}

/// The number of division steps [`inv_mod`] runs for the modulus `p`
/// (little-endian bytes), whatever the value inverted.
pub fn division_steps(p: &[u8]) -> usize {
    62 * batches(modulus_bits(p))
}

/// The inverse of `x` modulo the odd prime `p`, both little-endian bytes of
/// the same length, `x < p`; written to `out`. Zero for `x = 0`.
///
/// For `g < f < 2^d` with `f` odd, `(49 d + 57) / 17` division steps from
/// `delta = 1` end with `g = 0` and `f = 1` or `-1` (Theorem 11.2 of the
/// paper, `d >= 46`); further steps change nothing, so the count is rounded
/// up to whole batches.
pub fn inv_mod(x: &[u8], p: &[u8], out: &mut [u8]) {
    let bits = modulus_bits(p);
    debug_assert!(bits >= 46 && bits + 2 <= 62 * N);
    let n = (bits / 62 + 1).min(N);
    let batches = batches(bits);
    let m = to_limbs(p);
    // 1 / m modulo 2^62, by Newton's iteration on the low limb (public)
    let m0 = m[0] as u64;
    let mut m_inv = m0;
    for _ in 0..6 {
        m_inv = m_inv.wrapping_mul(2u64.wrapping_sub(m0.wrapping_mul(m_inv)));
    }
    let m_inv = m_inv & M62;
    let (mut f, mut g) = (m, to_limbs(x));
    let (mut d, mut e) = ([0i64; N], [0i64; N]);
    e[0] = 1;
    let mut eta = -1i64;
    for _ in 0..batches {
        let (neta, t) = divsteps_62(eta, f[0] as u64, g[0] as u64);
        eta = neta;
        update_de(&mut d, &mut e, &t, &m, m_inv, n);
        update_fg(&mut f, &mut g, &t, n);
    }
    // d x = f (mod m) with f = 1 or -1, d in (-2m, m): into [0, m), by
    // masks. The masks go through black_box: without it the compiler turned
    // them into a branch on the sign (see the module's note).
    let sign = core::hint::black_box(f[n - 1] >> 63);
    let add = core::hint::black_box(d[n - 1] >> 63);
    for i in 0..n {
        d[i] += m[i] & add;
        d[i] = (d[i] ^ sign) - sign;
    }
    for i in 0..n - 1 {
        d[i + 1] += d[i] >> 62;
        d[i] &= M62 as i64;
    }
    let add = core::hint::black_box(d[n - 1] >> 63);
    for i in 0..n {
        d[i] += m[i] & add;
    }
    for i in 0..n - 1 {
        d[i + 1] += d[i] >> 62;
        d[i] &= M62 as i64;
    }
    to_bytes(&d, out);
}

/// The Jacobi symbol of `x` modulo the odd prime `p` (both little-endian
/// bytes of the same length, `x < p`): `1`, `-1`, or `0` for `x = 0`.
/// Variable time, for public values. `None` if the computation did not end
/// within its allowance of steps, which is not known to happen; the caller
/// then computes the symbol another way.
///
/// The symbol is carried through division steps that keep `f` and `g`
/// nonnegative, as in Hamburg, "Computing the Jacobi symbol using
/// Bernstein-Yang" (ePrint 2021/1271), in the form of libsecp256k1's
/// `jacobi64`: with `f` odd, halving `g` changes the sign of `(g / f)` when
/// `f` is 3 or 5 modulo 8, exchanging two odd values changes it when both
/// are 3 modulo 4, and adding `f` to `g` does not change it. A batch is 56
/// steps on the low 64 bits, so that the three low bits of `f` that the
/// rules read are exact to its end.
pub fn jacobi(x: &[u8], p: &[u8]) -> Option<i32> {
    const STEPS: u32 = 56;
    let bits = 8 * p.len() - p.iter().rev().take_while(|b| **b == 0).count() * 8;
    debug_assert!(bits >= 46 && bits + 2 <= 62 * N);
    let n = (bits / 62 + 1).min(N);
    let (mut f, mut g) = (to_limbs(p), to_limbs(x));
    let mut eta = -1i64;
    let mut jac = 0u64;
    for _ in 0..(8 * bits).div_ceil(STEPS as usize) {
        // (g / 1) = 1: the steps end here, and would not move from
        // f = g = 1; g = 0 with another f is a common factor
        if f[0] == 1 && f[1..n].iter().all(|l| *l == 0) {
            return Some(1 - 2 * (jac & 1) as i32);
        }
        if g[..n].iter().all(|l| *l == 0) {
            return Some(0);
        }
        let low = |v: &[i64; N]| (v[0] as u64) | ((v[1] as u64) << 62);
        let (mut ff, mut gg) = (low(&f), low(&g));
        let (mut u, mut v, mut q, mut r) = (1u64, 0u64, 0u64, 1u64);
        for _ in 0..STEPS {
            if gg & 1 == 1 {
                if eta < 0 {
                    eta = -eta;
                    jac ^= (ff & gg) >> 1;
                    core::mem::swap(&mut ff, &mut gg);
                    core::mem::swap(&mut u, &mut q);
                    core::mem::swap(&mut v, &mut r);
                }
                gg = gg.wrapping_add(ff);
                q += u;
                r += v;
            }
            gg >>= 1;
            u <<= 1;
            v <<= 1;
            eta -= 1;
            jac ^= (ff >> 1) ^ (ff >> 2);
        }
        // the matrix is scaled by 2^56; update_fg divides by 2^62
        let pad = 62 - STEPS;
        let t = [
            (u << pad) as i64,
            (v << pad) as i64,
            (q << pad) as i64,
            (r << pad) as i64,
        ];
        update_fg(&mut f, &mut g, &t, n);
    }
    None
}

#[cfg(test)]
mod tests {
    use super::division_steps;
    use crate::{Prime, P324_3, P500_27, P664_17};

    /// The bit length of a little-endian integer.
    fn bit_length(p: &[u8]) -> usize {
        let top = p.iter().rposition(|b| *b != 0).unwrap();
        8 * top + (8 - p[top].leading_zeros() as usize)
    }

    /// At least `floor((49 d + 57) / 17)` steps for the `d`-bit prime of
    /// each level (Theorem 11.2 of the paper, `d >= 46`): 943, 1458, 1931.
    #[test]
    fn steps_reach_the_bound_of_theorem_11_2() {
        for (p, bound) in [
            (P324_3::prime_le_bytes(), 943),
            (P500_27::prime_le_bytes(), 1458),
            (P664_17::prime_le_bytes(), 1931),
        ] {
            let d = bit_length(p);
            assert!(d >= 46);
            assert_eq!((49 * d + 57) / 17, bound);
            assert!(division_steps(p) >= bound);
        }
    }
}
