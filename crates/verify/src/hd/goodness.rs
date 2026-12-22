//! The goodness test on the response degree `q`, repeated by the verifier
//! before Cornacchia's algorithm and applied by the signer to every
//! candidate: `q < 2^e` and `2^e − q` a probable prime congruent to 1
//! modulo 4 (so `q` is odd and `q ≡ 3 mod 4`). The test is deterministic:
//! forty Miller-Rabin rounds with the first forty primes as bases. Variable
//! time; `q` is public.

use super::uint::{Monty, U6};

/// The first forty primes, the Miller-Rabin bases.
pub const MR_BASES: [u64; 40] = [
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
    101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173,
];

/// Whether `n` is a probable prime: trial division by [`MR_BASES`], then
/// forty Miller-Rabin rounds with those bases.
pub fn is_probable_prime(n: &U6) -> bool {
    if *n == U6::from_u64(2) {
        return true;
    }
    if !n.is_odd() || *n == U6::ONE {
        return false;
    }
    // trial division by the bases: exact for n below 173^2, and it removes
    // most composites before any exponentiation
    for &b in MR_BASES.iter() {
        if n.rem_u64(b) == 0 {
            return *n == U6::from_u64(b);
        }
    }
    let nm1 = n.wrapping_sub(&U6::ONE);
    let s = nm1.trailing_zeros();
    let d = nm1.shr(s);
    let mt = Monty::new(n);
    let one = mt.to(&U6::ONE);
    let minus_one = n.wrapping_sub(&one);
    'bases: for &b in MR_BASES.iter() {
        let mut x = mt.pow(&mt.to(&U6::from_u64(b)), &d);
        if x == one || x == minus_one {
            continue;
        }
        for _ in 1..s {
            x = mt.mul(&x, &x);
            if x == minus_one {
                continue 'bases;
            }
            if x == one {
                return false;
            }
        }
        return false;
    }
    true
}

/// Whether `q` is a good degree for the exponent `e`: `q < 2^e` and
/// `2^e − q` a probable prime congruent to 1 modulo 4.
pub fn is_good_degree(e: u32, q: &U6) -> bool {
    let two_e = U6::pow2(e);
    if !q.lt(&two_e) {
        return false;
    }
    let n = two_e.wrapping_sub(q);
    if n.0[0] & 3 != 1 {
        return false;
    }
    is_probable_prime(&n)
}

/// The goodness test of a signer that leaves the rest to the norm equation:
/// `q < 2^e`, `2^e − q` congruent to 1 modulo 4 and with no prime factor
/// among [`MR_BASES`]. A degree that passes is kept only if
/// `norm_equation_2f_minus_q` then succeeds, which tests `2^e − q` to one
/// base; for the verifier without its primality test.
pub fn is_candidate_degree(e: u32, q: &U6) -> bool {
    if !is_admissible_degree(e, q) {
        return false;
    }
    let n = U6::pow2(e).wrapping_sub(q);
    MR_BASES.iter().all(|&b| n.rem_u64(b) != 0)
}

/// The part of the goodness test that the verifier's later steps rely on:
/// `q < 2^e` and `2^e - q` congruent to 1 modulo 4. Primality is left to the
/// signer: Cornacchia's algorithm returns `a1`, `a2` only after checking
/// `a1^2 + a2^2 = 2^e - q`, which is all the verifier uses.
pub fn is_admissible_degree(e: u32, q: &U6) -> bool {
    let two_e = U6::pow2(e);
    if !q.lt(&two_e) {
        return false;
    }
    two_e.wrapping_sub(q).0[0] & 3 == 1
}

/// Whether the pair `(a1, a2)` of the norm equation `a1^2 + a2^2 = 2^e − q`
/// is one that the signer of the dimension-4 formats sets aside:
/// `2 a1 + a2 = 2^(e/2 + 1)`, for `e` even. For such a pair the fourfold in
/// the middle of the verifier's chain is a product of two surfaces, and the
/// compact verifier rejects an honest signature on its image check. With
/// `t = 2^(e/2) − a1` the pair is `(2^(e/2) − t, 2t)` and the degree is
/// `t (2^(e/2 + 1) − 5t)`; about one candidate of the signer in `2^88` at
/// level I has such a pair. The verifiers do not make this test.
pub fn is_product_pair(e: u32, a1: &U6, a2: &U6) -> bool {
    e % 2 == 0 && a1.wrapping_add(a1).wrapping_add(a2) == U6::pow2(e / 2 + 1)
}

/// The last test of the signer of the dimension-4 formats on a candidate
/// degree `q`: the norm equation `a1^2 + a2^2 = 2^e − q` has a solution
/// that the verifier finds, `v_2(a2)` is at most `max_m` (the verifier's
/// bound on the gluing), and the pair is not one of [`is_product_pair`].
pub fn signer_keeps_degree(e: u32, q: &U6, max_m: usize) -> bool {
    match super::kani::norm_equation_2f_minus_q(e, q) {
        Some((a1, a2)) => a2.trailing_zeros() as usize <= max_m && !is_product_pair(e, &a1, &a2),
        None => false,
    }
}

#[cfg(test)]
mod tests {
    use super::{is_good_degree, is_probable_prime, is_product_pair, signer_keeps_degree, U6};
    use crate::hd::kani::norm_equation_2f_minus_q;

    #[test]
    fn small_numbers_against_trial_division() {
        let trial = |n: u64| n >= 2 && (2..).take_while(|d| d * d <= n).all(|d| n % d != 0);
        for n in 0..20_000u64 {
            assert_eq!(is_probable_prime(&U6::from_u64(n)), trial(n), "{n}");
        }
        // squares and products of the bases' neighbours
        for n in [173u64 * 173, 173 * 179, 179 * 179, 179 * 181, 65537 * 65539] {
            assert!(!is_probable_prime(&U6::from_u64(n)), "{n}");
        }
    }

    #[test]
    fn known_primes_and_composites_at_the_three_sizes() {
        // 2^e - c prime for these c (checked with an independent tool)
        for (e, c) in [(174u32, 3u64), (264, 275), (346, 363)] {
            let p = U6::pow2(e).wrapping_sub(&U6::from_u64(c));
            assert!(is_probable_prime(&p), "2^{e} - {c}");
            // a strong pseudoprime candidate: the square of a prime is composite
            let half = U6::pow2(e / 2).wrapping_sub(&U6::from_u64(1));
            assert!(!is_probable_prime(&half.wrapping_mul(&half)));
        }
        // Carmichael numbers
        for n in [561u64, 41041, 825265, 321197185, 5394826801, 232250619601] {
            assert!(!is_probable_prime(&U6::from_u64(n)), "{n}");
        }
    }

    #[test]
    fn goodness_rejects_what_the_paper_lists() {
        let e = 174;
        // q >= 2^e
        assert!(!is_good_degree(e, &U6::pow2(e)));
        // q even: 2^e - q even
        assert!(!is_good_degree(e, &U6::from_u64(2)));
        // q = 1 mod 4: 2^e - q = 3 mod 4
        assert!(!is_good_degree(e, &U6::from_u64(1)));
        // q = 3: 2^174 - 3 is prime and 1 mod 4
        assert!(is_good_degree(e, &U6::from_u64(3)));
        // q = 7: 2^174 - 7 = 1 mod 4 and composite
        assert!(!is_good_degree(e, &U6::from_u64(7)));
    }

    #[test]
    fn product_pairs_at_small_sizes() {
        let u = U6::from_u64;
        // the pairs of the paper's runs at reduced parameters
        assert!(is_product_pair(14, &u(105), &u(46)));
        assert!(!is_product_pair(14, &u(71), &u(90)));
        assert!(is_product_pair(10, &u(31), &u(2)));
        assert!(!is_product_pair(10, &u(17), &u(26)));
        assert!(is_product_pair(6, &u(5), &u(6)));
        // every pair with a1 odd, a2 even and positive at e = 6, 8, 10, 12:
        // the test agrees with its definition, and such a pair has
        // a2 = 2t and q = t (2^(e/2 + 1) - 5t) for t = 2^(e/2) - a1
        for e in [6u32, 8, 10, 12] {
            let nu = 1u64 << (e / 2);
            for a1 in (1..nu).step_by(2) {
                for a2 in (2..nu).step_by(2) {
                    let is = is_product_pair(e, &u(a1), &u(a2));
                    assert_eq!(is, 2 * a1 + a2 == 2 * nu, "{e} {a1} {a2}");
                    if is {
                        let t = nu - a1;
                        assert_eq!(a2, 2 * t);
                        assert_eq!((1u64 << e) - a1 * a1 - a2 * a2, t * (2 * nu - 5 * t));
                    }
                }
            }
        }
    }

    /// At each level, a good degree within the signer's range whose pair is
    /// a product pair exists, the verifier's norm equation returns that
    /// pair, and the signer's last test sets it aside; the next good degree
    /// found in the same way but with a pair off the line is kept.
    #[test]
    fn signer_sets_product_pairs_aside_at_the_three_levels() {
        for e in [174u32, 264, 346] {
            let nu = U6::pow2(e / 2);
            let two_e = U6::pow2(e);
            let mut found = false;
            // t odd, from 2^(e/2) / 8 up: within 2^(e/2)/15 <= t <= 2^(e/2)/3
            let mut t = U6::pow2(e / 2 - 3).wrapping_add(&U6::ONE);
            for _ in 0..4000 {
                let a1 = nu.wrapping_sub(&t);
                let a2 = t.wrapping_add(&t);
                let n = a1.wrapping_mul(&a1).wrapping_add(&a2.wrapping_mul(&a2));
                let q = two_e.wrapping_sub(&n);
                if is_good_degree(e, &q) {
                    // 9q >= 2^e: the signer's range
                    let nine_q = q.wrapping_mul(&U6::from_u64(9));
                    assert!(!nine_q.lt(&two_e));
                    assert_eq!(norm_equation_2f_minus_q(e, &q), Some((a1, a2)));
                    assert!(is_product_pair(e, &a1, &a2));
                    assert_eq!(a2.trailing_zeros(), 1);
                    assert!(!signer_keeps_degree(e, &q, 40));
                    // the same degree would be kept without the rule
                    found = true;
                    break;
                }
                t = t.wrapping_add(&U6::from_u64(2));
            }
            assert!(found, "no good degree with a product pair found at e = {e}");
            // a good degree with a pair off the line is kept
            let mut kept = false;
            let mut q = U6::pow2(e - 1).wrapping_add(&U6::from_u64(3));
            for _ in 0..4000 {
                if is_good_degree(e, &q) {
                    let (a1, a2) = norm_equation_2f_minus_q(e, &q).unwrap();
                    assert!(!is_product_pair(e, &a1, &a2));
                    assert_eq!(
                        signer_keeps_degree(e, &q, 40),
                        a2.trailing_zeros() as usize <= 40
                    );
                    kept |= signer_keeps_degree(e, &q, 40);
                    if kept {
                        break;
                    }
                }
                q = q.wrapping_add(&U6::from_u64(4));
            }
            assert!(kept, "no kept degree found at e = {e}");
        }
    }
}
