//! Two counts behind the review of `HdVerifyOptions::skip_primality` and of
//! the inversion by division steps (never part of a timing session):
//!
//!     light_checks primality [--count <n>] [--n <hex> --e <exponent>]
//!     light_checks inversion [--count <n>]
//!
//! `primality`: for each level, `count` random composite `n = 1 mod 4` with
//! the top bit of the level's `2^e` range set, given to
//! `sum_of_two_squares`: how many it accepts, and where it stops on the
//! others. With `--n`, one chosen `n` instead: what the primality test, the
//! routine and the two degree tests say for `q = 2^e - n`.
//!
//! `inversion`: for each level, the number of division steps the inversion
//! runs against the bound of Bernstein and Yang's Theorem 11.2, then `count`
//! random field elements and `0`, `1`, `p - 1` inverted by the
//! exponentiation and by division steps; every difference is counted.

use std::thread;

use sqisign_verify::fp::inv_by::division_steps;
use sqisign_verify::fp::{Fp, FpBackend};
use sqisign_verify::hd::goodness::is_admissible_degree;
use sqisign_verify::hd::kani::{norm_equation_2f_minus_q, sum_of_two_squares};
use sqisign_verify::hd::uint::jacobi_small;
use sqisign_verify::hd::{is_good_degree, is_probable_prime, HdLevel, U6};
use sqisign_verify::{P324_3, P500_27, P664_17};

const THREADS: u64 = 16;

/// SplitMix64: a seeded stream of words, one seed per thread.
struct SplitMix(u64);
impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
}

/// A random `n = 1 mod 4` in `[2^(e-1), 2^e)`.
fn random_n(rng: &mut SplitMix, e: u32) -> U6 {
    let mut n = U6([0; 6]);
    for limb in n.0.iter_mut().take(e.div_ceil(64) as usize) {
        *limb = rng.next();
    }
    let top = ((e - 1) / 64) as usize;
    let bit = (e - 1) % 64;
    n.0[top] &= u64::MAX >> (63 - bit);
    n.0[top] |= 1 << bit;
    n.0[0] = (n.0[0] & !3) | 1;
    n
}

/// Where `sum_of_two_squares` stops on `n = 1 mod 4`: 0 accepted, 1 no base
/// with Jacobi symbol -1 below 1000, 2 the base's power does not square to
/// -1, 3 a root of -1 but no two squares from the descent.
fn stage(n: &U6) -> usize {
    if sum_of_two_squares(n).is_some() {
        return 0;
    }
    let Some(b) = (2..1000u64).find(|&b| jacobi_small(b, n) == -1) else {
        return 1;
    };
    let nm1 = n.wrapping_sub(&U6::ONE);
    let t = U6::from_u64(b).pow_mod(&nm1.shr(2), n);
    if t.mul_mod(&t, n) != nm1 {
        2
    } else {
        3
    }
}

fn primality_level(e: u32, count: u64) {
    let per = count.div_ceil(THREADS);
    let handles: Vec<_> = (0..THREADS)
        .map(|t| {
            thread::spawn(move || {
                let mut rng = SplitMix(0x5eed_0000 ^ ((e as u64) << 32) ^ t);
                let (mut stages, mut primes, mut done) = ([0u64; 4], 0u64, 0u64);
                while done < per {
                    let n = random_n(&mut rng, e);
                    if is_probable_prime(&n) {
                        primes += 1;
                        assert!(sum_of_two_squares(&n).is_some(), "a prime 1 mod 4 refused");
                        continue;
                    }
                    stages[stage(&n)] += 1;
                    done += 1;
                }
                (stages, primes)
            })
        })
        .collect();
    let (mut stages, mut primes) = ([0u64; 4], 0u64);
    for h in handles {
        let (s, p) = h.join().unwrap();
        for k in 0..4 {
            stages[k] += s[k];
        }
        primes += p;
    }
    println!(
        "e = {e}: {} random composite n = 1 mod 4 with {e} bits: accepted {}, no base below 1000 {}, the base's power does not square to -1 {}, a root of -1 and no two squares {}; {primes} probable primes met on the way, all accepted",
        stages.iter().sum::<u64>(),
        stages[0],
        stages[1],
        stages[2],
        stages[3]
    );
}

fn hex(x: &U6) -> String {
    let mut s = String::new();
    for limb in x.0.iter().rev() {
        s += &format!("{limb:016x}");
    }
    let t = s.trim_start_matches('0');
    if t.is_empty() {
        "0".into()
    } else {
        t.to_string()
    }
}

fn parse_hex(s: &str) -> U6 {
    let mut n = U6([0; 6]);
    for (i, c) in s.trim_start_matches("0x").bytes().rev().enumerate() {
        let d = (c as char).to_digit(16).expect("hex digit") as u64;
        n.0[i / 16] |= d << (4 * (i % 16));
    }
    n
}

fn primality_one(n: &U6, e: u32) {
    let q = U6::pow2(e).wrapping_sub(n);
    println!("n = 0x{} ({} bits), e = {e}", hex(n), n.bits());
    println!("is_probable_prime(n): {}", is_probable_prime(n));
    match sum_of_two_squares(n) {
        Some((a1, a2)) => println!(
            "sum_of_two_squares(n): a1 = 0x{}, a2 = 0x{}",
            hex(&a1),
            hex(&a2)
        ),
        None => println!("sum_of_two_squares(n): none"),
    }
    println!("q = 2^e - n = 0x{}", hex(&q));
    println!(
        "is_probable_prime(q): {}; is_good_degree(e, q): {}; is_admissible_degree(e, q): {}; norm_equation_2f_minus_q(e, q) finds squares: {}",
        is_probable_prime(&q),
        is_good_degree(e, &q),
        is_admissible_degree(e, &q),
        norm_equation_2f_minus_q(e, &q).is_some()
    );
}

/// The bit length of the level's prime.
fn prime_bits<L: FpBackend>() -> usize {
    let p = L::prime_le_bytes();
    let top = p.iter().rposition(|b| *b != 0).unwrap();
    8 * top + (8 - p[top].leading_zeros() as usize)
}

fn inversion_level<L: HdLevel>(level: &str, count: u64) {
    let d = prime_bits::<L>();
    let bound = (49 * d + 57) / 17;
    let steps = division_steps(L::prime_le_bytes());
    println!(
        "{level}: prime of {d} bits; Theorem 11.2 asks for {bound} division steps, the code runs {steps} ({} batches of 62): {}",
        steps / 62,
        if steps >= bound { "enough" } else { "TOO FEW" }
    );
    let zero = Fp::<L>::zero();
    let one = Fp::<L>::one();
    let minus_one = one.neg();
    for (name, x) in [("0", &zero), ("1", &one), ("p - 1", &minus_one)] {
        let (a, b) = (x.inv_exp(), x.inv_divsteps());
        let what = |y: &Fp<L>| {
            if bool::from(y.ct_is_zero()) {
                "0"
            } else if bool::from(y.ct_equal(&one)) {
                "1"
            } else if bool::from(y.ct_equal(&minus_one)) {
                "p - 1"
            } else {
                "another value"
            }
        };
        println!(
            "{level}: 1 / ({name}): exponentiation gives {}, division steps give {}, equal: {}",
            what(&a),
            what(&b),
            bool::from(a.ct_equal(&b))
        );
    }
    let per = count.div_ceil(THREADS);
    let handles: Vec<_> = (0..THREADS)
        .map(|t| {
            thread::spawn(move || {
                let mut rng = SplitMix(0x1b7_0000 ^ ((d as u64) << 32) ^ t);
                let (mut differ, mut not_inverse) = (0u64, 0u64);
                let one = Fp::<L>::one();
                let mut bytes = [0u8; 96];
                for _ in 0..per {
                    for c in bytes.as_chunks_mut::<8>().0 {
                        c.copy_from_slice(&rng.next().to_le_bytes());
                    }
                    let x = Fp::<L>::decode_reduce(&bytes);
                    let (a, b) = (x.inv_exp(), x.inv_divsteps());
                    differ += !bool::from(a.ct_equal(&b)) as u64;
                    not_inverse += !bool::from(b.mul(&x).ct_equal(&one)) as u64;
                }
                (differ, not_inverse)
            })
        })
        .collect();
    let (mut differ, mut not_inverse) = (0u64, 0u64);
    for h in handles {
        let (a, b) = h.join().unwrap();
        differ += a;
        not_inverse += b;
    }
    println!(
        "{level}: {} random elements: the two inversions differ on {differ}; x * inv_divsteps(x) != 1 on {not_inverse}",
        per * THREADS
    );
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let mode = argv.first().map(String::as_str).unwrap_or("");
    let (mut count, mut n, mut e) = (1_000_000u64, None::<U6>, 174u32);
    let mut i = 1;
    while i < argv.len() {
        let v = argv.get(i + 1).cloned().unwrap_or_default();
        match argv[i].as_str() {
            "--count" => count = v.parse().unwrap(),
            "--n" => n = Some(parse_hex(&v)),
            "--e" => e = v.parse().unwrap(),
            s => panic!("unknown argument {s}"),
        }
        i += 2;
    }
    match mode {
        "primality" => match n {
            Some(n) => primality_one(&n, e),
            None => {
                for e in [P324_3::E_EMBED, P500_27::E_EMBED, P664_17::E_EMBED] {
                    primality_level(e, count);
                }
            }
        },
        "inversion" => {
            inversion_level::<P324_3>("I", count);
            inversion_level::<P500_27>("III", count);
            inversion_level::<P664_17>("V", count);
        }
        _ => panic!("primality or inversion"),
    }
}
