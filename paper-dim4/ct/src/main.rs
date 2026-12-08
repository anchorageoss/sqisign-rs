//! dudect timing tests of the field inversion by division steps
//! (`Fp::inv_divsteps`, the cargo feature `divstep-inv` of sqisign-verify)
//! at the three levels (a crate of its own, never part of a timing session):
//!
//!     inv_ct                      every bench once
//!     inv_ct --continuous <name>  one bench until interrupted
//!
//! Each bench times one function on two input classes drawn at random,
//! Left (one fixed element) and Right (a fresh random element), and the
//! framework reports Welch's t statistic between the two timing
//! distributions. `|t|` above about 4.5 with enough samples is a
//! detectable difference; a small `|t|` is evidence for this machine,
//! these classes and this number of samples, and not a proof. The fixed
//! element is a generic one, then `1`, then `0`. The inversion by
//! exponentiation is measured the same way, and an early-exit comparison is
//! the positive control: the harness must flag it. The pieces of the
//! division-step inversion are timed apart as well: `inv_mod` on canonical
//! bytes, and the field encoding and decoding around it.

use dudect_bencher::{ctbench_main, BenchRng, Class, CtRunner};
use sqisign_verify::fp::inv_by::inv_mod;
use sqisign_verify::fp::{Fp, FpBackend};
use sqisign_verify::{Prime, P324_3, P500_27, P664_17};

const SAMPLES: usize = 100_000;

/// SplitMix64: the classes and the random elements.
struct SplitMix(u64);
impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn element<L: FpBackend>(&mut self) -> Fp<L> {
        let mut bytes = [0u8; 96];
        for c in bytes.as_chunks_mut::<8>().0 {
            c.copy_from_slice(&self.next().to_le_bytes());
        }
        Fp::<L>::decode_reduce(&bytes)
    }
}

/// Which fixed element the Left class holds.
#[derive(Clone, Copy)]
enum Fixed {
    Generic,
    One,
    Zero,
}

fn fixed<L: FpBackend>(which: Fixed) -> Fp<L> {
    match which {
        Fixed::Generic => SplitMix(0x0f1e_2d3c_4b5a_6978).element::<L>(),
        Fixed::One => Fp::<L>::one(),
        Fixed::Zero => Fp::<L>::zero(),
    }
}

/// `f` on the fixed element (Left) against random elements (Right), the
/// inputs prepared before the timed runs.
fn fixed_against_random<L: FpBackend>(
    runner: &mut CtRunner,
    which: Fixed,
    seed: u64,
    f: impl Fn(&Fp<L>) -> Fp<L>,
) {
    let mut rng = SplitMix(seed);
    let left = fixed::<L>(which);
    let inputs: Vec<(Class, Fp<L>)> = (0..SAMPLES)
        .map(|_| {
            // the random element is drawn for both classes, so that the
            // preparation does not depend on the class
            let random = rng.element::<L>();
            if rng.next() & 1 == 0 {
                (Class::Left, left.clone())
            } else {
                (Class::Right, random)
            }
        })
        .collect();
    for (class, x) in inputs {
        runner.run_one(class, || f(&x));
    }
}

/// The pieces of `inv_divsteps` on their own, the fixed element generic:
/// the division steps on canonical bytes prepared before the timed runs
/// (`inv_mod`, no field encoding around it), and the encoding and decoding
/// around them (`decode(encode(x))`).
fn core_fixed_against_random<L: FpBackend + Prime>(runner: &mut CtRunner, seed: u64) {
    let mut rng = SplitMix(seed);
    let left = fixed::<L>(Fixed::Generic).encode();
    let mut p = left.clone();
    p.iter_mut().for_each(|b| *b = 0);
    let pb = L::prime_le_bytes();
    let k = p.len().min(pb.len());
    p[..k].copy_from_slice(&pb[..k]);
    let inputs: Vec<_> = (0..SAMPLES)
        .map(|_| {
            let random = rng.element::<L>().encode();
            if rng.next() & 1 == 0 {
                (Class::Left, left.clone())
            } else {
                (Class::Right, random)
            }
        })
        .collect();
    for (class, x) in inputs {
        runner.run_one(class, || {
            let mut out = x.clone();
            inv_mod(&x, &p, &mut out);
            out
        });
    }
}

macro_rules! pieces {
    ($L:ty, $core:ident, $codec:ident, $seed:expr) => {
        fn $core(runner: &mut CtRunner, _: &mut BenchRng) {
            core_fixed_against_random::<$L>(runner, $seed);
        }
        fn $codec(runner: &mut CtRunner, _: &mut BenchRng) {
            fixed_against_random::<$L>(runner, Fixed::Generic, $seed + 1, |x| {
                Fp::<$L>::decode(&x.encode()).unwrap()
            });
        }
    };
}

pieces!(P324_3, divsteps_core_level1, encode_decode_level1, 0x1100);
pieces!(P500_27, divsteps_core_level3, encode_decode_level3, 0x3100);
pieces!(P664_17, divsteps_core_level5, encode_decode_level5, 0x5100);

macro_rules! benches {
    ($L:ty, $div:ident, $div_one:ident, $div_zero:ident, $exp:ident, $seed:expr) => {
        fn $div(runner: &mut CtRunner, _: &mut BenchRng) {
            fixed_against_random::<$L>(runner, Fixed::Generic, $seed, |x| x.inv_divsteps());
        }
        fn $div_one(runner: &mut CtRunner, _: &mut BenchRng) {
            fixed_against_random::<$L>(runner, Fixed::One, $seed + 1, |x| x.inv_divsteps());
        }
        fn $div_zero(runner: &mut CtRunner, _: &mut BenchRng) {
            fixed_against_random::<$L>(runner, Fixed::Zero, $seed + 2, |x| x.inv_divsteps());
        }
        fn $exp(runner: &mut CtRunner, _: &mut BenchRng) {
            fixed_against_random::<$L>(runner, Fixed::Generic, $seed + 3, |x| x.inv_exp());
        }
    };
}

benches!(
    P324_3,
    divsteps_level1,
    divsteps_level1_fixed_one,
    divsteps_level1_fixed_zero,
    exponentiation_level1,
    0x1000
);
benches!(
    P500_27,
    divsteps_level3,
    divsteps_level3_fixed_one,
    divsteps_level3_fixed_zero,
    exponentiation_level3,
    0x3000
);
benches!(
    P664_17,
    divsteps_level5,
    divsteps_level5_fixed_one,
    divsteps_level5_fixed_zero,
    exponentiation_level5,
    0x5000
);

/// The positive control: a comparison of the encodings that stops at the
/// first byte that differs from the fixed element's.
fn control_early_exit(runner: &mut CtRunner, _: &mut BenchRng) {
    let reference = fixed::<P324_3>(Fixed::Generic).encode();
    fixed_against_random::<P324_3>(runner, Fixed::Generic, 0x7000, |x| {
        let bytes = x.encode();
        let mut same = 0u64;
        for (a, b) in bytes.iter().zip(reference.iter()) {
            if a != b {
                break;
            }
            same += 1;
        }
        Fp::<P324_3>::from_small(same)
    });
}

ctbench_main!(
    divsteps_level1,
    divsteps_level1_fixed_one,
    divsteps_level1_fixed_zero,
    divsteps_level3,
    divsteps_level3_fixed_one,
    divsteps_level3_fixed_zero,
    divsteps_level5,
    divsteps_level5_fixed_one,
    divsteps_level5_fixed_zero,
    exponentiation_level1,
    exponentiation_level3,
    exponentiation_level5,
    divsteps_core_level1,
    divsteps_core_level3,
    divsteps_core_level5,
    encode_decode_level1,
    encode_decode_level3,
    encode_decode_level5,
    control_early_exit
);
