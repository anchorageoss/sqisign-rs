//! Where the cycles of one dimension-4 verification go.
//!
//! Paper: "Improving the Efficiency of 4-Dimensional SQIsign" (Ray,
//! Barreto; ePrint 2026/2906). Scheme: the COMPACT dimension-4 format,
//! verified by the paper's main verifier (two kernel points, one
//! half-chain, the lighter computations outside the chain, no primality
//! test). Nothing here is a number of the paper: this tool looks for what
//! is still worth optimizing.
//!
//!   verify_breakdown <level 1|3|5> <keys> <signatures per key> <runs>
//!
//! It prints, for one level:
//!   A. the whole verification, timed without the profiler;
//!   B. the eight phases of the verifier's profiler;
//!   C. their 22 sub-phases, and what of each phase no sub-phase covers;
//!   D. the unit costs and the strategy counts behind five candidate
//!      savings, and an estimate for each;
//!   E. with the cargo feature `op-counters`, the field operations of each
//!      phase and sub-phase (inversions among them). That build is slower:
//!      read its counts, not its cycles.
//!
//! Every quantity is the median over keys x signatures x runs. The unit is
//! the kilocycle (rdtsc) on x86-64 and the microsecond elsewhere.

use std::hint::black_box;

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign_stats,
    compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::fp::opcount::{self, OPS, OP_NAMES};
use sqisign_verify::hd::{
    canonical_hints, challenge_limbs, hd_torsion_basis, hd_unit_costs, hd_verify_bytes_with,
    hd_verify_profiled_record, parse_public_key, parse_signature, HalfChains, HdLevel, HdSignature,
    HdVerifyOptions, KernelPoints, SLOTS, SLOT_NAMES, SUB_NAMES, SUB_SLOTS,
};
use sqisign_verify::{P324_3, P500_27, P664_17};

#[allow(dead_code)]
#[path = "timer.rs"]
mod timer;
use timer::Timer;

#[cfg(target_arch = "x86_64")]
type Clock = timer::TscTimer;
#[cfg(not(target_arch = "x86_64"))]
type Clock = timer::WallTimer;

/// The unit printed: thousands of what the clock counts.
#[cfg(target_arch = "x86_64")]
const UNIT: &str = "kcyc";
#[cfg(not(target_arch = "x86_64"))]
const UNIT: &str = "usec";

fn now() -> u64 {
    Clock::counter()
}

/// Short names of the eight phases, in the profiler's order.
const SLOT_SHORT: [&str; SLOTS] = [
    "bases, challenge, response",
    "two squares, kernel setup",
    "dimension-2 steps",
    "gluing",
    "plain steps: doublings, images",
    "plain steps: codomains",
    "middle test",
    "image check",
];

/// The phase of each sub-phase (sub-phase 10 is retired and reads zero).
const SUB_SLOT: [usize; SUB_SLOTS] = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 0, 1, 7, 7, 7, 7,
];

fn median(v: &mut [u64]) -> u64 {
    if v.is_empty() {
        return 0;
    }
    v.sort_unstable();
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2
    }
}

fn k(x: u64) -> f64 {
    x as f64 / 1000.0
}

struct Samples {
    total: Vec<u64>,
    decode: Vec<u64>,
    slots: [Vec<u64>; SLOTS],
    subs: [Vec<u64>; SUB_SLOTS],
    ops: [[Vec<u64>; OPS]; SLOTS],
    sub_ops: [[Vec<u64>; OPS]; SUB_SLOTS],
    hints_pk: Vec<u64>,
    basis_pk: Vec<u64>,
    unit: [Vec<u64>; 6],
    counts: [Vec<u64>; 6],
    unmatched: u64,
}

fn run<L: HdLevel, const N: usize>(
    name: &str,
    params: &Params<N>,
    keys: usize,
    sigs: usize,
    runs: usize,
) {
    let (pk_len, sig_len) = (
        compact_public_key_bytes::<L>(),
        compact_signature_bytes::<L>(),
    );
    let opts = HdVerifyOptions {
        kernel_points: KernelPoints::TwoWithImageCheck,
        half_chains: HalfChains::One,
        light: true,
        skip_primality: true,
    };
    let tag = format!("DIM4 COMPACT | level {name} | verify breakdown");
    println!("{tag} | key {pk_len} bytes, signature {sig_len} bytes");
    println!(
        "{tag} | verifier: two kernel points, one half-chain, lighter setup, no primality test"
    );
    println!("{tag} | {keys} keys x {sigs} signatures x {runs} runs; medians; unit {UNIT}");
    println!(
        "{tag} | field kernels: {}; op-counters: {}",
        sqisign_verify::fp::arithmetic_backend(),
        if opcount::ENABLED {
            "ON (cycles of this build are not to be used)"
        } else {
            "off"
        }
    );

    let mut s = Samples {
        total: Vec::new(),
        decode: Vec::new(),
        slots: core::array::from_fn(|_| Vec::new()),
        subs: core::array::from_fn(|_| Vec::new()),
        ops: core::array::from_fn(|_| core::array::from_fn(|_| Vec::new())),
        sub_ops: core::array::from_fn(|_| core::array::from_fn(|_| Vec::new())),
        hints_pk: Vec::new(),
        basis_pk: Vec::new(),
        unit: core::array::from_fn(|_| Vec::new()),
        counts: core::array::from_fn(|_| Vec::new()),
        unmatched: 0,
    };
    let clock: &dyn Fn() -> u64 = &now;
    // one inversion, square root, Legendre symbol and multiplication in F_p^2
    let exp_unit: [u64; 4] = {
        use sqisign_verify::Fp2;
        let mut x = Fp2::<L>::from_small(3).add(&Fp2::<L>::from_small(5).inv());
        let mut v: [Vec<u64>; 4] = core::array::from_fn(|_| Vec::new());
        for _ in 0..50 {
            x = x.sqr().add(&Fp2::<L>::from_small(7));
            let t = now();
            black_box(black_box(&x).inv());
            v[0].push(now() - t);
            let sq = x.sqr();
            let t = now();
            black_box(black_box(&sq).sqrt());
            v[1].push(now() - t);
            let t = now();
            black_box(black_box(&x).is_square());
            v[2].push(now() - t);
            let t = now();
            let mut y = x.clone();
            for _ in 0..100 {
                y = y.mul(black_box(&x));
            }
            black_box(&y);
            v[3].push((now() - t) / 100);
        }
        core::array::from_fn(|i| median(&mut v[i]))
    };

    for key in 0..keys {
        let mut r = ShakeRng::new(
            format!("verify breakdown {name} key {key}").as_bytes(),
            b"vbd",
        );
        let (pk, sk) = compact_keygen::<L, N>(params, &mut r).unwrap();
        let mut pkb = vec![0u8; pk_len];
        compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
        let pp = parse_public_key::<L>(&pkb).unwrap();
        for j in 0..sigs {
            let msg =
                format!("verify breakdown, level {name}, key {key}, signature {j}").into_bytes();
            let mut sb = vec![0u8; sig_len];
            compact_sign_stats::<L, N>(params, &pk, &sk, &msg, &mut r, &mut sb).unwrap();
            for _ in 0..runs {
                // A. the whole verification from bytes, no profiler
                let c0 = now();
                let (verdict, _) =
                    hd_verify_bytes_with::<L>(black_box(&sb), black_box(&pkb), &msg, &opts);
                s.total.push(now() - c0);
                assert_eq!(verdict, Ok(()), "{tag}: an honest signature was rejected");

                // B, C, E. the profiled verification
                let c0 = now();
                let ps = parse_signature::<L>(&sb).unwrap();
                let pq = parse_public_key::<L>(&pkb).unwrap();
                let chal = challenge_limbs::<L>(&ps, &pq, &msg).unwrap();
                let hdsig = HdSignature {
                    a_pk: pq.a_pk.clone(),
                    a_com: ps.a_com.clone(),
                    hint_pk_p: pq.hint_pk_p,
                    hint_pk_q: pq.hint_pk_q,
                    hint_com_p: ps.hint_com_p,
                    hint_com_q: ps.hint_com_q,
                    chal_limbs: &chal,
                    resp_a: ps.a,
                    resp_b: ps.b,
                    resp_c_or_d: ps.c_or_d,
                    q: ps.q,
                };
                s.decode.push(now() - c0);
                let (verdict, _, rec) = hd_verify_profiled_record::<L>(&hdsig, &opts, clock);
                assert_eq!(verdict, Ok(()));
                for i in 0..SLOTS {
                    s.slots[i].push(rec.slots[i]);
                    for o in 0..OPS {
                        s.ops[i][o].push(rec.ops[i][o]);
                    }
                }
                for i in 0..SUB_SLOTS {
                    s.subs[i].push(rec.subs[i]);
                    for o in 0..OPS {
                        s.sub_ops[i][o].push(rec.sub_ops[i][o]);
                    }
                }
                s.unmatched += rec.unmatched;

                // D. what depends on the key alone, and the unit costs
                let c0 = now();
                let h = canonical_hints::<L>(black_box(&pp.a_pk));
                s.hints_pk.push(now() - c0);
                assert_eq!(h, Some((pp.hint_pk_p, pp.hint_pk_q)));
                let c0 = now();
                black_box(hd_torsion_basis::<L>(
                    black_box(&pp.a_pk),
                    pp.hint_pk_p,
                    pp.hint_pk_q,
                ));
                s.basis_pk.push(now() - c0);
                let u = hd_unit_costs::<L>(&hdsig, clock).expect("unit costs");
                for (v, x) in s.unit.iter_mut().zip([
                    u.generators,
                    u.gluing_eval_point,
                    u.product_double_point,
                    u.dim4_precompute,
                    u.dim4_double_pair,
                    u.null_inverse,
                ]) {
                    v.push(x);
                }
                for (v, x) in s.counts.iter_mut().zip([
                    u.plain_steps,
                    u.doublings,
                    u.edge_doublings,
                    u.edge_nodes,
                    u.images,
                    u.codomains_doubled_on,
                ]) {
                    v.push(x as u64);
                }
            }
        }
    }

    let total = median(&mut s.total);
    let decode = median(&mut s.decode);
    let slots: [u64; SLOTS] = core::array::from_fn(|i| median(&mut s.slots[i]));
    let subs: [u64; SUB_SLOTS] = core::array::from_fn(|i| median(&mut s.subs[i]));
    let sum: u64 = slots.iter().sum();
    let pct = |x: u64| 100.0 * x as f64 / total.max(1) as f64;

    println!("{tag} | A. WHOLE VERIFICATION");
    println!(
        "{tag} |   from bytes, no profiler        {:10.1} {UNIT}  100.0 %",
        k(total)
    );
    println!(
        "{tag} |   decoding and the challenge hash {:9.1} {UNIT}  {:5.1} %",
        k(decode),
        pct(decode)
    );
    println!(
        "{tag} |   sum of the eight phases        {:10.1} {UNIT}  {:5.1} %",
        k(sum),
        pct(sum)
    );
    let chain = slots[4] + slots[5];
    println!(
        "{tag} |   of which the plain steps       {:10.1} {UNIT}  {:5.1} %",
        k(chain),
        pct(chain)
    );

    println!("{tag} | B. PHASES (percent of A)");
    for i in 0..SLOTS {
        println!(
            "{tag} |   P{i} {:<32} {:10.1} {UNIT}  {:5.1} %",
            SLOT_SHORT[i],
            k(slots[i]),
            pct(slots[i])
        );
    }
    for (i, n) in SLOT_NAMES.iter().enumerate() {
        println!("{tag} |   P{i} is: {n}");
    }

    println!("{tag} | C. SUB-PHASES (percent of A)");
    for i in 0..SUB_SLOTS {
        if i == 10 {
            continue;
        }
        println!(
            "{tag} |   S{i:<2} in P{} {:10.1} {UNIT}  {:5.1} %  {}",
            SUB_SLOT[i],
            k(subs[i]),
            pct(subs[i]),
            SUB_NAMES[i]
        );
    }
    for p in [0usize, 1, 7] {
        let covered: u64 = (0..SUB_SLOTS)
            .filter(|&i| SUB_SLOT[i] == p)
            .map(|i| subs[i])
            .sum();
        let rest = slots[p] as i64 - covered as i64;
        println!(
            "{tag} |   P{p} not covered by a sub-phase: {:8.1} {UNIT}  {:5.1} %",
            rest as f64 / 1000.0,
            100.0 * rest as f64 / total.max(1) as f64
        );
    }

    let hints_pk = median(&mut s.hints_pk);
    let basis_pk = median(&mut s.basis_pk);
    let unit: [u64; 6] = core::array::from_fn(|i| median(&mut s.unit[i]));
    let counts: [u64; 6] = core::array::from_fn(|i| median(&mut s.counts[i]));
    println!("{tag} | D. CANDIDATE SAVINGS (estimates from the medians above; percent of A)");
    let d1 = hints_pk + basis_pk + subs[4];
    println!(
        "{tag} |   D1 data that depend on the key alone (a verifier could keep them per key):"
    );
    println!("{tag} |      canonical hints of E_pk {:.1}, basis of E_pk {:.1}, pairing e(P,Q) (S4) {:.1}", k(hints_pk), k(basis_pk), k(subs[4]));
    println!("{tag} |      D1 total                    {:10.1} {UNIT}  {:5.1} %  (plus the doublings inside S1, not separated)", k(d1), pct(d1));
    println!(
        "{tag} |   D2 the (f - r) doublings to R, S on E_com (S7) {:8.1} {UNIT}  {:5.1} %",
        k(subs[7]),
        pct(subs[7])
    );
    let d3 = subs[4] + subs[8];
    println!(
        "{tag} |   D3 pairings and the logarithm (S4 + S8) {:10.1} {UNIT}  {:5.1} %",
        k(d3),
        pct(d3)
    );
    let d4 = subs[12] + subs[14];
    println!("{tag} |   D4 kernel generators (S12 + S14) {:10.1} {UNIT}  {:5.1} %  (a1 = 1 by scaling saves part of S14 = {:.1})", k(d4), pct(d4), k(subs[14]));
    println!(
        "{tag} |   D5 image check (P7)             {:10.1} {UNIT}  {:5.1} %",
        k(slots[7]),
        pct(slots[7])
    );
    println!("{tag} |   D6 the left edge of the strategy, now doubled in dimension 4:");
    println!("{tag} |      plain steps {}, doublings of the pair {}, of them on the gluing codomain {} in {} stack entries; images of a pair {}", counts[0], counts[1], counts[2], counts[3], counts[4]);
    println!("{tag} |      unit costs: one doubling of the pair in dimension 4 {:.2}; one point through the dimension-2 steps and the gluing {:.2};", k(unit[4]), k(unit[1]));
    println!("{tag} |      the pair of generators from the tables {:.2}; one doubling of a point on the product {:.2}; doubling constants of a codomain {:.2}", k(unit[0]), k(unit[2]), k(unit[3]));
    let edge_now = counts[2] * unit[4];
    let edge_new = counts[2] * 2 * unit[2] + counts[3] * 2 * unit[1];
    let net = edge_now as i64 - edge_new as i64;
    println!(
        "{tag} |      edge now: {} doublings x {:.2} = {:.1} {UNIT}",
        counts[2],
        k(unit[4]),
        k(edge_now)
    );
    println!(
        "{tag} |      edge on the product: {} x 2 x {:.2} + {} entries x 2 x {:.2} = {:.1} {UNIT}",
        counts[2],
        k(unit[2]),
        counts[3],
        k(unit[1]),
        k(edge_new)
    );
    println!("{tag} |      D6 estimated saving          {:10.1} {UNIT}  {:5.1} %  (negative = a loss: leave the strategy as it is)", net as f64 / 1000.0, 100.0 * net as f64 / total.max(1) as f64);
    let per_image = if counts[4] > 0 {
        (slots[4] as i64 - (counts[1] * unit[4]) as i64) / counts[4] as i64
    } else {
        0
    };
    println!("{tag} |      (implied cost of one image of the pair: {:.2} {UNIT}; the strategy assumes one doubling = 1.4 images)", per_image as f64 / 1000.0);
    let d7 = counts[5] * unit[5];
    println!("{tag} |   D7 the image check inverts each null point again (inside S20): {} dual steps x {:.2} = {:.1} {UNIT}", counts[0], k(unit[5]), k(counts[0] * unit[5]));
    println!(
        "{tag} |      the chain already has that inverse on the {} fourfolds where it doubles:",
        counts[5]
    );
    println!("{tag} |      D7 estimated saving          {:10.1} {UNIT}  {:5.1} %  (keep the doubling constants for the image check)", k(d7), pct(d7));

    println!("{tag} |   D8 exponentiation-type operations in F_p^2 (unit costs, medians of 50):");
    println!(
        "{tag} |      one inversion {:.2}, one square root {:.2}, one Legendre symbol {:.2}, one multiplication {:.3} {UNIT}",
        k(exp_unit[0]),
        k(exp_unit[1]),
        k(exp_unit[2]),
        k(exp_unit[3])
    );
    if opcount::ENABLED {
        let cnt = |o: usize, s: &mut Samples| -> u64 {
            (0..SLOTS).map(|i| median(&mut s.ops[i][o])).sum()
        };
        let (ni, nq, nl) = (
            cnt(opcount::OP_INV, &mut s),
            cnt(opcount::OP_SQRT, &mut s),
            cnt(opcount::OP_LEGENDRE, &mut s),
        );
        let d8 = ni * exp_unit[0] + nq * exp_unit[1] + nl * exp_unit[2];
        println!("{tag} |      per verification: {ni} inversions, {nq} square roots, {nl} Legendre symbols");
        println!(
            "{tag} |      D8 total                     {:10.1} {UNIT}  (compare with A of the TIMED build; batching or projective formulas would remove part of it)",
            k(d8)
        );
    } else {
        println!("{tag} |      their numbers per verification are in section E of the build with the counters");
    }

    if opcount::ENABLED {
        println!(
            "{tag} | E. FIELD OPERATIONS IN F_p^2 (medians of counts); spans not attributed: {}",
            s.unmatched
        );
        println!(
            "{tag} |   {:<6} {}",
            "",
            OP_NAMES.map(|n| format!("{n:>9}")).join("")
        );
        for i in 0..SLOTS {
            let row: Vec<String> = (0..OPS)
                .map(|o| format!("{:>9}", median(&mut s.ops[i][o])))
                .collect();
            println!("{tag} |   P{i:<5} {}", row.join(""));
        }
        for i in 0..SUB_SLOTS {
            if i == 10 {
                continue;
            }
            let row: Vec<String> = (0..OPS)
                .map(|o| format!("{:>9}", median(&mut s.sub_ops[i][o])))
                .collect();
            println!("{tag} |   S{i:<5} {}", row.join(""));
        }
    } else {
        println!("{tag} | E. field operations: not in this build (feature op-counters)");
    }
    println!("{tag} | END");
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    if argv.len() != 4 {
        eprintln!("usage: verify_breakdown <level 1|3|5> <keys> <signatures per key> <runs>");
        std::process::exit(2);
    }
    let n = |i: usize| -> usize { argv[i].parse().expect("a number") };
    let (keys, sigs, runs) = (n(1), n(2), n(3));
    eprintln!("{}", timer::prefer_performance_core());
    const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
    const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
    const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;
    match argv[0].as_str() {
        "1" => run::<P324_3, N1>("I", &level1(), keys, sigs, runs),
        "3" => run::<P500_27, N3>("III", &level3(), keys, sigs, runs),
        "5" => run::<P664_17, N5>("V", &level5(), keys, sigs, runs),
        l => panic!("unknown level {l} (1, 3 or 5)"),
    }
}
