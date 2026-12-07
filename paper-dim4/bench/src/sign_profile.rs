//! Where signing time goes, stage by stage (SECENG-2852; feature
//! `instrument`, never part of a timing session):
//!
//!     sign_profile --level 1|3|5 [--signs n] [--dim2 n] [--reference] --out <dir>
//!
//! * `compact-<level>.csv`: `n` compact signatures on the stream of
//!   `paper`'s signing block at that level (the same key, messages and
//!   randomness, so the same signatures and the same sample counts). Per
//!   signature: the whole call, the good-degree loop's counts, and for each
//!   slot of `sqisign_rs::profile` how many times the stage ran and the
//!   timer units spent in it.
//! * `dim2-<level>.csv`: the same for `n` dimension-2 signatures on the
//!   stream of `paper`'s dimension-2 block.
//! * `summary-<level>.txt`: totals, the cost of a rejected sample by stage,
//!   and the fixed cost by stage of both signers.
//!
//! With `--reference` the compact signatures go through the good-degree
//! loop as it was before SECENG-2852 (`compact_sign_stats_reference`: the
//! response lattice reduced for every sample).
//!
//! The timer brackets cost about 30 cycles each, so a slot that runs once
//! per sample carries that much overhead per run; the summary prints the
//! run counts next to the totals.

use std::fmt::Write as _;
use std::fs::{self, File};
use std::io::Write;
use std::path::{Path, PathBuf};

use rand::rngs::StdRng;
use rand::SeedableRng;
use sqisign_rs::compact::{
    compact_keygen, compact_sign_stats, compact_sign_stats_reference, compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::profile::{self, Slot, SLOTS, SLOT_NAMES};
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::hd::HdLevel;
use sqisign_verify::{P324_3, P500_27, P664_17};

#[allow(dead_code)]
mod timer;
use timer::Timer;

#[cfg(target_arch = "x86_64")]
type Clock = timer::TscTimer;
#[cfg(not(target_arch = "x86_64"))]
type Clock = timer::WallTimer;

fn clock() -> u64 {
    Clock::counter()
}

/// One signature's record.
struct Row {
    total: u64,
    samples: u32,
    tests: u32,
    restarts: u32,
    slots: [Slot; SLOTS],
}

fn write_rows(path: &Path, header: &str, rows: &[Row]) {
    let mut f = File::create(path).unwrap();
    writeln!(f, "# {header}; timer: {}", Clock::NAME).unwrap();
    for (k, n) in SLOT_NAMES.iter().enumerate() {
        writeln!(f, "# slot{k} = {n}").unwrap();
    }
    let cols: Vec<String> = (0..SLOTS)
        .map(|k| format!("slot{k}_runs,slot{k}_units"))
        .collect();
    writeln!(
        f,
        "signature,total,samples,tests,restarts,{}",
        cols.join(",")
    )
    .unwrap();
    for (i, r) in rows.iter().enumerate() {
        let cells: Vec<String> = r
            .slots
            .iter()
            .map(|s| format!("{},{}", s.count, s.units))
            .collect();
        writeln!(
            f,
            "{i},{},{},{},{},{}",
            r.total,
            r.samples,
            r.tests,
            r.restarts,
            cells.join(",")
        )
        .unwrap();
    }
}

fn compact<L: HdLevel, const N: usize>(
    level: &str,
    params: &Params<N>,
    signs: u64,
    reference: bool,
) -> Vec<Row> {
    let mut r = ShakeRng::new(format!("paper session {level} sign").as_bytes(), b"sgn");
    let (pk, sk) = compact_keygen::<L, N>(params, &mut r).unwrap();
    let mut sig = vec![0u8; compact_signature_bytes::<L>()];
    let mut rows = Vec::new();
    for i in 0..signs {
        profile::take();
        let c0 = clock();
        let msg = i.to_le_bytes();
        let (_, s) = if reference {
            compact_sign_stats_reference::<L, N>(params, &pk, &sk, &msg, &mut r, &mut sig, 4096)
        } else {
            compact_sign_stats::<L, N>(params, &pk, &sk, &msg, &mut r, &mut sig)
        }
        .unwrap();
        let total = clock() - c0;
        rows.push(Row {
            total,
            samples: s.response_samples,
            tests: s.primality_tests,
            restarts: s.restarts,
            slots: profile::take(),
        });
    }
    rows
}

fn dim2<L: sqisign_rs::SigningLevel>(level: &str, signs: u64) -> Vec<Row> {
    use sqisign_rs::generate;
    // the stream of `paper`'s dimension-2 block: 52 key generations first
    let mut rng = StdRng::seed_from_u64(0x2026_1114 ^ ((level.len() as u64) << 32));
    for _ in 0..52 {
        generate::<L>(&mut rng);
    }
    let (_pk, sk) = generate::<L>(&mut rng);
    let mut rows = Vec::new();
    for i in 0..signs {
        profile::take();
        let c0 = clock();
        std::hint::black_box(sk.sign(&i.to_le_bytes(), &mut rng).unwrap());
        let total = clock() - c0;
        rows.push(Row {
            total,
            samples: 0,
            tests: 0,
            restarts: 0,
            slots: profile::take(),
        });
    }
    rows
}

fn median(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n == 0 {
        return 0.0;
    }
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// Least squares of `y` on `x`: (slope, intercept).
fn fit(x: &[f64], y: &[f64]) -> (f64, f64) {
    let n = x.len() as f64;
    let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let sxy: f64 = x.iter().zip(y).map(|(a, b)| (a - mx) * (b - my)).sum();
    let sxx: f64 = x.iter().map(|a| (a - mx) * (a - mx)).sum();
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    (slope, my - slope * mx)
}

#[allow(clippy::needless_range_loop)]
fn summary(level: &str, c: &[Row], d: &[Row]) -> String {
    let mut s = String::new();
    let mc = |u: f64| u / 1e6;
    let n = c.len() as f64;
    let sum = |rows: &[Row], k: usize| -> (u64, u64) {
        rows.iter().fold((0, 0), |(a, b), r| {
            (a + r.slots[k].count, b + r.slots[k].units)
        })
    };
    let samples: u64 = c.iter().map(|r| r.samples as u64).sum();
    let tests: u64 = c.iter().map(|r| r.tests as u64).sum();
    let restarts: u64 = c.iter().map(|r| r.restarts as u64).sum();
    let mut totals: Vec<f64> = c.iter().map(|r| r.total as f64).collect();
    let mut per_sig_samples: Vec<f64> = c.iter().map(|r| r.samples as f64).collect();
    let xs = per_sig_samples.clone();
    let (slope, intercept) = fit(&xs, &totals);
    let min = totals.iter().cloned().fold(f64::MAX, f64::min);
    let max = totals.iter().cloned().fold(0.0, f64::max);
    writeln!(
        s,
        "level {level}, compact signer, {} signatures, timer units: {}",
        c.len(),
        Clock::NAME
    )
    .unwrap();
    writeln!(
        s,
        "signing: median {:.2}, mean {:.2}, min {:.2}, max {:.2} megacycles",
        mc(median(&mut totals)),
        mc(c.iter().map(|r| r.total as f64).sum::<f64>() / n),
        mc(min),
        mc(max)
    )
    .unwrap();
    writeln!(
        s,
        "samples per signature: mean {:.2}, median {:.1}; samples {samples}, of which {tests} reached the goodness test ({:.2} percent); restarts {restarts}",
        samples as f64 / n,
        median(&mut per_sig_samples),
        100.0 * tests as f64 / samples as f64
    )
    .unwrap();
    writeln!(
        s,
        "least squares of the signing time on the sample count: {:.4} megacycles per sample, {:.2} megacycles at zero samples",
        mc(slope),
        mc(intercept)
    )
    .unwrap();
    let loop_total = sum(c, profile::HD_LOOP).1 as f64;
    writeln!(
        s,
        "the good-degree loop as a whole: {:.4} megacycles per sample ({:.2} per signature)",
        mc(loop_total / samples as f64),
        mc(loop_total / n)
    )
    .unwrap();
    writeln!(s, "\nthe loop by stage (runs over all signatures, cycles per run, megacycles per sample, share of the loop):").unwrap();
    for k in profile::LOOP_GRAM..=profile::LOOP_NORM_EQUATION {
        let (runs, units) = sum(c, k);
        if runs == 0 {
            writeln!(s, "  {:>9} runs  {}", 0, SLOT_NAMES[k]).unwrap();
            continue;
        }
        writeln!(
            s,
            "  {runs:>9} runs  {:>12.0} cycles per run  {:>8.5} Mc per sample  {:>6.2} %  {}",
            units as f64 / runs as f64,
            mc(units as f64 / samples as f64),
            100.0 * units as f64 / loop_total,
            SLOT_NAMES[k]
        )
        .unwrap();
    }
    writeln!(
        s,
        "\nthe compact signer by stage (megacycles per signature, median and mean):"
    )
    .unwrap();
    for k in profile::HD_COMMIT_IDEAL..=profile::HD_RESPONSE {
        let mut v: Vec<f64> = c.iter().map(|r| r.slots[k].units as f64).collect();
        let mean = v.iter().sum::<f64>() / n;
        writeln!(
            s,
            "  {:>8.2} {:>8.2}  {}",
            mc(median(&mut v)),
            mc(mean),
            SLOT_NAMES[k]
        )
        .unwrap();
    }
    if !d.is_empty() {
        let nd = d.len() as f64;
        let mut totals: Vec<f64> = d.iter().map(|r| r.total as f64).collect();
        writeln!(
            s,
            "\nlevel {level}, dimension-2 signer, {} signatures: median {:.2}, mean {:.2} megacycles",
            d.len(),
            mc(median(&mut totals)),
            mc(d.iter().map(|r| r.total as f64).sum::<f64>() / nd)
        )
        .unwrap();
        writeln!(
            s,
            "the dimension-2 signer by stage (megacycles per signature, median and mean):"
        )
        .unwrap();
        for k in profile::D2_COMMIT..=profile::D2_REST {
            let mut v: Vec<f64> = d.iter().map(|r| r.slots[k].units as f64).collect();
            let mean = v.iter().sum::<f64>() / nd;
            writeln!(
                s,
                "  {:>8.2} {:>8.2}  {}",
                mc(median(&mut v)),
                mc(mean),
                SLOT_NAMES[k]
            )
            .unwrap();
        }
    }
    s
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let (mut out, mut level, mut signs, mut d2) = (PathBuf::from("."), 1u32, 100u64, 0u64);
    let mut reference = false;
    let mut i = 0;
    while i < argv.len() {
        let value = || argv.get(i + 1).expect("a value").clone();
        match argv[i].as_str() {
            "--out" => out = PathBuf::from(value()),
            "--level" => level = value().parse().expect("--level 1|3|5"),
            "--signs" => signs = value().parse().expect("--signs <n>"),
            "--dim2" => d2 = value().parse().expect("--dim2 <n>"),
            "--reference" => {
                reference = true;
                i += 1;
                continue;
            }
            s => panic!("unknown argument {s}"),
        }
        i += 2;
    }
    fs::create_dir_all(&out).unwrap();
    eprintln!("{}", timer::prefer_performance_core());
    profile::set_clock(clock);
    const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
    const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
    const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;
    let (roman, c, d) = match level {
        1 => (
            "I",
            compact::<P324_3, N1>("I", &level1(), signs, reference),
            dim2::<sqisign_rs::Level1>("I", d2),
        ),
        3 => (
            "III",
            compact::<P500_27, N3>("III", &level3(), signs, reference),
            dim2::<sqisign_rs::Level3>("III", d2),
        ),
        5 => (
            "V",
            compact::<P664_17, N5>("V", &level5(), signs, reference),
            dim2::<sqisign_rs::Level5>("V", d2),
        ),
        l => panic!("level {l}: 1, 3 or 5"),
    };
    write_rows(
        &out.join(format!("compact-{roman}.csv")),
        &format!(
            "compact | {roman} | sign{}, the stream of paper's signing block, {signs} signatures, per stage",
            if reference { " with the loop before SECENG-2852" } else { "" }
        ),
        &c,
    );
    if !d.is_empty() {
        write_rows(
            &out.join(format!("dim2-{roman}.csv")),
            &format!("dimension 2 | {roman} | sign, the stream of paper's dimension-2 block, {d2} signatures, per stage"),
            &d,
        );
    }
    let text = summary(roman, &c, &d);
    print!("{text}");
    fs::write(out.join(format!("summary-{roman}.txt")), text).unwrap();
}
