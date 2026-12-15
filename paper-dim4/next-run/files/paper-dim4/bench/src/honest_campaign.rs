//! Honest signatures in bulk: the compact signer as it is, and every
//! signature through the verifiers. A completeness measurement, never part
//! of a timing session.
//!
//!   honest_campaign <level> <signatures> <threads> [out-dir]
//!   honest_campaign <level> replay <key> <message>
//!
//! `level` is 1, 3 or 5. The signatures are spread evenly over 1000 keys.
//! Everything is seeded: key `k` of a level comes from the stream
//! `SHAKE256("honest campaign" || "key <level> <k>")`, and signature `j` of
//! that key signs the message `honest campaign level <level> key <k>
//! message <j>` with the stream `SHAKE256("honest campaign" || "sign
//! <level> <k> <j>")`. `replay` makes one signature again from these three
//! numbers and prints it with the verdicts.
//!
//! Each signature goes through
//!   - `compact`: the verifier of the compact format with two kernel
//!     points, one half-chain, the lighter computations and no primality
//!     test (`AGGRESSIVE_OPTIONS`), which is the one the paper times;
//!   - `aggressive-strict` and `aggressive-fast`: the 128-byte form of the
//!     same signature (195 and 257 bytes at levels III and V) with its
//!     strict and its fast verifier.
//!
//! One signature in a hundred (`(k + j) % 100 == 0`), and every signature
//! that one of the three rejects, also goes through
//!   - `four-point`: the verifier with four kernel points, two half-chains
//!     and the primality test (`HdVerifyOptions::default()`).
//!
//! The run appends a line to `<out-dir>/level<level>.log` every 10 000
//! signatures and writes `<out-dir>/SUMMARY-level<level>.txt` at the end.
//! A signature that a verifier rejects is saved under
//! `<out-dir>/rejected-level<level>/`; after ten of them the run stops.
use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign_stats,
    compact_signature_bytes, CompactPublicKey, CompactSecretKey, CompactSignStats,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::hd::{
    aggressive_verify_bytes, aggressive_verify_strict_bytes, aggressive_wire_bytes,
    compact_to_aggressive_bytes, hd_verify_bytes, hd_verify_bytes_with, norm_equation_2f_minus_q,
    parse_signature, HdLevel, HdReject, AGGRESSIVE_OPTIONS, U6,
};
use sqisign_verify::{P324_3, P500_27, P664_17};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs::{self, OpenOptions};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Mutex;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

const KEYS: u64 = 1000;
const PROGRESS_EVERY: u64 = 10_000;
const STOP_AFTER_REJECTED: u64 = 10;
const SEED: &[u8] = b"honest campaign";
const VERIFIERS: [&str; 4] = [
    "compact",
    "aggressive-strict",
    "aggressive-fast",
    "four-point",
];

fn word<T>(r: &Result<T, HdReject>) -> String {
    match r {
        Ok(_) => "accepted".into(),
        Err(e) => format!("{e:?}"),
    }
}

fn hex(b: &[u8]) -> String {
    b.iter().fold(String::new(), |mut s, x| {
        write!(s, "{x:02x}").unwrap();
        s
    })
}

/// `YYYY-MM-DD HH:MM:SS UTC` of the system clock.
fn utc_now() -> String {
    let t = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0);
    let (days, s) = ((t / 86_400) as i64, t % 86_400);
    // civil date from days since 1970-01-01
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + (m <= 2) as i64;
    format!(
        "{y:04}-{m:02}-{d:02} {:02}:{:02}:{:02} UTC",
        s / 3600,
        s % 3600 / 60,
        s % 60
    )
}

fn message(level: u32, k: u64, j: u64) -> Vec<u8> {
    format!("honest campaign level {level} key {k} message {j}").into_bytes()
}

type Key<L, const N: usize> = (CompactPublicKey<L>, CompactSecretKey<L, N>, Vec<u8>);

fn key<L: HdLevel, const N: usize>(params: &Params<N>, level: u32, k: u64) -> Option<Key<L, N>> {
    let mut rng = ShakeRng::new(SEED, format!("key {level} {k}").as_bytes());
    let (pk, sk) = compact_keygen::<L, N>(params, &mut rng)?;
    let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
    compact_public_key_to_bytes(&pk, &mut pkb)?;
    Some((pk, sk, pkb))
}

/// One signature and its verdicts.
struct One {
    /// The signature, or the signer's error.
    sig: Result<(Vec<u8>, CompactSignStats), String>,
    /// The aggressive form, or why there is none.
    agg: Result<Vec<u8>, String>,
    /// The verdict of each verifier of [`VERIFIERS`] that ran.
    verdicts: Vec<(&'static str, String)>,
}

impl One {
    fn rejected(&self) -> bool {
        self.sig.is_ok() && (self.agg.is_err() || self.verdicts.iter().any(|v| v.1 != "accepted"))
    }
    fn disagreement(&self) -> bool {
        let acc = self.verdicts.iter().filter(|v| v.1 == "accepted").count();
        acc != 0 && acc != self.verdicts.len()
    }
}

fn one<L: HdLevel, const N: usize>(
    params: &Params<N>,
    key: &Key<L, N>,
    level: u32,
    k: u64,
    j: u64,
) -> One {
    let (pk, sk, pkb) = key;
    let msg = message(level, k, j);
    let mut rng = ShakeRng::new(SEED, format!("sign {level} {k} {j}").as_bytes());
    let mut sig = vec![0u8; compact_signature_bytes::<L>()];
    let stats = match compact_sign_stats::<L, N>(params, pk, sk, &msg, &mut rng, &mut sig) {
        Err(e) => {
            return One {
                sig: Err(format!("{e:?}")),
                agg: Err("not signed".into()),
                verdicts: Vec::new(),
            }
        }
        Ok((n, stats)) => {
            sig.truncate(n);
            stats
        }
    };
    let mut verdicts = vec![(
        VERIFIERS[0],
        word(&hd_verify_bytes_with::<L>(&sig, pkb, &msg, &AGGRESSIVE_OPTIONS).0),
    )];
    let mut agg = vec![0u8; aggressive_wire_bytes::<L>()];
    let agg = match compact_to_aggressive_bytes::<L>(&sig, &mut agg) {
        Err(e) => Err(format!("{e:?}")),
        Ok(n) => {
            agg.truncate(n);
            verdicts.push((
                VERIFIERS[1],
                word(&aggressive_verify_strict_bytes::<L>(&agg, pkb, &msg)),
            ));
            verdicts.push((
                VERIFIERS[2],
                word(&aggressive_verify_bytes::<L>(&agg, pkb, &msg)),
            ));
            Ok(agg)
        }
    };
    if (k + j) % 100 == 0 || agg.is_err() || verdicts.iter().any(|v| v.1 != "accepted") {
        verdicts.push((VERIFIERS[3], word(&hd_verify_bytes::<L>(&sig, pkb, &msg))));
    }
    One {
        sig: Ok((sig, stats)),
        agg,
        verdicts,
    }
}

fn describe<L: HdLevel>(level: u32, k: u64, j: u64, pkb: &[u8], o: &One) -> String {
    let mut s = String::new();
    writeln!(s, "level {level}, key {k}, message {j}").unwrap();
    writeln!(
        s,
        "message: {}",
        String::from_utf8_lossy(&message(level, k, j))
    )
    .unwrap();
    writeln!(s, "public key: {}", hex(pkb)).unwrap();
    match &o.sig {
        Err(e) => writeln!(s, "the signer returned the error {e}").unwrap(),
        Ok((sig, st)) => {
            writeln!(s, "compact signature: {}", hex(sig)).unwrap();
            writeln!(
                s,
                "signer: {} response samples, {} commitments given up",
                st.response_samples, st.restarts
            )
            .unwrap();
            // the degree of the response and the two squares the verifier uses
            if let Ok(p) = parse_signature::<L>(sig) {
                let h = |u: &U6| {
                    u.0.iter().rev().fold(String::new(), |mut t, l| {
                        write!(t, "{l:016x}").unwrap();
                        t
                    })
                };
                writeln!(
                    s,
                    "q ({} bits, e = {}): 0x{}",
                    p.q.bits(),
                    L::E_EMBED,
                    h(&p.q)
                )
                .unwrap();
                if let Some((a1, a2)) = norm_equation_2f_minus_q(L::E_EMBED, &p.q) {
                    writeln!(s, "a1: 0x{}", h(&a1)).unwrap();
                    writeln!(s, "a2: 0x{}", h(&a2)).unwrap();
                    writeln!(s, "v2(a2): {}", a2.trailing_zeros()).unwrap();
                }
            }
        }
    }
    match &o.agg {
        Err(e) => writeln!(s, "aggressive form: none ({e})").unwrap(),
        Ok(a) => writeln!(s, "aggressive signature: {}", hex(a)).unwrap(),
    }
    for (name, v) in &o.verdicts {
        writeln!(s, "verifier {name}: {v}").unwrap();
    }
    writeln!(s, "again: honest_campaign {level} replay {k} {j}").unwrap();
    s
}

#[derive(Default)]
struct Tally {
    signatures: u64,
    sign_errors: BTreeMap<String, u64>,
    key_failures: u64,
    keys: u64,
    given_up: u64,
    given_up_no_basis: u64,
    with_given_up: u64,
    samples: u64,
    max_samples: u32,
    runs: BTreeMap<&'static str, u64>,
    rejections: BTreeMap<(&'static str, String), u64>,
    no_aggressive: BTreeMap<String, u64>,
    rejected: u64,
    disagreements: u64,
    keygen_seconds: f64,
}

impl Tally {
    fn sign_calls(&self) -> u64 {
        self.signatures + self.sign_errors.values().sum::<u64>()
    }
    fn add(&mut self, o: &One) {
        match &o.sig {
            Err(e) => *self.sign_errors.entry(e.clone()).or_insert(0) += 1,
            Ok((_, st)) => {
                self.signatures += 1;
                self.given_up += st.restarts as u64;
                self.given_up_no_basis += st.restarts_no_basis as u64;
                self.with_given_up += (st.restarts > 0) as u64;
                self.samples += st.response_samples as u64;
                self.max_samples = self.max_samples.max(st.response_samples);
                if let Err(e) = &o.agg {
                    *self.no_aggressive.entry(e.clone()).or_insert(0) += 1;
                }
                for (name, v) in &o.verdicts {
                    *self.runs.entry(name).or_insert(0) += 1;
                    if v != "accepted" {
                        *self.rejections.entry((name, v.clone())).or_insert(0) += 1;
                    }
                }
                self.rejected += o.rejected() as u64;
                self.disagreements += o.disagreement() as u64;
            }
        }
    }
    fn rejections_of(&self, name: &str) -> u64 {
        self.rejections
            .iter()
            .filter(|((n, _), _)| *n == name)
            .map(|(_, c)| *c)
            .sum()
    }
    fn line(&self, elapsed: f64) -> String {
        format!(
            "{} signatures {} sign-errors {} given-up {} rejected {} disagreements {} elapsed {:.0} s, {:.1} signatures/s",
            utc_now(),
            self.signatures,
            self.sign_errors.values().sum::<u64>(),
            self.given_up,
            self.rejected,
            self.disagreements,
            elapsed,
            self.signatures as f64 / elapsed.max(1e-9),
        )
    }
}

fn level_name(level: u32) -> &'static str {
    match level {
        1 => "I",
        3 => "III",
        _ => "V",
    }
}

#[allow(clippy::too_many_arguments)]
fn summary(
    t: &Tally,
    level: u32,
    asked: u64,
    threads: usize,
    started: &str,
    elapsed: f64,
    stopped_early: bool,
) -> String {
    let mut s = String::new();
    let w = &mut s;
    writeln!(
        w,
        "honest_campaign, level {}: {asked} signatures asked over {KEYS} keys, {threads} threads",
        level_name(level)
    )
    .unwrap();
    writeln!(
        w,
        "commit: {}",
        std::env::var("CAMPAIGN_COMMIT").unwrap_or_else(|_| "not given".into())
    )
    .unwrap();
    writeln!(w, "started {started}, finished {}", utc_now()).unwrap();
    writeln!(
        w,
        "elapsed {elapsed:.0} s; key generation {:.0} thread-seconds; {:.1} signatures per second over the whole run",
        t.keygen_seconds,
        t.signatures as f64 / elapsed.max(1e-9)
    )
    .unwrap();
    if stopped_early {
        writeln!(
            w,
            "STOPPED EARLY: {STOP_AFTER_REJECTED} rejected signatures were saved"
        )
        .unwrap();
    }
    writeln!(
        w,
        "keys: {} generated, {} failures of key generation",
        t.keys, t.key_failures
    )
    .unwrap();
    writeln!(w, "sign calls: {}", t.sign_calls()).unwrap();
    writeln!(w, "signatures: {}", t.signatures).unwrap();
    writeln!(
        w,
        "sign calls that returned an error: {}",
        t.sign_errors.values().sum::<u64>()
    )
    .unwrap();
    for (e, n) in &t.sign_errors {
        writeln!(w, "  {e}: {n}").unwrap();
    }
    writeln!(
        w,
        "commitments given up: {} (in {} signatures), of which {} for a curve with no hinted basis and {} for an exhausted search",
        t.given_up,
        t.with_given_up,
        t.given_up_no_basis,
        t.given_up - t.given_up_no_basis
    )
    .unwrap();
    writeln!(
        w,
        "response samples per signature: mean {:.1}, max {}",
        t.samples as f64 / (t.signatures.max(1)) as f64,
        t.max_samples
    )
    .unwrap();
    writeln!(
        w,
        "verifiers: compact = compact format, two kernel points with the check at the gluing, one half-chain, lighter computations, no primality test; aggressive-strict and aggressive-fast = the aggressive form of the same signature; four-point = compact format, four kernel points, two half-chains, primality test, on one signature in a hundred and on every rejected one"
    )
    .unwrap();
    for name in VERIFIERS {
        writeln!(
            w,
            "  {name}: {} runs, {} rejections",
            t.runs.get(name).copied().unwrap_or(0),
            t.rejections_of(name)
        )
        .unwrap();
        for ((n, why), c) in &t.rejections {
            if *n == name {
                writeln!(w, "    {why}: {c}").unwrap();
            }
        }
    }
    writeln!(
        w,
        "signatures with no aggressive form: {}",
        t.no_aggressive.values().sum::<u64>()
    )
    .unwrap();
    for (e, n) in &t.no_aggressive {
        writeln!(w, "  {e}: {n}").unwrap();
    }
    writeln!(
        w,
        "signatures rejected by at least one verifier: {}",
        t.rejected
    )
    .unwrap();
    writeln!(w, "disagreements between verifiers: {}", t.disagreements).unwrap();
    if t.rejected == 0 && t.signatures > 0 {
        writeln!(
            w,
            "no rejection in {} signatures: the rejection rate is below 3 / {} = {:.2e} with 95 percent confidence. This is a measurement, not a proof.",
            t.signatures,
            t.signatures,
            3.0 / t.signatures as f64
        )
        .unwrap();
    }
    s
}

fn campaign<L: HdLevel, const N: usize>(
    params: fn() -> Params<N>,
    level: u32,
    asked: u64,
    threads: usize,
    out: &Path,
) -> bool {
    fs::create_dir_all(out).expect("the output directory");
    let rejected_dir = out.join(format!("rejected-level{level}"));
    let log_path = out.join(format!("level{level}.log"));
    let started = utc_now();
    let t0 = Instant::now();
    let tally = Mutex::new(Tally::default());
    let next = AtomicU64::new(0);
    let stop = AtomicBool::new(false);
    let log = |line: &str| {
        let mut f = OpenOptions::new()
            .create(true)
            .append(true)
            .open(&log_path)
            .expect("the log");
        writeln!(f, "{line}").expect("the log");
    };
    log(&format!(
        "{started} start: level {}, {asked} signatures, {KEYS} keys, {threads} threads",
        level_name(level)
    ));
    std::thread::scope(|scope| {
        for _ in 0..threads {
            std::thread::Builder::new()
                .stack_size(256 << 20)
                .spawn_scoped(scope, || {
                    let params = params();
                    loop {
                        let k = next.fetch_add(1, Ordering::Relaxed);
                        if k >= KEYS || stop.load(Ordering::Relaxed) {
                            break;
                        }
                        let n = asked / KEYS + (k < asked % KEYS) as u64;
                        if n == 0 {
                            continue;
                        }
                        let tk = Instant::now();
                        let key = key::<L, N>(&params, level, k);
                        let dt = tk.elapsed().as_secs_f64();
                        {
                            let mut t = tally.lock().unwrap();
                            t.keygen_seconds += dt;
                            match key {
                                Some(_) => t.keys += 1,
                                None => t.key_failures += 1,
                            }
                        }
                        let Some(key) = key else { continue };
                        for j in 0..n {
                            if stop.load(Ordering::Relaxed) {
                                break;
                            }
                            let o = one::<L, N>(&params, &key, level, k, j);
                            let mut t = tally.lock().unwrap();
                            t.add(&o);
                            if o.rejected() {
                                fs::create_dir_all(&rejected_dir).expect("the directory");
                                fs::write(
                                    rejected_dir.join(format!("key{k}-message{j}.txt")),
                                    describe::<L>(level, k, j, &key.2, &o),
                                )
                                .expect("a rejected signature");
                                if t.rejected >= STOP_AFTER_REJECTED {
                                    stop.store(true, Ordering::Relaxed);
                                }
                            }
                            if o.sig.is_ok() && t.signatures % PROGRESS_EVERY == 0 {
                                log(&t.line(t0.elapsed().as_secs_f64()));
                            }
                        }
                    }
                })
                .expect("a thread");
        }
    });
    let t = tally.into_inner().unwrap();
    let elapsed = t0.elapsed().as_secs_f64();
    let stopped_early = stop.load(Ordering::Relaxed);
    let text = summary(&t, level, asked, threads, &started, elapsed, stopped_early);
    log(&format!("{} end", t.line(elapsed)));
    fs::write(out.join(format!("SUMMARY-level{level}.txt")), &text).expect("the summary");
    print!("{text}");
    t.rejected == 0
}

fn replay<L: HdLevel, const N: usize>(params: fn() -> Params<N>, level: u32, k: u64, j: u64) {
    let params = params();
    let key = key::<L, N>(&params, level, k).expect("key generation");
    let mut o = one::<L, N>(&params, &key, level, k, j);
    // every verifier, whatever the selection of the campaign
    if let (Ok((sig, _)), false) = (&o.sig, o.verdicts.iter().any(|v| v.0 == VERIFIERS[3])) {
        let v = word(&hd_verify_bytes::<L>(sig, &key.2, &message(level, k, j)));
        o.verdicts.push((VERIFIERS[3], v));
    }
    print!("{}", describe::<L>(level, k, j, &key.2, &o));
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let usage = "honest_campaign <level> <signatures> <threads> [out-dir] | honest_campaign <level> replay <key> <message>";
    if a.len() < 4 {
        panic!("{usage}");
    }
    let level: u32 = a[1].parse().expect(usage);
    if a[2] == "replay" {
        let (k, j): (u64, u64) = (a[3].parse().expect(usage), a[4].parse().expect(usage));
        match level {
            1 => replay::<P324_3, { sqisign_rs::precomp::p324_3::IBZ_NLIMBS }>(level1, 1, k, j),
            3 => replay::<P500_27, { sqisign_rs::precomp::p500_27::IBZ_NLIMBS }>(level3, 3, k, j),
            5 => replay::<P664_17, { sqisign_rs::precomp::p664_17::IBZ_NLIMBS }>(level5, 5, k, j),
            _ => panic!("level 1, 3 or 5"),
        }
        return;
    }
    let asked: u64 = a[2].parse().expect(usage);
    let threads: usize = a[3].parse().expect(usage);
    let out = PathBuf::from(a.get(4).cloned().unwrap_or_else(|| ".".into()));
    let clean = match level {
        1 => campaign::<P324_3, { sqisign_rs::precomp::p324_3::IBZ_NLIMBS }>(
            level1, 1, asked, threads, &out,
        ),
        3 => campaign::<P500_27, { sqisign_rs::precomp::p500_27::IBZ_NLIMBS }>(
            level3, 3, asked, threads, &out,
        ),
        5 => campaign::<P664_17, { sqisign_rs::precomp::p664_17::IBZ_NLIMBS }>(
            level5, 5, asked, threads, &out,
        ),
        _ => panic!("level 1, 3 or 5"),
    };
    // 2: an honest signature was rejected
    if !clean {
        std::process::exit(2);
    }
}
