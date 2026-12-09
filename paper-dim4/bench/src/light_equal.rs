//! Three verifiers on the same inputs (feature `instrument`; never part of
//! a timing session): the verifier as first measured, with
//! `HdVerifyOptions::light`, and with `light` and `skip_primality`, all with
//! two kernel points, the check at the gluing and one half-chain.
//!
//!     light_equal --level 1|3|5 --campaign --sigs <n> --random <n> [--only <i>] --out <file>
//!     light_equal --level 1|3|5 --honest <n> --shard <k> --out <file>
//!
//! `--campaign`: the tampered inputs of `tamper.rs` (the session of
//! 2026-11-16; every bit of the signature, the key and the message among
//! them) for `--sigs` signatures of one key, or for the one signature
//! `--only` names, so that the signatures can run as separate processes
//! (the counters of `sqisign_verify::hd::zero_trace` are global). Each
//! input goes to the three verifiers; the record has, per class, the
//! verdicts of the first, every input on which another verifier differs in
//! verdict or in reason, every accepted input, the runs in which a vector
//! of `SITES` was all zero, and the visits of the sites (so that a count of
//! zero is seen to come from counters that ran).
//!
//! `--honest`: `n` fresh signatures of a key of the shard `k`, each
//! verified by the three.
//!
//! The record is tab-separated, one fact a line, for
//! `light_equal_report.py`. Exit status 2 when two verifiers differ on an
//! input or an honest signature is rejected.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign,
    compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::hd::self_contained::hd_verify_without_hint_check;
use sqisign_verify::hd::zero_trace::{reset, snapshot, SITES};
use sqisign_verify::hd::{
    challenge_limbs, hd_verify_bytes_with, hd_verify_parsed_with, HalfChains, HdLevel, HdReject,
    HdSignature, HdVerifyOptions, KernelPoints, ParsedPublicKey, ParsedSignature,
};
use sqisign_verify::{P324_3, P500_27, P664_17};

mod tamper;
use tamper::{tampered_inputs, Sink};

/// The three verifiers, in the order of the record's columns.
const VERIFIERS: [(&str, HdVerifyOptions); 3] = [
    ("published", verifier(false, false)),
    ("light", verifier(true, false)),
    ("light-noprime", verifier(true, true)),
];

const fn verifier(light: bool, skip_primality: bool) -> HdVerifyOptions {
    HdVerifyOptions {
        kernel_points: KernelPoints::TwoWithImageCheck,
        half_chains: HalfChains::One,
        light,
        skip_primality,
    }
}

/// The sites that are not an all-zero vector: counted apart.
const NOT_ZERO_VECTOR: [usize; 4] = [
    sqisign_verify::hd::zero_trace::XEQ_LEFT_Z0,
    sqisign_verify::hd::zero_trace::XEQ_RIGHT_Z0,
    sqisign_verify::hd::zero_trace::IMAGE_C3_NOT_ID,
    sqisign_verify::hd::zero_trace::D2_DUAL_NOT_PRODUCT,
];

fn name(v: &Result<(), HdReject>) -> String {
    match v {
        Ok(()) => "ACCEPTED".to_string(),
        Err(e) => format!("{e:?}"),
    }
}

#[derive(Default)]
struct Class {
    inputs: u64,
    undecodable: u64,
    verdicts: BTreeMap<String, u64>,
    accepted: [u64; 3],
    differs: [u64; 3],
    zero_runs: [u64; 3],
    site_hits: [Vec<u64>; 3],
    site_visits: [Vec<u64>; 3],
    accepted_list: Vec<String>,
    differs_list: Vec<String>,
}

#[derive(Default)]
struct Tally {
    classes: BTreeMap<&'static str, Class>,
    order: Vec<&'static str>,
}

impl Tally {
    fn class(&mut self, name: &'static str) -> &mut Class {
        if !self.classes.contains_key(name) {
            self.order.push(name);
            let sites = || vec![0; SITES.len()];
            self.classes.insert(
                name,
                Class {
                    site_hits: [sites(), sites(), sites()],
                    site_visits: [sites(), sites(), sites()],
                    ..Class::default()
                },
            );
        }
        self.classes.get_mut(name).unwrap()
    }
}

impl<L: HdLevel> Sink<L> for Tally {
    /// One tampered input, to the three verifiers.
    fn input(
        &mut self,
        class: &'static str,
        what: &str,
        sig: &ParsedSignature<L>,
        pk: &ParsedPublicKey<L>,
        msg: &[u8],
        hint_check: bool,
    ) {
        let mut verdicts = Vec::with_capacity(3);
        let mut zeros = [false; 3];
        for (k, (_, opts)) in VERIFIERS.iter().enumerate() {
            reset();
            let verdict = if hint_check {
                hd_verify_parsed_with::<L>(sig, pk, msg, opts).0
            } else {
                match challenge_limbs::<L>(sig, pk, msg) {
                    None => Err(HdReject::BadCurve),
                    Some(chal) => hd_verify_without_hint_check::<L>(
                        &HdSignature {
                            a_pk: pk.a_pk.clone(),
                            a_com: sig.a_com.clone(),
                            hint_pk_p: pk.hint_pk_p,
                            hint_pk_q: pk.hint_pk_q,
                            hint_com_p: sig.hint_com_p,
                            hint_com_q: sig.hint_com_q,
                            chal_limbs: &chal,
                            resp_a: sig.a,
                            resp_b: sig.b,
                            resp_c_or_d: sig.c_or_d,
                            q: sig.q,
                        },
                        opts,
                    ),
                }
            };
            let snap = snapshot();
            let c = self.class(class);
            for (i, (visits, hits)) in snap.iter().enumerate() {
                c.site_visits[k][i] += visits;
                c.site_hits[k][i] += hits;
                if *hits > 0 && !NOT_ZERO_VECTOR.contains(&i) {
                    zeros[k] = true;
                }
            }
            verdicts.push(name(&verdict));
        }
        let c = self.class(class);
        c.inputs += 1;
        *c.verdicts.entry(verdicts[0].clone()).or_insert(0) += 1;
        for k in 0..3 {
            c.accepted[k] += (verdicts[k] == "ACCEPTED") as u64;
            c.zero_runs[k] += zeros[k] as u64;
            if verdicts[k] != verdicts[0] {
                c.differs[k] += 1;
            }
        }
        if verdicts.iter().any(|v| *v != verdicts[0]) {
            c.differs_list.push(format!(
                "{what}\t{}\t{}\t{}",
                verdicts[0], verdicts[1], verdicts[2]
            ));
        }
        if class != "honest" && verdicts.iter().any(|v| v == "ACCEPTED") {
            c.accepted_list.push(format!(
                "{what}\t{}\t{}\t{}",
                verdicts[0], verdicts[1], verdicts[2]
            ));
        }
    }

    fn undecodable(&mut self, class: &'static str) {
        let c = self.class(class);
        c.inputs += 1;
        c.undecodable += 1;
        *c.verdicts.entry("MalformedInput".into()).or_insert(0) += 1;
    }
}

/// The record of a campaign run and whether two verifiers differed.
fn record(t: &Tally, level: u32, shard: &str) -> (String, bool) {
    let mut s = String::new();
    let mut differs = false;
    for class in &t.order {
        let c = &t.classes[class];
        writeln!(
            s,
            "class\t{level}\t{shard}\t{class}\t{}\t{}",
            c.inputs, c.undecodable
        )
        .unwrap();
        for (v, n) in &c.verdicts {
            writeln!(s, "verdict\t{level}\t{shard}\t{class}\t{v}\t{n}").unwrap();
        }
        for (k, (verifier, _)) in VERIFIERS.iter().enumerate() {
            writeln!(
                s,
                "verifier\t{level}\t{shard}\t{class}\t{verifier}\t{}\t{}\t{}\t{}",
                c.accepted[k],
                c.differs[k],
                c.zero_runs[k],
                c.site_visits[k].iter().sum::<u64>()
            )
            .unwrap();
            for (i, site) in SITES.iter().enumerate() {
                if c.site_hits[k][i] > 0 {
                    writeln!(
                        s,
                        "site\t{level}\t{shard}\t{class}\t{verifier}\t{site}\t{}\t{}",
                        c.site_hits[k][i], c.site_visits[k][i]
                    )
                    .unwrap();
                }
            }
        }
        for a in &c.accepted_list {
            writeln!(s, "accepted\t{level}\t{shard}\t{class}\t{a}").unwrap();
        }
        for d in &c.differs_list {
            differs = true;
            writeln!(s, "differs\t{level}\t{shard}\t{class}\t{d}").unwrap();
        }
    }
    (s, differs)
}

fn campaign<L: HdLevel, const N: usize>(
    params: &Params<N>,
    label: &[u8],
    level: u32,
    sigs: usize,
    random: usize,
    only: Option<usize>,
) -> (String, bool) {
    let mut t = Tally::default();
    tampered_inputs::<L, N, _>(
        params,
        label,
        sigs,
        random,
        &|n| only.is_none_or(|o| o == n),
        &mut t,
    );
    let shard = only.map_or("all".to_string(), |o| o.to_string());
    record(&t, level, &shard)
}

/// `count` fresh signatures of the key of the shard, each to the three
/// verifiers from bytes.
fn honest<L: HdLevel, const N: usize>(
    params: &Params<N>,
    level: u32,
    count: usize,
    shard: usize,
) -> (String, bool) {
    let label = format!("light equal honest {level} {shard}");
    let mut rng = ShakeRng::new(label.as_bytes(), b"honest");
    let (pk, sk) = compact_keygen::<L, N>(params, &mut rng).expect("keygen");
    let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
    compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
    let mut ok = [0u64; 3];
    let mut s = String::new();
    for j in 0..count {
        let msg = format!("honest {level} {shard} {j}").into_bytes();
        let mut sig = vec![0u8; compact_signature_bytes::<L>()];
        compact_sign::<L, N>(params, &pk, &sk, &msg, &mut rng, &mut sig).expect("sign");
        for (k, (verifier, opts)) in VERIFIERS.iter().enumerate() {
            let verdict = hd_verify_bytes_with::<L>(&sig, &pkb, &msg, opts).0;
            ok[k] += verdict.is_ok() as u64;
            if verdict.is_err() {
                writeln!(
                    s,
                    "rejected\t{level}\t{shard}\t{j}\t{verifier}\t{}",
                    name(&verdict)
                )
                .unwrap();
            }
        }
    }
    writeln!(
        s,
        "honest\t{level}\t{shard}\t{count}\t{}\t{}\t{}",
        ok[0], ok[1], ok[2]
    )
    .unwrap();
    (s, ok.iter().any(|n| *n != count as u64))
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let (mut level, mut sigs, mut random, mut out) = (1u32, 1usize, 20usize, String::new());
    let (mut only, mut honest_count, mut shard, mut run_campaign) = (None, 0usize, 0usize, false);
    let mut i = 0;
    while i < argv.len() {
        let v = argv.get(i + 1).cloned().unwrap_or_default();
        match argv[i].as_str() {
            "--campaign" => {
                run_campaign = true;
                i += 1;
                continue;
            }
            "--level" => level = v.parse().unwrap(),
            "--sigs" => sigs = v.parse().unwrap(),
            "--random" => random = v.parse().unwrap(),
            "--only" => only = Some(v.parse().unwrap()),
            "--honest" => honest_count = v.parse().unwrap(),
            "--shard" => shard = v.parse().unwrap(),
            "--out" => out = v,
            s => panic!("unknown argument {s}"),
        }
        i += 2;
    }
    const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
    const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
    const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;
    let (text, bad) = match (level, run_campaign) {
        (1, true) => campaign::<P324_3, N1>(&level1(), b"zero trace I", 1, sigs, random, only),
        (3, true) => campaign::<P500_27, N3>(&level3(), b"zero trace III", 3, sigs, random, only),
        (5, true) => campaign::<P664_17, N5>(&level5(), b"zero trace V", 5, sigs, random, only),
        (1, false) => honest::<P324_3, N1>(&level1(), 1, honest_count, shard),
        (3, false) => honest::<P500_27, N3>(&level3(), 3, honest_count, shard),
        (5, false) => honest::<P664_17, N5>(&level5(), 5, honest_count, shard),
        _ => panic!("level 1, 3 or 5"),
    };
    if out.is_empty() {
        print!("{text}");
    } else {
        fs::write(&out, &text).unwrap();
    }
    if bad {
        std::process::exit(2);
    }
}
