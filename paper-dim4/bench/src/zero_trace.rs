//! All-zero vectors in the compact verifier under tampering (feature
//! `instrument`; never part of a timing session):
//!
//!     zero_trace --level 1|3|5 --sigs <n> --random <n> --out <file>
//!
//! For `n` signatures of one key at the level, every tampered input of the
//! classes below is given to the verifier in its three modes (four points,
//! two points with the check at the gluing, two points without). For each
//! class the record has the verdicts, the number of runs in which some
//! vector of `sqisign_verify::hd::zero_trace::SITES` was all zero, the
//! totals per site, and every accepted input. The classes `top-bit` (with
//! or without the third scalar) and `negation` are the two malleabilities
//! the paper states; an acceptance in any other class is reported as
//! UNEXPECTED and the exit status is 2.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;

use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::hd::self_contained::hd_verify_without_hint_check;
use sqisign_verify::hd::zero_trace::{reset, snapshot, SITES};
use sqisign_verify::hd::{
    challenge_limbs, hd_verify_parsed_with, HdLevel, HdReject, HdSignature, HdVerifyOptions,
    KernelPoints, ParsedPublicKey, ParsedSignature,
};
use sqisign_verify::{P324_3, P500_27, P664_17};

mod tamper;
use tamper::{tampered_inputs, Sink};

const MODES: [(KernelPoints, &str); 3] = [
    (KernelPoints::Four, "four"),
    (KernelPoints::TwoWithImageCheck, "two+check"),
    (KernelPoints::TwoWithoutImageCheck, "two"),
];

/// The sites that are not an all-zero vector: counted apart.
const NOT_ZERO_VECTOR: [usize; 4] = [
    sqisign_verify::hd::zero_trace::XEQ_LEFT_Z0,
    sqisign_verify::hd::zero_trace::XEQ_RIGHT_Z0,
    sqisign_verify::hd::zero_trace::IMAGE_C3_NOT_ID,
    sqisign_verify::hd::zero_trace::D2_DUAL_NOT_PRODUCT,
];

#[derive(Default)]
struct Class {
    inputs: u64,
    runs: u64,
    verdicts: BTreeMap<String, u64>,
    accepted: u64,
    runs_with_zero: u64,
    accepted_with_zero: u64,
    site_hits: Vec<u64>,
    site_visits: Vec<u64>,
    accepted_list: Vec<String>,
}

struct Tally {
    classes: BTreeMap<&'static str, Class>,
    order: Vec<&'static str>,
}

impl Tally {
    fn class(&mut self, name: &'static str) -> &mut Class {
        if !self.classes.contains_key(name) {
            self.order.push(name);
            self.classes.insert(
                name,
                Class {
                    site_hits: vec![0; SITES.len()],
                    site_visits: vec![0; SITES.len()],
                    ..Class::default()
                },
            );
        }
        self.classes.get_mut(name).unwrap()
    }
}

impl<L: HdLevel> Sink<L> for Tally {
    /// One tampered input, in the three modes.
    fn input(
        &mut self,
        class: &'static str,
        what: &str,
        sig: &ParsedSignature<L>,
        pk: &ParsedPublicKey<L>,
        msg: &[u8],
        hint_check: bool,
    ) {
        self.class(class).inputs += 1;
        for (mode, mode_name) in MODES {
            let opts = HdVerifyOptions {
                kernel_points: mode,
                ..Default::default()
            };
            reset();
            let verdict = if hint_check {
                hd_verify_parsed_with::<L>(sig, pk, msg, &opts).0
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
                        &opts,
                    ),
                }
            };
            assert!(class != "honest" || verdict.is_ok(), "{what} rejected");
            let snap = snapshot();
            let c = self.class(class);
            c.runs += 1;
            let mut zero = false;
            for (i, (visits, hits)) in snap.iter().enumerate() {
                c.site_visits[i] += visits;
                c.site_hits[i] += hits;
                if *hits > 0 && !NOT_ZERO_VECTOR.contains(&i) {
                    zero = true;
                }
            }
            c.runs_with_zero += zero as u64;
            let key = match verdict {
                Ok(()) => "ACCEPTED".to_string(),
                Err(e) => format!("{e:?}"),
            };
            *c.verdicts.entry(key).or_insert(0) += 1;
            if verdict.is_ok() {
                c.accepted += 1;
                c.accepted_with_zero += zero as u64;
                c.accepted_list
                    .push(format!("{what} [{mode_name}] zero vector: {zero}"));
            }
        }
    }

    fn undecodable(&mut self, class: &'static str) {
        let c = self.class(class);
        c.inputs += 1;
        c.runs += 1;
        *c.verdicts.entry("MalformedInput".into()).or_insert(0) += 1;
    }
}

fn run<L: HdLevel, const N: usize>(
    params: &Params<N>,
    label: &[u8],
    sigs: usize,
    random: usize,
) -> Tally {
    let mut t = Tally {
        classes: BTreeMap::new(),
        order: Vec::new(),
    };
    tampered_inputs::<L, N, _>(params, label, sigs, random, &|_| true, &mut t);
    t
}

fn report(t: &Tally, level: u32, sigs: usize) -> (String, u64) {
    let mut s = String::new();
    let mut unexpected = 0;
    writeln!(s, "level {level}: {sigs} signatures of one key; each tampered input in the three verifier modes (a run is one input in one mode; an input the decoder rejects is one run)").unwrap();
    for name in &t.order {
        let c = &t.classes[name];
        writeln!(s, "\n[{name}]").unwrap();
        writeln!(
            s,
            "  inputs {}, runs {}, accepted runs {}, runs with an all-zero vector {}, accepted runs with an all-zero vector {}",
            c.inputs, c.runs, c.accepted, c.runs_with_zero, c.accepted_with_zero
        )
        .unwrap();
        let v: Vec<String> = c.verdicts.iter().map(|(k, n)| format!("{k} {n}")).collect();
        writeln!(s, "  verdicts: {}", v.join(", ")).unwrap();
        for (i, site) in SITES.iter().enumerate() {
            if c.site_hits[i] > 0 {
                writeln!(
                    s,
                    "  site hit: {site}: {} of {} visits",
                    c.site_hits[i], c.site_visits[i]
                )
                .unwrap();
            }
        }
        let expected = matches!(
            *name,
            "honest" | "top-bit" | "top-bit, with the third scalar" | "negation"
        );
        if c.accepted > 0 && !expected {
            unexpected += c.accepted;
            writeln!(s, "  UNEXPECTED ACCEPTANCE").unwrap();
        }
        if *name != "honest" {
            for a in &c.accepted_list {
                writeln!(s, "  accepted: {a}").unwrap();
            }
        }
    }
    let total = |f: &dyn Fn(&Class) -> u64| -> u64 {
        t.order
            .iter()
            .filter(|n| **n != "honest")
            .map(|n| f(&t.classes[n]))
            .sum()
    };
    writeln!(
        s,
        "\ntotal over the tampered classes: inputs {}, runs {}, accepted runs {} (unexpected {unexpected}), runs with an all-zero vector {}, accepted runs with an all-zero vector {}",
        total(&|c| c.inputs),
        total(&|c| c.runs),
        total(&|c| c.accepted),
        total(&|c| c.runs_with_zero),
        total(&|c| c.accepted_with_zero),
    )
    .unwrap();
    (s, unexpected)
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let (mut level, mut sigs, mut random, mut out) = (1u32, 1usize, 20usize, String::new());
    let mut i = 0;
    while i < argv.len() {
        let v = argv.get(i + 1).cloned().unwrap_or_default();
        match argv[i].as_str() {
            "--level" => level = v.parse().unwrap(),
            "--sigs" => sigs = v.parse().unwrap(),
            "--random" => random = v.parse().unwrap(),
            "--out" => out = v,
            s => panic!("unknown argument {s}"),
        }
        i += 2;
    }
    let t = match level {
        1 => run::<P324_3, { sqisign_rs::precomp::p324_3::IBZ_NLIMBS }>(
            &level1(),
            b"zero trace I",
            sigs,
            random,
        ),
        3 => run::<P500_27, { sqisign_rs::precomp::p500_27::IBZ_NLIMBS }>(
            &level3(),
            b"zero trace III",
            sigs,
            random,
        ),
        5 => run::<P664_17, { sqisign_rs::precomp::p664_17::IBZ_NLIMBS }>(
            &level5(),
            b"zero trace V",
            sigs,
            random,
        ),
        _ => panic!("level 1, 3 or 5"),
    };
    let (text, unexpected) = report(&t, level, sigs);
    print!("{text}");
    if !out.is_empty() {
        fs::write(&out, &text).unwrap();
    }
    if unexpected > 0 {
        std::process::exit(2);
    }
}
