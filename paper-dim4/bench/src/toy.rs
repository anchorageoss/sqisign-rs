//! Exhaustive tests of the aggressive verifiers at toy levels (feature
//! `toy`): for one honest transcript, every label and every triple of
//! scalars.
//!
//!   toy <e> check <q> <seeds>            honest transcripts, all verifiers
//!   toy <e> all <q> <seed> [part parts]  every input of the aggressive format
//!   toy <e> compact <q> <seed>           every input of the compact format
//!   toy <e> both <q> <seed> [part parts] one half-chain against two, every input
use sqisign_verify::fp::toy::{Toy10, Toy6, Toy8};
use sqisign_verify::hd::{
    aggressive_verify_strict_transcript_with, aggressive_verify_transcript_with, canonical_label,
    canonical_scalars, compact_to_aggressive, hd_verify_transcript_with, label_is_canonical,
    scalars_are_canonical, toy_transcript, HalfChains, HdLevel, HdReject, HdVerifyOptions,
    KernelPoints, ParsedAggressive, ParsedSignature, ToyTranscript, U6, W,
};
use std::collections::BTreeMap;

const fn opts(k: KernelPoints, h: HalfChains, light: bool) -> HdVerifyOptions {
    HdVerifyOptions {
        kernel_points: k,
        half_chains: h,
        light,
        skip_primality: true,
    }
}
const FOUR: HdVerifyOptions = opts(KernelPoints::Four, HalfChains::Two, false);
const TWO: HdVerifyOptions = opts(KernelPoints::TwoWithImageCheck, HalfChains::Two, true);
const ONE: HdVerifyOptions = opts(KernelPoints::TwoWithImageCheck, HalfChains::One, true);
const ONE4: HdVerifyOptions = opts(KernelPoints::Four, HalfChains::One, false);

fn word<T>(r: &Result<T, HdReject>) -> String {
    match r {
        Ok(_) => "accepted".into(),
        Err(e) => format!("{e:?}"),
    }
}

fn check<L: HdLevel>(q: u64, seeds: u64) {
    let mut t: BTreeMap<String, usize> = BTreeMap::new();
    for seed in 1..=seeds {
        let line = match toy_transcript::<L>(seed, q) {
            Err(e) => format!("no transcript: {e}"),
            Ok(tr) => {
                let c = |o: &HdVerifyOptions| {
                    word(&hd_verify_transcript_with::<L>(&tr.compact, &tr.pk, &tr.chal, o).0)
                };
                let agg = compact_to_aggressive::<L>(&tr.compact);
                let a = match &agg {
                    None => "no aggressive form".to_string(),
                    Some(g) => format!(
                        "fast-1 {} fast-2 {} strict-1 {} strict-2 {}",
                        word(&aggressive_verify_transcript_with::<L>(
                            g, &tr.pk, &tr.chal, &ONE
                        )),
                        word(&aggressive_verify_transcript_with::<L>(
                            g, &tr.pk, &tr.chal, &TWO
                        )),
                        word(&aggressive_verify_strict_transcript_with::<L>(
                            g, &tr.pk, &tr.chal, &ONE
                        )),
                        word(&aggressive_verify_strict_transcript_with::<L>(
                            g, &tr.pk, &tr.chal, &TWO
                        )),
                    ),
                };
                format!(
                    "compact: four {} two {} one {} one4 {} | aggressive: {}",
                    c(&FOUR),
                    c(&TWO),
                    c(&ONE),
                    c(&ONE4),
                    a
                )
            }
        };
        *t.entry(line).or_insert(0) += 1;
    }
    for (k, n) in &t {
        println!("{n:5}  {k}");
    }
}

/// The class of an accepted input under the four known changes: the
/// canonical form of its label and of its scalars.
fn class(c: W, a: W, b: W, t: W, r: u32) -> (W, W, W, W) {
    let (a, b, t) = canonical_scalars(a, b, t, r);
    (canonical_label(c, r), a, b, t)
}

fn all<L: HdLevel>(q: u64, seed: u64, part: u64, parts: u64) {
    let tr: ToyTranscript<L> = toy_transcript::<L>(seed, q).expect("transcript");
    let r = L::R;
    let honest = compact_to_aggressive::<L>(&tr.compact).expect("aggressive form");
    let hclass = (honest.c, honest.a, honest.b, honest.c_or_d);
    println!(
        "honest input, canonical: c = {}, scalars ({}, {}, {})",
        honest.c.0[0], honest.a.0[0], honest.b.0[0], honest.c_or_d.0[0]
    );
    let n = 1u64 << r;
    let mut reasons: BTreeMap<String, u64> = BTreeMap::new();
    let mut accepted: BTreeMap<String, u64> = BTreeMap::new();
    let mut total = 0u64;
    // c: every even nonzero value below 2^(r-1); a, b, third: every residue
    for ch in 1..(1u64 << (r - 2)) {
        let c = W::from_u64(2 * ch);
        for a in 0..n {
            // a slice: the residues of a modulo `parts` equal to ± `part`
            if a % parts != part && (parts - a % parts) % parts != part {
                continue;
            }
            for b in 0..n {
                for t in 0..n {
                    total += 1;
                    let g = ParsedAggressive::<L> {
                        a_com: tr.compact.a_com.clone(),
                        c,
                        a: W::from_u64(a),
                        b: W::from_u64(b),
                        c_or_d: W::from_u64(t),
                        hint_com_p: tr.compact.hint_com_p,
                        hint_com_q: tr.compact.hint_com_q,
                    };
                    let f1 = aggressive_verify_transcript_with::<L>(&g, &tr.pk, &tr.chal, &ONE);
                    if let Err(e) = &f1 {
                        *reasons.entry(format!("{e:?}")).or_insert(0) += 1;
                        continue;
                    }
                    let f2 = aggressive_verify_transcript_with::<L>(&g, &tr.pk, &tr.chal, &TWO);
                    let f4 = aggressive_verify_transcript_with::<L>(&g, &tr.pk, &tr.chal, &ONE4);
                    let st =
                        aggressive_verify_strict_transcript_with::<L>(&g, &tr.pk, &tr.chal, &ONE);
                    let canon =
                        label_is_canonical(c, r) && scalars_are_canonical(g.a, g.b, g.c_or_d, r);
                    let in_class = class(c, g.a, g.b, g.c_or_d, r) == hclass;
                    let key = format!(
                        "fast-2 {} | fast-1 four points {} | strict {} | {} | {}",
                        word(&f2),
                        word(&f4),
                        match &st {
                            Ok((b1, b2)) =>
                                format!("accepted, integers ({}, {})", b1.0[0], b2.0[0]),
                            Err(e) => format!("{e:?}"),
                        },
                        if canon { "canonical" } else { "not canonical" },
                        if in_class {
                            "in the class of the honest input"
                        } else {
                            "NOT in the class of the honest input"
                        }
                    );
                    if !in_class {
                        println!(
                            "  outside the class: c={} a={} b={} t={}  (honest c={} a={} b={} t={})",
                            2 * ch, a, b, t, hclass.0 .0[0], hclass.1 .0[0], hclass.2 .0[0],
                            hclass.3 .0[0]
                        );
                    }
                    *accepted.entry(key).or_insert(0) += 1;
                }
            }
        }
    }
    println!(
        "e = {}, r = {}, q = {q}, seed {seed}, part {part} of {parts}: {total} inputs",
        L::E_EMBED,
        r
    );
    println!("accepted by the fast verifier with one half-chain:");
    for (k, v) in &accepted {
        println!("{v:9}  {k}");
    }
    println!("rejected by it:");
    for (k, v) in &reasons {
        println!("{v:9}  {k}");
    }
}

/// Every input of the aggressive format through the fast verifier with one
/// half-chain and with two: the pairs of verdicts.
fn both<L: HdLevel>(q: u64, seed: u64, part: u64, parts: u64) {
    let tr: ToyTranscript<L> = toy_transcript::<L>(seed, q).expect("transcript");
    let r = L::R;
    let n = 1u64 << r;
    let mut tally: BTreeMap<String, u64> = BTreeMap::new();
    let mut total = 0u64;
    for ch in 1..(1u64 << (r - 2)) {
        for a in 0..n {
            if a % parts != part {
                continue;
            }
            for b in 0..n {
                for t in 0..n {
                    total += 1;
                    let g = ParsedAggressive::<L> {
                        a_com: tr.compact.a_com.clone(),
                        c: W::from_u64(2 * ch),
                        a: W::from_u64(a),
                        b: W::from_u64(b),
                        c_or_d: W::from_u64(t),
                        hint_com_p: tr.compact.hint_com_p,
                        hint_com_q: tr.compact.hint_com_q,
                    };
                    let f1 = aggressive_verify_transcript_with::<L>(&g, &tr.pk, &tr.chal, &ONE);
                    let f2 = aggressive_verify_transcript_with::<L>(&g, &tr.pk, &tr.chal, &TWO);
                    *tally
                        .entry(format!("one {} | two {}", word(&f1), word(&f2)))
                        .or_insert(0) += 1;
                }
            }
        }
    }
    println!(
        "e = {}, q = {q}, seed {seed}, part {part} of {parts}: {total} inputs",
        L::E_EMBED
    );
    for (k, v) in &tally {
        println!("{v:9}  {k}");
    }
}

fn compact<L: HdLevel>(q: u64, seed: u64) {
    let tr: ToyTranscript<L> = toy_transcript::<L>(seed, q).expect("transcript");
    let r = L::R;
    let n = 1u64 << r;
    println!(
        "honest input: q={q} a={} b={} t={}",
        tr.compact.a.0[0], tr.compact.b.0[0], tr.compact.c_or_d.0[0]
    );
    let mut tally: BTreeMap<String, u64> = BTreeMap::new();
    let mut total = 0u64;
    // every degree 3 modulo 4 below 2^e, every triple of scalars
    for qq in (3..(1u64 << L::E_EMBED)).step_by(4) {
        for a in 0..n {
            for b in 0..n {
                for t in 0..n {
                    total += 1;
                    let s = ParsedSignature::<L> {
                        a_com: tr.compact.a_com.clone(),
                        a: W::from_u64(a),
                        b: W::from_u64(b),
                        c_or_d: W::from_u64(t),
                        q: U6::from_u64(qq),
                        hint_com_p: tr.compact.hint_com_p,
                        hint_com_q: tr.compact.hint_com_q,
                    };
                    let v = hd_verify_transcript_with::<L>(&s, &tr.pk, &tr.chal, &ONE).0;
                    if matches!(v, Ok(()) | Err(HdReject::HdImageMismatch)) {
                        println!(
                            "  passes the middle test: q={qq} a={a} b={b} t={t}: {}",
                            word(&v)
                        );
                    }
                    let key = match &v {
                        Ok(()) => {
                            let h = &tr.compact;
                            let (ca, cb, ct) = canonical_scalars(s.a, s.b, s.c_or_d, r);
                            let hc = canonical_scalars(h.a, h.b, h.c_or_d, r);
                            format!(
                                "accepted: degree {}, scalars {}",
                                if qq == q {
                                    "of the honest input"
                                } else {
                                    "ANOTHER"
                                },
                                if (ca, cb, ct) == hc {
                                    "in the class of the honest ones"
                                } else {
                                    "NOT in the class of the honest ones"
                                }
                            )
                        }
                        Err(e) => format!("{e:?}"),
                    };
                    *tally.entry(key).or_insert(0) += 1;
                }
            }
        }
    }
    println!(
        "e = {}, q = {q}, seed {seed}: {total} inputs of the compact format",
        L::E_EMBED
    );
    for (k, v) in &tally {
        println!("{v:9}  {k}");
    }
}

fn run<L: HdLevel>(a: &[String]) {
    let q: u64 = a[3].parse().unwrap();
    let s: u64 = a[4].parse().unwrap();
    match a[2].as_str() {
        "check" => check::<L>(q, s),
        "compact" => compact::<L>(q, s),
        "both" => {
            let part = a.get(5).map(|x| x.parse().unwrap()).unwrap_or(0);
            let parts = a.get(6).map(|x| x.parse().unwrap()).unwrap_or(1);
            both::<L>(q, s, part, parts)
        }
        _ => {
            let part = a.get(5).map(|x| x.parse().unwrap()).unwrap_or(0);
            let parts = a.get(6).map(|x| x.parse().unwrap()).unwrap_or(1);
            all::<L>(q, s, part, parts)
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a[1].as_str() {
        "6" => run::<Toy6>(&a),
        "8" => run::<Toy8>(&a),
        _ => run::<Toy10>(&a),
    }
}
