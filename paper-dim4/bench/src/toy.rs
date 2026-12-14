//! Exhaustive tests of the aggressive verifiers at toy levels (feature
//! `toy`): for one honest transcript, every label and every triple of
//! scalars.
//!
//!   toy <e> check <q> <seeds>            honest transcripts, all verifiers
//!   toy <e> sweep <seeds> [part parts]   honest transcripts of every good degree, one line each
//!   toy <e> stage <seeds> [q ...]        how far each chain goes, from the profiler's slots
//!   toy <e> all <q> <seed> [part parts]  every input of the aggressive format
//!   toy <e> compact <q> <seed>           every input of the compact format
//!   toy <e> both <q> <seed> [part parts] one half-chain against two, every input
use sqisign_verify::fp::toy::{
    Toy10, Toy12, Toy14, Toy16, Toy18, Toy20, Toy22, Toy24, Toy26, Toy6, Toy8,
};
use sqisign_verify::hd::{
    aggressive_verify_strict_transcript_with, aggressive_verify_transcript_with, canonical_label,
    canonical_scalars, compact_to_aggressive, hd_verify_profiled, hd_verify_transcript_with,
    is_good_degree, label_is_canonical, norm_equation_2f_minus_q, scalars_are_canonical,
    toy_transcript, HalfChains, HdLevel, HdReject, HdSignature, HdVerifyOptions, KernelPoints,
    ParsedAggressive, ParsedSignature, ToyTranscript, U6, W,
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

/// The response degrees of the toy transcripts: the odd primes that divide
/// the cofactor of the toy prime.
const DEGREES: [u64; 6] = [3, 23, 47, 59, 83, 239];

/// Where one verification stopped, from the counters of
/// `sqisign_verify::hd::zero_trace` (feature `instrument`): how many
/// codomains it computed of each kind, and the sites that met an all-zero
/// vector. A half-chain has `m = v_2(a_2)` steps in dimension 2, the gluing
/// and `e/2 - m - 1` plain steps; a verifier with two half-chains runs the
/// second only when the first is computed, and the counts add up.
#[cfg(feature = "instrument")]
fn traced<T>(f: impl FnOnce() -> T) -> (T, String) {
    use sqisign_verify::hd::zero_trace::{
        reset, snapshot, D2_GLUING_NULL, D2_PLAIN_NULL, D4_GLUING_NULL, D4_PLAIN_NULL, SITES,
    };
    reset();
    let out = f();
    let s = snapshot();
    let zeros: Vec<String> = SITES
        .iter()
        .enumerate()
        .filter(|(i, _)| s[*i].1 > 0)
        .map(|(i, name)| format!("{name} x{}", s[i].1))
        .collect();
    let trace = format!(
        "dim-2 gluings {} dim-2 plain {} gluings {} plain {} zero [{}]",
        s[D2_GLUING_NULL].0,
        s[D2_PLAIN_NULL].0,
        s[D4_GLUING_NULL].0,
        s[D4_PLAIN_NULL].0,
        zeros.join("; ")
    );
    (out, trace)
}

#[cfg(not(feature = "instrument"))]
fn traced<T>(f: impl FnOnce() -> T) -> (T, String) {
    (f(), "not traced (build with the feature instrument)".into())
}

/// Honest transcripts of every degree of [`DEGREES`] that is good at the
/// level, `seeds` of them each (those with `seed % parts == part`), through
/// every verifier: one line per transcript, with the two squares the
/// verifier uses and, for the verifier with one half-chain and for the one
/// with two half-chains and four points, where the chain stopped.
fn sweep<L: HdLevel>(seeds: u64, part: u64, parts: u64) {
    let e = L::E_EMBED;
    for q in DEGREES {
        let qu = U6::from_u64(q);
        if q >> e != 0 || !is_good_degree(e, &qu) {
            continue;
        }
        let (a1, a2) = norm_equation_2f_minus_q(e, &qu).expect("two squares of a good degree");
        let (a1, a2) = (a1.low_w().0[0], a2.low_w().0[0]);
        let m = a2.trailing_zeros();
        let head = format!(
            "e={e} q={q} a1={a1} a2={a2} m={m} plain-steps={}",
            (e / 2).saturating_sub(m + 1)
        );
        for seed in (1..=seeds).filter(|s| s % parts == part % parts) {
            let tr = match toy_transcript::<L>(seed, q) {
                Err(why) => {
                    println!("{head} seed={seed} | no transcript: {why}");
                    continue;
                }
                Ok(tr) => tr,
            };
            let c = |o: &HdVerifyOptions| {
                traced(|| word(&hd_verify_transcript_with::<L>(&tr.compact, &tr.pk, &tr.chal, o).0))
            };
            let (four, four_trace) = c(&FOUR);
            let (one, one_trace) = c(&ONE);
            let agg = match compact_to_aggressive::<L>(&tr.compact) {
                None => "no aggressive form".to_string(),
                Some(g) => format!(
                    "fast-1 {} | fast-2 {} | strict-1 {} | strict-2 {}",
                    word(&aggressive_verify_transcript_with::<L>(
                        &g, &tr.pk, &tr.chal, &ONE
                    )),
                    word(&aggressive_verify_transcript_with::<L>(
                        &g, &tr.pk, &tr.chal, &TWO
                    )),
                    word(&aggressive_verify_strict_transcript_with::<L>(
                        &g, &tr.pk, &tr.chal, &ONE
                    )),
                    word(&aggressive_verify_strict_transcript_with::<L>(
                        &g, &tr.pk, &tr.chal, &TWO
                    )),
                ),
            };
            println!(
                "{head} seed={seed} | four {four} | two {} | one {one} | one4 {} | {agg} | trace one: {one_trace} | trace four: {four_trace}",
                c(&TWO).0,
                c(&ONE4).0,
            );
        }
    }
}

/// How far the verifier goes on honest transcripts, without a change to it:
/// the profiled entry under a clock that counts its own calls, so that a
/// slot holds the number of clock readings charged to it. One half-chain
/// that runs to its end charges 3 to the gluing (before the dimension-2
/// steps, after the gluing codomain, after the gluing images of the kernel),
/// and 2 to the pushes and 2 to the codomains for each plain step. A chain
/// that stops shows where by what is missing: a gluing count of 1 is a
/// failed dimension-2 chain, of 2 failed gluing images, and with 3 an odd
/// push count is a plain codomain that could not be computed, an even one a
/// codomain on which the next step cannot double.
///
/// Without a list, the degrees are those of the sweep; with one, the given
/// degrees (an odd divisor of the cofactor of the toy prime).
fn stage<L: HdLevel>(seeds: u64, degrees: &[u64]) {
    let e = L::E_EMBED;
    let degrees = if degrees.is_empty() {
        &DEGREES[..]
    } else {
        degrees
    };
    for &q in degrees {
        let qu = U6::from_u64(q);
        if q >> e != 0 || !is_good_degree(e, &qu) {
            continue;
        }
        let (a1, a2) = norm_equation_2f_minus_q(e, &qu).expect("two squares of a good degree");
        let (a1, a2) = (a1.low_w().0[0], a2.low_w().0[0]);
        let m = a2.trailing_zeros();
        let head = format!(
            "e={e} q={q} a1={a1} a2={a2} m={m} plain-steps={}",
            (e / 2).saturating_sub(m + 1)
        );
        for seed in 1..=seeds {
            let tr = match toy_transcript::<L>(seed, q) {
                Err(why) => {
                    println!("{head} seed={seed} | no transcript: {why}");
                    continue;
                }
                Ok(tr) => tr,
            };
            let sig = HdSignature {
                a_pk: tr.pk.a_pk.clone(),
                a_com: tr.compact.a_com.clone(),
                hint_pk_p: tr.pk.hint_pk_p,
                hint_pk_q: tr.pk.hint_pk_q,
                hint_com_p: tr.compact.hint_com_p,
                hint_com_q: tr.compact.hint_com_q,
                chal_limbs: &tr.chal,
                resp_a: tr.compact.a,
                resp_b: tr.compact.b,
                resp_c_or_d: tr.compact.c_or_d,
                q: tr.compact.q,
            };
            let run = |name: &str, o: &HdVerifyOptions| {
                let n = std::cell::Cell::new(0u64);
                let clock = || {
                    n.set(n.get() + 1);
                    n.get()
                };
                let (verdict, _, s) = hd_verify_profiled::<L>(&sig, o, &clock);
                format!(
                    "{name} {}: dim-2 {} gluing {} pushes {} codomains {} compare {} image {}",
                    word(&verdict),
                    s[2],
                    s[3],
                    s[4],
                    s[5],
                    s[6],
                    s[7]
                )
            };
            println!(
                "{head} seed={seed} | {} | {} | {} | {}",
                run("one4", &ONE4),
                run("one", &ONE),
                run("four", &FOUR),
                run("two", &TWO)
            );
        }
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
    if a[2] == "sweep" {
        let seeds: u64 = a[3].parse().unwrap();
        let part = a.get(4).map(|x| x.parse().unwrap()).unwrap_or(0);
        let parts = a.get(5).map(|x| x.parse().unwrap()).unwrap_or(1);
        return sweep::<L>(seeds, part, parts);
    }
    if a[2] == "stage" {
        let degrees: Vec<u64> = a[4..].iter().map(|x| x.parse().unwrap()).collect();
        return stage::<L>(a[3].parse().unwrap(), &degrees);
    }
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
        "10" => run::<Toy10>(&a),
        "12" => run::<Toy12>(&a),
        "14" => run::<Toy14>(&a),
        "16" => run::<Toy16>(&a),
        "18" => run::<Toy18>(&a),
        "20" => run::<Toy20>(&a),
        "22" => run::<Toy22>(&a),
        "24" => run::<Toy24>(&a),
        "26" => run::<Toy26>(&a),
        e => panic!("no toy level with e = {e}"),
    }
}
