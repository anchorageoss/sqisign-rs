//! The verifier with one half-chain against the verifier with two, on the
//! tampered inputs of `tamper.rs` (feature `instrument`; never part of a
//! timing session):
//!
//!     half_chains --level 1|3|5 --sigs <n> --random <n> --out <file>
//!
//! One thread per signature. Every input is given to both verifiers in the
//! three kernel modes, and the record has, per class:
//!
//! - the verdicts, and every input on which the two verifiers differ in
//!   verdict or in reason (a DISAGREEMENT);
//! - for the inputs whose two half-chains are computable, in each mode:
//!   whether every codomain null point of the second half-chain, from the
//!   gluing on, is `VARPI` of the first's, projectively, and whether the
//!   middle test on one codomain gives what the comparison of the two gives;
//! - once per input: the image `F(T)` computed both ways, component by
//!   component up to sign, and whether each component is a well-formed
//!   identity in one exactly when it is in the other. The verifiers reach
//!   the image only when the middle test holds: a difference there is a
//!   finding; where the middle test fails the two images are counted and
//!   nothing more (neither verifier computes them).
//!
//! The exit status is 3 on a finding.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;

use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::ec::JacPoint;
use sqisign_verify::hd::self_contained::hd_verify_without_hint_check;
use sqisign_verify::hd::{
    challenge_limbs, hd_codomains, hd_image, hd_image_one_half, hd_verify_parsed_with,
    middle_codomain_matches, middle_fixed_by_involution, permute_varpi, HalfChains, HdLevel,
    HdReject, HdSignature, HdVerifyOptions, KernelPoints, ParsedPublicKey, ParsedSignature,
};
use sqisign_verify::{P324_3, P500_27, P664_17};

mod tamper;
use tamper::{tampered_inputs, Sink};

const MODES: [(KernelPoints, &str); 3] = [
    (KernelPoints::Four, "four"),
    (KernelPoints::TwoWithImageCheck, "two+check"),
    (KernelPoints::TwoWithoutImageCheck, "two"),
];

/// The counts of one class.
#[derive(Default, Clone)]
struct Class {
    inputs: u64,
    undecodable: u64,
    /// One input in one mode, in both verifiers.
    runs: u64,
    same_verdict: u64,
    /// The verdict of the verifier with two half-chains.
    verdicts: BTreeMap<String, u64>,
    /// Runs with the same verdict after the half-chains, and those among
    /// them with another fall-back flag for the first half-chain.
    flags_compared: u64,
    flags_differ: u64,
    /// Runs whose two half-chains are computable.
    chains: u64,
    /// Among them, runs in which the two half-chains differ in falling back.
    fall_back_differs: u64,
    codomains: u64,
    codomains_related: u64,
    middle_same: u64,
    middle_holds: u64,
    /// Inputs whose middle test holds (four points), with the image
    /// computed both ways, and its components.
    images: u64,
    components: u64,
    components_same: u64,
    /// The same for the inputs whose middle test fails, which no verifier
    /// evaluates; `off_one_sided` counts those with one image only.
    off_images: u64,
    off_components: u64,
    off_components_same: u64,
    off_one_sided: u64,
    findings: Vec<String>,
}

impl Class {
    fn add(&mut self, o: &Class) {
        self.inputs += o.inputs;
        self.undecodable += o.undecodable;
        self.runs += o.runs;
        self.same_verdict += o.same_verdict;
        for (k, n) in &o.verdicts {
            *self.verdicts.entry(k.clone()).or_insert(0) += n;
        }
        self.flags_compared += o.flags_compared;
        self.flags_differ += o.flags_differ;
        self.chains += o.chains;
        self.fall_back_differs += o.fall_back_differs;
        self.codomains += o.codomains;
        self.codomains_related += o.codomains_related;
        self.middle_same += o.middle_same;
        self.middle_holds += o.middle_holds;
        self.images += o.images;
        self.components += o.components;
        self.components_same += o.components_same;
        self.off_images += o.off_images;
        self.off_components += o.off_components;
        self.off_components_same += o.off_components_same;
        self.off_one_sided += o.off_one_sided;
        self.findings.extend(o.findings.iter().cloned());
    }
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
            self.classes.insert(name, Class::default());
        }
        self.classes.get_mut(name).unwrap()
    }

    fn merge(&mut self, o: &Tally) {
        for name in &o.order {
            self.class(name).add(&o.classes[name]);
        }
    }
}

fn reason(r: &Result<(), HdReject>) -> String {
    match r {
        Ok(()) => "ACCEPTED".to_string(),
        Err(e) => format!("{e:?}"),
    }
}

/// Whether the verdict is one the half-chains or the checks after them give.
fn past_the_setup(r: &Result<(), HdReject>) -> bool {
    matches!(
        r,
        Ok(())
            | Err(HdReject::ChainFailed)
            | Err(HdReject::MiddleCodomainMismatch)
            | Err(HdReject::HdImageMismatch)
    )
}

/// The same point up to sign: both with `z = 0`, or the same affine `x`.
fn x_same<L: HdLevel>(a: &JacPoint<L>, b: &JacPoint<L>) -> bool {
    let (az, bz) = (bool::from(a.z.ct_is_zero()), bool::from(b.z.ct_is_zero()));
    if az || bz {
        return az && bz;
    }
    let (az2, bz2) = (a.z.sqr(), b.z.sqr());
    bool::from(a.x.mul(&bz2).ct_equal(&b.x.mul(&az2)))
}

/// The identity as the image check wants it: `z = 0`, `x` and `y` not zero.
fn well_formed_identity<L: HdLevel>(p: &JacPoint<L>) -> bool {
    let zero = |c: &sqisign_verify::Fp2<L>| bool::from(c.ct_is_zero());
    zero(&p.z) && !zero(&p.x) && !zero(&p.y)
}

impl<L: HdLevel> Sink<L> for Tally {
    fn input(
        &mut self,
        class: &'static str,
        what: &str,
        sig: &ParsedSignature<L>,
        pk: &ParsedPublicKey<L>,
        msg: &[u8],
        hint_check: bool,
    ) {
        let chal = challenge_limbs::<L>(sig, pk, msg);
        let hd = chal.as_ref().map(|chal| HdSignature::<L> {
            a_pk: pk.a_pk.clone(),
            a_com: sig.a_com.clone(),
            hint_pk_p: pk.hint_pk_p,
            hint_pk_q: pk.hint_pk_q,
            hint_com_p: sig.hint_com_p,
            hint_com_q: sig.hint_com_q,
            chal_limbs: chal,
            resp_a: sig.a,
            resp_b: sig.b,
            resp_c_or_d: sig.c_or_d,
            q: sig.q,
        });
        let verify = |opts: &HdVerifyOptions| -> (Result<(), HdReject>, Option<[bool; 2]>) {
            if hint_check {
                let (v, report) = hd_verify_parsed_with::<L>(sig, pk, msg, opts);
                (v, Some(report.fell_back))
            } else {
                match &hd {
                    None => (Err(HdReject::BadCurve), None),
                    Some(hd) => (hd_verify_without_hint_check::<L>(hd, opts), None),
                }
            }
        };
        let c = self.class(class);
        c.inputs += 1;
        let mut reaches_the_chains = false;
        // the middle test with four points, where the half-chains are computable
        let mut middle_four = None;
        for (mode, mode_name) in MODES {
            let two = HdVerifyOptions {
                kernel_points: mode,
                half_chains: HalfChains::Two,
                light: false,
                skip_primality: false,
            };
            let one = HdVerifyOptions {
                kernel_points: mode,
                half_chains: HalfChains::One,
                light: false,
                skip_primality: false,
            };
            let (v2, flags2) = verify(&two);
            let (v1, flags1) = verify(&one);
            assert!(class != "honest" || (v2.is_ok() && v1.is_ok()), "{what}");
            c.runs += 1;
            *c.verdicts.entry(reason(&v2)).or_insert(0) += 1;
            if v1 == v2 {
                c.same_verdict += 1;
            } else {
                c.findings.push(format!(
                    "DISAGREEMENT {what} [{mode_name}]: two half-chains {}, one half-chain {}",
                    reason(&v2),
                    reason(&v1)
                ));
            }
            if v1 == v2 && v2 != Err(HdReject::ChainFailed) && past_the_setup(&v2) {
                if let (Some(f2), Some(f1)) = (flags2, flags1) {
                    c.flags_compared += 1;
                    if f1[0] != f2[0] {
                        c.flags_differ += 1;
                        c.findings.push(format!(
                            "FALL-BACK FLAG {what} [{mode_name}]: first half-chain {} with two, {} with one",
                            f2[0], f1[0]
                        ));
                    }
                }
            }
            reaches_the_chains |= past_the_setup(&v2) || past_the_setup(&v1);
            // the two half-chains, codomain by codomain
            let (true, true, Some(hd)) = (hint_check, past_the_setup(&v2), &hd) else {
                continue;
            };
            let Some(cod) = hd_codomains::<L>(hd, &two) else {
                continue;
            };
            c.chains += 1;
            c.fall_back_differs += u64::from(cod.fell_back[0] != cod.fell_back[1]);
            let n = cod.plain[0].len();
            let mut unrelated: Vec<String> = Vec::new();
            if cod.plain[1].len() != n {
                unrelated.push(format!("{} and {} plain steps", n, cod.plain[1].len()));
            }
            c.codomains += 1;
            if cod.gluing[1].projective_eq(&permute_varpi(&cod.gluing[0])) {
                c.codomains_related += 1;
            } else {
                unrelated.push("gluing".to_string());
            }
            for k in 0..n.min(cod.plain[1].len()) {
                c.codomains += 1;
                if cod.plain[1][k].projective_eq(&permute_varpi(&cod.plain[0][k])) {
                    c.codomains_related += 1;
                } else {
                    unrelated.push(format!("{k}"));
                }
            }
            if !unrelated.is_empty() {
                c.findings.push(format!(
                    "NOT RELATED BY VARPI {what} [{mode_name}]: {} of {} codomains, the first at {}",
                    unrelated.len(),
                    n + 1,
                    unrelated[0]
                ));
            }
            if let (Some(l1), Some(l2)) = (cod.plain[0].last(), cod.plain[1].last()) {
                let both = middle_codomain_matches(l1, l2);
                let alone = middle_fixed_by_involution(l1);
                c.middle_holds += u64::from(both);
                if mode == KernelPoints::Four {
                    middle_four = Some(both && alone);
                }
                if both == alone {
                    c.middle_same += 1;
                } else {
                    c.findings.push(format!(
                        "MIDDLE TEST {what} [{mode_name}]: {both} on the two codomains, {alone} on the first alone"
                    ));
                }
            }
        }
        // the image, both ways
        let (true, true, Some(hd)) = (hint_check, reaches_the_chains, &hd) else {
            return;
        };
        let on = middle_four == Some(true);
        match (hd_image::<L>(hd), hd_image_one_half::<L>(hd)) {
            (Some((f2, _, _)), Some((f1, _, _))) => {
                let same = (0..4)
                    .filter(|&k| {
                        x_same(&f2.c[k], &f1.c[k])
                            && well_formed_identity(&f2.c[k]) == well_formed_identity(&f1.c[k])
                    })
                    .count() as u64;
                if on {
                    c.images += 1;
                    c.components += 4;
                    c.components_same += same;
                    if same != 4 {
                        c.findings.push(format!(
                            "IMAGE {what}: the middle test holds and {} components differ",
                            4 - same
                        ));
                    }
                } else {
                    c.off_images += 1;
                    c.off_components += 4;
                    c.off_components_same += same;
                }
            }
            (None, None) => {}
            (two, one) => {
                if on {
                    c.findings.push(format!(
                        "IMAGE {what}: the middle test holds; computable with two half-chains {}, with one {}",
                        two.is_some(),
                        one.is_some()
                    ));
                } else {
                    c.off_one_sided += 1;
                }
            }
        }
    }

    fn undecodable(&mut self, class: &'static str) {
        let c = self.class(class);
        c.inputs += 1;
        c.undecodable += 1;
    }
}

fn run<L: HdLevel, const N: usize>(
    params: &Params<N>,
    label: &[u8],
    sigs: usize,
    random: usize,
) -> Tally
where
    Params<N>: Sync,
{
    let parts: Vec<Tally> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..sigs)
            .map(|k| {
                scope.spawn(move || {
                    let mut t = Tally::default();
                    tampered_inputs::<L, N, _>(params, label, sigs, random, &|n| n == k, &mut t);
                    t
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut all = Tally::default();
    for t in &parts {
        all.merge(t);
    }
    all
}

fn report(t: &Tally, level: u32, sigs: usize) -> (String, usize) {
    let mut s = String::new();
    writeln!(s, "level {level}: {sigs} signatures of one key; each tampered input in the three kernel modes, with two half-chains and with one (a run is one input in one mode)").unwrap();
    let mut total = Class::default();
    let line = |s: &mut String, c: &Class| {
        writeln!(
            s,
            "  inputs {} (the decoder rejects {}), runs {}, the same verdict and reason in {}",
            c.inputs, c.undecodable, c.runs, c.same_verdict
        )
        .unwrap();
        let v: Vec<String> = c.verdicts.iter().map(|(k, n)| format!("{k} {n}")).collect();
        writeln!(s, "  verdicts with two half-chains: {}", v.join(", ")).unwrap();
        writeln!(
            s,
            "  runs with both half-chains computed {}: codomains compared {}, related by VARPI {}; the middle test on one codomain as on two in {} (it holds in {}); half-chains differing in falling back {}",
            c.chains, c.codomains, c.codomains_related, c.middle_same, c.middle_holds, c.fall_back_differs
        )
        .unwrap();
        writeln!(
            s,
            "  fall-back flag of the first half-chain compared in {} runs, different in {}",
            c.flags_compared, c.flags_differ
        )
        .unwrap();
        writeln!(
            s,
            "  images where the middle test holds: {} inputs, components compared {}, the same up to sign {}",
            c.images, c.components, c.components_same
        )
        .unwrap();
        writeln!(
            s,
            "  images where it fails (no verifier computes them): {} inputs, components compared {}, the same up to sign {}; one image only for {} inputs",
            c.off_images, c.off_components, c.off_components_same, c.off_one_sided
        )
        .unwrap();
    };
    for name in &t.order {
        let c = &t.classes[name];
        writeln!(s, "\n[{name}]").unwrap();
        line(&mut s, c);
        for f in &c.findings {
            writeln!(s, "  {f}").unwrap();
        }
        if *name != "honest" {
            total.add(c);
        }
    }
    writeln!(s, "\n[total over the tampered classes]").unwrap();
    line(&mut s, &total);
    writeln!(s, "  findings {}", total.findings.len()).unwrap();
    (s, total.findings.len())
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
    // the seeds of zero_trace.rs: the same key, signatures and inputs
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
    let (text, findings) = report(&t, level, sigs);
    print!("{text}");
    if !out.is_empty() {
        fs::write(&out, &text).unwrap();
    }
    if findings > 0 {
        std::process::exit(3);
    }
}
