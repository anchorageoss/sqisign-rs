//! The aggressive format under test: round trips, tampering campaigns and
//! timings, at one level.
//!
//!   aggressive <level> roundtrip <nsig>
//!   aggressive <level> bytes <nsig> <nrand>
//!   aggressive <level> fields <nsig> <nrand>
//!   aggressive <level> time <nsig> <reps>
//!   aggressive <level> compactbits <nsig>
//!
//! `bytes` tampers with the encoded signature and goes through the decoder;
//! `fields` tampers with the decoded fields and calls the verifiers on them
//! directly, so that it shows what the chain accepts before the canonical
//! form is asked for.
use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign,
    compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::hd::{
    aggressive_to_compact, aggressive_verify_bytes_with, aggressive_verify_parsed_with,
    aggressive_verify_strict_bytes_with, aggressive_verify_strict_parsed_with,
    aggressive_wire_bits, aggressive_wire_bytes, compact_to_aggressive,
    compact_to_aggressive_bytes, degree_of_integers, encode_aggressive, hd_verify_bytes_with,
    hd_verify_parsed_with, label_is_canonical, norm_equation_2f_minus_q, parse_aggressive,
    parse_public_key, parse_signature, scalars_are_canonical, HalfChains, HdLevel, HdReject,
    HdVerifyOptions, KernelPoints, ParsedAggressive, ParsedPublicKey, AGGRESSIVE_OPTIONS, W,
};
use sqisign_verify::{P324_3, P500_27, P664_17};
use std::collections::BTreeMap;

const ONE: HdVerifyOptions = AGGRESSIVE_OPTIONS;
const TWO: HdVerifyOptions = HdVerifyOptions {
    kernel_points: KernelPoints::TwoWithImageCheck,
    half_chains: HalfChains::Two,
    light: true,
    skip_primality: true,
};

struct Vector<L: HdLevel> {
    pk: Vec<u8>,
    ppk: ParsedPublicKey<L>,
    compact: Vec<u8>,
    agg: Vec<u8>,
    msg: Vec<u8>,
}

fn vectors<L: HdLevel, const N: usize>(params: &Params<N>, n: usize) -> Vec<Vector<L>> {
    let mut r = ShakeRng::new(b"aggressive format", b"vectors");
    let mut out = Vec::new();
    for j in 0..n {
        // a new key every fourth signature
        let (pk, sk) = compact_keygen::<L, N>(params, &mut r).unwrap();
        let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
        compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
        let msg = format!("aggressive {j}").into_bytes();
        let mut compact = vec![0u8; compact_signature_bytes::<L>()];
        compact_sign::<L, N>(params, &pk, &sk, &msg, &mut r, &mut compact).unwrap();
        let mut agg = vec![0u8; aggressive_wire_bytes::<L>()];
        compact_to_aggressive_bytes::<L>(&compact, &mut agg).unwrap();
        out.push(Vector {
            ppk: parse_public_key::<L>(&pkb).unwrap(),
            pk: pkb,
            compact,
            agg,
            msg,
        });
    }
    out
}

struct Xs(u64);
impl Xs {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn w(&mut self, bits: u32) -> W {
        W([self.next(), self.next(), self.next()]) & W::mask(bits)
    }
}

type Tally = BTreeMap<(String, String), usize>;
fn note(t: &mut Tally, tag: &str, v: String) {
    *t.entry((tag.to_string(), v)).or_insert(0) += 1;
}
fn show(t: &Tally) {
    for ((tag, v), n) in t {
        println!("{n:7}  {tag:34} {v}");
    }
}
fn word<T: std::fmt::Debug>(r: &Result<T, HdReject>) -> String {
    match r {
        Ok(_) => "accepted".into(),
        Err(e) => format!("{e:?}"),
    }
}

fn roundtrip<L: HdLevel>(vs: &[Vector<L>]) {
    let mut t = Tally::new();
    for v in vs {
        let c = parse_signature::<L>(&v.compact).unwrap();
        let (x1, x2) = norm_equation_2f_minus_q(L::E_EMBED, &c.q).unwrap();
        note(
            &mut t,
            "compact, main verifier",
            word(&hd_verify_bytes_with::<L>(&v.compact, &v.pk, &v.msg, &ONE).0),
        );
        note(
            &mut t,
            "fast, one half-chain",
            word(&aggressive_verify_bytes_with::<L>(
                &v.agg, &v.pk, &v.msg, &ONE,
            )),
        );
        note(
            &mut t,
            "fast, two half-chains",
            word(&aggressive_verify_bytes_with::<L>(
                &v.agg, &v.pk, &v.msg, &TWO,
            )),
        );
        for (name, o) in [("one", &ONE), ("two", &TWO)] {
            let s = aggressive_verify_strict_bytes_with::<L>(&v.agg, &v.pk, &v.msg, o);
            let same = matches!(&s, Ok((b1, b2)) if *b1 == x1.low_w() && *b2 == x2.low_w());
            let degree = matches!(&s, Ok((b1, b2)) if degree_of_integers::<L>(*b1, *b2) == c.q);
            note(
                &mut t,
                &format!("strict, {name}: integers, degree"),
                format!("{} {same} {degree}", word(&s)),
            );
        }
        let pa = parse_aggressive::<L>(&v.agg).unwrap();
        let back = aggressive_to_compact::<L>(&pa, &v.ppk, &v.msg, &ONE);
        let verdict = match &back {
            Ok(b) => {
                let ok = hd_verify_parsed_with::<L>(b, &v.ppk, &v.msg, &ONE).0;
                let again = compact_to_aggressive::<L>(b).unwrap();
                let mut e = vec![0u8; aggressive_wire_bytes::<L>()];
                encode_aggressive::<L>(&again, &mut e).unwrap();
                format!(
                    "compact {}, same degree {}, same aggressive bytes {}",
                    word(&ok),
                    b.q == c.q,
                    e == v.agg
                )
            }
            Err(e) => format!("{e:?}"),
        };
        note(&mut t, "back to compact", verdict);
        note(
            &mut t,
            "wrong message",
            word(&aggressive_verify_bytes_with::<L>(
                &v.agg, &v.pk, b"another", &ONE,
            )),
        );
    }
    println!(
        "{} bits, {} bytes; {} signatures",
        aggressive_wire_bits::<L>(),
        aggressive_wire_bytes::<L>(),
        vs.len()
    );
    show(&t);
}

/// Tampering with the bytes: every verifier of the format reads them
/// through the decoder.
fn bytes<L: HdLevel>(vs: &[Vector<L>], nrand: usize) {
    let mut t = Tally::new();
    let mut x = Xs(0x9e3779b97f4a7c15);
    let nbits = 8 * aggressive_wire_bytes::<L>();
    let field = |bit: usize| -> &'static str {
        let p = 2 * L::P_BITS as usize;
        let r = L::R as usize;
        if bit < p {
            "A_com"
        } else if bit < p + r - 2 {
            "c"
        } else if bit < p + r - 2 + 3 * r {
            "scalars"
        } else if bit < p + r - 2 + 3 * r + 16 {
            "hints"
        } else {
            "padding"
        }
    };
    let verdict = |t: &mut Tally, tag: &str, s: &[u8], v: &Vector<L>| {
        let f1 = aggressive_verify_bytes_with::<L>(s, &v.pk, &v.msg, &ONE);
        let f2 = aggressive_verify_bytes_with::<L>(s, &v.pk, &v.msg, &TWO);
        let st = aggressive_verify_strict_bytes_with::<L>(s, &v.pk, &v.msg, &ONE);
        note(
            t,
            tag,
            format!(
                "fast-1 {} | fast-2 {} | strict {}",
                word(&f1),
                word(&f2),
                word(&st)
            ),
        );
    };
    for v in vs {
        for bit in 0..nbits {
            let mut s = v.agg.clone();
            s[bit / 8] ^= 1 << (bit % 8);
            verdict(&mut t, &format!("one bit of {}", field(bit)), &s, v);
        }
        for _ in 0..nrand {
            // two or three distinct bits
            let mut s = v.agg.clone();
            let mut done: Vec<usize> = Vec::new();
            let k = 2 + (x.next() % 2) as usize;
            while done.len() < k {
                let bit = (x.next() as usize) % nbits;
                if !done.contains(&bit) {
                    done.push(bit);
                    s[bit / 8] ^= 1 << (bit % 8);
                }
            }
            verdict(&mut t, &format!("{k} bits"), &s, v);
        }
    }
    println!("{} signatures, {} bits each", vs.len(), nbits);
    show(&t);
}

/// Tampering with the decoded fields, verifiers called on the fields: what
/// the chain accepts, and whether the decoder's canonical form removes it.
fn fields<L: HdLevel>(vs: &[Vector<L>], nrand: usize) {
    let mut t = Tally::new();
    let mut x = Xs(0x2545f4914f6cdd1d);
    let r = L::R;
    let mask = W::mask(r);
    let half = W::mask(r - 1);
    let verdict = |t: &mut Tally, tag: &str, s: &ParsedAggressive<L>, v: &Vector<L>| {
        let f1 = aggressive_verify_parsed_with::<L>(s, &v.ppk, &v.msg, &ONE).0;
        let f2 = aggressive_verify_parsed_with::<L>(s, &v.ppk, &v.msg, &TWO).0;
        let st = aggressive_verify_strict_parsed_with::<L>(s, &v.ppk, &v.msg, &ONE).0;
        let canon = !s.c.is_zero()
            && s.c.bits() <= r - 1
            && label_is_canonical(s.c, r)
            && scalars_are_canonical(s.a, s.b, s.c_or_d, r);
        note(
            t,
            tag,
            format!(
                "fast-1 {} | fast-2 {} | strict {} | {}",
                word(&f1),
                word(&f2),
                word(&st),
                if canon { "canonical" } else { "not canonical" }
            ),
        );
    };
    for v in vs {
        let p = parse_aggressive::<L>(&v.agg).unwrap();
        let with = |c: W, a: W, b: W, d: W| ParsedAggressive {
            a_com: p.a_com.clone(),
            c,
            a,
            b,
            c_or_d: d,
            hint_com_p: p.hint_com_p,
            hint_com_q: p.hint_com_q,
        };
        // the four known families
        verdict(&mut t, "unchanged", &p, v);
        verdict(
            &mut t,
            "label negated",
            &with(p.c.wrapping_neg() & half, p.a, p.b, p.c_or_d),
            v,
        );
        verdict(
            &mut t,
            "scalars negated",
            &with(
                p.c,
                p.a.wrapping_neg() & mask,
                p.b.wrapping_neg() & mask,
                p.c_or_d.wrapping_neg() & mask,
            ),
            v,
        );
        // the seven patterns of top bits: the one of the odd scalars
        // (the matrix times 1 + 2^(r-1)), and the six others
        let top = W::pow2(r - 1);
        let odd = [p.a.is_odd(), p.b.is_odd(), p.c_or_d.is_odd()];
        for pat in 1..8u32 {
            let f = |i: usize, x: W| if pat >> i & 1 == 1 { x ^ top } else { x };
            let is_odd_pattern = (0..3).all(|i| (pat >> i & 1 == 1) == odd[i]);
            let tag = format!(
                "top bits of {} scalar{}, {}",
                pat.count_ones(),
                if pat.count_ones() == 1 { "" } else { "s" },
                if is_odd_pattern {
                    "the odd ones"
                } else {
                    "not the odd ones"
                }
            );
            verdict(
                &mut t,
                &tag,
                &with(p.c, f(0, p.a), f(1, p.b), f(2, p.c_or_d)),
                v,
            );
        }
        // every other bit
        for bit in 1..r - 1 {
            verdict(
                &mut t,
                "one bit of c",
                &with(p.c ^ W::pow2(bit), p.a, p.b, p.c_or_d),
                v,
            );
        }
        for bit in 0..r - 1 {
            let f = W::pow2(bit);
            verdict(
                &mut t,
                "one lower bit of a",
                &with(p.c, p.a ^ f, p.b, p.c_or_d),
                v,
            );
            verdict(
                &mut t,
                "one lower bit of b",
                &with(p.c, p.a, p.b ^ f, p.c_or_d),
                v,
            );
            verdict(
                &mut t,
                "one lower bit of third scalar",
                &with(p.c, p.a, p.b, p.c_or_d ^ f),
                v,
            );
        }
        // small offsets, odd scalings, random fields
        for d in 1..=8u64 {
            let o = W::from_u64(2 * d);
            verdict(
                &mut t,
                "c plus or minus a small even number",
                &with(p.c.wrapping_add(o) & half, p.a, p.b, p.c_or_d),
                v,
            );
            verdict(
                &mut t,
                "c plus or minus a small even number",
                &with(p.c.wrapping_sub(o) & half, p.a, p.b, p.c_or_d),
                v,
            );
        }
        for _ in 0..nrand {
            let lam = x.w(r) | W::ONE;
            verdict(
                &mut t,
                "scalars times a random odd residue",
                &with(
                    p.c,
                    lam.wrapping_mul(p.a) & mask,
                    lam.wrapping_mul(p.b) & mask,
                    lam.wrapping_mul(p.c_or_d) & mask,
                ),
                v,
            );
            verdict(
                &mut t,
                "c times a random odd residue",
                &with(lam.wrapping_mul(p.c) & half, p.a, p.b, p.c_or_d),
                v,
            );
            let c = (x.w(r - 1) >> 1) << 1;
            verdict(&mut t, "random c", &with(c, p.a, p.b, p.c_or_d), v);
            verdict(
                &mut t,
                "random scalars",
                &with(p.c, x.w(r), x.w(r), x.w(r)),
                v,
            );
        }
    }
    println!("{} signatures", vs.len());
    show(&t);
}

/// The seven patterns of top bits on the compact signature, through the
/// compact verifier (with its image check), with one and with two
/// half-chains.
fn compact_bits<L: HdLevel>(vs: &[Vector<L>]) {
    let mut t = Tally::new();
    let r = L::R;
    let top = W::pow2(r - 1);
    for v in vs {
        let p = parse_signature::<L>(&v.compact).unwrap();
        let odd = [p.a.is_odd(), p.b.is_odd(), p.c_or_d.is_odd()];
        for pat in 0..8u32 {
            let f = |i: usize, x: W| if pat >> i & 1 == 1 { x ^ top } else { x };
            let mut s = p.clone();
            s.a = f(0, p.a);
            s.b = f(1, p.b);
            s.c_or_d = f(2, p.c_or_d);
            let is_odd_pattern = (0..3).all(|i| (pat >> i & 1 == 1) == odd[i]);
            let tag = if pat == 0 {
                "unchanged".to_string()
            } else {
                format!(
                    "top bits of {}, {}",
                    pat.count_ones(),
                    if is_odd_pattern {
                        "the odd ones"
                    } else {
                        "not the odd ones"
                    }
                )
            };
            let one = hd_verify_parsed_with::<L>(&s, &v.ppk, &v.msg, &ONE).0;
            let two = hd_verify_parsed_with::<L>(&s, &v.ppk, &v.msg, &TWO).0;
            note(
                &mut t,
                &tag,
                format!("one {} | two {}", word(&one), word(&two)),
            );
        }
    }
    println!("{} signatures, compact format", vs.len());
    show(&t);
}

/// The cycle counter on x86-64; elsewhere the monotonic clock, in
/// nanoseconds (the unit printed says which).
#[cfg(target_arch = "x86_64")]
fn tsc() -> u64 {
    // SAFETY: rdtsc is available on every x86-64 CPU.
    unsafe { core::arch::x86_64::_rdtsc() }
}
#[cfg(not(target_arch = "x86_64"))]
fn tsc() -> u64 {
    static T0: std::sync::OnceLock<std::time::Instant> = std::sync::OnceLock::new();
    T0.get_or_init(std::time::Instant::now).elapsed().as_nanos() as u64
}
#[cfg(target_arch = "x86_64")]
const UNIT: &str = "Mc";
#[cfg(not(target_arch = "x86_64"))]
const UNIT: &str = "ms";

fn time<L: HdLevel>(vs: &[Vector<L>], reps: usize) {
    const MAIN: HdVerifyOptions = HdVerifyOptions {
        kernel_points: KernelPoints::TwoWithImageCheck,
        half_chains: HalfChains::One,
        light: true,
        skip_primality: true,
    };
    let mut rows: Vec<(&str, Vec<u64>)> = vec![
        ("compact, main verifier", vec![]),
        ("aggressive, fast", vec![]),
        ("aggressive, strict", vec![]),
        ("aggressive, fast, two half-chains", vec![]),
        ("compact, two half-chains", vec![]),
        // the strict verifier followed by the two-squares test on
        // b1^2 + b2^2 (the paper's test (Ttest)) and by the conversion of
        // the scalars: what a verifier that claims strong unforgeability
        // for the aggressive format runs
        ("aggressive, strict, with test", vec![]),
    ];
    for _ in 0..reps {
        for v in vs {
            let t = tsc();
            let a = hd_verify_bytes_with::<L>(&v.compact, &v.pk, &v.msg, &MAIN).0;
            rows[0].1.push(tsc() - t);
            let t = tsc();
            let b = aggressive_verify_bytes_with::<L>(&v.agg, &v.pk, &v.msg, &ONE);
            rows[1].1.push(tsc() - t);
            let t = tsc();
            let c = aggressive_verify_strict_bytes_with::<L>(&v.agg, &v.pk, &v.msg, &ONE);
            rows[2].1.push(tsc() - t);
            let t = tsc();
            let d = aggressive_verify_bytes_with::<L>(&v.agg, &v.pk, &v.msg, &TWO);
            rows[3].1.push(tsc() - t);
            let t = tsc();
            let e = hd_verify_bytes_with::<L>(&v.compact, &v.pk, &v.msg, &TWO).0;
            rows[4].1.push(tsc() - t);
            let t = tsc();
            let f = parse_aggressive::<L>(&v.agg).and_then(|pa| {
                let ppk = parse_public_key::<L>(&v.pk)?;
                aggressive_to_compact::<L>(&pa, &ppk, &v.msg, &ONE)
            });
            rows[5].1.push(tsc() - t);
            assert!(a.is_ok() && b.is_ok() && c.is_ok() && d.is_ok() && e.is_ok());
            assert!(f.is_ok());
        }
    }
    let base = {
        let mut m = rows[0].1.clone();
        m.sort();
        m[m.len() / 2] as f64
    };
    for (name, m) in rows.iter_mut() {
        m.sort();
        let med = m[m.len() / 2] as f64;
        println!(
            "{name:36} {:8.2} {UNIT}  {:+6.1} %  ({} runs)",
            med / 1e6,
            100.0 * (med / base - 1.0),
            m.len()
        );
    }
}

fn run<L: HdLevel, const N: usize>(params: &Params<N>, a: &[String]) {
    let n: usize = a[3].parse().unwrap();
    let vs = vectors::<L, N>(params, n);
    let k: usize = a.get(4).map(|s| s.parse().unwrap()).unwrap_or(0);
    match a[2].as_str() {
        "roundtrip" => roundtrip::<L>(&vs),
        "bytes" => bytes::<L>(&vs, k),
        "fields" => fields::<L>(&vs, k),
        "compactbits" => compact_bits::<L>(&vs),
        _ => time::<L>(&vs, k.max(1)),
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    match a[1].as_str() {
        "1" => run::<P324_3, { sqisign_rs::precomp::p324_3::IBZ_NLIMBS }>(&level1(), &a),
        "3" => run::<P500_27, { sqisign_rs::precomp::p500_27::IBZ_NLIMBS }>(&level3(), &a),
        _ => run::<P664_17, { sqisign_rs::precomp::p664_17::IBZ_NLIMBS }>(&level5(), &a),
    }
}
