//! The tampered inputs of the session of 2026-11-16, for more than one
//! harness (`zero_trace.rs`, `half_chains.rs`): for `sigs` signatures of one
//! key at a level, every input of the classes below goes to a [`Sink`].
//! The classes: every bit of the signature, the key and the message; every
//! bit of either curve with the canonical hints of the new curve; the
//! commitment curve with the hint check off; top bits and negations of the
//! scalars; `a` and `b` both even; scalars of zeros and ones; other good
//! degrees; random scalars; crafted curves.

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign,
    compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::Params;
use sqisign_verify::hd::{
    canonical_hints, is_good_degree, parse_public_key, parse_signature, HdLevel, ParsedPublicKey,
    ParsedSignature, U6, W,
};
use sqisign_verify::Fp2;

/// What a harness does with the inputs.
pub trait Sink<L: HdLevel> {
    /// One input that decodes. `hint_check` is `false` for the class that
    /// is run with the canonical-hint check off.
    fn input(
        &mut self,
        class: &'static str,
        what: &str,
        sig: &ParsedSignature<L>,
        pk: &ParsedPublicKey<L>,
        msg: &[u8],
        hint_check: bool,
    );
    /// One input the decoder rejects.
    fn undecodable(&mut self, class: &'static str);
}

/// The sink behind a gate: closed for the signatures a run leaves out, so
/// that a run of one signature sees the inputs that signature has in the
/// run of all of them.
struct Gate<'a, S> {
    sink: &'a mut S,
    open: bool,
}

impl<S> Gate<'_, S> {
    fn input<L: HdLevel>(
        &mut self,
        class: &'static str,
        what: &str,
        sig: &ParsedSignature<L>,
        pk: &ParsedPublicKey<L>,
        msg: &[u8],
        hint_check: bool,
    ) where
        S: Sink<L>,
    {
        if self.open {
            self.sink.input(class, what, sig, pk, msg, hint_check);
        }
    }

    /// A tampered byte string: the decoder first.
    fn bytes<L: HdLevel>(
        &mut self,
        class: &'static str,
        what: &str,
        sig: &[u8],
        pk: &[u8],
        msg: &[u8],
    ) where
        S: Sink<L>,
    {
        if !self.open {
            return;
        }
        match (parse_signature::<L>(sig), parse_public_key::<L>(pk)) {
            (Ok(s), Ok(p)) => self.sink.input(class, what, &s, &p, msg, true),
            _ => self.sink.undecodable(class),
        }
    }
}

struct XorShift(u64);
impl XorShift {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn w(&mut self, r: u32) -> W {
        let l: Vec<u64> = (0..4).map(|_| self.next()).collect();
        W::from_limbs(&l) & W::mask(r)
    }
}

fn flip(bytes: &[u8], bit: usize) -> Vec<u8> {
    let mut t = bytes.to_vec();
    t[bit / 8] ^= 1 << (bit % 8);
    t
}

/// The good degrees `2^e - p` for primes `p = a1^2 + a2^2` with a chosen
/// `v2(a2) = m`: the first `a1` odd for which the verifier's own test
/// passes.
fn degree_with_m(e: u32, m: u32) -> Option<(U6, u64)> {
    let a2sq = U6::pow2(2 * m);
    (1u64..4000).step_by(2).find_map(|a1| {
        let p = a2sq.wrapping_add(&U6::from_u64(a1 * a1));
        let q = U6::pow2(e).wrapping_sub(&p);
        is_good_degree(e, &q).then_some((q, a1))
    })
}

fn with_canonical_com<L: HdLevel>(s: &ParsedSignature<L>) -> Option<ParsedSignature<L>> {
    let (hp, hq) = canonical_hints::<L>(&s.a_com)?;
    let mut t = s.clone();
    t.hint_com_p = hp;
    t.hint_com_q = hq;
    Some(t)
}

fn with_canonical_pk<L: HdLevel>(p: &ParsedPublicKey<L>) -> Option<ParsedPublicKey<L>> {
    let (hp, hq) = canonical_hints::<L>(&p.a_pk)?;
    let mut t = p.clone();
    t.hint_pk_p = hp;
    t.hint_pk_q = hq;
    Some(t)
}

/// The inputs of `sigs` signatures of the key of `label`, `random` random
/// scalar triples per signature, to `sink`; only the signatures `select`
/// holds for are given to it.
pub fn tampered_inputs<L: HdLevel, const N: usize, S: Sink<L>>(
    params: &Params<N>,
    label: &[u8],
    sigs: usize,
    random: usize,
    select: &dyn Fn(usize) -> bool,
    sink: &mut S,
) {
    let mut t = Gate { sink, open: true };
    let r = L::R;
    let e = L::E_EMBED;
    let top = W::pow2(r - 1);
    let mask = W::mask(r);
    let neg = |x: W| x.wrapping_neg() & mask;
    let mut rng = ShakeRng::new(label, b"zero");
    let (pk, sk) = compact_keygen::<L, N>(params, &mut rng).expect("keygen");
    let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
    compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
    let ppk = parse_public_key::<L>(&pkb).unwrap();
    let mut xs = XorShift(0x9e3779b97f4a7c15 ^ (e as u64));
    let small = |v: u64| Fp2::<L>::from_small(v);
    let i = Fp2::<L>::i_element();

    for n in 0..sigs {
        let msg = [n as u8, 0x5a, 0xc3, L::R as u8];
        let mut sig = vec![0u8; compact_signature_bytes::<L>()];
        compact_sign::<L, N>(params, &pk, &sk, &msg, &mut rng, &mut sig).expect("sign");
        let ps = parse_signature::<L>(&sig).unwrap();
        t.open = select(n);
        if t.open {
            eprintln!("signature {n}");
        }

        // the signature itself: the reference for the counters
        t.input("honest", "the signature", &ps, &ppk, &msg, true);

        // every bit of the signature, of the key, and the message
        for bit in 0..8 * sig.len() {
            let what = format!("sig {n} bit {bit}");
            t.bytes("sig-bit", &what, &flip(&sig, bit), &pkb, &msg);
        }
        for bit in 0..8 * pkb.len() {
            let what = format!("sig {n} pk bit {bit}");
            t.bytes("pk-bit", &what, &sig, &flip(&pkb, bit), &msg);
        }
        for bit in 0..8 * msg.len() {
            let what = format!("sig {n} msg bit {bit}");
            t.bytes("msg-bit", &what, &sig, &pkb, &flip(&msg, bit));
        }
        t.bytes("msg-bit", "empty message", &sig, &pkb, &[]);

        // every bit of the commitment curve, with the canonical hints of
        // the new curve (the real verifier), and with the hint check off
        for bit in 0..2 * L::P_BITS as usize {
            let Ok(s) = parse_signature::<L>(&flip(&sig, bit)) else {
                continue;
            };
            let what = format!("sig {n} A_com bit {bit}");
            if let Some(c) = with_canonical_com(&s) {
                t.input("acom-bit+canonical-hints", &what, &c, &ppk, &msg, true);
            }
            t.input("acom-bit, hint check off", &what, &s, &ppk, &msg, false);
        }
        // every bit of the key's curve with its canonical hints
        for bit in 0..8 * L::FP2_BYTES {
            let Ok(p) = parse_public_key::<L>(&flip(&pkb, bit)) else {
                continue;
            };
            if let Some(c) = with_canonical_pk(&p) {
                let what = format!("sig {n} A_pk bit {bit}");
                t.input("apk-bit+canonical-hints", &what, &ps, &c, &msg, true);
            }
        }

        // the top bit of the scalars: the seven subsets
        for subset in 1..8u8 {
            let mut s = ps.clone();
            if subset & 1 != 0 {
                s.a = s.a ^ top;
            }
            if subset & 2 != 0 {
                s.b = s.b ^ top;
            }
            if subset & 4 != 0 {
                s.c_or_d = s.c_or_d ^ top;
            }
            let class = if subset & 4 != 0 {
                "top-bit, with the third scalar"
            } else {
                "top-bit"
            };
            let what = format!("sig {n} top bits {subset:03b} (c_or_d, b, a)");
            t.input(class, &what, &s, &ppk, &msg, true);
        }
        // the negations
        for subset in 1..8u8 {
            let mut s = ps.clone();
            if subset & 1 != 0 {
                s.a = neg(s.a);
            }
            if subset & 2 != 0 {
                s.b = neg(s.b);
            }
            if subset & 4 != 0 {
                s.c_or_d = neg(s.c_or_d);
            }
            let class = if subset == 7 {
                "negation"
            } else {
                "negation of some scalars"
            };
            let what = format!("sig {n} negated {subset:03b} (c_or_d, b, a)");
            t.input(class, &what, &s, &ppk, &msg, true);
        }

        // a and b both even
        let even = |x: W| x & (mask ^ W::ONE);
        let both_even: [(W, W, &str); 6] = [
            (even(ps.a), even(ps.b), "low bits cleared"),
            (W::from_u64(0), W::from_u64(0), "a = b = 0"),
            (W::from_u64(0), W::from_u64(2), "a = 0, b = 2"),
            (W::from_u64(2), W::from_u64(0), "a = 2, b = 0"),
            (top, top, "a = b = 2^(r-1)"),
            (even(ps.a), W::from_u64(0), "a even, b = 0"),
        ];
        for (a, b, name) in both_even {
            for (cd, cd_name) in [
                (ps.c_or_d, "kept"),
                (W::from_u64(0), "0"),
                (W::from_u64(1), "1"),
            ] {
                let mut s = ps.clone();
                (s.a, s.b, s.c_or_d) = (a, b, cd);
                let what = format!("sig {n} {name}, c_or_d {cd_name}");
                t.input("both-even", &what, &s, &ppk, &msg, true);
            }
        }

        // scalars with zeros and ones
        let z = W::from_u64(0);
        let o = W::from_u64(1);
        let simple: [(W, W, W, &str); 14] = [
            (z, ps.b, ps.c_or_d, "a = 0"),
            (ps.a, z, ps.c_or_d, "b = 0"),
            (ps.a, ps.b, z, "c_or_d = 0"),
            (o, z, z, "(1, 0, 0)"),
            (z, o, z, "(0, 1, 0)"),
            (o, z, o, "(1, 0, 1)"),
            (z, o, o, "(0, 1, 1)"),
            (o, o, z, "(1, 1, 0)"),
            (o, o, o, "(1, 1, 1)"),
            (mask, mask, mask, "all ones"),
            (o, z, ps.c_or_d, "(1, 0, c_or_d)"),
            (z, o, ps.c_or_d, "(0, 1, c_or_d)"),
            (ps.b, ps.a, ps.c_or_d, "a and b swapped"),
            (ps.a, ps.b, ps.a, "c_or_d = a"),
        ];
        for (a, b, cd, name) in simple {
            let mut s = ps.clone();
            (s.a, s.b, s.c_or_d) = (a, b, cd);
            t.input(
                "zero-and-one scalars",
                &format!("sig {n} {name}"),
                &s,
                &ppk,
                &msg,
                true,
            );
        }

        // other good degrees: the neighbours, and 2^e - p for the small
        // primes and for p = a1^2 + 2^(2m) over the range of m and past it
        let mut degrees: Vec<(U6, String)> = Vec::new();
        for dir in [true, false] {
            let mut q = ps.q;
            let mut found = 0;
            while found < 3 {
                q = if dir {
                    q.wrapping_add(&U6::from_u64(4))
                } else {
                    q.wrapping_sub(&U6::from_u64(4))
                };
                if is_good_degree(e, &q) {
                    found += 1;
                    degrees.push((q, format!("good neighbour {found} {dir}")));
                }
            }
        }
        for p in [5u64, 13, 17, 29, 37, 41, 257, 65537] {
            let q = U6::pow2(e).wrapping_sub(&U6::from_u64(p));
            degrees.push((q, format!("2^e - {p}")));
        }
        for m in [1u32, 2, 3, 10, 20, 30, 38, 39, 40, 41, 42, 50, 60] {
            if 2 * m + 1 < e {
                if let Some((q, a1)) = degree_with_m(e, m) {
                    degrees.push((q, format!("2^e - ({a1}^2 + 2^{})", 2 * m)));
                }
            }
        }
        degrees.push((U6::from_u64(3), "q = 3".into()));
        degrees.push((U6::from_u64(7), "q = 7".into()));
        for (q, name) in &degrees {
            let mut s = ps.clone();
            s.q = *q;
            let what = format!("sig {n} q: {name}");
            t.input("other degree", &what, &s, &ppk, &msg, true);
            // and with scalars that are not the signature's
            s.a = o;
            s.b = z;
            s.c_or_d = z;
            t.input(
                "other degree, scalars (1, 0, 0)",
                &what,
                &s,
                &ppk,
                &msg,
                true,
            );
            s.a = xs.w(r) | W::ONE;
            s.b = xs.w(r);
            s.c_or_d = xs.w(r);
            t.input("other degree, random scalars", &what, &s, &ppk, &msg, true);
        }

        // random scalars under the signature's degree
        for k in 0..random {
            let mut s = ps.clone();
            s.a = xs.w(r);
            s.b = xs.w(r);
            s.c_or_d = xs.w(r);
            if k % 3 == 1 {
                s.a = ps.a;
            }
            if k % 3 == 2 {
                s.c_or_d = ps.c_or_d;
            }
            let what = format!("sig {n} random scalars {k}");
            t.input("random scalars", &what, &s, &ppk, &msg, true);
        }

        // crafted curves, each with its canonical hints
        let curves: Vec<(Fp2<L>, &str)> = vec![
            (ppk.a_pk.clone(), "A = A_pk (as the commitment only)"),
            (small(0), "A = 0"),
            (small(6), "A = 6"),
            (small(6).neg(), "A = -6"),
            (small(2), "A = 2"),
            (small(2).neg(), "A = -2"),
            (small(1), "A = 1"),
            (small(3), "A = 3"),
            (i.clone(), "A = i"),
            (i.mul(&small(6)), "A = 6 i"),
            (ppk.a_pk.neg(), "A = -A_pk"),
            (ppk.a_pk.conjugate(), "A = conj(A_pk)"),
            (ps.a_com.neg(), "A = -A_com"),
            (ps.a_com.conjugate(), "A = conj(A_com)"),
        ];
        for (a, name) in &curves {
            let mut s = ps.clone();
            s.a_com = a.clone();
            let what = format!("sig {n} commitment {name}");
            match with_canonical_com(&s) {
                Some(c) => {
                    t.input("crafted commitment curve", &what, &c, &ppk, &msg, true);
                    let mut c1 = c.clone();
                    (c1.a, c1.b, c1.c_or_d) = (o, z, z);
                    t.input("crafted commitment curve", &what, &c1, &ppk, &msg, true);
                    let mut c2 = c.clone();
                    (c2.a, c2.b, c2.c_or_d) = (xs.w(r) | W::ONE, xs.w(r), xs.w(r));
                    t.input("crafted commitment curve", &what, &c2, &ppk, &msg, true);
                }
                None => t.input("crafted commitment curve", &what, &s, &ppk, &msg, true),
            }
            let mut p = ppk.clone();
            p.a_pk = a.clone();
            if *name == "A = -A_com" || *name == "A = conj(A_com)" {
                // as a key: the commitment curve itself and its conjugate
                p.a_pk = if *name == "A = -A_com" {
                    ps.a_com.clone()
                } else {
                    ps.a_com.conjugate()
                };
            }
            let what = format!("sig {n} key {name}");
            if bool::from(p.a_pk.ct_equal(&ppk.a_pk)) {
                continue;
            }
            match with_canonical_pk(&p) {
                Some(c) => t.input("crafted key curve", &what, &ps, &c, &msg, true),
                None => t.input("crafted key curve", &what, &ps, &p, &msg, true),
            }
        }
        // the commitment curve with a zero coordinate
        for (a, name) in [
            (
                Fp2::<L>::decode(&{
                    let mut enc = ps.a_com.encode().to_vec();
                    let half = enc.len() / 2;
                    enc[half..].iter_mut().for_each(|b| *b = 0);
                    enc
                }),
                "Im(A_com) = 0",
            ),
            (
                Fp2::<L>::decode(&{
                    let mut enc = ps.a_com.encode().to_vec();
                    let half = enc.len() / 2;
                    enc[..half].iter_mut().for_each(|b| *b = 0);
                    enc
                }),
                "Re(A_com) = 0",
            ),
        ] {
            let mut s = ps.clone();
            s.a_com = a.expect("a field element");
            let what = format!("sig {n} commitment {name}");
            let c = with_canonical_com(&s).unwrap_or(s);
            t.input("crafted commitment curve", &what, &c, &ppk, &msg, true);
        }
    }
}
