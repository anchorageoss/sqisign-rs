//! Measurement only (fork sync of 2026-12-21): verification from bytes at
//! levels I, III and V, dimension 2 (the round-3 signature) and the
//! dimension-4 main verifier (compact format; two kernel points, one
//! half-chain, the lighter setup, no primality test), in one build.
//!
//! Usage: sync_verify_cost <label> [keys] [signatures per key] [passes]
//! (defaults 4, 5, 10: 200 verifications per level and dimension). The label
//! names the build in the output; the program cannot see which inversion the
//! verifier crate was built with, so it also times one inversion in F_p.
//!
//! A verification is from bytes: decode the key, decode the signature,
//! verify. Every one must accept; the program stops on a rejection. Key
//! generation and signing are not timed. Medians and quartiles, in
//! megacycles (rdtsc). Pin the process to one idle core with taskset.
//!
//! Build with `--features compact`; add `sqisign-verify/exp-inv` for the
//! inversion by exponentiation.

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign,
    compact_signature_bytes,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{keygen, level1, level3, level5, sign, Params};
use sqisign_verify::fp::{Fp, FpBackend};
use sqisign_verify::hd::{hd_verify_bytes_with, HdLevel, AGGRESSIVE_OPTIONS};
use sqisign_verify::precomp::PrimePrecomp;
use sqisign_verify::sqisign::{
    public_key_from_bytes, public_key_to_bytes, signature_from_bytes, signature_to_bytes, verify,
};
use sqisign_verify::{P324_3, P500_27, P664_17};
use std::hint::black_box;

#[cfg(target_arch = "x86_64")]
fn ticks() -> u64 {
    // SAFETY: rdtsc is available on every x86-64 CPU.
    unsafe { core::arch::x86_64::_rdtsc() }
}
#[cfg(not(target_arch = "x86_64"))]
fn ticks() -> u64 {
    0
}

/// The value at the fraction `q` of the sorted samples.
fn quantile(sorted: &[f64], q: f64) -> f64 {
    let pos = q * (sorted.len() - 1) as f64;
    let (lo, hi) = (pos.floor() as usize, pos.ceil() as usize);
    sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo as f64)
}

fn row(label: &str, level: &str, what: &str, mut mc: Vec<f64>) {
    mc.sort_by(|a, b| a.partial_cmp(b).unwrap());
    println!(
        "{label} | level {level:<3} | {what:<28} | median {:>9.3} Mc | q1 {:>9.3} | q3 {:>9.3} | min {:>9.3} | max {:>9.3} | n = {}",
        quantile(&mc, 0.5),
        quantile(&mc, 0.25),
        quantile(&mc, 0.75),
        mc[0],
        mc[mc.len() - 1],
        mc.len(),
    );
}

/// FNV-1a over the inputs of a level, to tell whether two builds verified
/// the same bytes.
fn fnv(h: &mut u64, bytes: &[u8]) {
    for b in bytes {
        *h ^= *b as u64;
        *h = h.wrapping_mul(0x100_0000_01b3);
    }
}

struct Counts {
    keys: usize,
    sigs: usize,
    passes: usize,
}

fn level<L: HdLevel + FpBackend + PrimePrecomp, const N: usize>(
    label: &str,
    name: &str,
    params: &Params<N>,
    n: &Counts,
) {
    let vp = &params.verify;
    let mut h = 0xcbf2_9ce4_8422_2325u64;

    // one inversion in F_p, as a check of which inversion this build has
    let x = Fp::<L>::from_small(0x1234_5678_9abc_def1);
    let mut inv = Vec::new();
    for _ in 0..200 {
        let c = ticks();
        let y = black_box(&x).inv();
        inv.push(ticks().wrapping_sub(c) as f64 / 1e6);
        black_box(y);
    }
    row(label, name, "one inversion in F_p", inv);

    // dimension 2
    let mut rng = ShakeRng::new(
        format!("sync verify cost, dim 2, {name}").as_bytes(),
        b"tst",
    );
    let mut keys = Vec::new();
    let mut signed = Vec::new();
    for k in 0..n.keys {
        let (pk, sk) = keygen::<L, N>(params, &mut rng).expect("keygen");
        let mut pkb = vec![0u8; vp.publickey_bytes];
        assert_eq!(public_key_to_bytes(&pk, &mut pkb), vp.publickey_bytes);
        fnv(&mut h, &pkb);
        for i in 0..n.sigs {
            let msg = format!("sync verify cost, dim 2, {name}, key {k}, message {i}").into_bytes();
            let sig = sign::<L, N>(params, &pk, &sk, &msg, &mut rng).expect("sign");
            let mut sigb = vec![0u8; vp.signature_bytes];
            assert_eq!(
                signature_to_bytes(vp, &sig, &mut sigb),
                Some(vp.signature_bytes)
            );
            fnv(&mut h, &sigb);
            signed.push((k, msg, sigb));
        }
        keys.push(pkb);
    }
    let mut mc = Vec::new();
    for _ in 0..n.passes {
        for (k, msg, sigb) in &signed {
            let pkb = &keys[*k];
            let c = ticks();
            let pk = public_key_from_bytes::<L>(vp, black_box(pkb)).expect("key bytes");
            let sig = signature_from_bytes::<L>(vp, black_box(sigb)).expect("signature bytes");
            let ok = verify(vp, &pk, &sig, msg);
            mc.push(ticks().wrapping_sub(c) as f64 / 1e6);
            assert!(ok, "{name}: dimension 2 rejected an honest signature");
        }
    }
    row(label, name, "dimension 2, from bytes", mc);

    // dimension 4, main verifier
    let (pk_len, sig_len) = (
        compact_public_key_bytes::<L>(),
        compact_signature_bytes::<L>(),
    );
    let mut rng = ShakeRng::new(
        format!("sync verify cost, dim 4, {name}").as_bytes(),
        b"tst",
    );
    let mut keys = Vec::new();
    let mut signed = Vec::new();
    for k in 0..n.keys {
        let (pk, sk) = compact_keygen::<L, N>(params, &mut rng).expect("keygen");
        let mut pkb = vec![0u8; pk_len];
        assert_eq!(compact_public_key_to_bytes(&pk, &mut pkb), Some(pk_len));
        fnv(&mut h, &pkb);
        for i in 0..n.sigs {
            let msg = format!("sync verify cost, dim 4, {name}, key {k}, message {i}").into_bytes();
            let mut sigb = vec![0u8; sig_len];
            let m =
                compact_sign::<L, N>(params, &pk, &sk, &msg, &mut rng, &mut sigb).expect("sign");
            assert_eq!(m, sig_len);
            fnv(&mut h, &sigb);
            signed.push((k, msg, sigb));
        }
        keys.push(pkb);
    }
    let mut mc = Vec::new();
    for _ in 0..n.passes {
        for (k, msg, sigb) in &signed {
            let pkb = &keys[*k];
            let c = ticks();
            let v = hd_verify_bytes_with::<L>(
                black_box(sigb),
                black_box(pkb),
                msg,
                &AGGRESSIVE_OPTIONS,
            )
            .0;
            mc.push(ticks().wrapping_sub(c) as f64 / 1e6);
            assert_eq!(v, Ok(()), "{name}: the main verifier rejected");
        }
    }
    row(label, name, "dimension 4, main verifier", mc);
    println!(
        "{label} | level {name:<3} | sizes: dim 2 key {} B, signature {} B; dim 4 key {pk_len} B, signature {sig_len} B | inputs fnv {h:016x}",
        vp.publickey_bytes, vp.signature_bytes
    );
}

fn main() {
    let mut args = std::env::args().skip(1);
    let label = args.next().expect("a label for the build");
    let mut num = |d: usize| args.next().map_or(d, |a| a.parse().expect("a count"));
    let n = Counts {
        keys: num(4),
        sigs: num(5),
        passes: num(10),
    };
    println!(
        "{label} | field kernels: {} | {} keys x {} signatures x {} passes per level and dimension",
        sqisign_verify::fp::arithmetic_backend(),
        n.keys,
        n.sigs,
        n.passes
    );
    level::<P324_3, { sqisign_rs::precomp::p324_3::IBZ_NLIMBS }>(&label, "I", &level1(), &n);
    level::<P500_27, { sqisign_rs::precomp::p500_27::IBZ_NLIMBS }>(&label, "III", &level3(), &n);
    level::<P664_17, { sqisign_rs::precomp::p664_17::IBZ_NLIMBS }>(&label, "V", &level5(), &n);
}
