//! The compact signer with its response lattice reduced once per commitment
//! signs exactly as the signer that reduced it for every sample
//! (SECENG-2852). Features `compact` and `reference-loop`.
//!
//! For the same key, message and randomness the two paths must give the
//! same signature bytes, the same number of lattice samples, the same
//! number of goodness tests and the same number of abandoned commitments:
//! 1000 messages at level I, 200 each at levels III and V, under several
//! keys, every signature verified. A second run at each level uses a
//! sampling budget of 8 per commitment, so that most signatures go through
//! several commitments and the randomness left after an abandoned loop
//! feeds the next one: a path that consumed randomness differently would
//! sign differently.
#![cfg(all(feature = "compact", feature = "reference-loop"))]

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes,
    compact_sign_stats_reference, compact_sign_stats_with_budget, compact_signature_bytes,
    CompactSignStats,
};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5, Params};
use sqisign_verify::hd::{hd_verify_bytes, HdLevel};
use sqisign_verify::{P324_3, P500_27, P664_17};

const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
const N3: usize = sqisign_rs::precomp::p500_27::IBZ_NLIMBS;
const N5: usize = sqisign_rs::precomp::p664_17::IBZ_NLIMBS;

/// The signer's own budget (`MAX_RESPONSE_TRIES`).
const FULL_BUDGET: usize = 4096;

/// `messages` messages under one key, both paths on the same randomness.
/// Returns the counts of every signature.
fn one_key<L: HdLevel, const N: usize>(
    params: &Params<N>,
    label: &str,
    key: usize,
    messages: usize,
    budget: usize,
) -> Vec<CompactSignStats> {
    let seed = format!("response loop {label} key {key} budget {budget}");
    let mut r = ShakeRng::new(seed.as_bytes(), b"key");
    let (pk, sk) = compact_keygen::<L, N>(params, &mut r).expect("keygen");
    let mut pkb = vec![0u8; compact_public_key_bytes::<L>()];
    compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
    // one stream per path, read in step
    let mut r_new = ShakeRng::new(seed.as_bytes(), b"sgn");
    let mut r_old = ShakeRng::new(seed.as_bytes(), b"sgn");
    let mut sig_new = vec![0u8; compact_signature_bytes::<L>()];
    let mut sig_old = vec![0u8; compact_signature_bytes::<L>()];
    let mut out = Vec::with_capacity(messages);
    for i in 0..messages {
        let msg = format!("{label} key {key} message {i}").into_bytes();
        let new = compact_sign_stats_with_budget::<L, N>(
            params,
            &pk,
            &sk,
            &msg,
            &mut r_new,
            &mut sig_new,
            budget,
        );
        let old = compact_sign_stats_reference::<L, N>(
            params,
            &pk,
            &sk,
            &msg,
            &mut r_old,
            &mut sig_old,
            budget,
        );
        let (n_new, s_new) = new.expect("the new path signs");
        let (n_old, s_old) = old.expect("the old path signs");
        assert_eq!(s_new, s_old, "{label} key {key} message {i}: counts");
        assert_eq!(n_new, n_old, "{label} key {key} message {i}: length");
        assert_eq!(
            sig_new, sig_old,
            "{label} key {key} message {i}: signature bytes"
        );
        assert_eq!(
            hd_verify_bytes::<L>(&sig_new[..n_new], &pkb, &msg),
            Ok(()),
            "{label} key {key} message {i}: verification"
        );
        out.push(s_new);
    }
    out
}

/// `keys` keys in parallel, `messages` messages each.
fn level<L: HdLevel, const N: usize>(
    params: &Params<N>,
    label: &str,
    keys: usize,
    messages: usize,
    budget: usize,
) -> Vec<CompactSignStats> {
    let all: Vec<Vec<CompactSignStats>> = std::thread::scope(|s| {
        let handles: Vec<_> = (0..keys)
            .map(|k| s.spawn(move || one_key::<L, N>(params, label, k, messages, budget)))
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("a key's thread"))
            .collect()
    });
    let stats: Vec<CompactSignStats> = all.into_iter().flatten().collect();
    let mut samples: Vec<u32> = stats.iter().map(|s| s.response_samples).collect();
    samples.sort_unstable();
    let n = samples.len();
    let mean = samples.iter().map(|&x| x as f64).sum::<f64>() / n as f64;
    let median = (samples[(n - 1) / 2] as f64 + samples[n / 2] as f64) / 2.0;
    let restarts: u32 = stats.iter().map(|s| s.restarts).sum();
    let tests: u64 = stats.iter().map(|s| s.primality_tests as u64).sum();
    eprintln!(
        "level {label}, budget {budget}: {n} signatures under {keys} keys, every one identical on both paths \
         (bytes, samples, goodness tests, restarts) and verified; samples per signature: mean {mean:.2}, \
         median {median:.1}, min {}, max {}; goodness tests {tests}; abandoned commitments {restarts}",
        samples[0],
        samples[n - 1]
    );
    stats
}

#[test]
fn level1_1000_messages() {
    let stats = level::<P324_3, N1>(&level1(), "I", 10, 100, FULL_BUDGET);
    assert_eq!(stats.len(), 1000);
}

#[test]
fn level3_200_messages() {
    let stats = level::<P500_27, N3>(&level3(), "III", 8, 25, FULL_BUDGET);
    assert_eq!(stats.len(), 200);
}

#[test]
fn level5_200_messages() {
    let stats = level::<P664_17, N5>(&level5(), "V", 8, 25, FULL_BUDGET);
    assert_eq!(stats.len(), 200);
}

/// Several commitments per signature: the two paths stay in step across
/// abandoned commitments.
#[test]
fn small_budget_restarts() {
    let s1 = level::<P324_3, N1>(&level1(), "I", 4, 25, 8);
    let s3 = level::<P500_27, N3>(&level3(), "III", 4, 10, 8);
    let s5 = level::<P664_17, N5>(&level5(), "V", 4, 10, 8);
    for (label, s) in [("I", &s1), ("III", &s3), ("V", &s5)] {
        let restarts: u32 = s.iter().map(|x| x.restarts).sum();
        assert!(
            restarts as usize > s.len(),
            "level {label}: the small budget should abandon commitments"
        );
    }
}
