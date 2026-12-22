//! SIGNET (signcryption suite from isogenies), level I: what the suite adds
//! to its primitives. Feature `masked`.
//!
//! This is NOT a test of the signature or of MIKE. It runs the part of a
//! signcryption that is new in SIGNET-Unlinkable and SIGNET-Binding:
//!
//! * sender: one ephemeral curve (a walk of `k` steps from `E_0`, the shape
//!   of a MIKE key), then attempts that KEEP that curve and draw a new walk
//!   each time: masked commitment (one conversion), for SIGNET-Binding the
//!   tag of that commitment, and a signature on the message (with the tag);
//! * receiver: the walk from the ephemeral curve to the commitment, the tag,
//!   and the unchanged verifier.
//!
//! Signatures are in the 128-byte (aggressive) format and are checked by its
//! full (strict) verifier, as in the paper.
//!
//! Not run: MIKE's shared secret and the symmetric cipher. The shared secret
//! is replaced by 32 random bytes, which is all that the tag needs here.
//!
//! `SIGNET_KEYS` signing keys (default 5), `SIGNET_RUNS` ciphertexts for each
//! key and each scheme (default 4).
//!
//! cargo test --release --features masked --test masked_commitment -- --nocapture
#![cfg(feature = "masked")]

use std::time::Instant;

use sqisign_rs::compact::{
    compact_keygen, compact_public_key_bytes, compact_public_key_to_bytes, compact_sign,
    compact_sign_on_commitment, compact_signature_bytes, CompactSignError,
};
use sqisign_rs::masked::{ephemeral, mask_commitment, recompute_commitment};
use sqisign_rs::mp::{Ibz, Rng, ShakeRng};
use sqisign_rs::sqisign::level1;
use sqisign_verify::hd::{
    aggressive_verify_strict_bytes, compact_to_aggressive_bytes, parse_signature,
};
use sqisign_verify::P324_3;

const N1: usize = sqisign_rs::precomp::p324_3::IBZ_NLIMBS;
/// The length of a MIKE walk at this prime.
const K: u32 = 228;
/// Bytes of the tag of SIGNET-Binding at level I.
const TAG: usize = 16;
/// Bytes of the walk's scalar, of the cipher's code, and of a curve.
const WALK: usize = 29;
const CODE: usize = 16;
const CURVE: usize = 82;
const WHAT: &str = "SIGNET signcryption suite, level I";

#[derive(Clone, Copy, PartialEq)]
enum Scheme {
    Unlinkable,
    Binding,
}

impl Scheme {
    fn name(self) -> &'static str {
        match self {
            Scheme::Unlinkable => "SIGNET-Unlinkable",
            Scheme::Binding => "SIGNET-Binding",
        }
    }
}

#[derive(Default, Clone, Copy)]
struct Sums {
    ciphertexts: u32,
    attempts: u32,
    walks_redrawn: u32,
    sender: f64,
    receiver_walk: f64,
    verify: f64,
}

fn env(name: &str, default: usize) -> usize {
    std::env::var(name)
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(default)
}

/// The tag of SIGNET-Binding: a hash of the label, the shared secret, the
/// ephemeral curve, the receiver's key and the commitment.
fn tag(shared: &[u8], a_e: &[u8], receiver: &[u8], a_com: &[u8]) -> [u8; TAG] {
    let mut out = [0u8; TAG];
    let mut xof = ShakeRng::from_parts(&[
        b"SIGNET-Binding, one receiver, tag",
        shared,
        a_e,
        receiver,
        a_com,
    ]);
    xof.fill(&mut out);
    out
}

#[test]
fn signet_sender_and_receiver() {
    let keys = env("SIGNET_KEYS", 5);
    let runs = env("SIGNET_RUNS", 4);
    let params = level1();
    let mut rng = ShakeRng::new(b"SIGNET experiment", b"tst");
    let sig_len = compact_signature_bytes::<P324_3>();
    let msg = b"SIGNET: signed, sealed, detached";

    println!();
    println!("==== {WHAT} ====");
    println!("==== what the suite adds to its primitives; MIKE and the cipher are NOT run ====");
    println!(
        "==== {keys} signing keys, {runs} ciphertexts for each key and each scheme ===="
    );

    let schemes = [Scheme::Unlinkable, Scheme::Binding];
    let mut total = [Sums::default(); 2];
    let (mut plain_time, mut plain_count) = (0f64, 0u32);
    // bytes of a signature in the 128-byte format (set by the first one made)
    let mut short_len = 0usize;

    for key in 1..=keys {
        let (pk, sk) = compact_keygen::<P324_3, N1>(&params, &mut rng).expect("keygen");
        let mut pkb = vec![0u8; compact_public_key_bytes::<P324_3>()];
        compact_public_key_to_bytes(&pk, &mut pkb).unwrap();

        // the reference: plain signatures under this key
        let mut key_plain = 0f64;
        for _ in 0..runs {
            let mut plain = vec![0u8; sig_len];
            let mut short = vec![0u8; sig_len];
            let t = Instant::now();
            compact_sign::<P324_3, N1>(&params, &pk, &sk, msg, &mut rng, &mut plain)
                .expect("plain signature");
            let n = compact_to_aggressive_bytes::<P324_3>(&plain, &mut short)
                .expect("plain signature, 128-byte format");
            key_plain += t.elapsed().as_secs_f64();
            short_len = n;
            assert!(aggressive_verify_strict_bytes::<P324_3>(&short[..n], &pkb, msg).is_ok());
        }
        plain_time += key_plain;
        plain_count += runs as u32;

        for (s, scheme) in schemes.iter().enumerate() {
            let mut here = Sums::default();
            for _ in 0..runs {
                // stand-ins for what MIKE would give
                let mut shared = [0u8; 32];
                let mut receiver = [0u8; CURVE];
                assert!(rng.fill(&mut shared) && rng.fill(&mut receiver));

                // ---- sender ----
                let t = Instant::now();
                let eph = ephemeral::<P324_3, N1>(&params, K, &mut rng).expect("ephemeral");
                let a_e = eph.curve.a.encode();
                let mut sig = vec![0u8; sig_len];
                let mut short = vec![0u8; sig_len];
                let (masked, signed) = loop {
                    here.attempts += 1;
                    assert!(here.attempts < 64 * (runs as u32 + 1), "too many attempts");
                    // the ephemeral curve is kept; only the walk is drawn again
                    let masked = match mask_commitment(&params, &eph, &mut rng) {
                        Ok(m) => m,
                        Err(_) => {
                            here.walks_redrawn += 1;
                            continue;
                        }
                    };
                    let mut signed = msg.to_vec();
                    if *scheme == Scheme::Binding {
                        let a_com = masked.commitment.curve.a.encode();
                        signed.extend_from_slice(&tag(&shared, &a_e, &receiver, &a_com));
                    }
                    match compact_sign_on_commitment(
                        &params,
                        &pk,
                        &sk,
                        &signed,
                        &mut rng,
                        &mut sig,
                        &masked.commitment,
                    ) {
                        Ok(n) => {
                            assert_eq!(n, sig_len);
                            let m = compact_to_aggressive_bytes::<P324_3>(&sig, &mut short)
                                .expect("128-byte format");
                            assert_eq!(m, short_len);
                            break (masked, signed);
                        }
                        Err(CompactSignError::NoGoodResponse) => continue,
                        Err(e) => panic!("{}: sign: {e:?}", scheme.name()),
                    }
                };
                here.sender += t.elapsed().as_secs_f64();

                // ---- receiver: A_e and w give the commitment ----
                let t = Instant::now();
                let again = recompute_commitment::<P324_3, N1>(&eph.curve.a, &masked.w, K)
                    .expect("receiver's walk");
                here.receiver_walk += t.elapsed().as_secs_f64();
                assert!(
                    bool::from(again.a.ct_equal(&masked.commitment.curve.a)),
                    "{}: the receiver recomputes the commitment",
                    scheme.name()
                );
                let parsed = parse_signature::<P324_3>(&sig).expect("parse");
                assert!(
                    bool::from(parsed.a_com.ct_equal(&again.a)),
                    "{}: the signature carries the recomputed commitment",
                    scheme.name()
                );
                // another walk gives another commitment
                let other = masked.w.add(&Ibz::one()).mod2exp(K);
                let wrong = recompute_commitment::<P324_3, N1>(&eph.curve.a, &other, K).unwrap();
                assert!(!bool::from(wrong.a.ct_equal(&again.a)));

                // ---- receiver: the tag, and the unchanged verifier ----
                let mut expect = msg.to_vec();
                if *scheme == Scheme::Binding {
                    let t = tag(&shared, &a_e, &receiver, &again.a.encode());
                    expect.extend_from_slice(&t);
                    // the signature is on the message with its tag, not on the message
                    assert!(
                        aggressive_verify_strict_bytes::<P324_3>(&short[..short_len], &pkb, msg)
                            .is_err()
                    );
                    // and a tag for another receiver does not verify
                    let mut elsewhere = receiver;
                    elsewhere[0] ^= 1;
                    let mut moved = msg.to_vec();
                    moved.extend_from_slice(&tag(&shared, &a_e, &elsewhere, &again.a.encode()));
                    assert!(aggressive_verify_strict_bytes::<P324_3>(
                        &short[..short_len],
                        &pkb,
                        &moved
                    )
                    .is_err());
                }
                assert_eq!(expect, signed);
                let t = Instant::now();
                assert!(aggressive_verify_strict_bytes::<P324_3>(
                    &short[..short_len],
                    &pkb,
                    &expect
                )
                .is_ok());
                here.verify += t.elapsed().as_secs_f64();
                here.ciphertexts += 1;
            }
            let n = here.ciphertexts as f64;
            println!(
                "[{WHAT}] key {key}/{keys}, {}: sender {:.1} ms ({:.2} x a plain signature of this key), {:.2} attempts per ciphertext, all {} round trips accepted",
                scheme.name(),
                1e3 * here.sender / n,
                here.sender / key_plain,
                here.attempts as f64 / n,
                here.ciphertexts,
            );
            let t = &mut total[s];
            t.ciphertexts += here.ciphertexts;
            t.attempts += here.attempts;
            t.walks_redrawn += here.walks_redrawn;
            t.sender += here.sender;
            t.receiver_walk += here.receiver_walk;
            t.verify += here.verify;
        }
    }

    let plain_ms = 1e3 * plain_time / plain_count as f64;
    println!();
    println!("==== {WHAT}: summary over {keys} keys ====");
    println!(
        "plain signature (reference, {plain_count} signatures of {short_len} bytes): {plain_ms:.1} ms"
    );
    for (s, scheme) in schemes.iter().enumerate() {
        let t = &total[s];
        let n = t.ciphertexts as f64;
        let detached = short_len + if *scheme == Scheme::Binding { TAG } else { 0 };
        println!("-- {} ({} ciphertexts) --", scheme.name(), t.ciphertexts);
        println!(
            "   sender: ephemeral curve, masked commitment, signature   {:8.1} ms = {:.2} x plain",
            1e3 * t.sender / n,
            (1e3 * t.sender / n) / plain_ms
        );
        println!(
            "   attempts per ciphertext {:.2} (walks drawn again before signing: {})",
            t.attempts as f64 / n,
            t.walks_redrawn
        );
        println!(
            "   receiver: walk to the commitment                        {:8.1} ms",
            1e3 * t.receiver_walk / n
        );
        println!(
            "   receiver: verification (full verifier, 128-byte format) {:8.1} ms",
            1e3 * t.verify / n
        );
        println!(
            "   bytes: ciphertext overhead {} = {} + {} + {} + {}; detached signature {}",
            CURVE + (short_len - CURVE) + WALK + CODE,
            CURVE,
            short_len - CURVE,
            WALK,
            CODE,
            detached
        );
    }
    println!("==== {WHAT}: MIKE's shared secret and the cipher are not included ====");
    println!("==== {WHAT}: done, every round trip accepted ====");
}
