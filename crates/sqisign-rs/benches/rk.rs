//! Cycle counts of the randomisable keys at level I, in `rdtsc` megacycles,
//! as a markdown table: `RandPK`, `RandSK`, `VerKey`, the signing key of a
//! MIKE secret, one silent-payment scan step (a MIKE shared secret, then
//! `RandPK`), and signing and verifying under a derived key next to the
//! same under its master key. Run on one pinned core:
//!
//!     cargo bench -p sqisign-rs --features mike-compat --bench rk --no-run
//!     taskset -c 2 cargo bench -p sqisign-rs --features mike-compat --bench rk
//!
//! Seeds are fixed. Signing is variable time; its median and mean are both
//! printed.

use mike_rs::mike::MIKE_P324_3;
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::{generate, Level1, PublicKey, Signature, SigningKey};
use sqisign_verify::rk::hd::silent_payment_output;
use sqisign_verify::rng::Rng;
use std::hint::black_box;

fn rdtsc() -> u64 {
    #[cfg(target_arch = "x86_64")]
    unsafe {
        core::arch::x86_64::_rdtsc()
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        0
    }
}

/// A deterministic `rand_core` generator over the crate's SHAKE stream.
struct Det(ShakeRng);
impl rand_core::RngCore for Det {
    fn next_u32(&mut self) -> u32 {
        let mut b = [0u8; 4];
        self.fill_bytes(&mut b);
        u32::from_le_bytes(b)
    }
    fn next_u64(&mut self) -> u64 {
        let mut b = [0u8; 8];
        self.fill_bytes(&mut b);
        u64::from_le_bytes(b)
    }
    fn fill_bytes(&mut self, dest: &mut [u8]) {
        assert!(self.0.fill(dest));
    }
    fn try_fill_bytes(&mut self, dest: &mut [u8]) -> Result<(), rand_core::Error> {
        self.fill_bytes(dest);
        Ok(())
    }
}
impl rand_core::CryptoRng for Det {}

/// Median and mean, in megacycles, of `n` runs of `f(i)`.
fn measure(n: usize, mut f: impl FnMut(usize)) -> (f64, f64) {
    let mut samples = Vec::with_capacity(n);
    for i in 0..n {
        let t = rdtsc();
        f(i);
        samples.push(rdtsc() - t);
    }
    samples.sort_unstable();
    let median = samples[n / 2] as f64 / 1e6;
    let mean = samples.iter().sum::<u64>() as f64 / n as f64 / 1e6;
    (median, mean)
}

fn row(name: &str, n: usize, (median, mean): (f64, f64)) {
    println!("| {name} | {median:.1} | {mean:.1} | {n} |");
}

fn rho(i: usize) -> [u8; 32] {
    let mut out = [0u8; 32];
    assert!(ShakeRng::new(&(i as u64).to_le_bytes(), b"bench-rho").fill(&mut out));
    out
}

fn main() {
    let mut rng = Det(ShakeRng::new(b"rk bench", b"bench"));
    let (pk, sk): (PublicKey<Level1>, SigningKey<Level1>) = generate(&mut rng);
    let child_sk = sk.randomise(&rho(0)).expect("RandSK");
    let child_pk = pk.randomise(&rho(0)).expect("RandPK");
    assert_eq!(child_sk.public_key().to_bytes(), child_pk.to_bytes());

    println!("| operation, level I | median (Mcycles) | mean (Mcycles) | runs |");
    println!("|---|---|---|---|");

    let n = 50;
    row(
        "key generation",
        n,
        measure(n, |_| {
            black_box(generate::<Level1>(&mut rng));
        }),
    );
    let n = 200;
    row(
        "RandPK",
        n,
        measure(n, |i| {
            black_box(pk.randomise(&rho(i)).expect("RandPK"));
        }),
    );
    let n = 100;
    row(
        "RandSK",
        n,
        measure(n, |i| {
            black_box(sk.randomise(&rho(i)).expect("RandSK"));
        }),
    );
    row(
        "VerKey",
        n,
        measure(n, |_| {
            assert!(black_box(child_sk.ver_key(&child_pk, &mut rng)));
        }),
    );

    // MIKE: key pairs from the vendored reference, seeded
    let n = 100;
    let mike: Vec<_> = (0..n)
        .map(|i| {
            let mut seed = [0u8; 48];
            assert!(ShakeRng::new(&(i as u64).to_le_bytes(), b"bench-mike").fill(&mut seed));
            MIKE_P324_3.keygen_seeded(&seed).expect("mike keygen")
        })
        .collect();
    let secrets: Vec<_> = mike.iter().map(|(_, s)| s.encode()).collect();
    row(
        "signing key of a MIKE secret",
        n,
        measure(n, |i| {
            black_box(SigningKey::<Level1>::from_mike_secret(&secrets[i]).expect("derivation"));
        }),
    );
    let bob_vk = PublicKey::<Level1>::from_mike_bytes(&mike[0].0.encode()).expect("re-encoding");
    let bob_sk = &mike[0].1;
    row(
        "public key from MIKE bytes",
        n,
        measure(n, |i| {
            black_box(
                PublicKey::<Level1>::from_mike_bytes(&mike[i].0.encode()).expect("re-encoding"),
            );
        }),
    );
    row(
        "MIKE shared secret (mike_rs)",
        n,
        measure(n, |i| {
            black_box(bob_sk.shared_secret(&mike[i].0).expect("shared secret"));
        }),
    );
    // one scan step: the recipient's shared secret with one input key, then
    // the candidate output key
    row(
        "silent-payment scan step",
        n,
        measure(n, |i| {
            let shared = bob_sk.shared_secret(&mike[i].0).expect("shared secret");
            black_box(silent_payment_output(&bob_vk, &shared, 0).expect("RandPK"));
        }),
    );

    // signing and verifying, master next to derived
    let n = 200;
    let msg = |i: usize| format!("message {i}").into_bytes();
    let mut master_sigs: Vec<Signature<Level1>> = Vec::with_capacity(n);
    row(
        "sign, master key",
        n,
        measure(n, |i| {
            master_sigs.push(sk.sign(&msg(i), &mut rng).expect("sign"))
        }),
    );
    let mut child_sigs: Vec<Signature<Level1>> = Vec::with_capacity(n);
    row(
        "sign, derived key",
        n,
        measure(n, |i| {
            child_sigs.push(child_sk.sign(&msg(i), &mut rng).expect("sign"))
        }),
    );
    row(
        "verify, master key",
        n,
        measure(n, |i| {
            assert!(black_box(pk.verify(&msg(i), &master_sigs[i])).is_ok())
        }),
    );
    row(
        "verify, derived key",
        n,
        measure(n, |i| {
            assert!(black_box(child_pk.verify(&msg(i), &child_sigs[i])).is_ok())
        }),
    );
}
