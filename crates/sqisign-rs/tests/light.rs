//! The verifier with the lighter fixed part (`HdVerifyOptions::light`),
//! with and without its primality test (`skip_primality`), against the
//! verifier without either, all with two points and one half-chain: the
//! same verdict, with the same reason, on honest signatures at the three
//! levels and on single-bit flips of a signature.
#![cfg(feature = "compact")]

use sqisign_rs::compact::{compact_keygen, compact_public_key_to_bytes, compact_sign};
use sqisign_rs::mp::ShakeRng;
use sqisign_rs::sqisign::{level1, level3, level5};
use sqisign_verify::hd::{
    challenge_limbs, hd_verify_with, parse_public_key, parse_signature, HalfChains, HdSignature,
    HdVerifyOptions, KernelPoints,
};
use sqisign_verify::{P324_3, P500_27, P664_17};

macro_rules! light_level {
    ($P:ty, $N:expr, $params:expr, $pkb:expr, $sgb:expr, $sigs:expr, $flipped:expr, $step:expr) => {{
        type P = $P;
        const N: usize = $N;
        let params = $params;
        let mut r = ShakeRng::new(b"light", b"set");
        let (pk, sk) = compact_keygen::<P, N>(&params, &mut r).unwrap();
        let mut pkb = [0u8; $pkb];
        compact_public_key_to_bytes(&pk, &mut pkb).unwrap();
        let run =
            |sig: &[u8], msg: &[u8], light: bool, skip_primality: bool| -> Result<(), String> {
                let s = parse_signature::<P>(sig).map_err(|e| format!("{e:?}"))?;
                let p = parse_public_key::<P>(&pkb).map_err(|e| format!("{e:?}"))?;
                let chal = challenge_limbs::<P>(&s, &p, msg).ok_or("challenge".to_string())?;
                let h = HdSignature {
                    a_pk: p.a_pk.clone(),
                    a_com: s.a_com.clone(),
                    hint_pk_p: p.hint_pk_p,
                    hint_pk_q: p.hint_pk_q,
                    hint_com_p: s.hint_com_p,
                    hint_com_q: s.hint_com_q,
                    chal_limbs: &chal,
                    resp_a: s.a,
                    resp_b: s.b,
                    resp_c_or_d: s.c_or_d,
                    q: s.q,
                };
                let opts = HdVerifyOptions {
                    kernel_points: KernelPoints::TwoWithImageCheck,
                    half_chains: HalfChains::One,
                    light,
                    skip_primality,
                };
                hd_verify_with::<P>(&h, &opts)
                    .0
                    .map_err(|e| format!("{e:?}"))
            };
        for j in 0..$sigs {
            let msg = format!("light {j}").into_bytes();
            let mut sig = [0u8; $sgb];
            compact_sign::<P, N>(&params, &pk, &sk, &msg, &mut r, &mut sig).unwrap();
            assert_eq!(run(&sig, &msg, false, false), Ok(()));
            assert_eq!(run(&sig, &msg, true, false), Ok(()));
            assert_eq!(run(&sig, &msg, true, true), Ok(()));
            if j < $flipped {
                for bit in (0..8 * $sgb).step_by($step) {
                    let mut t = sig;
                    t[bit / 8] ^= 1 << (bit % 8);
                    let base = run(&t, &msg, false, false);
                    assert_eq!(base, run(&t, &msg, true, false), "light, bit {bit}");
                    assert_eq!(base, run(&t, &msg, true, true), "no primality, bit {bit}");
                }
            }
        }
    }};
}

#[test]
fn light_level1() {
    light_level!(
        P324_3,
        sqisign_rs::precomp::p324_3::IBZ_NLIMBS,
        level1(),
        84,
        139,
        5,
        2,
        1
    );
}

#[test]
fn light_level3() {
    light_level!(
        P500_27,
        sqisign_rs::precomp::p500_27::IBZ_NLIMBS,
        level3(),
        130,
        212,
        3,
        1,
        3
    );
}

#[test]
fn light_level5() {
    light_level!(
        P664_17,
        sqisign_rs::precomp::p664_17::IBZ_NLIMBS,
        level5(),
        170,
        278,
        3,
        1,
        5
    );
}
