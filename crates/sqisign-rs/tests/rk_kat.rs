//! Known-answer vectors of the randomisable keys (feature `rk`) at levels
//! I, III and V: `vectors/rk_<prime>.txt` holds, per vector, a master key
//! (the reference's secret-key encoding, which carries the public key),
//! `rho`, the derived public key (`RandPK`), the derived secret key
//! (`RandSK`, deterministic) and a signature under the derived key, made
//! with a seeded generator. The level-I file ends with the key derived
//! from a MIKE secret. The test regenerates every value and compares the
//! text byte for byte, then reads the file on its own and verifies each
//! signature under each derived key. `SQISIGN_WRITE_RK_KAT=1` writes the
//! files instead.
//!
//! The domain strings are provisional; when they change, so do these
//! vectors.

mod common;

use common::{all_levels, rng};
use sqisign_rs::{
    generate, Level1, Level3, Level5, PublicKey, Signature, SigningKey, SigningLevel,
};
use sqisign_verify::rng::Rng;
use std::collections::HashMap;

/// The lengths of `rho` in the vectors: the usual 32 bytes, none, 64.
const RHO_LENS: [usize; 3] = [32, 0, 64];

fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

fn unhex(s: &str) -> Vec<u8> {
    (0..s.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&s[i..i + 2], 16).expect("hex"))
        .collect()
}

fn path(prime: &str) -> String {
    format!(
        "{}/tests/vectors/rk_{prime}.txt",
        env!("CARGO_MANIFEST_DIR")
    )
}

/// The vectors of one level, as the file's text.
fn generate_text<L: SigningLevel>(prime: &str, header: &str) -> String {
    let mut out = format!(
        "# sqisign-rs randomisable keys, {header}. Per vector: sk (master, the reference's\n\
         # secret-key encoding), pk, rho, child_pk = RandPK(pk, rho), child_sk = RandSK(sk, rho),\n\
         # msg, sig (under child_sk, seeded). Hex. The domain strings are provisional.\n"
    );
    for (i, len) in RHO_LENS.iter().enumerate() {
        let mut r = rng(&format!("rk kat {prime} {i}"), b"kat");
        let (pk, sk): (PublicKey<L>, SigningKey<L>) = generate(&mut r);
        let mut rho = vec![0u8; *len];
        assert!(r.0.fill(&mut rho));
        let child_pk = pk.randomise(&rho).expect("RandPK");
        let child_sk = sk.randomise(&rho).expect("RandSK");
        assert_eq!(child_sk.public_key().to_bytes(), child_pk.to_bytes());
        let msg = format!("randomisable keys, {prime}, vector {i}");
        let sig = child_sk.sign(msg.as_bytes(), &mut r).expect("sign");
        assert!(child_pk.verify(msg.as_bytes(), &sig).is_ok());
        // an empty rho is the bare key, with no trailing space
        let rho_line = if rho.is_empty() {
            "rho".to_string()
        } else {
            format!("rho {}", hex(&rho))
        };
        out.push_str(&format!(
            "\ncount {i}\nsk {}\npk {}\n{rho_line}\nchild_pk {}\nchild_sk {}\nmsg {}\nsig {}\n",
            hex(&sk.to_bytes()),
            hex(&pk.to_bytes()),
            hex(&child_pk.to_bytes()),
            hex(&child_sk.to_bytes()),
            hex(msg.as_bytes()),
            hex(&sig.to_bytes()),
        ));
    }
    out
}

/// The key of a MIKE secret at the shared level-I set: Alice's secret and
/// public key of `vectors/mike_p324_3.txt`.
fn generate_mike_text() -> String {
    let record = std::fs::read_to_string(format!(
        "{}/tests/vectors/mike_p324_3.txt",
        env!("CARGO_MANIFEST_DIR")
    ))
    .expect("the MIKE record");
    let field = |k: &str| {
        record
            .lines()
            .find_map(|l| l.strip_prefix(k).and_then(|v| v.strip_prefix(' ')))
            .unwrap_or_else(|| panic!("record key {k}"))
            .to_string()
    };
    let (s, mike_pk) = (field("alice_s"), field("alice_pk"));
    let sk = SigningKey::<Level1>::from_mike_secret(&unhex(&s)).expect("derivation");
    let pk = PublicKey::<Level1>::from_mike_bytes(&unhex(&mike_pk)).expect("re-encoding");
    assert_eq!(sk.public_key().to_bytes(), pk.to_bytes());
    let msg = "randomisable keys, p324_3, the key of a MIKE secret";
    let mut r = rng("rk kat mike", b"kat");
    let sig = sk.sign(msg.as_bytes(), &mut r).expect("sign");
    format!(
        "\n# The key of a MIKE key pair (3 * 2^324 - 1, e = 228): mike_s and mike_pk as MIKE encodes\n\
         # them, pk the re-encoding, sk the derived signing key, sig under it (seeded).\n\
         count mike\nmike_s {s}\nmike_pk {mike_pk}\npk {}\nsk {}\nmsg {}\nsig {}\n",
        hex(&pk.to_bytes()),
        hex(&sk.to_bytes()),
        hex(msg.as_bytes()),
        hex(&sig.to_bytes()),
    )
}

/// The file's blocks as key-value maps.
fn blocks(text: &str) -> Vec<HashMap<String, String>> {
    let mut out: Vec<HashMap<String, String>> = vec![];
    for line in text.lines() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let (k, v) = line.split_once(' ').unwrap_or((line, ""));
        if k == "count" {
            out.push(HashMap::new());
        }
        out.last_mut()
            .expect("a block starts with count")
            .insert(k.to_string(), v.to_string());
    }
    out
}

/// What a consumer of the file checks, from the file alone.
fn check_file<L: SigningLevel>(text: &str, expected: usize) {
    let vectors = blocks(text);
    assert_eq!(vectors.len(), expected);
    for v in &vectors {
        let get = |k: &str| unhex(&v[k]);
        let msg = get("msg");
        let sig = Signature::<L>::from_bytes(&get("sig")).expect("sig");
        if v["count"] == "mike" {
            let pk = PublicKey::<L>::from_mike_bytes(&get("mike_pk")).expect("re-encoding");
            assert_eq!(pk.to_bytes().to_vec(), get("pk"));
            let sk = SigningKey::<L>::from_mike_secret(&get("mike_s")).expect("derivation");
            assert_eq!(*sk.to_bytes(), get("sk"));
            assert!(pk.verify(&msg, &sig).is_ok());
            continue;
        }
        let sk = SigningKey::<L>::from_bytes(&get("sk")).expect("sk");
        let pk = PublicKey::<L>::from_bytes(&get("pk")).expect("pk");
        assert_eq!(sk.public_key().to_bytes(), pk.to_bytes());
        let rho = get("rho");
        let child_pk = pk.randomise(&rho).expect("RandPK");
        assert_eq!(child_pk.to_bytes().to_vec(), get("child_pk"));
        let child_sk = sk.randomise(&rho).expect("RandSK");
        assert_eq!(*child_sk.to_bytes(), get("child_sk"));
        assert!(child_pk.verify(&msg, &sig).is_ok(), "the child verifies");
        assert!(pk.verify(&msg, &sig).is_err(), "the parent rejects");
    }
}

fn run<L: SigningLevel>(prime: &str, header: &str, with_mike: bool) {
    let mut text = generate_text::<L>(prime, header);
    if with_mike {
        text.push_str(&generate_mike_text());
    }
    if std::env::var("SQISIGN_WRITE_RK_KAT").is_ok_and(|v| v == "1") {
        std::fs::write(path(prime), &text).expect("write");
        eprintln!("wrote {}", path(prime));
    }
    let file = std::fs::read_to_string(path(prime)).expect("the vectors");
    assert_eq!(
        text, file,
        "{prime}: the vectors are reproduced byte for byte"
    );
    check_file::<L>(&file, RHO_LENS.len() + usize::from(with_mike));
}

#[test]
fn rk_kat_level1() {
    run::<Level1>("p324_3", "level I, p = 3 * 2^324 - 1", true);
}

#[test]
fn rk_kat_level3() {
    if !all_levels() {
        return;
    }
    run::<Level3>("p500_27", "level III, p = 27 * 2^500 - 1", false);
}

#[test]
fn rk_kat_level5() {
    if !all_levels() {
        return;
    }
    run::<Level5>("p664_17", "level V, p = 17 * 2^664 - 1", false);
}
