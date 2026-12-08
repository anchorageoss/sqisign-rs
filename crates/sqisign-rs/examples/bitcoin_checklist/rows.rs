//! The rows of the Bitcoin key-management checklist of
//! conduition.io/cryptography/isogenies-intro ("Rerandomizable Public
//! Keys": Taproot key tweaking, hardened and unhardened child derivation,
//! silent payments) plus signing and key agreement, on one SQIsign/MIKE
//! key at the shared level-I prime `3 * 2^324 - 1`. Every row is a
//! composition of existing functions and the thin helpers of
//! `sqisign_verify::rk::hd` / `sqisign_rs::rk::hd`; no new cryptography.
//! The key seeds are fixed, so the printed key bytes are reproducible.
//! Shared by the example (which prints) and the test (which asserts).
//!
//! SQIsign signatures are not strongly unforgeable. This shows key
//! management on SQIsign keys; it is not a proposal to put SQIsign
//! signatures on a chain. Experimental, not audited.
#![allow(dead_code)]

use mike_rs::mike::MIKE_P324_3;
use rand_core::OsRng;
use sha3::digest::{ExtendableOutput, Update, XofReader};
use sha3::Shake256;
use sqisign_rs::rk::hd::hardened_rho;
use sqisign_rs::{Level1, PublicKey, Signature, SigningKey};
use sqisign_verify::rk::hd::{
    child_rho, derive_child_unhardened, rho, silent_payment_output, silent_payment_rho,
    tweak_public_key, verify_commitment,
};

/// A wallet seed, here also the seed of mike_rs's DRBG (48 bytes); Alice's
/// and Bob's are fixed.
pub const ALICE_SEED: [u8; 48] = [0xa1; 48];
pub const BOB_SEED: [u8; 48] = [0xb0; 48];
/// Domain of a child key pair drawn from the seed (provisional).
pub const SEED_CHILD_DS: &[u8] = b"sqisign-rs-hd-seed";

pub type Vk = PublicKey<Level1>;
pub type Sk = SigningKey<Level1>;

pub fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

pub fn pk_bytes(vk: &Vk) -> Vec<u8> {
    vk.to_bytes().to_vec()
}

fn sign(sk: &Sk, msg: &[u8]) -> Signature<Level1> {
    sk.sign(msg, &mut OsRng).expect("sign")
}

pub fn verifies(vk: &Vk, msg: &[u8], sig: &Signature<Level1>) -> bool {
    vk.verify(msg, sig).is_ok()
}

/// One party: a MIKE key pair at the shared prime and the SQIsign keys it is.
pub struct Party {
    pub mike_pk: Vec<u8>,
    pub mike_sk: Vec<u8>,
    pub vk: Vk,
    pub sk: Sk,
}

/// The outcome of a row.
pub enum Row {
    Done(String),
    Skipped(String),
}

impl Row {
    pub fn is_done(&self) -> bool {
        matches!(self, Row::Done(_))
    }
}

fn party(seed: &[u8; 48]) -> Party {
    let (pk, sk) = MIKE_P324_3.keygen_seeded(seed).expect("mike keygen");
    let vk = Vk::from_mike_bytes(&pk.encode()).expect("re-encoding");
    let ssk = Sk::from_mike_secret(&sk.encode()).expect("derivation");
    Party {
        mike_pk: pk.encode().to_vec(),
        mike_sk: sk.encode().to_vec(),
        vk,
        sk: ssk,
    }
}

/// The seed of the child key pair `index` of a wallet seed:
/// `SHAKE256("sqisign-rs-hd-seed" || seed || index)`, 48 bytes.
fn seed_child(seed: &[u8; 48], index: u32) -> [u8; 48] {
    let mut h = Shake256::default();
    h.update(SEED_CHILD_DS);
    h.update(seed);
    h.update(&index.to_le_bytes());
    let mut out = [0u8; 48];
    h.finalize_xof().read(&mut out);
    out
}

/// ROW 0: one key. A MIKE key pair at P324_3, re-encoded and derived.
pub fn row0_one_key() -> (Party, Row) {
    let alice = party(&ALICE_SEED);
    assert_eq!(pk_bytes(alice.sk.public_key()), pk_bytes(&alice.vk));
    let pkb = pk_bytes(&alice.vk);
    assert_eq!(pkb.len(), 83);
    let mut back = [0u8; 82];
    assert_eq!(
        alice.vk.to_mike_bytes(&mut back).expect("encoding"),
        &alice.mike_pk[..]
    );
    let note = format!(
        "pk {} bytes {}..; MIKE pk {} bytes, MIKE secret {} bytes",
        pkb.len(),
        &hex(&pkb)[..16],
        alice.mike_pk.len(),
        alice.mike_sk.len(),
    );
    (alice, Row::Done(note))
}

/// ROW 1: sign and verify with the unmodified verifier; another message
/// and another key are rejected. No claim of strong unforgeability:
/// SQIsign does not have it.
pub fn row1_sign_verify(p: &Party) -> Row {
    let msg = b"checklist row 1";
    let sig = sign(&p.sk, msg);
    assert!(verifies(&p.vk, msg, &sig));
    assert!(!verifies(&p.vk, b"another message", &sig));
    let bob = party(&BOB_SEED);
    assert!(!verifies(&bob.vk, msg, &sig));
    let bytes = sig.to_bytes();
    assert_eq!(bytes.len(), 200);
    Row::Done(format!(
        "{}-byte signature verifies; another message and another key rejected",
        bytes.len()
    ))
}

/// ROW 2: unhardened child derivation (BIP32 CKDpub shape) from the public key alone.
pub fn row2_unhardened_child(p: &Party) -> Row {
    let index = 7u32;
    let child_vk = derive_child_unhardened(&p.vk, index).expect("RandPK");
    let child_sk = p.sk.derive_child_unhardened(index).expect("RandSK");
    assert_eq!(pk_bytes(child_sk.public_key()), pk_bytes(&child_vk));
    let msg = b"checklist row 2";
    let sig = sign(&child_sk, msg);
    assert!(verifies(&child_vk, msg, &sig));
    assert!(
        !verifies(&p.vk, msg, &sig),
        "the parent key rejects the child's signature"
    );
    let sibling = derive_child_unhardened(&p.vk, index + 1).expect("RandPK");
    assert!(
        !verifies(&sibling, msg, &sig),
        "a sibling rejects the child's signature"
    );
    let parent_sig = sign(&p.sk, msg);
    assert!(
        !verifies(&child_vk, msg, &parent_sig),
        "the child key rejects the parent's signature"
    );
    Row::Done(format!(
        "child pk {}.. from the public key and index {index}",
        &hex(&pk_bytes(&child_vk))[..16]
    ))
}

/// ROW 3: hardened child derivation (CKDpriv shape), two kinds. A child by
/// `RandSK` with `rho` from the secret key signs; it is not a MIKE key and
/// does no key agreement. A child drawn from the wallet seed is a new MIKE
/// key pair: it signs and agrees.
pub fn row3_hardened_child(p: &Party) -> Row {
    let index = 7u32;
    let (child_sk, child_vk) = p.sk.derive_child_hardened(index).expect("hardened");
    assert_eq!(pk_bytes(child_sk.public_key()), pk_bytes(&child_vk));
    let msg = b"checklist row 3";
    let sig = sign(&child_sk, msg);
    assert!(verifies(&child_vk, msg, &sig));
    assert!(!verifies(&p.vk, msg, &sig));
    // a party with the public key and the index gets the unhardened child, a different key
    let unhardened = derive_child_unhardened(&p.vk, index).expect("RandPK");
    assert_ne!(pk_bytes(&unhardened), pk_bytes(&child_vk));
    assert_ne!(*hardened_rho(&p.sk, index), child_rho(&p.vk, index));

    // from the seed: a MIKE key pair, both roles
    let child_seed = seed_child(&ALICE_SEED, index);
    let seeded = party(&child_seed);
    assert_ne!(pk_bytes(&seeded.vk), pk_bytes(&p.vk));
    assert_ne!(pk_bytes(&seeded.vk), pk_bytes(&child_vk));
    let sig = sign(&seeded.sk, msg);
    assert!(verifies(&seeded.vk, msg, &sig));
    assert!(!verifies(&p.vk, msg, &sig));
    let (c_pk, c_sk) = MIKE_P324_3.keygen_seeded(&child_seed).expect("mike keygen");
    let (b_pk, b_sk) = MIKE_P324_3.keygen_seeded(&BOB_SEED).expect("mike keygen");
    let ab = c_sk.shared_secret(&b_pk).expect("shared secret");
    let ba = b_sk.shared_secret(&c_pk).expect("shared secret");
    assert_eq!(ab, ba);
    Row::Done(format!(
        "RandSK child pk {}.. (signs); seed child pk {}.. (signs and agrees)",
        &hex(&pk_bytes(&child_vk))[..16],
        &hex(&pk_bytes(&seeded.vk))[..16]
    ))
}

/// ROW 4: Taproot-style commitment (BIP341 shape): key path and script path.
pub fn row4_taproot(p: &Party) -> Row {
    let root: [u8; 32] = rho(b"script", &[b"OP_TRUE"]);
    let output_vk = tweak_public_key(&p.vk, &root).expect("RandPK");
    let output_sk = p.sk.tweak(&root).expect("RandSK");
    let msg = b"checklist row 4, key path";
    let sig = sign(&output_sk, msg);
    assert!(verifies(&output_vk, msg, &sig));
    assert!(
        verify_commitment(&output_vk, &p.vk, &root),
        "script path: the tweak recomputes"
    );
    let other = rho(b"script", &[b"OP_FALSE"]);
    assert!(!verify_commitment(&output_vk, &p.vk, &other));
    // No NUMS curve exists here: an output cannot disable its key path the
    // way a script-path-only Taproot output does. Stated, not solved.
    Row::Done(format!(
        "output pk {}..; key path signs, script path recomputes the tweak, wrong root rejected; no NUMS curve",
        &hex(&pk_bytes(&output_vk))[..16]
    ))
}

/// ROW 5: silent payments (BIP352 shape) between Alice and Bob.
pub fn row5_silent_payments(alice: &Party) -> Row {
    let bob = party(&BOB_SEED);
    let k = 0u32;
    // sender: the shared secret from Alice's MIKE secret and Bob's MIKE public key
    let (a_pk, a_sk) = MIKE_P324_3.keygen_seeded(&ALICE_SEED).expect("mike keygen");
    let (b_pk, b_sk) = MIKE_P324_3.keygen_seeded(&BOB_SEED).expect("mike keygen");
    let shared = a_sk.shared_secret(&b_pk).expect("shared secret");
    let output_vk = silent_payment_output(&bob.vk, &shared, k).expect("RandPK");
    // nothing but output_vk goes on the wire
    let wire = pk_bytes(&output_vk);
    // receiver: Bob recomputes from Alice's public input key (one scan step)
    let shared2 = b_sk.shared_secret(&a_pk).expect("shared secret");
    assert_eq!(shared2, shared);
    let output_vk2 = silent_payment_output(&bob.vk, &shared2, k).expect("RandPK");
    assert_eq!(pk_bytes(&output_vk2), wire);
    let output_sk = bob.sk.silent_payment_spend(&shared2, k).expect("RandSK");
    let msg = b"checklist row 5, spend";
    let sig = sign(&output_sk, msg);
    assert!(verifies(&output_vk, msg, &sig));
    // an observer with both public keys and neither secret: rho needs the
    // shared secret, which needs a MIKE secret; a guess from public data lands elsewhere
    let guess = rho(b"observer", &[&alice.mike_pk, &bob.mike_pk]);
    assert_ne!(
        silent_payment_rho(&guess, k),
        silent_payment_rho(&shared, k)
    );
    let observer_vk = silent_payment_output(&bob.vk, &guess, k).expect("RandPK");
    assert_ne!(pk_bytes(&observer_vk), wire);
    let extra = wire.len() - 83;
    Row::Done(format!(
        "output pk {}..; bytes on the wire beyond the output key: {extra}",
        &hex(&wire)[..16]
    ))
}

/// ROW 6: key agreement alone.
pub fn row6_key_agreement() -> Row {
    let (a_pk, a_sk) = MIKE_P324_3.keygen_seeded(&ALICE_SEED).expect("mike keygen");
    let (b_pk, b_sk) = MIKE_P324_3.keygen_seeded(&BOB_SEED).expect("mike keygen");
    let ab = a_sk.shared_secret(&b_pk).expect("shared secret");
    let ba = b_sk.shared_secret(&a_pk).expect("shared secret");
    assert_eq!(ab, ba);
    Row::Done(format!(
        "shared secret agrees both ways, {} bytes",
        ab.len()
    ))
}

/// ROW 7: multisig. Not built.
pub fn row7_multisig() -> Row {
    Row::Skipped(
        "not built: no multi-party signing protocol for SQIsign is implemented here".into(),
    )
}

pub const NAMES: [&str; 8] = [
    "one key (MIKE key pair re-encoded and derived)",
    "sign and verify",
    "unhardened child derivation (BIP32 CKDpub shape)",
    "hardened child derivation (BIP32 CKDpriv shape)",
    "Taproot-style commitment (BIP341 shape)",
    "silent payments (BIP352 shape)",
    "key agreement (MIKE)",
    "multisig",
];

/// All rows, in order, each printed as it runs.
pub fn run_all() -> Vec<Row> {
    let (alice, r0) = row0_one_key();
    let rows = vec![
        r0,
        row1_sign_verify(&alice),
        row2_unhardened_child(&alice),
        row3_hardened_child(&alice),
        row4_taproot(&alice),
        row5_silent_payments(&alice),
        row6_key_agreement(),
        row7_multisig(),
    ];
    for (name, row) in NAMES.iter().zip(rows.iter()) {
        match row {
            Row::Done(note) => println!("{name}: {note}"),
            Row::Skipped(why) => println!("{name}: pending ({why})"),
        }
    }
    rows
}

/// The checklist as a table: one row per item, its state and a note.
pub fn table(rows: &[Row]) -> String {
    let mut out = String::from("| item | state | note |\n|---|---|---|\n");
    for (name, row) in NAMES.iter().zip(rows.iter()) {
        let (state, note) = match row {
            Row::Done(_) => (
                "done",
                "one MIKE key pair at 3 * 2^324 - 1; 83 B public key, 200 B signature",
            ),
            Row::Skipped(why) => ("pending", why.as_str()),
        };
        out.push_str(&format!("| {name} | {state} | {note} |\n"));
    }
    out
}
