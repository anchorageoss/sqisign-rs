//! The rows of `paper` with the cargo feature `uncompressed`
//! (PAPER_FEATURES=uncompressed for paper_session.sh): the dimension-4
//! verifier on an uncompressed signature `(E_com, q, R1, R2)`, the format
//! of ePrint 2026/2983, beside the compact verifier on the same signatures
//! and messages, both with two kernel points and one half-chain.
//!
//! * `dim4-<level>-verify-uncompressed`: the points arrive as affine
//!   points; timed: decode the key, the challenge hash, verify.
//! * `dim4-<level>-verify-uncompressed-bytes`: from the bit-packed layout
//!   with each point as `x` and a sign bit; timed: decode the signature and
//!   the key, the challenge hash, verify (two square roots more).
//! * `dim4-<level>-stages-compact.csv`, `-stages-uncompressed.csv`,
//!   `-stages-uncompressed-bytes.csv`: the decode, the challenge hash,
//!   every slot and every sub-slot of the verifier's phase profile, ten
//!   runs per signature.
//! * `dim4-<level>-sizes.csv`: the bits of every field of both layouts.
//!
//! Every row and stage file is written three times: as above for the
//! verifier as first measured, with the suffix `-light` for
//! `HdVerifyOptions::light`, and with `-light-noprime` for `light` and
//! `skip_primality`.

use std::fs::File;
use std::hint::black_box;
use std::io::Write;
use std::path::Path;

use sqisign_verify::hd::self_contained::uncompressed::{
    encode_uncompressed, hd_verify_uncompressed, hd_verify_uncompressed_bytes,
    hd_verify_uncompressed_profiled, parse_uncompressed, uncompressed_bits, uncompressed_bytes,
    uncompressed_challenge, uncompressed_from_compact, UncompressedSignature,
    UNCOMPRESSED_SUB_NAMES,
};
use sqisign_verify::hd::{
    challenge_limbs, hd_verify_profiled_full, parse_public_key, parse_signature, pk_wire_bytes,
    sig_wire_bits, sig_wire_bytes, HalfChains, HdLevel, HdSignature, HdVerifyOptions, KernelPoints,
    SLOTS, SLOT_NAMES, SUB_NAMES, SUB_SLOTS,
};

use super::timer::Timer;
use super::Raw;

/// Two kernel points with the check at the gluing, one half-chain: the
/// verifier as first measured, with the lighter computations outside the
/// chain, and with those and no primality test. The suffix of the row and
/// file names, what the header says, the options.
const VARIANTS: [(&str, &str, HdVerifyOptions); 3] = [
    ("", "", variant(false, false)),
    ("-light", ", lighter fixed part", variant(true, false)),
    (
        "-light-noprime",
        ", lighter fixed part, no primality test",
        variant(true, true),
    ),
];

const fn variant(light: bool, skip_primality: bool) -> HdVerifyOptions {
    HdVerifyOptions {
        kernel_points: KernelPoints::TwoWithImageCheck,
        half_chains: HalfChains::One,
        light,
        skip_primality,
    }
}

fn sizes<L: HdLevel>(level: &str, raw: &Path) {
    let mut f = File::create(raw.join(format!("dim4-{level}-sizes.csv"))).unwrap();
    let (p, e, r) = (L::P_BITS as usize, L::E_EMBED as usize, L::R as usize);
    writeln!(f, "# {level} | bits of every field, both layouts bit-packed and padded once to a whole byte; log2 p = {p}, e = {e}, r = {r}, one F_p^2 element in whole bytes = {}", L::FP2_BYTES).unwrap();
    writeln!(f, "layout,field,bits").unwrap();
    for (name, bits) in [
        ("A_com", 2 * p),
        ("(q - 3)/4", e - 2),
        ("a", r),
        ("b", r),
        ("c_or_d", r),
        ("hints of E_com", 16),
        ("padding", 8 * sig_wire_bytes::<L>() - sig_wire_bits::<L>()),
        ("total bits", sig_wire_bits::<L>()),
        ("total bytes", sig_wire_bytes::<L>()),
        ("public key bytes", pk_wire_bytes::<L>()),
    ] {
        writeln!(f, "compact,{name},{bits}").unwrap();
    }
    for (name, bits) in [
        ("A_com", 2 * p),
        ("(q - 3)/4", e - 2),
        ("x(R1)", 2 * p),
        ("x(R2)", 2 * p),
        ("signs of y(R1) and y(R2)", 2),
        (
            "padding",
            8 * uncompressed_bytes::<L>() - uncompressed_bits::<L>(),
        ),
        ("total bits", uncompressed_bits::<L>()),
        ("total bytes", uncompressed_bytes::<L>()),
        (
            "total bytes with every field in whole bytes (three F_p^2 elements, q, one byte of signs)",
            3 * L::FP2_BYTES + (e - 2).div_ceil(8) + 1,
        ),
    ] {
        writeln!(f, "uncompressed,{name},{bits}").unwrap();
    }
}

fn stages_header<T: Timer>(file: &mut File, level: &str, what: &str, subs: &[&str; SUB_SLOTS]) {
    writeln!(file, "# {what} | {level} | two kernel points with the check at the gluing, one half-chain; in the unit of the timer ({}); total = decode + hash + verify", T::NAME).unwrap();
    for (k, n) in SLOT_NAMES.iter().enumerate() {
        writeln!(file, "# slot{k} = {n}").unwrap();
    }
    for (k, n) in subs.iter().enumerate() {
        writeln!(file, "# sub{k} = {n}").unwrap();
    }
    let slots: Vec<String> = (0..SLOTS).map(|k| format!("slot{k}")).collect();
    let subs: Vec<String> = (0..SUB_SLOTS).map(|k| format!("sub{k}")).collect();
    writeln!(
        file,
        "iteration,signature,total,decode,hash,{},{}",
        slots.join(","),
        subs.join(",")
    )
    .unwrap();
}

fn stages_line(
    file: &mut File,
    it: usize,
    j: usize,
    c: [u64; 4],
    sl: &[u64; SLOTS],
    subs: &[u64; SUB_SLOTS],
) {
    let a: Vec<String> = sl.iter().map(|v| v.to_string()).collect();
    let b: Vec<String> = subs.iter().map(|v| v.to_string()).collect();
    writeln!(
        file,
        "{it},{j},{},{},{},{},{}",
        c[3] - c[0],
        c[1] - c[0],
        c[2] - c[1],
        a.join(","),
        b.join(",")
    )
    .unwrap();
}

/// `set`: the compact signatures with their messages; `pkb`: the key.
pub fn run<T: Timer, L: HdLevel>(
    level: &str,
    set: &[(Vec<u8>, Vec<u8>)],
    pkb: &[u8],
    runs_per_sig: usize,
    raw: &Path,
) {
    let sigs = set.len();
    let pk = parse_public_key::<L>(pkb).unwrap();
    let points: Vec<UncompressedSignature<L>> = set
        .iter()
        .map(|(s, msg)| {
            uncompressed_from_compact::<L>(&parse_signature::<L>(s).unwrap(), &pk, msg).unwrap()
        })
        .collect();
    let bytes: Vec<Vec<u8>> = points
        .iter()
        .map(|u| encode_uncompressed::<L>(u).unwrap())
        .collect();
    sizes::<L>(level, raw);

    let clock: &dyn Fn() -> u64 = &T::counter;
    for (suffix, what, opts) in VARIANTS {
        let mut f = Raw::open(
            raw,
            &format!("dim4-{level}-verify-uncompressed{suffix}"),
            &format!("uncompressed (E_com, q, R1, R2) | {level} | the points given as affine points; timed: decode the key ({} bytes), the challenge hash, verify with the input checks of 2026/2983 A.1; two points with the check, one half-chain{what}; {sigs} signatures x {runs_per_sig} runs in turn, the signatures and messages of the compact rows; extra = signature;fell back F1", pkb.len()),
        );
        for it in 0..sigs * runs_per_sig {
            let j = it % sigs;
            let msg = &set[j].1;
            f.time::<T, _>(|| {
                let pk = parse_public_key::<L>(black_box(pkb)).unwrap();
                let (verdict, report) =
                    hd_verify_uncompressed::<L>(black_box(&points[j]), &pk, msg, &opts);
                assert_eq!(verdict, Ok(()));
                format!("{j};{}", report.fell_back[0] as u8)
            });
        }

        let mut f = Raw::open(
            raw,
            &format!("dim4-{level}-verify-uncompressed-bytes{suffix}"),
            &format!("uncompressed (E_com, q, R1, R2) | {level} | from bytes ({} + {} bytes, bit-packed, each point as x and a sign bit); timed: decode, the challenge hash, verify with the input checks of 2026/2983 A.1; two points with the check, one half-chain{what}; {sigs} signatures x {runs_per_sig} runs in turn, the signatures and messages of the compact rows; extra = signature;fell back F1", pkb.len(), bytes[0].len()),
        );
        for it in 0..sigs * runs_per_sig {
            let j = it % sigs;
            let msg = &set[j].1;
            f.time::<T, _>(|| {
                let (verdict, report) = hd_verify_uncompressed_bytes::<L>(
                    black_box(&bytes[j]),
                    black_box(pkb),
                    msg,
                    &opts,
                );
                assert_eq!(verdict, Ok(()));
                format!("{j};{}", report.fell_back[0] as u8)
            });
        }

        let mut file =
            File::create(raw.join(format!("dim4-{level}-stages-compact{suffix}.csv"))).unwrap();
        stages_header::<T>(
            &mut file,
            level,
            &format!("compact, from bytes{what}"),
            &SUB_NAMES,
        );
        for it in 0..sigs * 10 {
            let j = it % sigs;
            let (s, msg) = &set[j];
            let c0 = T::counter();
            let ps = parse_signature::<L>(black_box(s)).unwrap();
            let pp = parse_public_key::<L>(black_box(pkb)).unwrap();
            let c1 = T::counter();
            let chal = challenge_limbs::<L>(&ps, &pp, msg).unwrap();
            let c2 = T::counter();
            let hdsig = HdSignature {
                a_pk: pp.a_pk.clone(),
                a_com: ps.a_com.clone(),
                hint_pk_p: pp.hint_pk_p,
                hint_pk_q: pp.hint_pk_q,
                hint_com_p: ps.hint_com_p,
                hint_com_q: ps.hint_com_q,
                chal_limbs: &chal,
                resp_a: ps.a,
                resp_b: ps.b,
                resp_c_or_d: ps.c_or_d,
                q: ps.q,
            };
            let (verdict, _, sl, subs) = hd_verify_profiled_full::<L>(&hdsig, &opts, clock);
            let c3 = T::counter();
            assert_eq!(verdict, Ok(()));
            stages_line(&mut file, it, j, [c0, c1, c2, c3], &sl, &subs);
        }

        let mut file =
            File::create(raw.join(format!("dim4-{level}-stages-uncompressed{suffix}.csv")))
                .unwrap();
        stages_header::<T>(
            &mut file,
            level,
            &format!("uncompressed, the points given as affine points{what}"),
            &UNCOMPRESSED_SUB_NAMES,
        );
        for it in 0..sigs * 10 {
            let j = it % sigs;
            let msg = &set[j].1;
            let c0 = T::counter();
            let pp = parse_public_key::<L>(black_box(pkb)).unwrap();
            let c1 = T::counter();
            let chal = uncompressed_challenge::<L>(&points[j].a_com, &pp, msg).unwrap();
            let c2 = T::counter();
            let (verdict, sl, subs) = hd_verify_uncompressed_profiled::<L>(
                black_box(&points[j]),
                &pp,
                &chal,
                &opts,
                clock,
            );
            let c3 = T::counter();
            assert_eq!(verdict, Ok(()));
            stages_line(&mut file, it, j, [c0, c1, c2, c3], &sl, &subs);
        }

        let mut file = File::create(raw.join(format!(
            "dim4-{level}-stages-uncompressed-bytes{suffix}.csv"
        )))
        .unwrap();
        stages_header::<T>(
            &mut file,
            level,
            &format!("uncompressed, from bytes (each point as x and a sign bit){what}"),
            &UNCOMPRESSED_SUB_NAMES,
        );
        for it in 0..sigs * 10 {
            let j = it % sigs;
            let msg = &set[j].1;
            let c0 = T::counter();
            let u = parse_uncompressed::<L>(black_box(&bytes[j])).unwrap();
            let pp = parse_public_key::<L>(black_box(pkb)).unwrap();
            let c1 = T::counter();
            let chal = uncompressed_challenge::<L>(&u.a_com, &pp, msg).unwrap();
            let c2 = T::counter();
            let (verdict, sl, subs) =
                hd_verify_uncompressed_profiled::<L>(&u, &pp, &chal, &opts, clock);
            let c3 = T::counter();
            assert_eq!(verdict, Ok(()));
            stages_line(&mut file, it, j, [c0, c1, c2, c3], &sl, &subs);
        }
    }
}
