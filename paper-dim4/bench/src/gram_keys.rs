//! The response lattices of many keys (feature `instrument`; never part of
//! a timing session):
//!
//!     gram_keys <level> <keys> <signatures per key> <out-dir>
//!
//! `level` is 1, 3 or 5. For each of `keys` fresh keys, signs `signatures
//! per key` messages with the compact signer and writes, to
//! `<out-dir>/gram-<I|III|V>.csv`, the Gram matrix of the response lattice
//! of every commitment, in the columns of `paper_instrument`'s `gram.csv`
//! followed by the index of the key. `gram_minima.py <out-dir> --level
//! <I|III|V> --file gram-<I|III|V>.csv` computes the successive minima.
//!
//! Everything is seeded: key `k` comes from the stream `SHAKE256("gram
//! keys <level> key <k>")`, which also signs its messages.

#[cfg(feature = "instrument")]
mod imp {
    use std::fs::{self, File};
    use std::io::Write;
    use std::path::PathBuf;

    use sqisign_rs::compact::{compact_keygen, compact_sign_records, compact_signature_bytes};
    use sqisign_rs::mp::ShakeRng;
    use sqisign_rs::sqisign::{level1, level3, level5, Params};
    use sqisign_verify::hd::HdLevel;
    use sqisign_verify::{P324_3, P500_27, P664_17};

    fn run<L: HdLevel, const N: usize>(
        params: &Params<N>,
        level: &str,
        name: &str,
        keys: u64,
        per_key: u64,
        out: &PathBuf,
    ) {
        fs::create_dir_all(out).unwrap();
        let mut gram = File::create(out.join(format!("gram-{name}.csv"))).unwrap();
        writeln!(gram, "# level {name}: the Gram matrix G of the response lattice of each commitment (x^T G x is twice the degree of the response x); {keys} keys, {per_key} signatures per key").unwrap();
        writeln!(gram, "signature,commitment,samples,tests,g00,g01,g02,g03,g10,g11,g12,g13,g20,g21,g22,g23,g30,g31,g32,g33,key").unwrap();
        let mut sig = vec![0u8; compact_signature_bytes::<L>()];
        let mut buf = vec![0u8; 4096];
        let mut commitments = 0u64;
        let mut samples = 0u64;
        for k in 0..keys {
            let seed = format!("gram keys {level} key {k}");
            let mut r = ShakeRng::new(seed.as_bytes(), b"sgn");
            let (pk, sk) = compact_keygen::<L, N>(params, &mut r).unwrap();
            for j in 0..per_key {
                let s = k * per_key + j;
                let msg = s.to_le_bytes();
                let (_, stats, rec) =
                    compact_sign_records::<L, N>(params, &pk, &sk, &msg, &mut r, &mut sig, false)
                        .unwrap();
                samples += stats.response_samples as u64;
                for (c, g) in rec.gram.iter().enumerate() {
                    let cells: Vec<String> =
                        g.0.iter()
                            .flat_map(|row| row.iter())
                            .map(|x| x.to_hex(&mut buf).to_string())
                            .collect();
                    writeln!(
                        gram,
                        "{s},{c},{},{},{},{k}",
                        stats.response_samples,
                        stats.primality_tests,
                        cells.join(",")
                    )
                    .unwrap();
                    commitments += 1;
                }
            }
        }
        println!(
            "level {name}: {keys} keys, {} signatures, {commitments} commitments, {:.1} samples per signature",
            keys * per_key,
            samples as f64 / (keys * per_key) as f64
        );
    }

    pub fn main() {
        let a: Vec<String> = std::env::args().collect();
        if a.len() != 5 {
            eprintln!("usage: gram_keys <level 1|3|5> <keys> <signatures per key> <out-dir>");
            std::process::exit(2);
        }
        let keys: u64 = a[2].parse().expect("<keys>");
        let per_key: u64 = a[3].parse().expect("<signatures per key>");
        let out = PathBuf::from(&a[4]);
        match a[1].as_str() {
            "1" => run::<P324_3, { sqisign_rs::precomp::p324_3::IBZ_NLIMBS }>(
                &level1(),
                "1",
                "I",
                keys,
                per_key,
                &out,
            ),
            "3" => run::<P500_27, { sqisign_rs::precomp::p500_27::IBZ_NLIMBS }>(
                &level3(),
                "3",
                "III",
                keys,
                per_key,
                &out,
            ),
            "5" => run::<P664_17, { sqisign_rs::precomp::p664_17::IBZ_NLIMBS }>(
                &level5(),
                "5",
                "V",
                keys,
                per_key,
                &out,
            ),
            _ => panic!("level is 1, 3 or 5"),
        }
    }
}

#[cfg(feature = "instrument")]
fn main() {
    imp::main()
}

#[cfg(not(feature = "instrument"))]
fn main() {
    eprintln!("gram_keys needs the feature `instrument`");
    std::process::exit(2);
}
