//! The Bitcoin key-management checklist of
//! conduition.io/cryptography/isogenies-intro, row by row, on one
//! SQIsign/MIKE key at the shared level-I prime (the README's
//! "Checklist").
//!
//!     cargo run --release -p sqisign-rs --example bitcoin_checklist --features mike-compat
//!
//! SQIsign signatures are not strongly unforgeable: this shows key
//! management on SQIsign keys and is not a proposal to use SQIsign
//! signatures on a chain. Experimental, not audited.

mod rows;

fn main() {
    let rows = rows::run_all();
    println!();
    print!("{}", rows::table(&rows));
}
