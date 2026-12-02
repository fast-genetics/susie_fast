// SPDX-License-Identifier: GPL-3.0-or-later
// Part of susie_fast (https://github.com/fast-genetics/susie_fast). See LICENSE and THIRD_PARTY.md.
//! susie_fast: SuSiE fine-mapping from summary statistics, giving the numbers susieR gives.
//!
//!   susie_fast fit      z-scores (or beta and se) + LD matrix  -> PIPs, credible sets, full fit
//!   susie_fast ld       PLINK genotype file + variant list     -> the LD matrix plink2 would write
//!   susie_fast finemap  regions + summary statistics + panel   -> all of the above, in batch
//!
//! `susie_fast <command> --help` lists the options of a command.
mod brent;
mod cli;
mod finemap;
mod gmath;
mod io;
mod ld80;
mod panel;
mod pread;
mod rmath;
mod rrng;
mod simd;
mod susie;
mod tabix;
mod xtx;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let code = match args.get(1).map(|s| s.as_str()) {
        Some("fit") => cli::fit(&args[2..]),
        Some("ld") => cli::ld(&args[2..]),
        Some("finemap") => finemap::finemap(&args[2..]),
        Some("selftest") => cli::selftest(&args[2..]),
        Some("window") => cli::window(&args[2..]),
        Some("--version") | Some("version") => { println!("susie_fast {}", env!("CARGO_PKG_VERSION")); 0 }
        Some("--help") | Some("-h") | Some("help") => { print!("{}", cli::USAGE); 0 }
        Some(other) => { eprint!("susie_fast: unknown command '{other}'\n\n{}", cli::USAGE); 2 }
        None => { eprint!("{}", cli::USAGE); 2 }
    };
    std::process::exit(code);
}
