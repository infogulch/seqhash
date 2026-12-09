//! Regenerate construction tables and print SHA-256 + indices.
use clap::{Parser, ValueEnum};
use std::fs;
use std::io::Write;
use std::path::PathBuf;

#[derive(Clone, ValueEnum)]
enum Construction {
    Gf2e64,
    Gf2e127,
    Fp256,
}

#[derive(Parser)]
#[command(about = "Regenerate a seqhash table from its specification")]
struct Args {
    construction: Construction,
    /// Output matrix table path
    #[arg(short, long)]
    output: PathBuf,
    /// Optional indices output path
    #[arg(long)]
    indices: Option<PathBuf>,
}

fn main() {
    let args = Args::parse();
    match args.construction {
        Construction::Gf2e64 => {
            let (bytes, idx) = seqhash::gf2e64::generate_table();
            fs::write(&args.output, bytes).unwrap();
            println!("wrote {} ({} bytes)", args.output.display(), bytes.len());
            println!("sha256 {}", seqhash::gf2e64::table_sha256(&bytes));
            println!("context {:?}", seqhash::gf2e64::CONTEXT);
            if let Some(p) = args.indices {
                fs::write(&p, idx).unwrap();
            }
            print!("indices:");
            for (i, &v) in idx.iter().enumerate() {
                if i % 32 == 0 {
                    println!();
                }
                print!("{v} ");
            }
            println!();
        }
        Construction::Gf2e127 => {
            let (bytes, idx) = seqhash::gf2e127::generate_table();
            fs::write(&args.output, bytes).unwrap();
            println!("wrote {} ({} bytes)", args.output.display(), bytes.len());
            println!("sha256 {}", seqhash::gf2e127::table_sha256(&bytes));
            println!("context {:?}", seqhash::gf2e127::CONTEXT);
            if let Some(p) = args.indices {
                fs::write(&p, idx).unwrap();
            }
            let mut out = std::io::stdout().lock();
            writeln!(out, "indices:").unwrap();
            for (i, &v) in idx.iter().enumerate() {
                if i % 32 == 0 {
                    writeln!(out).unwrap();
                }
                write!(out, "{v} ").unwrap();
            }
            writeln!(out).unwrap();
        }
        Construction::Fp256 => {
            let (bytes, idx) = seqhash::fp256::generate_table();
            fs::write(&args.output, bytes).unwrap();
            println!("wrote {} ({} bytes)", args.output.display(), bytes.len());
            println!("sha256 {}", seqhash::fp256::table_sha256(&bytes));
            println!("context {:?}", seqhash::fp256::CONTEXT);
            if let Some(p) = args.indices {
                fs::write(&p, idx).unwrap();
            }
            let mut out = std::io::stdout().lock();
            writeln!(out, "indices:").unwrap();
            for (i, &v) in idx.iter().enumerate() {
                if i % 32 == 0 {
                    writeln!(out).unwrap();
                }
                write!(out, "{v} ").unwrap();
            }
            writeln!(out).unwrap();
        }
    }
}
