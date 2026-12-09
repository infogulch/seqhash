//! Table hygiene checker with correct length coverage (including odd lengths).
//!
//! For max length L (default 4 for CI):
//! - no generator is I; no commuting distinct generator pairs
//! - no H(w)=I for 1 ≤ |w| ≤ L (meet-in-the-middle for even lengths; expand for odd)
//! - duplicate digests among equal-length short words reported as collisions
//! - length-2 involutions (ab)²=I with ab≠I reported (no self-inverse skip)
//!
//! Supports `gf2e64` and `fp256`. `--plant-test` builds broken tables
//! and expects failure.

use clap::{Parser, ValueEnum};
use seqhash::fp256::{self, field::Fp256, Mat256};
use seqhash::gf2e64::{self, field::F64, Mat64};
use std::collections::HashMap;
use std::fs;
use std::hash::Hash;

#[derive(Clone, ValueEnum)]
enum Construction {
    Gf2e64,
    Fp256,
}

#[derive(Parser)]
struct Args {
    construction: Construction,
    #[arg(short, long)]
    table: Option<String>,
    /// Check relations for 1 ≤ |w| ≤ L (CI uses 4; offline may use 6).
    #[arg(short = 'L', long, default_value_t = 4)]
    max_len: usize,
    #[arg(long)]
    plant_test: bool,
}

trait GroupElem: Copy + Eq {
    type Key: Eq + Hash + Copy;
    fn mul_g(self, other: Self) -> Self;
    fn inv_g(self) -> Self;
    fn is_id(self) -> bool;
    fn key(self) -> Self::Key;
}

impl GroupElem for Mat64 {
    type Key = [u8; 32];
    fn mul_g(self, other: Self) -> Self {
        self.mul(other)
    }
    fn inv_g(self) -> Self {
        self.inv().expect("invertible generator/product")
    }
    fn is_id(self) -> bool {
        self.is_identity()
    }
    fn key(self) -> [u8; 32] {
        self.to_bytes()
    }
}

impl GroupElem for Mat256 {
    type Key = [u8; 128];
    fn mul_g(self, other: Self) -> Self {
        self.mul(other)
    }
    fn inv_g(self) -> Self {
        self.inv_sl2()
    }
    fn is_id(self) -> bool {
        self.is_psl_identity()
    }
    fn key(self) -> [u8; 128] {
        self.to_bytes()
    }
}

fn check_table<G: GroupElem>(table: &[G; 256], max_len: usize) -> Result<(), String> {
    assert!((1..=6).contains(&max_len), "L in 1..=6 for this tool");

    for (i, m) in table.iter().enumerate() {
        if m.is_id() {
            return Err(format!("generator {i} is I"));
        }
    }
    let mut comm = 0usize;
    for i in 0..256 {
        for j in (i + 1)..256 {
            if table[i].mul_g(table[j]).key() == table[j].mul_g(table[i]).key() {
                comm += 1;
            }
        }
    }
    if comm != 0 {
        return Err(format!("commuting pairs: {comm}"));
    }
    println!("commuting generator pairs: 0 / 32640");

    let mut len2: Vec<(G, u16)> = Vec::with_capacity(65536);
    let mut map2: HashMap<G::Key, u16> = HashMap::with_capacity(65536);
    let mut dup2 = 0usize;
    let mut id2 = 0usize;
    let mut invol = 0usize;
    for a in 0..256u16 {
        for b in 0..256u16 {
            let m = table[a as usize].mul_g(table[b as usize]);
            let w = (a << 8) | b;
            if m.is_id() {
                id2 += 1;
                eprintln!("H(w)=I len=2 w={:04x}", w);
            }
            if !m.is_id() && m.mul_g(m).is_id() {
                invol += 1;
                eprintln!("(ab)^2=I len=2 w={:04x}", w);
            }
            let key = m.key();
            if let Some(prev) = map2.get(&key) {
                if *prev != w {
                    dup2 += 1;
                    eprintln!("duplicate len=2 digest {:04x} vs {:04x}", prev, w);
                }
            } else {
                map2.insert(key, w);
            }
            len2.push((m, w));
        }
    }
    if id2 != 0 {
        return Err(format!("relations H(w)=I at length 2: {id2}"));
    }
    if invol != 0 {
        return Err(format!("length-2 involutions: {invol}"));
    }
    if dup2 != 0 {
        return Err(format!("duplicate digests at length 2: {dup2}"));
    }
    println!("length 2: 65536 words, 0 identity, 0 involutions, 0 digest collisions");

    if max_len >= 3 {
        let mut gen_map: HashMap<G::Key, usize> = HashMap::with_capacity(256);
        for (g, gen) in table.iter().enumerate() {
            gen_map.insert(gen.key(), g);
        }
        let mut id3 = 0usize;
        for (m, w) in &len2 {
            let inv = m.inv_g();
            if let Some(&g) = gen_map.get(&inv.key()) {
                id3 += 1;
                eprintln!("H(w)=I len=3 w={:04x}{:02x}", w, g);
            }
        }
        if id3 != 0 {
            return Err(format!("relations H(w)=I at length 3: {id3}"));
        }
        println!("length 3: 0 identity relations");
    }

    if max_len >= 4 {
        let mut id4 = 0usize;
        for (m, w) in &len2 {
            let inv = m.inv_g();
            if let Some(w2) = map2.get(&inv.key()) {
                id4 += 1;
                if w != w2 {
                    eprintln!("H(w)=I len=4 via {:04x} || {:04x}", w, w2);
                }
            }
        }
        if id4 != 0 {
            return Err(format!("relations H(w)=I at length 4 (raw hits): {id4}"));
        }
        println!("length 4: 0 identity relations");
    }

    if max_len >= 5 {
        let mut id5 = 0usize;
        for (m, w) in &len2 {
            for (g, gen) in table.iter().enumerate() {
                let left = m.mul_g(*gen);
                let inv = left.inv_g();
                if map2.contains_key(&inv.key()) {
                    id5 += 1;
                    eprintln!("H(w)=I len=5 prefix {:04x}{:02x}", w, g);
                }
            }
        }
        if id5 != 0 {
            return Err(format!("relations H(w)=I at length 5: {id5}"));
        }
        println!("length 5: 0 identity relations");
    }

    if max_len >= 6 {
        let mut id6 = 0usize;
        for (p, _wp) in &len2 {
            for (q, _wq) in &len2 {
                let pq = p.mul_g(*q);
                let inv = pq.inv_g();
                if map2.contains_key(&inv.key()) {
                    id6 += 1;
                }
            }
        }
        if id6 != 0 {
            return Err(format!("relations H(w)=I at length 6 (raw hits): {id6}"));
        }
        println!("length 6: 0 identity relations (expensive path)");
    }

    Ok(())
}

fn load_gf2e64(path: Option<&str>) -> [Mat64; 256] {
    match path {
        Some(p) => {
            let raw = fs::read(p).expect("read table");
            assert!(raw.len() >= 8192);
            let mut arr = [0u8; 8192];
            arr.copy_from_slice(&raw[..8192]);
            gf2e64::table::matrices_from_bytes(&arr)
        }
        None => gf2e64::embedded_matrices(),
    }
}

fn load_fp256(path: Option<&str>) -> [Mat256; 256] {
    match path {
        Some(p) => {
            let raw = fs::read(p).expect("read table");
            assert!(raw.len() >= 32768);
            let mut arr = [0u8; 32768];
            arr.copy_from_slice(&raw[..32768]);
            fp256::table::matrices_from_bytes(&arr)
        }
        None => fp256::embedded_matrices(),
    }
}

fn plant_tests(construction: Construction) {
    match construction {
        Construction::Gf2e64 => {
            let mut t = gf2e64::embedded_matrices();
            let p = t[0].mul(t[1]);
            t[255] = p.inv().unwrap();
            let err = check_table(&t, 3).expect_err("planted gf2e64 len-3 must fail");
            assert!(
                err.contains("length 3"),
                "expected length-3 failure, got: {err}"
            );
            println!("gf2e64 planted length-3 relation: correctly rejected ({err})");

            let mut t2 = gf2e64::embedded_matrices();
            let m = Mat64 {
                a: F64::ONE,
                b: F64::new(12345),
                c: F64::ZERO,
                d: F64::ONE,
            };
            assert!(!m.is_identity() && m.mul(m).is_identity());
            t2[201] = t2[200].inv().unwrap().mul(m);
            let err = check_table(&t2, 4).expect_err("planted gf2e64 involution must fail");
            assert!(
                err.contains("involution"),
                "expected involution failure, got: {err}"
            );
            println!("gf2e64 planted length-2 involution: correctly rejected ({err})");
        }
        Construction::Fp256 => {
            let mut t = fp256::embedded_matrices();
            let p = t[0].mul(t[1]);
            t[255] = p.inv_sl2().canonical();
            let err = check_table(&t, 3).expect_err("planted fp256 len-3 must fail");
            assert!(
                err.contains("length 3"),
                "expected length-3 failure, got: {err}"
            );
            println!("fp256 planted length-3 relation: correctly rejected ({err})");

            // S = [[0, 1], [-1, 0]] has det = 1, S != ±I, S^2 = -I ≡ I in PSL(2, F_p).
            let mut t2 = fp256::embedded_matrices();
            let s = Mat256 {
                a: Fp256::ZERO,
                b: Fp256::ONE,
                c: Fp256::ONE.neg(),
                d: Fp256::ZERO,
            };
            assert!(!s.is_psl_identity() && s.mul(s).is_psl_identity());
            t2[201] = t2[200].inv_sl2().mul(s).canonical();
            let err = check_table(&t2, 4).expect_err("planted fp256 involution must fail");
            assert!(
                err.contains("involution"),
                "expected involution failure, got: {err}"
            );
            println!("fp256 planted length-2 involution: correctly rejected ({err})");
        }
    }
}

fn main() {
    let args = Args::parse();
    if args.plant_test {
        plant_tests(args.construction);
        return;
    }
    let l = if args.max_len > 4 {
        eprintln!(
            "warning: L>4 is expensive; proceeding with L={}",
            args.max_len
        );
        args.max_len
    } else {
        args.max_len
    };
    let res = match args.construction {
        Construction::Gf2e64 => check_table(&load_gf2e64(args.table.as_deref()), l),
        Construction::Fp256 => check_table(&load_fp256(args.table.as_deref()), l),
    };
    match res {
        Ok(()) => {
            println!("hygiene ok (L={l})");
            std::process::exit(0);
        }
        Err(e) => {
            eprintln!("FAIL: {e}");
            std::process::exit(1);
        }
    }
}
