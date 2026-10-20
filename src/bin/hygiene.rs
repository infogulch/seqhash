//! Table hygiene checker with correct length coverage (including odd lengths).
//!
//! For max length L (default 4 for CI):
//! - no generator is I; no commuting distinct generator pairs
//! - no H(w)=I for 1 ≤ |w| ≤ L (meet-in-the-middle for even lengths; expand for odd)
//! - duplicate digests among equal-length short words reported as collisions
//! - length-2 involutions (ab)²=I with ab≠I reported (no self-inverse skip)
//!
//! `--plant-test` builds broken tables and expects failure.

use clap::{Parser, ValueEnum};
use seqhash::gf2e64::{self, field::F64, Mat64};
use std::collections::HashMap;
use std::fs;

#[derive(Clone, ValueEnum)]
enum Construction {
    Gf2e64,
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

fn mat_inv(m: Mat64) -> Mat64 {
    let idet = m.det().inv();
    Mat64 {
        a: idet.mul(m.d),
        b: idet.mul(m.b),
        c: idet.mul(m.c),
        d: idet.mul(m.a),
    }
}

fn check_gf2e64(table: &[Mat64; 256], max_len: usize) -> Result<(), String> {
    assert!((1..=6).contains(&max_len), "L in 1..=6 for this tool");

    for (i, m) in table.iter().enumerate() {
        if m.is_identity() {
            return Err(format!("generator {i} is I"));
        }
    }
    let mut comm = 0usize;
    for i in 0..256 {
        for j in (i + 1)..256 {
            if table[i].mul(table[j]) == table[j].mul(table[i]) {
                comm += 1;
            }
        }
    }
    if comm != 0 {
        return Err(format!("commuting pairs: {comm}"));
    }
    println!("commuting generator pairs: 0 / 32640");

    // length-1 done (gens ≠ I)

    // All length-2 products
    let mut len2: Vec<(Mat64, u16)> = Vec::with_capacity(65536);
    let mut map2: HashMap<[u8; 32], u16> = HashMap::with_capacity(65536);
    let mut dup2 = 0usize;
    let mut id2 = 0usize;
    let mut invol = 0usize;
    for a in 0..256u16 {
        for b in 0..256u16 {
            let m = table[a as usize].mul(table[b as usize]);
            let w = (a << 8) | b;
            if m.is_identity() {
                id2 += 1;
                eprintln!("H(w)=I len=2 w={:04x}", w);
            }
            if !m.is_identity() && m.mul(m).is_identity() {
                invol += 1;
                eprintln!("(ab)^2=I len=2 w={:04x}", w);
            }
            let key = m.to_bytes();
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
        // length 3: P * g = I iff g = P^{-1} and P^{-1} is a generator
        let mut id3 = 0usize;
        for (m, w) in &len2 {
            let inv = mat_inv(*m);
            for (g, gen) in table.iter().enumerate() {
                if inv == *gen {
                    id3 += 1;
                    eprintln!("H(w)=I len=3 w={:04x}{:02x}", w, g);
                }
            }
        }
        if id3 != 0 {
            return Err(format!("relations H(w)=I at length 3: {id3}"));
        }
        println!("length 3: 0 identity relations");
    }

    if max_len >= 4 {
        // length 4: H(w)=I iff len2 product P has inv(P) also a len2 product
        // Include self-inverse: inv(P)=P with P≠I means (ab)^2=I (already counted), still a relation.
        let mut id4 = 0usize;
        for (m, w) in &len2 {
            let inv = mat_inv(*m);
            if let Some(w2) = map2.get(&inv.to_bytes()) {
                // Relation word = w || w2 of length 4. Count all including w==w2 (involution).
                id4 += 1;
                if w != w2 {
                    eprintln!("H(w)=I len=4 via {:04x} || {:04x}", w, w2);
                }
            }
        }
        // Each relation counted twice (once from each half) except involutions once from each
        // equal half... Actually for P * Q = I with Q=inv(P), when we iterate P=w we find w2,
        // and when we iterate P'=w2 we find w. So factor 2 for distinct halves.
        // For reporting identity count of distinct words: id4/2.
        let distinct = id4 / 2;
        if distinct != 0 {
            return Err(format!("relations H(w)=I at length 4: {distinct}"));
        }
        println!("length 4: 0 identity relations");
    }

    if max_len >= 5 {
        // length 5: len2 * gen * len2 style — (P * g) has inverse in len2
        let mut id5 = 0usize;
        for (m, w) in &len2 {
            for (g, gen) in table.iter().enumerate() {
                let left = m.mul(*gen);
                let inv = mat_inv(left);
                if map2.contains_key(&inv.to_bytes()) {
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
        // length 6: store len3 products would be 2^24; use len2||len2||len2 meet:
        // P*Q*R=I with |P|=|Q|=|R|=2 ⇒ R = inv(P*Q), lookup.
        let mut id6 = 0usize;
        for (p, wp) in &len2 {
            for (q, wq) in &len2 {
                let pq = p.mul(*q);
                let inv = mat_inv(pq);
                if map2.contains_key(&inv.to_bytes()) {
                    id6 += 1;
                    let _ = (wp, wq);
                }
            }
        }
        // This is O(2^32) — too slow for CI. Only run if explicitly requested via L=6
        // and warn. Actually 65536^2 = 2^32 iterations of matmul — ~30s-few min. Skip by default.
        let distinct = id6; // rough
        if distinct != 0 {
            return Err(format!(
                "relations H(w)=I at length 6 (raw hits): {distinct}"
            ));
        }
        println!("length 6: 0 identity relations (expensive path)");
    }

    let _ = F64::ONE;
    Ok(())
}

fn plant_tests() {
    let mut t = gf2e64::embedded_matrices();
    let p = t[0].mul(t[1]);
    t[255] = mat_inv(p);
    assert!(check_gf2e64(&t, 3).is_err(), "planted len-3 must fail");
    println!("planted length-3 relation: correctly rejected");

    let mut t2 = gf2e64::embedded_matrices();
    let m = Mat64 {
        a: F64::ONE,
        b: F64::new(12345),
        c: F64::ZERO,
        d: F64::ONE,
    };
    assert!(m.mul(m).is_identity());
    let a = t2[50];
    t2[200] = a;
    t2[201] = mat_inv(a).mul(m);
    assert!(
        check_gf2e64(&t2, 4).is_err(),
        "planted involution must fail"
    );
    println!("planted length-2 involution: correctly rejected");
}

fn main() {
    let args = Args::parse();
    if args.plant_test {
        plant_tests();
        return;
    }
    match args.construction {
        Construction::Gf2e64 => {
            let table = load_gf2e64(args.table.as_deref());
            // Cap CI at L=4; L=6 is O(2^32) and not for default CI.
            let l = if args.max_len > 4 {
                eprintln!(
                    "warning: L>4 is expensive; proceeding with L={}",
                    args.max_len
                );
                args.max_len
            } else {
                args.max_len
            };
            match check_gf2e64(&table, l) {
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
    }
}
