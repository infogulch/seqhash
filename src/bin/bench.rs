//! Throughput bench for gf2e64 and fp256 (best-of-3).
use seqhash::pclmul::{active_backend, Backend};
use std::time::Instant;

fn bench(name: &str, size: usize, f: impl Fn(&[u8]) -> u64) {
    let mut data = vec![0u8; size];
    for (i, b) in data.iter_mut().enumerate() {
        *b = (i.wrapping_mul(131).wrapping_add(17)) as u8;
    }
    let mut best = f64::INFINITY;
    let mut sink = 0u64;
    for _ in 0..3 {
        let t0 = Instant::now();
        sink ^= f(&data);
        let dt = t0.elapsed().as_secs_f64();
        if dt < best {
            best = dt;
        }
    }
    std::hint::black_box(sink);
    let mbs = (size as f64) / best / (1024.0 * 1024.0);
    let ns = best * 1e9 / (size as f64);
    println!("{name}: {size} B best-of-3 → {mbs:.1} MB/s ({ns:.2} ns/byte)");
}

fn bench_items(name: &str, item_bytes: usize, count: usize, f: impl Fn(&[u8]) -> u64) {
    let mut data = vec![0u8; item_bytes];
    for (i, b) in data.iter_mut().enumerate() {
        *b = (i.wrapping_mul(131).wrapping_add(17)) as u8;
    }
    let mut best = f64::INFINITY;
    let mut sink = 0u64;
    for _ in 0..3 {
        let t0 = Instant::now();
        for i in 0..count {
            data[0] = i as u8;
            data[1] = (i >> 8) as u8;
            sink ^= f(&data);
        }
        let dt = t0.elapsed().as_secs_f64();
        if dt < best {
            best = dt;
        }
    }
    std::hint::black_box(sink);
    let ns_per_item = best * 1e9 / (count as f64);
    let mbs = ((item_bytes * count) as f64) / best / (1024.0 * 1024.0);
    println!(
        "{name}: {count} × {item_bytes} B best-of-3 → {ns_per_item:.1} ns/item ({mbs:.1} MB/s)"
    );
}

fn print_help() {
    println!("seqhash-bench — throughput and latency benchmark for gf2e64 and fp256");
    println!();
    println!("USAGE:");
    println!("    seqhash-bench [OPTIONS]");
    println!();
    println!("OPTIONS:");
    println!("    -h, --help    Print help information");
}

fn main() {
    if let Some(arg) = std::env::args().nth(1) {
        match arg.as_str() {
            "-h" | "--help" => {
                print_help();
                return;
            }
            other => {
                eprintln!("error: unexpected argument '{other}'");
                eprintln!("Run 'seqhash-bench --help' for usage.");
                std::process::exit(2);
            }
        }
    }

    let be = active_backend();
    println!(
        "clmul backend = {:?}{}",
        be,
        if be == Backend::Hardware {
            " (runtime-detected)"
        } else {
            " (software fallback)"
        }
    );
    #[cfg(target_arch = "x86_64")]
    println!(
        "pclmulqdq={} sse4.1={}",
        std::is_x86_feature_detected!("pclmulqdq"),
        std::is_x86_feature_detected!("sse4.1")
    );

    bench("gf2e64 (bytes)   ", 64 * 1024 * 1024, |d| {
        let h = seqhash::gf2e64::hash(d);
        u64::from_le_bytes(h[0..8].try_into().unwrap())
    });
    bench("fp256 (bytes)    ", 4 * 1024 * 1024, |d| {
        let h = seqhash::fp256::hash(d);
        let mut s = 0u64;
        for chunk in h.chunks_exact(8) {
            s ^= u64::from_le_bytes(chunk.try_into().unwrap());
        }
        s
    });
    bench("fp256 (1KiB elem)", 32 * 1024 * 1024, |d| {
        let mut h = seqhash::fp256::Hasher::new();
        for chunk in d.chunks(1024) {
            h.update_element(chunk);
        }
        let dig = h.finalize();
        let mut s = 0u64;
        for chunk in dig.chunks_exact(8) {
            s ^= u64::from_le_bytes(chunk.try_into().unwrap());
        }
        s
    });
    bench_items("fp256 hash_element (32B) ", 32, 200_000, |item| {
        let dig = seqhash::fp256::hash_element(item);
        u64::from_le_bytes(dig[0..8].try_into().unwrap())
    });
    bench_items("fp256 hash_element (1KiB)", 1024, 50_000, |item| {
        let dig = seqhash::fp256::hash_element(item);
        u64::from_le_bytes(dig[0..8].try_into().unwrap())
    });
}
