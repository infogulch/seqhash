//! Simple throughput bench for gf2e64 and gf2e127.
use std::time::Instant;

fn bench_gf2e64(size: usize, rounds: usize) {
    let data = vec![0xA5u8; size];
    for _ in 0..3 {
        std::hint::black_box(seqhash::gf2e64::hash(&data));
    }
    let t0 = Instant::now();
    let mut sink = 0u64;
    for _ in 0..rounds {
        let d = seqhash::gf2e64::hash(&data);
        sink ^= u64::from_le_bytes(d[0..8].try_into().unwrap());
    }
    std::hint::black_box(sink);
    let dt = t0.elapsed().as_secs_f64();
    let total = (size as f64) * (rounds as f64);
    println!(
        "gf2e64: {size} bytes × {rounds} → {:.1} MB/s",
        total / dt / 1e6
    );
}

fn bench_gf2e127(size: usize, rounds: usize) {
    let data = vec![0xA5u8; size];
    for _ in 0..3 {
        std::hint::black_box(seqhash::gf2e127::hash(&data));
    }
    let t0 = Instant::now();
    let mut sink = 0u64;
    for _ in 0..rounds {
        let d = seqhash::gf2e127::hash(&data);
        sink ^= u64::from_le_bytes(d[0..8].try_into().unwrap());
    }
    std::hint::black_box(sink);
    let dt = t0.elapsed().as_secs_f64();
    let total = (size as f64) * (rounds as f64);
    println!(
        "gf2e127: {size} bytes × {rounds} → {:.1} MB/s",
        total / dt / 1e6
    );
}

fn main() {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        println!("pclmulqdq={}", std::is_x86_feature_detected!("pclmulqdq"));
    }
    bench_gf2e64(64 * 1024 * 1024, 8);
    bench_gf2e127(32 * 1024 * 1024, 4);
}
