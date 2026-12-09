use criterion::{criterion_group, criterion_main, Criterion, Throughput};
use seqhash::{fp256, gf2e127, gf2e64};

fn bench_hash(c: &mut Criterion) {
    let data = vec![0xA5u8; 1 << 20];
    let mut g = c.benchmark_group("hash_1MiB");
    g.throughput(Throughput::Bytes(data.len() as u64));
    g.bench_function("gf2e64", |b| b.iter(|| gf2e64::hash(&data)));
    g.bench_function("gf2e127", |b| b.iter(|| gf2e127::hash(&data)));
    g.bench_function("fp256_1KiB_elem", |b| {
        b.iter(|| {
            let mut h = fp256::Hasher::new();
            for chunk in data.chunks(1024) {
                h.update_element(chunk);
            }
            h.finalize()
        })
    });
    g.finish();
}

criterion_group!(benches, bench_hash);
criterion_main!(benches);
