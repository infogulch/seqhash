use criterion::{criterion_group, criterion_main, Criterion, Throughput};
use seqhash::{gf2e127, gf2e64};

fn bench_hash(c: &mut Criterion) {
    let data64 = vec![0xA5u8; 1 << 20];
    let mut g = c.benchmark_group("hash_1MiB");
    g.throughput(Throughput::Bytes(data64.len() as u64));
    g.bench_function("gf2e64", |b| b.iter(|| gf2e64::hash(&data64)));
    g.bench_function("gf2e127", |b| b.iter(|| gf2e127::hash(&data64)));
    g.finish();
}

criterion_group!(benches, bench_hash);
criterion_main!(benches);
