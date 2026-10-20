//! Cross-check Rust gf2e64 against digests produced by the historical C/Python v1.0 path.
use seqhash::gf2e64;
use serde::Deserialize;

#[derive(Deserialize)]
struct Pair {
    name: String,
    input_hex: String,
    digest_hex: String,
}

#[derive(Deserialize)]
struct Assoc {
    a_hex: String,
    b_hex: String,
    ha: String,
    hb: String,
    hab: String,
}

#[derive(Deserialize)]
struct Corpus {
    table_sha256_8192: String,
    pairs: Vec<Pair>,
    assoc: Vec<Assoc>,
}

#[test]
fn crosscheck_against_v1_corpus() {
    let raw = include_str!("data/crosscheck64.json");
    let corpus: Corpus = serde_json::from_str(raw).unwrap();
    assert_eq!(corpus.table_sha256_8192, gf2e64::TABLE_SHA256);
    assert_eq!(
        gf2e64::table_sha256(gf2e64::EMBEDDED_TABLE),
        gf2e64::TABLE_SHA256
    );

    for p in &corpus.pairs {
        let data = hex::decode(&p.input_hex).unwrap();
        let got = hex::encode(gf2e64::hash(&data));
        assert_eq!(got, p.digest_hex, "pair {}", p.name);
    }
    for a in &corpus.assoc {
        let xa = hex::decode(&a.a_hex).unwrap();
        let xb = hex::decode(&a.b_hex).unwrap();
        let ha: [u8; 32] = hex::decode(&a.ha).unwrap().try_into().unwrap();
        let hb: [u8; 32] = hex::decode(&a.hb).unwrap().try_into().unwrap();
        let hab: [u8; 32] = hex::decode(&a.hab).unwrap().try_into().unwrap();
        assert_eq!(gf2e64::hash(&xa), ha);
        assert_eq!(gf2e64::hash(&xb), hb);
        assert_eq!(gf2e64::combine(&ha, &hb), hab);
        assert_eq!(gf2e64::hash(&[xa.as_slice(), xb.as_slice()].concat()), hab);
    }
}
