use seqhash::gf2e127;
use seqhash::gf2e64;

#[test]
fn gf2e64_spec_vectors() {
    let cases: &[(&str, &str)] = &[
        (
            "",
            "0100000000000000000000000000000000000000000000000100000000000000",
        ),
        (
            "00",
            "2f6183ef28a7d74d9cac1edd6d5411f1fc3ada1a72c578d8b055abd658b5100e",
        ),
        (
            "61",
            "8246561b95a5e5206705c1ca258b9faf53070fcea4cca47e8399d52655bbdad9",
        ),
        (
            "616263",
            "34b7d9ec67f8e8922074b5ba397860d3a7e5a141d532c64c8e09783b04588661",
        ),
        (
            "68656c6c6f20776f726c64",
            "14dc24efe9a0c5d5f4a7f21d0165151780b4025e71a1a0db1bef7e8d41ad556d",
        ),
    ];
    for (input_hex, want) in cases {
        let data = hex::decode(input_hex).unwrap();
        let got = hex::encode(gf2e64::hash(&data));
        assert_eq!(got, *want, "input {input_hex}");
    }
    assert_eq!(gf2e64::hash(b""), gf2e64::empty_digest());
}

#[test]
fn gf2e64_associativity_combine() {
    let a = b"hello";
    let b = b" world";
    let ha = gf2e64::hash(a);
    let hb = gf2e64::hash(b);
    let hab = gf2e64::hash(&[a.as_slice(), b.as_slice()].concat());
    assert_eq!(gf2e64::combine(&ha, &hb), hab);
}

#[test]
fn gf2e127_draft_vectors() {
    let raw = include_str!("data/gf2e127_vectors.json");
    let v: serde_json::Value = serde_json::from_str(raw).unwrap();
    assert_eq!(v["context"], gf2e127::CONTEXT);
    assert_eq!(v["table_sha256"], gf2e127::TABLE_SHA256);
    for vec in v["vectors"].as_array().unwrap() {
        let input = hex::decode(vec["input_hex"].as_str().unwrap()).unwrap();
        let want = vec["digest_hex"].as_str().unwrap();
        let got = hex::encode(gf2e127::hash(&input));
        assert_eq!(got, want, "name={}", vec["name"]);
    }
}
