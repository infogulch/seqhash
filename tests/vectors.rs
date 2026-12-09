use seqhash::fp256;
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
fn gf2e64_associativity_left_right_and_validation() {
    let a = b"hello";
    let b = b" world";
    let ha = gf2e64::hash(a);
    let hb = gf2e64::hash(b);
    let hab = gf2e64::hash(&[a.as_slice(), b.as_slice()].concat());
    assert_eq!(gf2e64::combine(&ha, &hb), hab);
    assert_eq!(gf2e64::try_combine(&ha, &hb).unwrap(), hab);

    // Prepend / combine_left / combine_right on Hasher
    let mut h = gf2e64::Hasher::new();
    h.update(b);
    h.prepend(a);
    assert_eq!(h.finalize(), hab);

    let mut hl = gf2e64::Hasher::new();
    hl.update(a);
    let mut hr = gf2e64::Hasher::new();
    hr.update(b);
    let mut hr_copy = hr.clone();
    hl.combine_right(&hr);
    assert_eq!(hl.finalize(), hab);
    let mut hl2 = gf2e64::Hasher::new();
    hl2.update(a);
    hr_copy.combine_left(&hl2);
    assert_eq!(hr_copy.finalize(), hab);

    // Singular matrix rejected by try_combine
    assert!(gf2e64::try_combine(&[0u8; 32], &ha).is_err());
    assert!(gf2e64::try_combine(&ha, &[0u8; 32]).is_err());

    // Large input exercises 4-lane chunking and matches streaming small chunks
    let big: Vec<u8> = (0..4099).map(|i| (i * 73 + 19) as u8).collect();
    let one_shot = gf2e64::hash(&big);
    let mut streamed = gf2e64::Hasher::new();
    for chunk in big.chunks(31) {
        streamed.update(chunk);
    }
    assert_eq!(streamed.finalize(), one_shot);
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

#[test]
fn gf2e127_left_right_and_validation() {
    let a = b"left-prefix-";
    let b = b"right-suffix";
    let full = gf2e127::hash(&[a.as_slice(), b.as_slice()].concat());

    let mut h = gf2e127::Hasher::new();
    h.update(b);
    h.prepend(a);
    assert_eq!(h.finalize(), full);

    let ha = gf2e127::hash(a);
    let hb = gf2e127::hash(b);
    assert_eq!(gf2e127::try_combine(&ha, &hb).unwrap(), full);

    // Malformed digest returns Err instead of panicking
    let mut bad = ha;
    bad[15] |= 0x80;
    assert!(gf2e127::try_combine(&bad, &hb).is_err());
    assert!(gf2e127::try_combine(&[0u8; 64], &hb).is_err());

    // Inverse in SL(2)
    let ma = gf2e127::Mat127::from_bytes(&ha).unwrap();
    assert_eq!(ma.mul(ma.inv_sl2()), gf2e127::Mat127::IDENTITY);

    // Large input exercises 2-lane chunking and matches streaming small chunks
    let big: Vec<u8> = (0..4099).map(|i| (i * 53 + 7) as u8).collect();
    let one_shot = gf2e127::hash(&big);
    let mut streamed = gf2e127::Hasher::new();
    for chunk in big.chunks(37) {
        streamed.update(chunk);
    }
    assert_eq!(streamed.finalize(), one_shot);
}

#[test]
fn fp256_draft_vectors() {
    let cases: &[(&str, &str)] = &[
        (
            "",
            "0100000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000000100000000000000000000000000000000000000000000000000000000000000",
        ),
        (
            "00",
            "7bb570c1f56635882821d3db89e6f60ec83b0a524be726ba5acf5fd70c955d4cfc089028cddcefb49aa7ee9074e16138a3963b1dd6a5390d655fa3faa76a91f407e0889755416574aaafe0858890d27297ebd759e9a1576e81e8445fcd830d30f43ad50bd8b9c0736369b3312047c9e5acc33779c8b74134eb814cd6513611d5",
        ),
        (
            "61",
            "3dedb414846a6ab2a27c66be9ec8cdea63a42460f3e069e8fb847e80d1cd0d1936328136933dc9b5cb68c54f9c417c255d10697590bf5e156e3781b869ea4bbb9a5b08532ca5836bca729b1c08786b9066244f4ad39c9747d393b97df6f6e448bec5b9f167c3921e28eff01f18ede8f1a103f357c75c3e5f043c6893c5cad431",
        ),
        (
            "616263",
            "6e18bf9da252882c08e191b6d362885dec353b595aaf9bf8563ecdf6ca6e1c558a4876bc46c84589d9b0fa5df4091e4eabe48ac51b57d3752494c3525904c91c895fb1bbcd47b0855de0992d9bfb7a04c27221b8662c2649d967a1a6468216e60a81e9c297cc7f6349e938692a5a2d16ad648a2dc64ec23a0c387f3d73c2966c",
        ),
        (
            "68656c6c6f20776f726c64",
            "17c2906db768b1d80b80c803fd4004b87e5b379bbc9f6741707a7727c8935970204b09ec4c9439a56e88122ab54f8126911938abf601fbde53a34e4159a1ba0fa73126765bf7b3592d4b40dd03cfa80e51d2b33ffd87b5379aac7d4d09879cf67d4cef32a65bd01f0682eb9de48b0ec45c9f02becb7131950a3538a31b5bcc92",
        ),
    ];
    for (input_hex, want) in cases {
        let data = hex::decode(input_hex).unwrap();
        let got = hex::encode(fp256::hash(&data));
        assert_eq!(got, *want, "input {input_hex}");
    }
    assert_eq!(fp256::hash(b""), fp256::empty_digest());
}

#[test]
fn fp256_associativity_elements_and_validation() {
    let a = b"hello";
    let b = b" world";
    let ha = fp256::hash(a);
    let hb = fp256::hash(b);
    let hab = fp256::hash(b"hello world");
    assert_eq!(fp256::combine(&ha, &hb), hab);
    assert_eq!(fp256::try_combine(&ha, &hb).unwrap(), hab);

    // Prepend / update symmetry
    let mut h = fp256::Hasher::new();
    h.update(b);
    h.prepend(a);
    assert_eq!(h.finalize(), hab);

    // Element-level associativity & order sensitivity
    let e1 = b"alpha";
    let e2 = b"beta";
    let e3 = b"gamma";
    let all = fp256::hash_list(&[e1, e2, e3]);
    let left = fp256::hash_list(&[e1, e2]);
    let right = fp256::hash_element(e3);
    assert_eq!(fp256::combine(&left, &right), all);
    assert_ne!(fp256::hash_list(&[e1, e2]), fp256::hash_list(&[e2, e1]));
    // Element mode distinguishes ["ab", "c"] from ["a", "bc"] automatically
    assert_ne!(
        fp256::hash_list(&[b"ab", b"c"]),
        fp256::hash_list(&[b"a", b"bc"])
    );

    let mut eh = fp256::Hasher::new();
    eh.update_element(e2);
    eh.prepend_element(e1);
    eh.update_element(e3);
    assert_eq!(eh.finalize(), all);

    // Validation rejects >= p, det != 1, and non-canonical PSL(2) sign
    assert!(fp256::try_combine(&[0u8; 128], &ha).is_err());
    assert!(fp256::try_combine(&[0xffu8; 128], &ha).is_err());
    let neg_m = fp256::Mat256::from_bytes(&ha).unwrap().neg();
    let mut raw_neg = [0u8; 128];
    raw_neg[0..32].copy_from_slice(&neg_m.a.to_le_bytes());
    raw_neg[32..64].copy_from_slice(&neg_m.b.to_le_bytes());
    raw_neg[64..96].copy_from_slice(&neg_m.c.to_le_bytes());
    raw_neg[96..128].copy_from_slice(&neg_m.d.to_le_bytes());
    assert!(fp256::Mat256::from_bytes(&raw_neg).is_err());
}
