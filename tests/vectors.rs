use seqhash::fp256;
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

#[test]
fn fp256_element_mode_vectors() {
    let elem_cases: &[(&[u8], &str)] = &[
        (
            b"",
            "0858b80688f09d65ad4c7e411bbbbafa4a2737be1ada79b8f5bd715707c5de28a800e15a6a2eccdb4ffe00b59683f4e9f845dfef2f2fc20ab7eb649ce1e7da4508d6ca1201029c74fc7eabd53f3c11b78be00d1d24ea2fb2b987dfa096ae3cce6ab3c4fb2c0e517af5c587e6dfff55addf5d9a5d59060093ea7be6d74b381e27",
        ),
        (
            b"abc",
            "93ebac5d447d49e949b1f491256b210fd0c0355ccda31893bda9f0b9712cd54228675ffda55060f4f9da369cb365266b742c1f90480aeb719e96d1ebaa94c138176773a850b0999d2182e1c3600ac730b5327be5a43a74ab32fa2b46ca294e137afedf79f7e918092b67c1e2235e3a36936dfa5ec5ba516f8f58dde652970c51",
        ),
        (
            b"hello world",
            "eba5bc7ce5c0369a417c9704d15d80a961ff8e168da5db76e98774be7777c11559796d66a93bf366b1c3085328fa8138678718a7b137db431d664fc2ae421b944d2af2f132445888e0cc925e17e221a0279af6157a586a0ab9f5e116abb6f6a52d48abd9b8182a82f44b958bd9eeb18cac7bdeff215cc6d8bad69d759288f7b2",
        ),
    ];
    for &(input, want) in elem_cases {
        let dig = fp256::hash_element(input);
        assert_eq!(hex::encode(dig), want, "hash_element({input:?})");
        let parsed = fp256::Mat256::from_bytes(&dig).unwrap();
        assert_eq!(fp256::element_matrix(input), parsed);
    }

    assert_eq!(fp256::hash_list(&[]), fp256::empty_digest());
    assert_eq!(
        hex::encode(fp256::hash_list(&[b"alpha", b"beta", b"gamma"])),
        "f25e2184b0c879684022434bf8f57b0173840b0335e0a85e91460e8ef171623b40ab293ebf8bca8cb5188f9f10dd9fb4cad28b76031e31abfe0af225764abcad12ffbe15e9e71b593377320f978cbcc0a5eb5a22c64c5db3142504d025f0800d3e414dbb7563bbfc25b5df9b42713f4a4a4640e7bde24f14164b0e0a3b5326de"
    );
}
