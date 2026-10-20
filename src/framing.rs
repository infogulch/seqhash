//! Length-prefixed framing for lists of blobs (unsigned LEB128).

/// Encode `n` as **minimal** unsigned LEB128 (Protocol Buffers / DWARF style).
///
/// Each byte contributes 7 data bits in the low bits; the high bit is set on all
/// bytes except the last. Overlong encodings are not produced. Example: 0 → `00`,
/// 127 → `7f`, 128 → `80 01`, 300 → `ac 02`.
///
/// Note: this is **not** Git's ofs-delta varint (which is big-endian with a +1 quirk).
pub fn varint(mut n: u64) -> Vec<u8> {
    let mut out = Vec::new();
    loop {
        let mut b = (n & 0x7f) as u8;
        n >>= 7;
        if n != 0 {
            b |= 0x80;
            out.push(b);
        } else {
            out.push(b);
            break;
        }
    }
    out
}

/// `varint(|e|) || e`.
pub fn frame(e: &[u8]) -> Vec<u8> {
    let mut v = varint(e.len() as u64);
    v.extend_from_slice(e);
    v
}

/// Concatenate frames of each element.
pub fn frame_list(elements: &[&[u8]]) -> Vec<u8> {
    let mut out = Vec::new();
    for e in elements {
        out.extend(frame(e));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn leb128_examples() {
        assert_eq!(varint(0), vec![0x00]);
        assert_eq!(varint(127), vec![0x7f]);
        assert_eq!(varint(128), vec![0x80, 0x01]);
        assert_eq!(varint(300), vec![0xac, 0x02]);
    }
}
