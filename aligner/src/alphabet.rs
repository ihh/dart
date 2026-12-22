//! Nucleotide encoding and third-order context indexing.

/// `A C G T` are 0..3; anything else is ambiguous.
pub const AMBIG: u8 = 4;

pub fn encode(c: u8) -> u8 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => AMBIG,
    }
}

pub fn decode(b: u8) -> u8 {
    match b {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        3 => b'T',
        _ => b'N',
    }
}

pub fn encode_seq(s: &[u8]) -> Vec<u8> {
    s.iter().map(|&c| encode(c)).collect()
}

/// Reverse complement of an encoded sequence.
pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| if b == AMBIG { AMBIG } else { 3 - b })
        .collect()
}

/// Number of third-order contexts.
pub const NCTX: usize = 64;

/// Context of the base at 0-based position `k`: the three preceding bases,
/// packed as `16*b[k-3] + 4*b[k-2] + b[k-1]`. Positions before the start of
/// the sequence, and ambiguous bases, read as `A`.
pub fn context_at(seq: &[u8], k: usize) -> usize {
    let g = |off: usize| -> usize {
        if k < off {
            0
        } else {
            let b = seq[k - off];
            if b == AMBIG {
                0
            } else {
                b as usize
            }
        }
    };
    16 * g(3) + 4 * g(2) + g(1)
}

/// All third-order contexts of a sequence, one per position.
pub fn contexts(seq: &[u8]) -> Vec<u16> {
    (0..seq.len()).map(|k| context_at(seq, k) as u16).collect()
}
