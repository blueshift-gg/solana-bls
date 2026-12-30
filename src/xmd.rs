//! RFC 9380 `expand_message_xmd` (SHA-256) and `hash_to_field` for Fp2.

use crate::{Fp, Fp2};

/// SHA-256 over the concatenation of `parts`. Implementable with the
/// `sol_sha256` syscall onchain.
pub trait Sha256 {
    fn hash(parts: &[&[u8]]) -> [u8; 32];
}

/// `sha2`-crate backed implementation (host/testing).
#[cfg(not(target_os = "solana"))]
pub struct Sha2;

#[cfg(not(target_os = "solana"))]
impl Sha256 for Sha2 {
    fn hash(parts: &[&[u8]]) -> [u8; 32] {
        use sha2::Digest;
        let mut h = sha2::Sha256::new();
        for p in parts {
            h.update(p);
        }
        h.finalize().into()
    }
}

const LEN_IN_BYTES: usize = 256; // count (2) * m (2) * L (64)
const ELL: usize = LEN_IN_BYTES / 32;

/// RFC 9380 §5.3.1 with SHA-256 and `len_in_bytes = 256`.
/// Panics if `dst` is longer than 255 bytes (out of scope).
pub fn expand_message_xmd<H: Sha256>(msg: &[u8], dst: &[u8]) -> [u8; LEN_IN_BYTES] {
    assert!(dst.len() <= 255, "DST longer than 255 bytes unsupported");
    let dst_len = [dst.len() as u8];
    let z_pad = [0u8; 64];
    let l_i_b = (LEN_IN_BYTES as u16).to_be_bytes();

    let b0 = H::hash(&[&z_pad, msg, &l_i_b, &[0u8], dst, &dst_len]);
    let mut out = [0u8; LEN_IN_BYTES];
    let mut bi = H::hash(&[&b0, &[1u8], dst, &dst_len]);
    out[..32].copy_from_slice(&bi);
    for i in 2..=ELL {
        let mut x = b0;
        for (a, b) in x.iter_mut().zip(bi.iter()) {
            *a ^= *b;
        }
        bi = H::hash(&[&x, &[i as u8], dst, &dst_len]);
        out[(i - 1) * 32..i * 32].copy_from_slice(&bi);
    }
    out
}

/// RFC 9380 §5.2 `hash_to_field` with count = 2, m = 2, L = 64.
#[inline(never)]
pub fn hash_to_field_fp2<H: Sha256>(msg: &[u8], dst: &[u8]) -> [Fp2; 2] {
    let u = expand_message_xmd::<H>(msg, dst);
    let el = |off: usize| Fp::from_u512_be(u[off..off + 64].try_into().unwrap());
    [
        Fp2 {
            c0: el(0),
            c1: el(64),
        },
        Fp2 {
            c0: el(128),
            c1: el(192),
        },
    ]
}
