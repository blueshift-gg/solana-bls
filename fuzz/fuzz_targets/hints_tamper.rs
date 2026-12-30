//! Every hint is uniquely determined by the message: XOR-ing any non-zero
//! mask into the 576 hint bytes must make `hash_to_g2_verify` reject (or the
//! decoding reject a non-canonical element), never yield another point.

#![no_main]

use libfuzzer_sys::fuzz_target;
use solana_bls::compute::{AffineAdd, compute_hints};
use solana_bls::xmd::Sha2;
use solana_bls::{DST_POP, Hints, hash_to_g2_verify};

fuzz_target!(|input: (&[u8], [u8; 32], u16)| {
    let (msg, mask, at) = input;
    if mask.iter().all(|&b| b == 0) {
        return;
    }
    let mut bytes = compute_hints(msg, DST_POP).to_bytes();
    // Apply the 32-byte mask at an arbitrary offset.
    let at = at as usize % (Hints::LEN - 31);
    for (b, m) in bytes[at..at + 32].iter_mut().zip(mask) {
        *b ^= m;
    }
    if let Some(h) = Hints::from_bytes(&bytes) {
        assert!(hash_to_g2_verify::<Sha2, AffineAdd>(msg, DST_POP, &h).is_none());
    }
});
