//! Cross-check hint generation + `hash_to_g2_verify`, and the hint-free
//! `hash_to_g2_compute`, against the
//! `bls12_381` crate's RFC 9380 `hash_to_curve`, over arbitrary messages
//! and DSTs.

#![no_main]

use bls12_381::hash_to_curve::{ExpandMsgXmd, HashToCurve};
use bls12_381::{G2Affine, G2Projective};
use libfuzzer_sys::fuzz_target;
use solana_bls::compute::{AffineAdd, compute_hints};
use solana_bls::hash_to_g2_verify;
use solana_bls::xmd::Sha2;

fuzz_target!(|input: (u8, &[u8])| {
    let (dst_len, data) = input;
    // A non-empty DST of up to 255 bytes, carved off the front.
    let dst_len = (dst_len as usize).clamp(1, data.len().max(1));
    if data.len() < dst_len {
        return;
    }
    let (dst, msg) = data.split_at(dst_len);
    let want = G2Affine::from(<G2Projective as HashToCurve<
        ExpandMsgXmd<sha2_09::Sha256>,
    >>::hash_to_curve(msg, dst))
    .to_uncompressed();
    let hints = compute_hints(msg, dst);
    assert_eq!(
        hash_to_g2_verify::<Sha2, AffineAdd>(msg, dst, &hints),
        Some(want)
    );
    // The one-pass, hint-free path agrees.
    assert_eq!(
        solana_bls::hash_to_g2_compute::<Sha2, AffineAdd>(msg, dst),
        Some(want)
    );
    // And through the wire encoding.
    let decoded = solana_bls::Hints::from_bytes(&hints.to_bytes()).unwrap();
    assert_eq!(decoded, hints);
});
