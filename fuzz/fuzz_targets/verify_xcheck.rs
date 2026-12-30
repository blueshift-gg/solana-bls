//! Differential test of `verify` against a reference built on the
//! `bls12_381` crate, over arbitrary key, signature and message bytes (with
//! honest hints), plus a valid signature from a fuzzed secret key.

#![no_main]

use bls12_381::hash_to_curve::{ExpandMsgXmd, HashToCurve};
use bls12_381::{G1Affine, G1Projective, G2Affine, G2Projective, Scalar, pairing};
use libfuzzer_sys::fuzz_target;
use solana_bls::compute::compute_hints;
use solana_bls::{DST_POP, verify_with_hints};

fn h(msg: &[u8]) -> G2Projective {
    <G2Projective as HashToCurve<ExpandMsgXmd<sha2_09::Sha256>>>::hash_to_curve(msg, DST_POP)
}

/// Accepts iff both points decode (curve + subgroup), neither is the
/// identity, and e(pk, H(m)) == e(g1, sig).
fn reference(pk: &[u8; 48], msg: &[u8], sig: &[u8; 96]) -> bool {
    let (Some(pk), Some(sig)) = (
        Option::<G1Affine>::from(G1Affine::from_compressed(pk)),
        Option::<G2Affine>::from(G2Affine::from_compressed(sig)),
    ) else {
        return false;
    };
    if bool::from(pk.is_identity()) || bool::from(sig.is_identity()) {
        return false;
    }
    pairing(&pk, &G2Affine::from(h(msg))) == pairing(&G1Affine::generator(), &sig)
}

fuzz_target!(|input: ([u8; 48], [u8; 96], u64, &[u8])| {
    let (pk, sig, sk, msg) = input;
    let hints = compute_hints(msg, DST_POP).to_bytes();

    // Arbitrary bytes: almost always rejected, but must agree.
    assert_eq!(
        verify_with_hints(&pk, msg, &sig, &hints, DST_POP).is_ok(),
        reference(&pk, msg, &sig)
    );

    // A real signature always verifies.
    let sk = Scalar::from(sk.max(1));
    let pk = G1Affine::from(G1Projective::generator() * sk).to_compressed();
    let sig = G2Affine::from(h(msg) * sk).to_compressed();
    assert_eq!(verify_with_hints(&pk, msg, &sig, &hints, DST_POP), Ok(()));
});
