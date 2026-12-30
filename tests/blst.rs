//! Signatures made by a standard `blst` signer (`min_pk`: key in G1,
//! signature in G2) verify with this crate under any DST, with hints from
//! `compute_hints(msg, dst)`. Hints depend only on the message and the DST,
//! so whoever builds the transaction can compute them.

use blst::BLST_ERROR;
use blst::min_pk::SecretKey;
use solana_bls::compute::compute_hints;
use solana_bls::{DST_POP, VerifyError, verify_uncompressed_with_hints, verify_with_hints};

fn key(seed: u8) -> SecretKey {
    SecretKey::key_gen(&[seed; 32], &[]).unwrap()
}

/// A 255-byte DST, the longest supported.
const LONG_DST: [u8; 255] = [b'D'; 255];

fn dsts() -> [&'static [u8]; 4] {
    [
        DST_POP,
        b"MYAPP-V01-CS01-with-BLS12381G2_XMD:SHA-256_SSWU_RO_",
        b"X",
        &LONG_DST,
    ]
}

#[test]
fn blst_signatures_verify_under_any_dst() {
    let digest = [0xabu8; 32];
    let msgs: [&[u8]; 4] = [b"", b"I own this key", &digest, &[7u8; 300]];
    for (i, dst) in dsts().into_iter().enumerate() {
        for (j, msg) in msgs.into_iter().enumerate() {
            let sk = key((4 * i + j) as u8);
            let pk = sk.sk_to_pk();
            let sig = sk.sign(msg, dst, &[]);
            assert_eq!(
                sig.verify(true, msg, dst, &[], &pk, true),
                BLST_ERROR::BLST_SUCCESS
            );
            let hints = compute_hints(msg, dst).to_bytes();
            assert_eq!(
                verify_with_hints(&pk.compress(), msg, &sig.compress(), &hints, dst),
                Ok(())
            );
            assert_eq!(
                verify_uncompressed_with_hints(&pk.serialize(), msg, &sig.serialize(), &hints, dst),
                Ok(())
            );
        }
    }
}

/// The DST is part of the hash: hints or a signature made under another
/// DST are rejected.
#[test]
fn dst_mismatch_is_rejected() {
    let [a, b, ..] = dsts();
    let msg = b"I own this key";
    let sk = key(1);
    let pk = sk.sk_to_pk().compress();
    let sig_a = sk.sign(msg, a, &[]).compress();
    let sig_b = sk.sign(msg, b, &[]).compress();
    let (hints_a, hints_b) = (
        compute_hints(msg, a).to_bytes(),
        compute_hints(msg, b).to_bytes(),
    );
    // Hints for another DST do not prove H(msg) under this one.
    assert_eq!(
        verify_with_hints(&pk, msg, &sig_a, &hints_b, a),
        Err(VerifyError::BadHints)
    );
    // Correct hints, signature made under the other DST.
    assert_eq!(
        verify_with_hints(&pk, msg, &sig_b, &hints_a, a),
        Err(VerifyError::BadSignature)
    );
    assert_eq!(verify_with_hints(&pk, msg, &sig_b, &hints_b, b), Ok(()));
}

/// blst's `aug` is prepended to the message: `sign(msg, dst, aug)` signs
/// `aug || msg`, which this crate verifies as that one message.
#[test]
fn blst_aug_is_a_message_prefix() {
    let sk = key(9);
    let pk = sk.sk_to_pk().compress();
    let (aug, msg) = (b"context:", b"I own this key");
    let sig = sk.sign(msg, DST_POP, aug).compress();
    let joined = [&aug[..], &msg[..]].concat();
    let hints = compute_hints(&joined, DST_POP).to_bytes();
    assert_eq!(
        verify_with_hints(&pk, &joined, &sig, &hints, DST_POP),
        Ok(())
    );
}
