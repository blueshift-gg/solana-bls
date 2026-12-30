//! `verify_with_hints` (and, with `big-mod-exp`, the hint-free `verify`)
//! off-chain, where the syscalls fall through to `sha2`,
//! `AffineAdd` and the `bls12_381` crate. Signatures are made with
//! `bls12_381` directly: `pk = sk·G1`, `sig = sk·H(msg)`. The same accept /
//! reject cases run on the real syscalls in `program/tests/tests.rs`.

use bls12_381::hash_to_curve::{ExpandMsgXmd, HashToCurve};
use bls12_381::{G1Affine, G1Projective, G2Affine, G2Projective, Scalar};
use proptest::prelude::*;
use solana_bls::compute::compute_hints;
use solana_bls::{DST_POP, Hints, VerifyError, verify_uncompressed_with_hints, verify_with_hints};

struct Signed {
    pk: [u8; 48],
    sig: [u8; 96],
    hints: [u8; Hints::LEN],
}

fn h(msg: &[u8]) -> G2Projective {
    <G2Projective as HashToCurve<ExpandMsgXmd<sha2_09::Sha256>>>::hash_to_curve(msg, DST_POP)
}

fn sign(sk: u64, msg: &[u8]) -> Signed {
    let sk = Scalar::from(sk);
    Signed {
        pk: G1Affine::from(G1Projective::generator() * sk).to_compressed(),
        sig: G2Affine::from(h(msg) * sk).to_compressed(),
        hints: compute_hints(msg, DST_POP).to_bytes(),
    }
}

fn check(s: &Signed, msg: &[u8]) -> Result<(), VerifyError> {
    verify_with_hints(&s.pk, msg, &s.sig, &s.hints, DST_POP)
}

#[test]
fn accepts_valid_signatures() {
    for (i, len) in [0usize, 1, 32, 100, 255, 1000].into_iter().enumerate() {
        let msg = vec![i as u8; len];
        assert_eq!(check(&sign(0x1234_5678 + i as u64, &msg), &msg), Ok(()));
    }
}

#[test]
fn rejects_wrong_message_key_and_signature() {
    let s = sign(7, b"alpenglow");
    // Hints are bound to the message.
    assert_eq!(check(&s, b"afterglow"), Err(VerifyError::BadHints));
    let other = Signed {
        hints: compute_hints(b"afterglow", DST_POP).to_bytes(),
        ..s
    };
    assert_eq!(check(&other, b"afterglow"), Err(VerifyError::BadSignature));
    let wrong_key = Signed {
        pk: sign(8, b"").pk,
        ..s
    };
    assert_eq!(
        check(&wrong_key, b"alpenglow"),
        Err(VerifyError::BadSignature)
    );
    let wrong_sig = Signed {
        sig: sign(7, b"afterglow").sig,
        ..s
    };
    assert_eq!(
        check(&wrong_sig, b"alpenglow"),
        Err(VerifyError::BadSignature)
    );
}

#[test]
fn rejects_wrong_dst() {
    let s = sign(7, b"alpenglow");
    let dst = b"BLS_SIG_BLS12381G2_XMD:SHA-256_SSWU_RO_NUL_";
    let hints = compute_hints(b"alpenglow", dst).to_bytes();
    assert_eq!(
        verify_with_hints(&s.pk, b"alpenglow", &s.sig, &hints, dst),
        Err(VerifyError::BadSignature)
    );
}

#[test]
fn rejects_identity_and_malformed_points() {
    let s = sign(7, b"alpenglow");
    let inf_pk = G1Affine::identity().to_compressed();
    let inf_sig = G2Affine::identity().to_compressed();
    // The identity key with the identity signature satisfies the pairing
    // equation for every message; it must be rejected before the pairing.
    for (pk, sig) in [
        (inf_pk, s.sig),
        (s.pk, inf_sig),
        (inf_pk, inf_sig),
        ([0x11; 48], s.sig),
        (s.pk, [0x11; 96]),
    ] {
        let t = Signed { pk, sig, ..s };
        assert_eq!(check(&t, b"alpenglow"), Err(VerifyError::BadSignature));
    }
}

/// Points on the curve but outside the prime-order subgroup: the first
/// compressed x (low byte only) whose point is not torsion-free.
fn non_subgroup_g1() -> [u8; 48] {
    (1u8..)
        .map(|x| {
            let mut b = [0u8; 48];
            b[0] = 0x80;
            b[47] = x;
            b
        })
        .find(|b| {
            bool::from(G1Affine::from_compressed_unchecked(b).is_some())
                && bool::from(G1Affine::from_compressed(b).is_none())
        })
        .unwrap()
}

fn non_subgroup_g2() -> [u8; 96] {
    (1u8..)
        .map(|x| {
            let mut b = [0u8; 96];
            b[0] = 0x80;
            b[95] = x;
            b
        })
        .find(|b| {
            bool::from(G2Affine::from_compressed_unchecked(b).is_some())
                && bool::from(G2Affine::from_compressed(b).is_none())
        })
        .unwrap()
}

#[test]
fn rejects_points_outside_subgroup() {
    let s = sign(7, b"alpenglow");
    let t = Signed {
        pk: non_subgroup_g1(),
        ..s
    };
    assert_eq!(check(&t, b"alpenglow"), Err(VerifyError::BadSignature));
    let t = Signed {
        sig: non_subgroup_g2(),
        ..s
    };
    assert_eq!(check(&t, b"alpenglow"), Err(VerifyError::BadSignature));
}

/// `verify_uncompressed_with_hints` leaves every key and signature check to the
/// pairing (curve and subgroup) and still rejects the identity itself.
#[test]
fn uncompressed_inputs() {
    let msg = b"alpenglow";
    let sk = Scalar::from(7u64);
    let pk = G1Affine::from(G1Projective::generator() * sk).to_uncompressed();
    let sig = G2Affine::from(h(msg) * sk).to_uncompressed();
    let hints = compute_hints(msg, DST_POP).to_bytes();
    let run = |pk: &[u8; 96], m: &[u8], sig: &[u8; 192]| {
        verify_uncompressed_with_hints(pk, m, sig, &hints, DST_POP)
    };
    assert_eq!(run(&pk, msg, &sig), Ok(()));
    // Agrees with the compressed entry point.
    assert_eq!(check(&sign(7, msg), msg), Ok(()));
    let bad = Err(VerifyError::BadSignature);
    // Identity key and signature: the pairing alone would accept them.
    let (inf1, inf2) = (
        G1Affine::identity().to_uncompressed(),
        G2Affine::identity().to_uncompressed(),
    );
    assert_eq!(run(&inf1, msg, &inf2), bad);
    assert_eq!(run(&inf1, msg, &sig), bad);
    assert_eq!(run(&pk, msg, &inf2), bad);
    // Outside the subgroup, off the curve, or the wrong signature.
    let ng1 = G1Affine::from_compressed_unchecked(&non_subgroup_g1())
        .unwrap()
        .to_uncompressed();
    let ng2 = G2Affine::from_compressed_unchecked(&non_subgroup_g2())
        .unwrap()
        .to_uncompressed();
    assert_eq!(run(&ng1, msg, &sig), bad);
    assert_eq!(run(&pk, msg, &ng2), bad);
    let mut off = sig;
    off[191] ^= 1;
    assert_eq!(run(&pk, msg, &off), bad);
    let mut off = pk;
    off[95] ^= 1;
    assert_eq!(run(&off, msg, &sig), bad);
    let other = G2Affine::from(h(b"afterglow") * sk).to_uncompressed();
    assert_eq!(run(&pk, msg, &other), bad);
    // A compression flag is not an uncompressed encoding.
    let mut flagged = sig;
    flagged[0] |= 0x80;
    assert_eq!(run(&pk, msg, &flagged), bad);
}

/// The hint-free entry points agree with the hinted ones.
#[cfg(feature = "big-mod-exp")]
#[test]
fn hint_free_entry_points() {
    use solana_bls::{verify, verify_uncompressed};
    let msg = b"alpenglow";
    let s = sign(7, msg);
    let bad = Err(VerifyError::BadSignature);
    assert_eq!(verify(&s.pk, msg, &s.sig, DST_POP), Ok(()));
    assert_eq!(verify(&s.pk, b"afterglow", &s.sig, DST_POP), bad);
    assert_eq!(verify(&sign(8, b"").pk, msg, &s.sig, DST_POP), bad);
    assert_eq!(verify(&s.pk, msg, &s.sig, b"OTHER_DST"), bad);
    let sk = Scalar::from(7u64);
    let pk = G1Affine::from(G1Projective::generator() * sk).to_uncompressed();
    let sig = G2Affine::from(h(msg) * sk).to_uncompressed();
    assert_eq!(verify_uncompressed(&pk, msg, &sig, DST_POP), Ok(()));
    assert_eq!(verify_uncompressed(&pk, b"afterglow", &sig, DST_POP), bad);
    let inf2 = G2Affine::identity().to_uncompressed();
    let inf1 = G1Affine::identity().to_uncompressed();
    assert_eq!(verify_uncompressed(&inf1, msg, &inf2, DST_POP), bad);
}

/// Prints the subgroup fixtures hard-coded in `program/tests/tests.rs`.
#[test]
fn non_subgroup_fixtures() {
    let (g1, g2) = (non_subgroup_g1(), non_subgroup_g2());
    assert_eq!((g1[47], g2[95]), (NON_SUBGROUP_G1_X, NON_SUBGROUP_G2_X));
}

const NON_SUBGROUP_G1_X: u8 = 4;
const NON_SUBGROUP_G2_X: u8 = 2;

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]

    #[test]
    fn signs_and_verifies(sk in 1u64.., msg in prop::collection::vec(any::<u8>(), 0..300)) {
        prop_assert_eq!(check(&sign(sk, &msg), &msg), Ok(()));
    }

    /// Flipping any bit of the hints is caught (non-canonical elements by
    /// decoding, the rest by the checks).
    #[test]
    fn any_hint_bit_flip_is_rejected(
        msg in prop::collection::vec(any::<u8>(), 0..64),
        bit in 0usize..Hints::LEN * 8,
    ) {
        let mut s = sign(7, &msg);
        s.hints[bit / 8] ^= 1 << (bit % 8);
        prop_assert_eq!(check(&s, &msg), Err(VerifyError::BadHints));
    }
}
