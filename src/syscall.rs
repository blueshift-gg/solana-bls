//! Onchain BLS signature verification, as Alpenglow's `solana-bls-signatures`
//! signs: public key in G1, signature in G2, `H(m)` = RFC 9380
//! hash_to_curve. `H(m)` is checked from client hints
//! ([`crate::hash_to_g2_verify`]); everything else uses the BLS12-381
//! syscalls (SIMD-0388).
//!
//! Off-chain, every syscall falls through to a reference implementation
//! (`sha2`, [`crate::compute::AffineAdd`] and the `bls12_381` crate) with the
//! same accept/reject behaviour, so the same calls work in host code and
//! tests.

use crate::xmd::Sha256;
use crate::{G2Add, Hints, hash_to_g2_verify};

#[cfg(target_os = "solana")]
use solana_define_syscall::definitions::{
    sol_curve_decompress, sol_curve_group_op, sol_curve_pairing_map, sol_sha256,
};

/// Curve ids (big endian encodings), per `solana-define-syscall`'s
/// `curve_constants`.
pub const BLS12_381_BE: u64 = 4 | 0x80;
pub const BLS12_381_G1_BE: u64 = 5 | 0x80;
pub const BLS12_381_G2_BE: u64 = 6 | 0x80;
/// `sol_curve_group_op` operation.
pub const OP_ADD: u64 = 0;
/// `sol_curve_group_op` subtraction.
pub const OP_SUB: u64 = 1;

/// The negated G1 generator, BE uncompressed (`x ‖ p - y`).
pub const NEG_G1: [u8; 96] = [
    0x17, 0xf1, 0xd3, 0xa7, 0x31, 0x97, 0xd7, 0x94, 0x26, 0x95, 0x63, 0x8c, 0x4f, 0xa9, 0xac, 0x0f,
    0xc3, 0x68, 0x8c, 0x4f, 0x97, 0x74, 0xb9, 0x05, 0xa1, 0x4e, 0x3a, 0x3f, 0x17, 0x1b, 0xac, 0x58,
    0x6c, 0x55, 0xe8, 0x3f, 0xf9, 0x7a, 0x1a, 0xef, 0xfb, 0x3a, 0xf0, 0x0a, 0xdb, 0x22, 0xc6, 0xbb,
    0x11, 0x4d, 0x1d, 0x68, 0x55, 0xd5, 0x45, 0xa8, 0xaa, 0x7d, 0x76, 0xc8, 0xcf, 0x2e, 0x21, 0xf2,
    0x67, 0x81, 0x6a, 0xef, 0x1d, 0xb5, 0x07, 0xc9, 0x66, 0x55, 0xb9, 0xd5, 0xca, 0xac, 0x42, 0x36,
    0x4e, 0x6f, 0x38, 0xba, 0x0e, 0xcb, 0x75, 0x1b, 0xad, 0x54, 0xdc, 0xd6, 0xb9, 0x39, 0xc2, 0xca,
];

/// `Fp12::one` in the pairing syscall's BE encoding: the tower is written
/// highest coefficient first, so `1` is the last 48-byte limb.
pub const GT_ONE: [u8; 576] = {
    let mut b = [0u8; 576];
    b[575] = 1;
    b
};

/// SHA-256 over the concatenation of `parts` (`sol_sha256`).
pub fn sha256(parts: &[&[u8]]) -> [u8; 32] {
    #[cfg(target_os = "solana")]
    {
        let mut out = [0u8; 32];
        // A `&[u8]` is laid out as the syscall's `(ptr, len)` pair.
        unsafe {
            sol_sha256(
                parts.as_ptr() as *const u8,
                parts.len() as u64,
                out.as_mut_ptr(),
            );
        }
        out
    }
    #[cfg(not(target_os = "solana"))]
    {
        use crate::xmd::{Sha2, Sha256};
        Sha2::hash(parts)
    }
}

pub struct SolSha256;

impl Sha256 for SolSha256 {
    fn hash(parts: &[&[u8]]) -> [u8; 32] {
        sha256(parts)
    }
}

/// G2 addition through `sol_curve_group_op` (no subgroup check).
pub struct SyscallG2Add;

impl G2Add for SyscallG2Add {
    fn add(a: &[u8; 192], b: &[u8; 192]) -> Option<[u8; 192]> {
        let mut out = [0u8; 192];
        Self::add_into(a, b, &mut out).then_some(out)
    }

    fn sub(a: &[u8; 192], b: &[u8; 192]) -> Option<[u8; 192]> {
        #[cfg(target_os = "solana")]
        {
            let mut out = [0u8; 192];
            let rc = unsafe {
                sol_curve_group_op(
                    BLS12_381_G2_BE,
                    OP_SUB,
                    a.as_ptr(),
                    b.as_ptr(),
                    out.as_mut_ptr(),
                )
            };
            (rc == 0).then_some(out)
        }
        #[cfg(not(target_os = "solana"))]
        {
            crate::compute::AffineAdd::sub(a, b)
        }
    }

    fn add_into(a: &[u8; 192], b: &[u8; 192], out: &mut [u8; 192]) -> bool {
        #[cfg(target_os = "solana")]
        {
            let rc = unsafe {
                sol_curve_group_op(
                    BLS12_381_G2_BE,
                    OP_ADD,
                    a.as_ptr(),
                    b.as_ptr(),
                    out.as_mut_ptr(),
                )
            };
            rc == 0
        }
        #[cfg(not(target_os = "solana"))]
        {
            crate::compute::AffineAdd::add_into(a, b, out)
        }
    }
}

/// Decompresses a G1 point (48 → 96 bytes); `None` if invalid or outside
/// the subgroup.
#[inline(never)]
fn decompress_g1(p: &[u8; 48]) -> Option<[u8; 96]> {
    #[cfg(target_os = "solana")]
    {
        let mut out = [0u8; 96];
        let rc = unsafe { sol_curve_decompress(BLS12_381_G1_BE, p.as_ptr(), out.as_mut_ptr()) };
        (rc == 0).then_some(out)
    }
    #[cfg(not(target_os = "solana"))]
    {
        // `from_compressed` checks the field, curve and subgroup, as the
        // syscall does.
        Option::<bls12_381::G1Affine>::from(bls12_381::G1Affine::from_compressed(p))
            .map(|q| q.to_uncompressed())
    }
}

/// Decompresses a G2 point (96 → 192 bytes); `None` if invalid or outside
/// the subgroup.
#[inline(never)]
fn decompress_g2(p: &[u8; 96]) -> Option<[u8; 192]> {
    #[cfg(target_os = "solana")]
    {
        let mut out = [0u8; 192];
        let rc = unsafe { sol_curve_decompress(BLS12_381_G2_BE, p.as_ptr(), out.as_mut_ptr()) };
        (rc == 0).then_some(out)
    }
    #[cfg(not(target_os = "solana"))]
    {
        Option::<bls12_381::G2Affine>::from(bls12_381::G2Affine::from_compressed(p))
            .map(|q| q.to_uncompressed())
    }
}

/// `e(-g1, sig) · e(pk, h) == 1`.
#[inline(never)]
fn pairing_check(pk: &[u8; 96], sig: &[u8; 192], h: &[u8; 192]) -> bool {
    #[cfg(target_os = "solana")]
    {
        let mut g1 = [0u8; 192];
        g1[..96].copy_from_slice(&NEG_G1);
        g1[96..].copy_from_slice(pk);
        let mut g2 = [0u8; 384];
        g2[..192].copy_from_slice(sig);
        g2[192..].copy_from_slice(h);
        let mut gt = [0u8; 576];
        let rc = unsafe {
            sol_curve_pairing_map(BLS12_381_BE, 2, g1.as_ptr(), g2.as_ptr(), gt.as_mut_ptr())
        };
        rc == 0 && gt == GT_ONE
    }
    #[cfg(not(target_os = "solana"))]
    {
        use bls12_381::{G1Affine, G2Affine, G2Prepared, Gt, multi_miller_loop};
        // Like the syscall, every input is checked on the curve and in the
        // subgroup.
        let g1 = |b: &[u8; 96]| Option::<G1Affine>::from(G1Affine::from_uncompressed(b));
        let g2 = |b: &[u8; 192]| Option::<G2Affine>::from(G2Affine::from_uncompressed(b));
        let (Some(neg_g1), Some(pk), Some(sig), Some(h)) = (g1(&NEG_G1), g1(pk), g2(sig), g2(h))
        else {
            return false;
        };
        let (sig, h) = (G2Prepared::from(sig), G2Prepared::from(h));
        multi_miller_loop(&[(&neg_g1, &sig), (&pk, &h)]).final_exponentiation() == Gt::identity()
    }
}

/// Infinity flag of a compressed point.
fn is_infinity(first_byte: u8) -> bool {
    first_byte & 0x40 != 0
}

/// `H(msg)` from `hints`. Kept out of line so the decoded [`Hints`] do not
/// share [`verify_with_hints`]'s stack frame (SBF frames are 4 KiB).
#[inline(never)]
fn hash_with_hints(msg: &[u8], dst: &[u8], hints: &[u8; Hints::LEN]) -> Option<[u8; 192]> {
    let hints = Hints::from_bytes(hints)?;
    hash_to_g2_verify::<SolSha256, SyscallG2Add>(msg, dst, &hints)
}

/// Why a signature was rejected.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VerifyError {
    /// The hints do not prove `H(msg)`.
    BadHints,
    /// The key or signature is invalid (or the identity), or the pairing
    /// check fails.
    BadSignature,
}

/// `H(msg)` with no hints: square roots and inversions on-chain with
/// `sol_big_mod_exp` ([`crate::hash_to_g2_compute`]).
#[cfg(feature = "big-mod-exp")]
#[inline(never)]
fn hash_without_hints(msg: &[u8], dst: &[u8]) -> Option<[u8; 192]> {
    crate::hash_to_g2_compute::<SolSha256, SyscallG2Add>(msg, dst)
}

/// Decompression and the pairing check, given `h = H(msg)`.
#[inline(never)]
fn verify_hashed(
    pk_compressed: &[u8; 48],
    sig_compressed: &[u8; 96],
    h: &[u8; 192],
) -> Result<(), VerifyError> {
    if is_infinity(pk_compressed[0]) || is_infinity(sig_compressed[0]) {
        return Err(VerifyError::BadSignature);
    }
    let pk = decompress_g1(pk_compressed).ok_or(VerifyError::BadSignature)?;
    let sig = decompress_g2(sig_compressed).ok_or(VerifyError::BadSignature)?;
    if pairing_check(&pk, &sig, h) {
        Ok(())
    } else {
        Err(VerifyError::BadSignature)
    }
}

/// Verifies the BLS signature `sig_compressed` over `msg` by
/// `pk_compressed` under domain separation tag `dst` (Alpenglow uses
/// [`crate::DST_POP`]). `hints` are [`Hints`] bytes, from
/// [`compute::compute_hints(msg, dst)`](crate::compute::compute_hints)
/// off-chain. Needs only the BLS12-381 syscalls; see `verify` (feature
/// `big-mod-exp`) for the hint-free version.
#[inline(never)]
pub fn verify_with_hints(
    pk_compressed: &[u8; 48],
    msg: &[u8],
    sig_compressed: &[u8; 96],
    hints: &[u8; Hints::LEN],
    dst: &[u8],
) -> Result<(), VerifyError> {
    let h = hash_with_hints(msg, dst, hints).ok_or(VerifyError::BadHints)?;
    verify_hashed(pk_compressed, sig_compressed, &h)
}

/// [`verify_with_hints`] with the key and signature uncompressed: `pk` as
/// 96 bytes and `sig` as 192 (Zcash BE encodings, `x || y`).
///
/// The pairing syscall checks every input itself (field, curve and
/// subgroup), so this skips the two decompressions, about 5,200 CU, for 144
/// more bytes of input. The identity is still rejected explicitly: the
/// pairing would accept an identity key with an identity signature.
#[inline(never)]
pub fn verify_uncompressed_with_hints(
    pk: &[u8; 96],
    msg: &[u8],
    sig: &[u8; 192],
    hints: &[u8; Hints::LEN],
    dst: &[u8],
) -> Result<(), VerifyError> {
    let h = hash_with_hints(msg, dst, hints).ok_or(VerifyError::BadHints)?;
    verify_hashed_uncompressed(pk, sig, &h)
}

/// The pairing check on uncompressed inputs, given `h = H(msg)`.
#[inline(never)]
fn verify_hashed_uncompressed(
    pk: &[u8; 96],
    sig: &[u8; 192],
    h: &[u8; 192],
) -> Result<(), VerifyError> {
    if is_infinity(pk[0]) || is_infinity(sig[0]) {
        return Err(VerifyError::BadSignature);
    }
    if pairing_check(pk, sig, h) {
        Ok(())
    } else {
        Err(VerifyError::BadSignature)
    }
}

/// Verifies the BLS signature `sig_compressed` over `msg` by
/// `pk_compressed` under domain separation tag `dst` (Alpenglow uses
/// [`crate::DST_POP`]), with no hints: the square roots and inversions of
/// hash-to-curve are computed on-chain with the `sol_big_mod_exp` syscall
/// (SIMD-0012), so the client sends only the key, signature and message.
///
/// **Not deployable yet:** `sol_big_mod_exp` is behind the
/// `enable_big_mod_exp_syscall` feature gate, which is inactive on
/// mainnet-beta, devnet and testnet; use [`verify_with_hints`] there.
/// Errors are only ever [`VerifyError::BadSignature`].
#[cfg(feature = "big-mod-exp")]
#[inline(never)]
pub fn verify(
    pk_compressed: &[u8; 48],
    msg: &[u8],
    sig_compressed: &[u8; 96],
    dst: &[u8],
) -> Result<(), VerifyError> {
    let h = hash_without_hints(msg, dst).ok_or(VerifyError::BadSignature)?;
    verify_hashed(pk_compressed, sig_compressed, &h)
}

/// [`verify`] with the key and signature uncompressed (see
/// [`verify_uncompressed_with_hints`]). Feature `big-mod-exp`; not
/// deployable yet.
#[cfg(feature = "big-mod-exp")]
#[inline(never)]
pub fn verify_uncompressed(
    pk: &[u8; 96],
    msg: &[u8],
    sig: &[u8; 192],
    dst: &[u8],
) -> Result<(), VerifyError> {
    let h = hash_without_hints(msg, dst).ok_or(VerifyError::BadSignature)?;
    verify_hashed_uncompressed(pk, sig, &h)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Fp;

    #[test]
    fn neg_g1_is_minus_generator() {
        // G1 generator (Zcash serialization, x ‖ y).
        let gx: [u8; 48] = [
            0x17, 0xf1, 0xd3, 0xa7, 0x31, 0x97, 0xd7, 0x94, 0x26, 0x95, 0x63, 0x8c, 0x4f, 0xa9,
            0xac, 0x0f, 0xc3, 0x68, 0x8c, 0x4f, 0x97, 0x74, 0xb9, 0x05, 0xa1, 0x4e, 0x3a, 0x3f,
            0x17, 0x1b, 0xac, 0x58, 0x6c, 0x55, 0xe8, 0x3f, 0xf9, 0x7a, 0x1a, 0xef, 0xfb, 0x3a,
            0xf0, 0x0a, 0xdb, 0x22, 0xc6, 0xbb,
        ];
        let gy: [u8; 48] = [
            0x08, 0xb3, 0xf4, 0x81, 0xe3, 0xaa, 0xa0, 0xf1, 0xa0, 0x9e, 0x30, 0xed, 0x74, 0x1d,
            0x8a, 0xe4, 0xfc, 0xf5, 0xe0, 0x95, 0xd5, 0xd0, 0x0a, 0xf6, 0x00, 0xdb, 0x18, 0xcb,
            0x2c, 0x04, 0xb3, 0xed, 0xd0, 0x3c, 0xc7, 0x44, 0xa2, 0x88, 0x8a, 0xe4, 0x0c, 0xaa,
            0x23, 0x29, 0x46, 0xc5, 0xe7, 0xe1,
        ];
        assert_eq!(NEG_G1[..48], gx);
        let neg_y = Fp::from_bytes_be(&gy).unwrap().neg().to_bytes_be();
        assert_eq!(NEG_G1[48..], neg_y);
    }
}
