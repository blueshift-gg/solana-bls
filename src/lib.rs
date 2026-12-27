#![no_std]

#[cfg(any(feature = "std", test))]
extern crate std;

pub mod cofactor;
#[cfg(feature = "std")]
pub mod compute;
pub mod fp;
pub mod fp2;
pub mod iso;
pub mod sswu;
pub mod syscall;
pub mod xmd;

pub use fp::Fp;
pub use fp2::Fp2;
pub use syscall::{verify, VerifyError};

/// The proof-of-possession ciphersuite DST, which Alpenglow signs with.
pub const DST_POP: &[u8] = b"BLS_SIG_BLS12381G2_XMD:SHA-256_SSWU_RO_POP_";

use xmd::{hash_to_field_fp2, Sha256};

/// Affine G2 point addition over 192-byte big-endian Zcash uncompressed
/// encodings (`x.c1 || x.c0 || y.c1 || y.c0`; infinity = flag `0x40` in byte 0
/// with all-zero coordinates). Inputs must be on the curve; no subgroup check.
/// Doubling is `add(p, p)`. Onchain this is the `sol_curve_group_op` syscall
/// (BLS12-381 G2 BE, ADD); offchain [`compute::AffineAdd`].
pub trait G2Add {
    fn add(a: &[u8; 192], b: &[u8; 192]) -> Option<[u8; 192]>;

    /// `*out = a + b`, `false` on failure (`out` is then unspecified). The
    /// default forwards to [`add`](Self::add); implementations can write in
    /// place to save the 192-byte copies of the hot cofactor loop.
    fn add_into(a: &[u8; 192], b: &[u8; 192], out: &mut [u8; 192]) -> bool {
        match Self::add(a, b) {
            Some(r) => {
                *out = r;
                true
            }
            None => false,
        }
    }
}

/// Hints for one `map_to_curve_simple_swu` call.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub struct MapHints {
    /// The RFC's y on E2' (`sgn0(y) == sgn0(u)`).
    pub y: Fp2,
    /// `inv0(Z^2 u^4 + Z u^2)`.
    pub inv_sswu: Fp2,
}

/// Client-supplied square roots, inverses and a slope that let
/// [`hash_to_g2_verify`] check RFC 9380 hash_to_curve without computing
/// them. Every value is uniquely determined by the message.
///
/// The two SSWU points are added on E2' and the 3-isogeny is applied once:
/// it is a group homomorphism, so `iso(Q0') + iso(Q1') = iso(Q0' + Q1')`
/// is the RFC's `R = Q0 + Q1`.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub struct Hints {
    pub maps: [MapHints; 2],
    /// Slope of the E2' addition (see [`sswu::add_verify`]).
    pub slope: Fp2,
    /// `inv0(R * 9 x_den * 27 y_den)` of the isogeny at the E2' sum
    /// (see [`iso::verify`]); 0 if the sum is the point at infinity.
    pub inv_iso: Fp2,
}

impl Hints {
    pub const LEN: usize = 576;

    /// `y0 || inv_sswu0 || y1 || inv_sswu1 || slope || inv_iso`, Fp2 as
    /// `c0 || c1`, every Fp as the canonical big-endian Montgomery
    /// representative ([`Fp::to_mont_bytes_be`]), so decoding needs no
    /// multiplication.
    pub fn to_bytes(&self) -> [u8; Self::LEN] {
        let vals = [
            self.maps[0].y,
            self.maps[0].inv_sswu,
            self.maps[1].y,
            self.maps[1].inv_sswu,
            self.slope,
            self.inv_iso,
        ];
        let mut o = [0u8; Self::LEN];
        for (k, v) in vals.iter().enumerate() {
            let off = 96 * k;
            o[off..off + 48].copy_from_slice(&v.c0.to_mont_bytes_be());
            o[off + 48..off + 96].copy_from_slice(&v.c1.to_mont_bytes_be());
        }
        o
    }

    /// `None` if any field element is non-canonical (>= p): the encoding is
    /// a bijection, so the hints stay uniquely determined.
    pub fn from_bytes(b: &[u8; Self::LEN]) -> Option<Hints> {
        // Filled in place: building it from nested Options blew the 4 KiB
        // SBF stack frame.
        let mut h = Hints {
            maps: [MapHints {
                y: Fp2::ZERO,
                inv_sswu: Fp2::ZERO,
            }; 2],
            slope: Fp2::ZERO,
            inv_iso: Fp2::ZERO,
        };
        let [m0, m1] = &mut h.maps;
        let slots = [
            &mut m0.y,
            &mut m0.inv_sswu,
            &mut m1.y,
            &mut m1.inv_sswu,
            &mut h.slope,
            &mut h.inv_iso,
        ];
        for (k, v) in slots.into_iter().enumerate() {
            let fp = |off: usize| Fp::from_mont_bytes_be(b[off..off + 48].try_into().unwrap());
            v.c0 = fp(96 * k)?;
            v.c1 = fp(96 * k + 48)?;
        }
        Some(h)
    }
}

/// RFC 9380 `hash_to_curve` for BLS12381G2_XMD:SHA-256_SSWU_RO_ (with the
/// caller's DST), checking `hints` instead of computing square roots and
/// inversions. Returns H(m) as BE Zcash uncompressed bytes, or `None` if any
/// hint is wrong (or `A::add` fails). no_std, allocation-free.
#[inline(never)]
pub fn hash_to_g2_verify<H: Sha256, A: G2Add>(
    msg: &[u8],
    dst: &[u8],
    hints: &Hints,
) -> Option<[u8; 192]> {
    let u = hash_to_field_fp2::<H>(msg, dst);
    let [m0, m1] = &hints.maps;
    let q0 = sswu::verify(&u[0], &m0.y, &m0.inv_sswu)?;
    let q1 = sswu::verify(&u[1], &m1.y, &m1.inv_sswu)?;
    let r = iso_of_sum(sswu::add_verify(&q0, &q1, &hints.slope)?, &hints.inv_iso)?;
    cofactor::clear_cofactor::<A>(&r)
}

/// The isogeny at the E2' sum (`None`: infinity, whose hint must be 0).
fn iso_of_sum(sum: Option<(Fp2, Fp2)>, inv_iso: &Fp2) -> Option<[u8; 192]> {
    match sum {
        Some((x, y)) => iso::verify(&x, &y, inv_iso),
        None => inv_iso.is_zero().then_some(INFINITY),
    }
}

/// Encoding of the point at infinity.
pub(crate) const INFINITY: [u8; 192] = {
    let mut b = [0u8; 192];
    b[0] = 0x40;
    b
};

/// [`encode_g2`] for coordinates held scaled by R^-1 (see
/// [`Fp::from_mont_bytes_be`]): no conversion out of Montgomery form.
pub(crate) fn encode_g2_scaled(x: &Fp2, y: &Fp2) -> [u8; 192] {
    let mut o = [0u8; 192];
    o[..48].copy_from_slice(&x.c1.to_mont_bytes_be());
    o[48..96].copy_from_slice(&x.c0.to_mont_bytes_be());
    o[96..144].copy_from_slice(&y.c1.to_mont_bytes_be());
    o[144..].copy_from_slice(&y.c0.to_mont_bytes_be());
    o
}

#[cfg(feature = "std")]
pub(crate) fn encode_g2(x: &Fp2, y: &Fp2) -> [u8; 192] {
    let mut o = [0u8; 192];
    o[..48].copy_from_slice(&x.c1.to_bytes_be());
    o[48..96].copy_from_slice(&x.c0.to_bytes_be());
    o[96..144].copy_from_slice(&y.c1.to_bytes_be());
    o[144..].copy_from_slice(&y.c0.to_bytes_be());
    o
}

/// Decoded G2 encoding: `None` for infinity.
pub(crate) type Decoded = Option<(Fp2, Fp2)>;

/// Parses the Zcash uncompressed encoding (flags and canonicity only, no
/// on-curve check). Outer `None`: malformed.
#[cfg(feature = "std")]
pub(crate) fn decode_g2(b: &[u8; 192]) -> Option<Decoded> {
    decode_g2_with(b, Fp::from_bytes_be)
}

/// [`decode_g2`] returning coordinates scaled by R^-1
/// ([`Fp::from_mont_bytes_be`]); pairs with [`encode_g2_scaled`].
pub(crate) fn decode_g2_scaled(b: &[u8; 192]) -> Option<Decoded> {
    decode_g2_with(b, Fp::from_mont_bytes_be)
}

fn decode_g2_with(b: &[u8; 192], parse: fn(&[u8; 48]) -> Option<Fp>) -> Option<Decoded> {
    // Compression (0x80) and sort (0x20) flags are invalid here.
    if b[0] & 0xa0 != 0 {
        return None;
    }
    if b[0] & 0x40 != 0 {
        return if b[0] == 0x40 && b[1..].iter().all(|&v| v == 0) {
            Some(None)
        } else {
            None
        };
    }
    let fp = |o: usize| parse(b[o..o + 48].try_into().unwrap());
    let x = Fp2 {
        c0: fp(48)?,
        c1: fp(0)?,
    };
    let y = Fp2 {
        c0: fp(144)?,
        c1: fp(96)?,
    };
    Some(Some((x, y)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn infinite_sum_requires_zero_iso_hint() {
        assert_eq!(iso_of_sum(None, &Fp2::ZERO), Some(INFINITY));
        assert_eq!(iso_of_sum(None, &Fp2::ONE), None);
    }
}
