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
pub mod xmd;

pub use fp::Fp;
pub use fp2::Fp2;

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

/// Hints for one `map_to_curve` call.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub struct MapHints {
    /// The RFC's y on E2' (`sgn0(y) == sgn0(u)`).
    pub y: Fp2,
    /// `inv0(Z^2 u^4 + Z u^2)`.
    pub inv_sswu: Fp2,
    /// `inv0(x_den * y_den)` of the 3-isogeny at this map's E2' point.
    pub inv_iso: Fp2,
}

/// Client-supplied square roots and inverses that let [`hash_to_g2_verify`]
/// check RFC 9380 hash_to_curve without computing them.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub struct Hints {
    pub maps: [MapHints; 2],
}

impl Hints {
    pub const LEN: usize = 576;

    /// Map 0 then map 1, each `y || inv_sswu || inv_iso`, Fp2 as `c0 || c1`,
    /// every Fp as the canonical big-endian Montgomery representative
    /// ([`Fp::to_mont_bytes_be`]), so decoding needs no multiplication.
    pub fn to_bytes(&self) -> [u8; Self::LEN] {
        let mut o = [0u8; Self::LEN];
        for (i, m) in self.maps.iter().enumerate() {
            let b = 288 * i;
            for (k, v) in [m.y, m.inv_sswu, m.inv_iso].iter().enumerate() {
                let off = b + 96 * k;
                o[off..off + 48].copy_from_slice(&v.c0.to_mont_bytes_be());
                o[off + 48..off + 96].copy_from_slice(&v.c1.to_mont_bytes_be());
            }
        }
        o
    }

    /// `None` if any field element is non-canonical (>= p): the encoding is
    /// a bijection, so the hints stay uniquely determined.
    pub fn from_bytes(b: &[u8; Self::LEN]) -> Option<Hints> {
        let fp = |off: usize| Fp::from_mont_bytes_be(b[off..off + 48].try_into().unwrap());
        let f = |off: usize| -> Option<Fp2> {
            Some(Fp2 {
                c0: fp(off)?,
                c1: fp(off + 48)?,
            })
        };
        let m = |b: usize| -> Option<MapHints> {
            Some(MapHints {
                y: f(b)?,
                inv_sswu: f(b + 96)?,
                inv_iso: f(b + 192)?,
            })
        };
        Some(Hints {
            maps: [m(0)?, m(288)?],
        })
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
    let q0 = map_to_curve_verify(&u[0], &hints.maps[0])?;
    let q1 = map_to_curve_verify(&u[1], &hints.maps[1])?;
    let r = A::add(&q0, &q1)?;
    cofactor::clear_cofactor::<A>(&r)
}

#[inline(never)]
fn map_to_curve_verify(u: &Fp2, h: &MapHints) -> Option<[u8; 192]> {
    let (x, y) = sswu::verify(u, &h.y, &h.inv_sswu)?;
    iso::verify(&x, &y, &h.inv_iso)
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
