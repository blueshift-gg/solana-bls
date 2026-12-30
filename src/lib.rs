#![no_std]

#[cfg(test)]
extern crate std;

pub mod cofactor;
#[cfg(not(target_os = "solana"))]
pub mod compute;
pub mod fp;
pub mod fp2;
pub mod iso;
pub mod sswu;
pub mod syscall;
pub mod xmd;

pub use fp::Fp;
pub use fp2::Fp2;
pub use syscall::{VerifyError, verify_uncompressed_with_hints, verify_with_hints};
#[cfg(feature = "big-mod-exp")]
pub use syscall::{verify, verify_uncompressed};

/// The proof-of-possession ciphersuite DST, which Alpenglow signs with.
pub const DST_POP: &[u8] = b"BLS_SIG_BLS12381G2_XMD:SHA-256_SSWU_RO_POP_";

use xmd::{Sha256, hash_to_field_fp2};

/// Affine G2 point addition over 192-byte big-endian Zcash uncompressed
/// encodings (`x.c1 || x.c0 || y.c1 || y.c0`; infinity = flag `0x40` in byte 0
/// with all-zero coordinates). No subgroup check.
///
/// **Must reject any input that is not on E2** (as the syscall does):
/// [`hash_to_g2_verify`] relies on that check of R to skip the second SSWU
/// point's curve equation. Doubling is `add(p, p)`. Onchain this is the `sol_curve_group_op` syscall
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

    /// `a - b`. The default adds [`cofactor::neg`]`(b)`; onchain it is the
    /// subtraction syscall, which saves the byte-level negation.
    fn sub(a: &[u8; 192], b: &[u8; 192]) -> Option<[u8; 192]> {
        Self::add(a, &cofactor::neg(b))
    }
}

/// Hints for one `map_to_curve_simple_swu` call: its output point on E2'.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub struct MapHints {
    /// The RFC's x on E2' (x1 or x2; see [`sswu::verify`]).
    pub x: Fp2,
    /// The RFC's y on E2' (`sgn0(y) == sgn0(u)`).
    pub y: Fp2,
    /// Whether `x` is the RFC's second candidate x2 (else x1). It is
    /// determined by `u`; naming it lets the check skip the other branch.
    pub is_x2: bool,
}

/// Client-supplied points and two inverses that let [`hash_to_g2_verify`]
/// check RFC 9380 hash_to_curve without computing square roots or
/// inversions. Every value is uniquely determined by the message.
///
/// The two SSWU points are added on E2' and the 3-isogeny is applied once:
/// it is a group homomorphism, so `iso(Q0') + iso(Q1') = iso(Q0' + Q1')`
/// is the RFC's `R = Q0 + Q1`.
#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub struct Hints {
    pub maps: [MapHints; 2],
    /// Slope of the E2' addition (see [`sswu::add_verify`]).
    pub slope: Fp2,
    /// `inv0(3w)` at the sum's x, `w = x + 6(1-u)`, from which the isogeny
    /// image is computed (see [`iso::verify`]).
    pub iso_inv: Fp2,
}

impl Hints {
    pub const LEN: usize = 576;

    /// Top bit of an x hint's first byte: the map's [`MapHints::is_x2`].
    /// Field elements are < 2^381, so the bit is otherwise always clear.
    pub const BRANCH_BIT: u8 = 0x80;

    /// `y0 || x0 || y1 || x1 || slope || iso_inv`: each Fp2 as `c0 || c1`,
    /// every Fp as the canonical big-endian Montgomery representative
    /// ([`Fp::to_mont_bytes_be`]), so decoding needs no multiplication.
    /// [`BRANCH_BIT`](Self::BRANCH_BIT) of the first byte of `x0` and of
    /// `x1` carries that map's branch.
    pub fn to_bytes(&self) -> [u8; Self::LEN] {
        let vals = [
            self.maps[0].y,
            self.maps[0].x,
            self.maps[1].y,
            self.maps[1].x,
            self.slope,
            self.iso_inv,
        ];
        let mut o = [0u8; Self::LEN];
        for (k, v) in vals.iter().enumerate() {
            let off = 96 * k;
            o[off..off + 48].copy_from_slice(&v.c0.to_mont_bytes_be());
            o[off + 48..off + 96].copy_from_slice(&v.c1.to_mont_bytes_be());
        }
        for (i, m) in self.maps.iter().enumerate() {
            if m.is_x2 {
                o[Self::x_offset(i)] |= Self::BRANCH_BIT;
            }
        }
        o
    }

    /// Byte offset of map `i`'s x hint.
    const fn x_offset(i: usize) -> usize {
        96 * (2 * i + 1)
    }

    /// `None` if any field element is non-canonical (>= p), with the branch
    /// bits cleared first: the encoding is a bijection, so the hints stay
    /// uniquely determined.
    pub fn from_bytes(b: &[u8; Self::LEN]) -> Option<Hints> {
        // Filled in place: building it from nested Options blew the 4 KiB
        // SBF stack frame.
        let mut h = Hints {
            maps: [MapHints {
                x: Fp2::ZERO,
                y: Fp2::ZERO,
                is_x2: false,
            }; 2],
            slope: Fp2::ZERO,
            iso_inv: Fp2::ZERO,
        };
        let [m0, m1] = &mut h.maps;
        let slots = [
            &mut m0.y,
            &mut m0.x,
            &mut m1.y,
            &mut m1.x,
            &mut h.slope,
            &mut h.iso_inv,
        ];
        for (k, v) in slots.into_iter().enumerate() {
            let fp = |off: usize| Fp::from_mont_bytes_be(b[off..off + 48].try_into().unwrap());
            v.c1 = fp(96 * k + 48)?;
            if k == 1 || k == 3 {
                // An x hint: strip the branch bit before the canonical check.
                let mut e: [u8; 48] = b[96 * k..96 * k + 48].try_into().unwrap();
                e[0] &= !Self::BRANCH_BIT;
                v.c0 = Fp::from_mont_bytes_be(&e)?;
            } else {
                v.c0 = fp(96 * k)?;
            }
        }
        for (i, m) in h.maps.iter_mut().enumerate() {
            m.is_x2 = b[Self::x_offset(i)] & Self::BRANCH_BIT != 0;
        }
        Some(h)
    }
}

/// [`Hints`] for `hash_to_g2_verify(msg, dst, _)`, hashing with `H`.
///
/// Needs field inversions and square roots: off-chain they are computed in
/// software, on-chain (feature `big-mod-exp`) with the `sol_big_mod_exp`
/// syscall. Off-chain, [`compute::compute_hints`] is the usual entry point.
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
#[inline(never)]
pub fn compute_hints_with<H: Sha256>(msg: &[u8], dst: &[u8]) -> Hints {
    let u = hash_to_field_fp2::<H>(msg, dst);
    let [(x0, y0), (x1, y1)] = sswu::compute_pair(&u);
    let (slope, iso_inv) = sum_hints(&(x0, y0), &(x1, y1));
    Hints {
        maps: [
            MapHints {
                x: x0,
                y: y0,
                is_x2: sswu::is_x2(&u[0], &x0),
            },
            MapHints {
                x: x1,
                y: y1,
                is_x2: sswu::is_x2(&u[1], &x1),
            },
        ],
        slope,
        iso_inv,
    }
}

/// RFC 9380 `hash_to_curve` computed directly, without hints, using
/// [`sol_big_mod_exp`](https://github.com/solana-foundation/solana-improvement-documents/blob/main/proposals/0012-big-mod-exp-syscall.md)
/// onchain for the square roots and inversions. Every value is computed,
/// not checked, so nothing is re-verified: the tests check each step
/// against the RFC. Returns H(m) as BE Zcash uncompressed bytes (`None`
/// only if a [`G2Add`] rejects a point, which a correct one never does).
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
#[inline(never)]
pub fn hash_to_g2_compute<H: Sha256, A: G2Add>(msg: &[u8], dst: &[u8]) -> Option<[u8; 192]> {
    match map_to_iso::<H>(msg, dst) {
        None => Some(INFINITY),
        Some((x, y)) => cofactor::clear_cofactor_scaled::<A>(&encode_g2_scaled(&x, &y), &(x, y)),
    }
}

/// `iso(map(u0) + map(u1))` as R^-1-scaled coordinates (`None`: infinity).
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
#[inline(never)]
fn map_to_iso<H: Sha256>(msg: &[u8], dst: &[u8]) -> Option<(Fp2, Fp2)> {
    let u = hash_to_field_fp2::<H>(msg, dst);
    let [q0, q1] = sswu::compute_pair(&u);
    let (x, y) = sswu::add_compute(&q0, &q1)?;
    iso::compute(&x, &y)
}

/// The slope of the E2' sum `q0 + q1` and the isogeny's `inv0(3w)` at it
/// (0 for an infinite sum). Out of line to keep [`compute_hints_with`]
/// inside one 4 KiB SBF frame.
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
#[inline(never)]
fn sum_hints(q0: &(Fp2, Fp2), q1: &(Fp2, Fp2)) -> (Fp2, Fp2) {
    let slope = sswu::add_slope(q0, q1);
    let iso_inv = match sswu::add_compute(q0, q1) {
        Some((x, _)) => iso::inverse(&x),
        None => Fp2::ZERO,
    };
    (slope, iso_inv)
}

/// RFC 9380 `hash_to_curve` for BLS12381G2_XMD:SHA-256_SSWU_RO_ (with the
/// caller's DST), checking `hints` instead of computing square roots and
/// inversions. Returns H(m) as BE Zcash uncompressed bytes, or `None` if any
/// hint is wrong.
#[inline(never)]
pub fn hash_to_g2_verify<H: Sha256, A: G2Add>(
    msg: &[u8],
    dst: &[u8],
    hints: &Hints,
) -> Option<[u8; 192]> {
    match check_point::<H>(msg, dst, hints)? {
        None => Some(INFINITY),
        Some((x, y)) => cofactor::clear_cofactor_scaled::<A>(&encode_g2_scaled(&x, &y), &(x, y)),
    }
}

/// Checks every hint and returns R (scaled coordinates, `None` for
/// infinity), or `None` if a hint is wrong.
#[inline(never)]
fn check_point<H: Sha256>(msg: &[u8], dst: &[u8], hints: &Hints) -> Option<Option<(Fp2, Fp2)>> {
    let (q0, q1) = check_maps::<H>(msg, dst, &hints.maps)?;
    sum_to_iso(&q0, &q1, &hints.slope, &hints.iso_inv)
}

/// `iso(q0 + q1)` given the slope and isogeny hints (outer `None`: a wrong
/// hint; inner `None`: infinity).
///
/// `q0` is on E2', but `q1`'s curve equation `y1^2 = g(x1)` is not checked
/// here in the usual case: it is implied once R is on E2, which the first
/// [`G2Add`] call of cofactor clearing checks (the syscall rejects points
/// off the curve). The isogeny satisfies `Y(x)^2 g(x) = X(x)^3 + b`, so
/// `R = (X(x3), y3 Y(x3))` is on E2 iff `(x3, y3)` is on E2' (`Y(x3) = 0`
/// would put R at a 2-torsion point, which E2 lacks over Fp2). The line
/// `y = y0 + slope (x - x0)` then meets E2' at q0 and at `(x3, -y3)`, so
/// for `x3 != x0` the cubic `g(x) - line(x)^2` has roots x0, x3 and
/// `slope^2 - x0 - x3 = x1`: `(x1, line(x1)) = (x1, y1)` is on E2'. When
/// `x0 == x1` or `x3 == x0`, where that argument fails, `y1` is checked
/// directly. A wrong `y1` thus always yields an R the syscall rejects, or
/// infinity, which no signature verifies against.
fn sum_to_iso(
    q0: &(Fp2, Fp2),
    q1: &(Fp2, Fp2),
    slope: &Fp2,
    iso_inv: &Fp2,
) -> Option<Option<(Fp2, Fp2)>> {
    let sum = sswu::add_verify(q0, q1, slope)?;
    let degenerate = match &sum {
        Some((x3, _)) => q0.0 == q1.0 || *x3 == q0.0,
        None => true,
    };
    if degenerate && q1.1.square() != sswu::g(&q1.0) {
        return None;
    }
    match sum {
        Some((x, y)) => iso::verify(&x, &y, iso_inv),
        // An infinite sum maps to infinity; the hint must then be 0.
        None => iso_inv.is_zero().then_some(None),
    }
}

/// The two SSWU points, checked against `hash_to_field(msg)`.
#[inline(never)]
fn check_maps<H: Sha256>(
    msg: &[u8],
    dst: &[u8],
    maps: &[MapHints; 2],
) -> Option<((Fp2, Fp2), (Fp2, Fp2))> {
    let u = hash_to_field_fp2::<H>(msg, dst);
    let [m0, m1] = maps;
    // The second point's curve equation is implied later (see sum_to_iso).
    Some((
        sswu::verify(&u[0], &m0.y, &m0.x, m0.is_x2)?,
        sswu::verify_except_curve(&u[1], &m1.y, &m1.x, m1.is_x2)?,
    ))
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

#[cfg(not(target_os = "solana"))]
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
#[cfg(not(target_os = "solana"))]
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

    /// Q1 = -Q0 sums to infinity (slope 0); the isogeny hint must then be 0.
    #[test]
    fn infinite_sum_requires_zero_iso_hint() {
        let q0 = sswu::compute(&Fp2::ONE);
        let q1 = (q0.0, q0.1.neg());
        assert_eq!(sum_to_iso(&q0, &q1, &Fp2::ZERO, &Fp2::ZERO), Some(None));
        assert_eq!(sum_to_iso(&q0, &q1, &Fp2::ZERO, &Fp2::ONE), None);
        // Same x, a y1 off the curve: checked directly in this case.
        let off = (q0.0, q0.1.add(&Fp2::ONE));
        assert_eq!(sum_to_iso(&q0, &off, &Fp2::ZERO, &Fp2::ZERO), None);
    }
}
