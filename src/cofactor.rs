//! RFC 9380 §8.8.2 / Appendix G.3 cofactor clearing for G2 (Budroni–Pintore):
//! `h_eff P = [x^2 - x - 1]P + [x - 1]psi(P) + psi^2(2P)`, x = -0xd201000000010000,
//! on BE Zcash uncompressed bytes with every group addition through [`G2Add`].

use crate::{decode_g2_scaled, encode_g2_scaled, Fp, G2Add, INFINITY};

/// |x| for BLS12-381 (x itself is negative).
const ABS_X: u64 = 0xd201_0000_0001_0000;

/// p, big-endian.
const P_BE: [u8; 48] = [
    0x1a, 0x01, 0x11, 0xea, 0x39, 0x7f, 0xe6, 0x9a, 0x4b, 0x1b, 0xa7, 0xb6, 0x43, 0x4b, 0xac, 0xd7,
    0x64, 0x77, 0x4b, 0x84, 0xf3, 0x85, 0x12, 0xbf, 0x67, 0x30, 0xd2, 0xa0, 0xf6, 0xb0, 0xf6, 0x24,
    0x1e, 0xab, 0xff, 0xfe, 0xb1, 0x53, 0xff, 0xff, 0xb9, 0xfe, 0xff, 0xff, 0xff, 0xff, 0xaa, 0xab,
];

/// psi x coefficient: 1 / (1+u)^((p-1)/3) = PSI_X * u.
const PSI_X: Fp = Fp::from_hex("1a0111ea397fe699ec02408663d4de85aa0d857d89759ad4897d29650fb85f9b409427eb4f49fffd8bfd00000000aaad");
/// psi y coefficient: 1 / (1+u)^((p-1)/2) = PSI_Y (1 - u).
const PSI_Y: Fp = Fp::from_hex("135203e60180a68ee2e9c448d77a2cd91c3dedd930b1cf60ef396489f61eb45e304466cf3e67fa0af1ee7b04121bdea2");
/// psi^2 x coefficient: 1 / 2^((p-1)/3) (real).
const PSI2_X: Fp = Fp::from_hex("1a0111ea397fe699ec02408663d4de85aa0d857d89759ad4897d29650fb85f9b409427eb4f49fffd8bfd00000000aaac");

fn is_inf(p: &[u8; 192]) -> bool {
    p[0] & 0x40 != 0
}

/// p - a for a canonical non-zero big-endian element (a = 0 stays 0).
fn neg_fp_be(a: &mut [u8]) {
    if a.iter().all(|&v| v == 0) {
        return;
    }
    let mut borrow = 0i16;
    for i in (0..48).rev() {
        let mut d = P_BE[i] as i16 - a[i] as i16 - borrow;
        borrow = (d < 0) as i16;
        if d < 0 {
            d += 256;
        }
        a[i] = d as u8;
    }
}

/// -P, negating y directly on the canonical bytes.
pub fn neg(p: &[u8; 192]) -> [u8; 192] {
    let mut o = *p;
    if !is_inf(p) {
        neg_fp_be(&mut o[96..144]);
        neg_fp_be(&mut o[144..192]);
    }
    o
}

/// psi(x, y) = (conj(x) * PSI_X u, conj(y) * PSI_Y (1 - u)). `None` if
/// malformed.
///
/// psi and psi^2 are linear in the coordinates, so they run on the
/// R^-1-scaled values of [`decode_g2_scaled`] and need no conversions.
pub fn psi(p: &[u8; 192]) -> Option<[u8; 192]> {
    match decode_g2_scaled(p)? {
        None => Some(INFINITY),
        Some((x, y)) => {
            let x = x.conjugate().mul_fp_u(&PSI_X);
            let y = y.conjugate().mul_1mu().mul_fp(&PSI_Y);
            Some(encode_g2_scaled(&x, &y))
        }
    }
}

/// psi^2(x, y) = (x * PSI2_X, -y). `None` if malformed.
pub fn psi2(p: &[u8; 192]) -> Option<[u8; 192]> {
    match decode_g2_scaled(p)? {
        None => Some(INFINITY),
        Some((x, y)) => Some(encode_g2_scaled(&x.mul_fp(&PSI2_X), &y.neg())),
    }
}

/// [x]P with x = -ABS_X: MSB-first double-and-add (63 doublings, 5 additions).
pub fn mul_by_x<A: G2Add>(p: &[u8; 192]) -> Option<[u8; 192]> {
    // Ping-pong between two buffers, writing each sum in place.
    let (mut b0, mut b1) = (*p, [0u8; 192]);
    let (mut acc, mut tmp) = (&mut b0, &mut b1);
    for bit in (0..63).rev() {
        if !A::add_into(acc, acc, tmp) {
            return None;
        }
        core::mem::swap(&mut acc, &mut tmp);
        if (ABS_X >> bit) & 1 == 1 {
            if !A::add_into(acc, p, tmp) {
                return None;
            }
            core::mem::swap(&mut acc, &mut tmp);
        }
    }
    Some(neg(acc))
}

/// h_eff * P: psi^2(2P) + [x]([x]P + psi(P)) - ([x]P + psi(P)) - P.
/// 141 [`G2Add`] calls.
pub fn clear_cofactor<A: G2Add>(p: &[u8; 192]) -> Option<[u8; 192]> {
    let s = A::add(&mul_by_x::<A>(p)?, &psi(p)?)?;
    let r = psi2(&A::add(p, p)?)?;
    let r = A::add(&r, &mul_by_x::<A>(&s)?)?;
    let r = A::add(&r, &neg(&s))?;
    A::add(&r, &neg(p))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Fp2;

    #[test]
    fn psi_y_coefficient() {
        // 1 / (1+u)^((p-1)/2), RFC 9380 Appendix G.3.
        let full = Fp2 {
            c0: Fp::from_hex("135203e60180a68ee2e9c448d77a2cd91c3dedd930b1cf60ef396489f61eb45e304466cf3e67fa0af1ee7b04121bdea2"),
            c1: Fp::from_hex("6af0e0437ff400b6831e36d6bd17ffe48395dabc2d3435e77f76e17009241c5ee67992f72ec05f4c81084fbede3cc09"),
        };
        let y = Fp2 {
            c0: Fp::from_u64(12345),
            c1: Fp::from_hex("1234567890abcdef1234567890abcdef"),
        };
        assert_eq!(y.mul_1mu().mul_fp(&PSI_Y), y.mul(&full));
    }
}
