//! RFC 9380 §8.8.2 / Appendix G.3 cofactor clearing for G2 (Budroni–Pintore):
//! `h_eff P = [x^2 - x - 1]P + [x - 1]psi(P) + psi^2(2P)`, x = -0xd201000000010000,
//! on BE Zcash uncompressed bytes with every group addition through [`G2Add`].

use crate::{decode_g2, encode_g2, Fp, Fp2, G2Add, INFINITY};

/// |x| for BLS12-381 (x itself is negative).
const ABS_X: u64 = 0xd201_0000_0001_0000;

/// p, big-endian.
const P_BE: [u8; 48] = [
    0x1a, 0x01, 0x11, 0xea, 0x39, 0x7f, 0xe6, 0x9a, 0x4b, 0x1b, 0xa7, 0xb6, 0x43, 0x4b, 0xac, 0xd7,
    0x64, 0x77, 0x4b, 0x84, 0xf3, 0x85, 0x12, 0xbf, 0x67, 0x30, 0xd2, 0xa0, 0xf6, 0xb0, 0xf6, 0x24,
    0x1e, 0xab, 0xff, 0xfe, 0xb1, 0x53, 0xff, 0xff, 0xb9, 0xfe, 0xff, 0xff, 0xff, 0xff, 0xaa, 0xab,
];

/// psi x coefficient: 1 / (1+u)^((p-1)/3) = PSI_X * u.
const PSI_X: Fp = Fp([
    0x890dc9e4867545c3,
    0x2af322533285a5d5,
    0x50880866309b7e2c,
    0xa20d1b8c7e881024,
    0x14e4f04fe2db9068,
    0x14e56d3f1564853a,
]);
/// psi y coefficient: 1 / (1+u)^((p-1)/2).
const PSI_Y: Fp2 = Fp2 {
    c0: Fp([
        0x3e2f585da55c9ad1,
        0x4294213d86c18183,
        0x382844c88b623732,
        0x92ad2afd19103e18,
        0x1d794e4fac7cf0b9,
        0x0bd592fc7d825ec8,
    ]),
    c1: Fp([
        0x7bcfa7a25aa30fda,
        0xdc17dec12a927e7c,
        0x2f088dd86b4ebef1,
        0xd1ca2087da74d4a7,
        0x2da2596696cebc1d,
        0x0e2b7eedbbfd87d2,
    ]),
};
/// psi^2 x coefficient: 1 / 2^((p-1)/3) (real).
const PSI2_X: Fp = Fp([
    0xcd03c9e48671f071,
    0x5dab22461fcda5d2,
    0x587042afd3851b95,
    0x8eb60ebe01bacb9e,
    0x03f97d6e83d050d2,
    0x18f0206554638741,
]);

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

/// psi(x, y) = (conj(x) * PSI_X u, conj(y) * PSI_Y). `None` if malformed.
pub fn psi(p: &[u8; 192]) -> Option<[u8; 192]> {
    match decode_g2(p)? {
        None => Some(INFINITY),
        Some((x, y)) => {
            let x = x.conjugate().mul_fp_u(&PSI_X);
            let y = y.conjugate().mul(&PSI_Y);
            Some(encode_g2(&x, &y))
        }
    }
}

/// psi^2(x, y) = (x * PSI2_X, -y). `None` if malformed.
pub fn psi2(p: &[u8; 192]) -> Option<[u8; 192]> {
    match decode_g2(p)? {
        None => Some(INFINITY),
        Some((x, y)) => Some(encode_g2(&x.mul_fp(&PSI2_X), &y.neg())),
    }
}

/// [x]P with x = -ABS_X: MSB-first double-and-add (63 doublings, 5 additions).
pub fn mul_by_x<A: G2Add>(p: &[u8; 192]) -> Option<[u8; 192]> {
    let mut acc = *p;
    for bit in (0..63).rev() {
        acc = A::add(&acc, &acc)?;
        if (ABS_X >> bit) & 1 == 1 {
            acc = A::add(&acc, p)?;
        }
    }
    Some(neg(&acc))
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
