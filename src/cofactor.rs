//! RFC 9380 §8.8.2 / Appendix G.3 cofactor clearing for G2 (Budroni–Pintore):
//! `h_eff P = [x^2 - x - 1]P + [x - 1]psi(P) + psi^2(2P)`, x = -0xd201000000010000,
//! on BE Zcash uncompressed bytes with every group addition through [`G2Add`].

use crate::{Fp, Fp2, G2Add, INFINITY, decode_g2_scaled, encode_g2_scaled};

/// p, big-endian.
const P_BE: [u8; 48] = [
    0x1a, 0x01, 0x11, 0xea, 0x39, 0x7f, 0xe6, 0x9a, 0x4b, 0x1b, 0xa7, 0xb6, 0x43, 0x4b, 0xac, 0xd7,
    0x64, 0x77, 0x4b, 0x84, 0xf3, 0x85, 0x12, 0xbf, 0x67, 0x30, 0xd2, 0xa0, 0xf6, 0xb0, 0xf6, 0x24,
    0x1e, 0xab, 0xff, 0xfe, 0xb1, 0x53, 0xff, 0xff, 0xb9, 0xfe, 0xff, 0xff, 0xff, 0xff, 0xaa, 0xab,
];

/// psi x coefficient: 1 / (1+u)^((p-1)/3) = PSI_X * u.
const PSI_X: Fp = Fp::from_hex(
    "1a0111ea397fe699ec02408663d4de85aa0d857d89759ad4897d29650fb85f9b409427eb4f49fffd8bfd00000000aaad",
);
/// psi y coefficient: 1 / (1+u)^((p-1)/2) = PSI_Y (1 - u).
const PSI_Y: Fp = Fp::from_hex(
    "135203e60180a68ee2e9c448d77a2cd91c3dedd930b1cf60ef396489f61eb45e304466cf3e67fa0af1ee7b04121bdea2",
);
/// psi^2 x coefficient: 1 / 2^((p-1)/3) (real).
const PSI2_X: Fp = Fp::from_hex(
    "1a0111ea397fe699ec02408663d4de85aa0d857d89759ad4897d29650fb85f9b409427eb4f49fffd8bfd00000000aaac",
);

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

/// psi(x, y) = (conj(x) * PSI_X u, conj(y) * PSI_Y (1 - u)).
///
/// psi and psi^2 are linear in the coordinates, so they run on the
/// R^-1-scaled values of `decode_g2_scaled` and need no conversions.
fn psi_scaled(x: &Fp2, y: &Fp2) -> [u8; 192] {
    let x = x.conjugate().mul_fp_u(&PSI_X);
    let y = y.conjugate().mul_1mu().mul_fp(&PSI_Y);
    encode_g2_scaled(&x, &y)
}

/// psi^2(x, y) = (x * PSI2_X, -y).
fn psi2_scaled(x: &Fp2, y: &Fp2) -> [u8; 192] {
    encode_g2_scaled(&x.mul_fp(&PSI2_X), &y.neg())
}

/// psi of a point given as bytes. `None` if malformed.
pub fn psi(p: &[u8; 192]) -> Option<[u8; 192]> {
    Some(match decode_g2_scaled(p)? {
        None => INFINITY,
        Some((x, y)) => psi_scaled(&x, &y),
    })
}

/// psi^2 of a point given as bytes. `None` if malformed.
pub fn psi2(p: &[u8; 192]) -> Option<[u8; 192]> {
    Some(match decode_g2_scaled(p)? {
        None => INFINITY,
        Some((x, y)) => psi2_scaled(&x, &y),
    })
}

/// `[|x|]P`: MSB-first double-and-add (63 doublings, 5 additions), fully
/// unrolled over the constant bits of `|x| = 0xd201000000010000` (the loop's bookkeeping cost
/// ~35 CU per syscall), ping-ponging between two buffers.
fn mul_by_abs_x<A: G2Add>(p: &[u8; 192]) -> Option<[u8; 192]> {
    let (mut a, mut b) = (*p, [0u8; 192]);
    let mut ok = true;
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, p, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, p, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, p, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, p, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, p, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok &= A::add_into(&a, &a, &mut b);
    ok &= A::add_into(&b, &b, &mut a);
    ok.then_some(a)
}

/// `[x]P` with `x = -0xd201000000010000`.
pub fn mul_by_x<A: G2Add>(p: &[u8; 192]) -> Option<[u8; 192]> {
    Some(neg(&mul_by_abs_x::<A>(p)?))
}

/// `h_eff * P`. `None` if `p` is malformed or off the curve.
#[inline(never)]
pub fn clear_cofactor<A: G2Add>(p: &[u8; 192]) -> Option<[u8; 192]> {
    match decode_g2_scaled(p)? {
        None => Some(INFINITY),
        Some(xy) => clear_cofactor_scaled::<A>(p, &xy),
    }
}

/// `h_eff * P` for a finite P given both as bytes `p` and as its
/// R^-1-scaled coordinates `xy` (the same point). With x = -|x| and
/// `s = [x]P + psi(P) = psi(P) - [|x|]P`:
/// `h_eff P = psi^2(2P) + [x]s - s - P = 2 psi^2(P) - [|x|]s - s - P`,
/// signs folded into subtractions so no point is negated. 141 [`G2Add`]
/// calls; the first doubling rejects a `p` off the curve.
#[inline(never)]
pub fn clear_cofactor_scaled<A: G2Add>(p: &[u8; 192], xy: &(Fp2, Fp2)) -> Option<[u8; 192]> {
    let (x, y) = xy;
    let s = A::sub(&psi_scaled(x, y), &mul_by_abs_x::<A>(p)?)?;
    let q = psi2_scaled(x, y);
    let r = A::add(&q, &q)?;
    let r = A::sub(&r, &mul_by_abs_x::<A>(&s)?)?;
    let r = A::sub(&r, &s)?;
    A::sub(&r, p)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn psi_y_coefficient() {
        // 1 / (1+u)^((p-1)/2), RFC 9380 Appendix G.3.
        let full = Fp2 {
            c0: Fp::from_hex(
                "135203e60180a68ee2e9c448d77a2cd91c3dedd930b1cf60ef396489f61eb45e304466cf3e67fa0af1ee7b04121bdea2",
            ),
            c1: Fp::from_hex(
                "6af0e0437ff400b6831e36d6bd17ffe48395dabc2d3435e77f76e17009241c5ee67992f72ec05f4c81084fbede3cc09",
            ),
        };
        let y = Fp2 {
            c0: Fp::from_u64(12345),
            c1: Fp::from_hex("1234567890abcdef1234567890abcdef"),
        };
        assert_eq!(y.mul_1mu().mul_fp(&PSI_Y), y.mul(&full));
    }
}
