//! RFC 9380 §6.6.2 simplified SWU onto E2': y^2 = x^3 + A'x + B' with
//! A' = 240u, B' = 1012(1+u), Z = -(2+u). The verify path takes y and
//! `inv0(Z^2 u^4 + Z u^2)` as hints.

use crate::{Fp, Fp2};

/// 240 (Montgomery form).
const C240: Fp = Fp([
    0xe53a000003135242,
    0x01080c0fdef80285,
    0xe7889edbe340f6bd,
    0x0b51375126310601,
    0x02d6985717c744ab,
    0x1220b4e979ea5467,
]);
/// 1012.
const C1012: Fp = Fp([
    0x22ea00000cf89db2,
    0x6ec832df71380aa4,
    0x6e1b94403db5a66e,
    0x75bf3c53a79473ba,
    0x3dd3a569412c0a34,
    0x125cdb5e74dc4fd1,
]);
/// 253/60: -B'/A' = (253/60)(-1 + u).
const C253_60: Fp = Fp([
    0x29c2aaaaaab85af8,
    0xbf133368e30eeefa,
    0xc7a27a7206cffb45,
    0x9dee04ce44c9425c,
    0x04a15ce53464ce83,
    0x0b8fcaf5b59dac95,
]);
/// 253/300: B'/(Z A') = (253/300)(-1 + 3u).
const C253_300: Fp = Fp([
    0xc726bbbbbbbe6787,
    0xf9263d7b1dad62fe,
    0x095d75d09919c9e1,
    0x66e11010a4dc776c,
    0x4325cdb8b189b245,
    0x07835f5ffc9f83d6,
]);

/// A' = 240u.
pub const A: Fp2 = Fp2 {
    c0: Fp::ZERO,
    c1: C240,
};
/// B' = 1012(1+u).
pub const B: Fp2 = Fp2 {
    c0: C1012,
    c1: C1012,
};

/// Z * a with Z = -(2+u): (b - 2a) + (-a - 2b)u. Additions only.
pub fn mul_by_z(a: &Fp2) -> Fp2 {
    let a2 = a.c0.add(&a.c0);
    let b2 = a.c1.add(&a.c1);
    Fp2 {
        c0: a.c1.sub(&a2),
        c1: a.c0.add(&b2).neg(),
    }
}

/// g(x) = x^3 + A'x + B' = x(x^2 + A') + B'.
pub fn g(x: &Fp2) -> Fp2 {
    let mut x2a = x.square();
    x2a.c1 = x2a.c1.add(&C240);
    x2a.mul(x).add(&B)
}

/// The first SSWU candidate from `tv1 = inv0(Z^2 u^4 + Z u^2)`:
/// `(-B'/A')(1 + tv1)`, or `B'/(Z A')` when `tv1 == 0`.
pub fn x1(tv1: &Fp2) -> Fp2 {
    if tv1.is_zero() {
        // (253/300)(-1 + 3u)
        let three = C253_300.add(&C253_300).add(&C253_300);
        Fp2 {
            c0: C253_300.neg(),
            c1: three,
        }
    } else {
        // (253/60)(-1 + u)(s0 + s1 u) = (253/60)((-s0 - s1) + (s0 - s1)u)
        let s0 = tv1.c0.add(&Fp::ONE);
        let s1 = tv1.c1;
        Fp2 {
            c0: s0.add(&s1).neg().mul(&C253_60),
            c1: s0.sub(&s1).mul(&C253_60),
        }
    }
}

/// `(t, t^2, t^2 + t)` with `t = Z u^2`, so `t^2 + t = Z^2 u^4 + Z u^2`.
fn t_and_den(u: &Fp2) -> (Fp2, Fp2, Fp2) {
    let t = mul_by_z(&u.square());
    let t2 = t.square();
    (t, t2, t2.add(&t))
}

/// Checks the hints and returns the E2' point `(x, y)`, or `None`.
///
/// Soundness: for t = Z u^2 != 0, g(t x1) = t^3 g(x1) and t^3 is a non-square
/// (Z is), so at most one candidate has a non-zero square g; `y^2 == g(x1)` is
/// tested first, matching the RFC's `is_square(gx1)` preference (also when
/// g(x1) = 0). In the exceptional case (u = 0) the RFC guarantees g(x1) is
/// square, so only x1 is accepted.
pub fn verify(u: &Fp2, y: &Fp2, inv: &Fp2) -> Option<(Fp2, Fp2)> {
    let (t, t2, den) = t_and_den(u);
    let exceptional = den.is_zero();
    if exceptional {
        if !inv.is_zero() {
            return None;
        }
    } else if den.mul(inv) != Fp2::ONE {
        return None;
    }
    let x1 = x1(inv);
    let gx1 = g(&x1);
    let yy = y.square();
    let x = if yy == gx1 {
        x1
    } else if !exceptional && yy == gx1.mul(&t2.mul(&t)) {
        t.mul(&x1)
    } else {
        return None;
    };
    // sgn0(-0) = sgn0(0), so y = 0 is accepted regardless of sgn0(u).
    if !y.is_zero() && y.sgn0() != u.sgn0() {
        return None;
    }
    Some((x, *y))
}

/// Compute mode: `(x, y, inv_sswu)` per RFC 9380 §6.6.2.
#[cfg(feature = "std")]
pub fn compute(u: &Fp2) -> (Fp2, Fp2, Fp2) {
    let (t, _, den) = t_and_den(u);
    let inv = den.invert();
    let x1 = x1(&inv);
    let (x, y) = match g(&x1).sqrt() {
        Some(y) => (x1, y),
        None => {
            let x2 = t.mul(&x1);
            (
                x2,
                g(&x2).sqrt().expect("g(x2) is square when g(x1) is not"),
            )
        }
    };
    let y = if y.sgn0() != u.sgn0() { y.neg() } else { y };
    (x, y, inv)
}
