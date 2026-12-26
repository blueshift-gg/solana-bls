//! RFC 9380 §6.6.2 simplified SWU onto E2': y^2 = x^3 + A'x + B' with
//! A' = 240u, B' = 1012(1+u), Z = -(2+u). The verify path takes y and
//! `inv0(Z^2 u^4 + Z u^2)` as hints.

use crate::{Fp, Fp2};

/// 240 (Montgomery form).
const C240: Fp = Fp::from_hex("f0");
/// 1012.
const C1012: Fp = Fp::from_hex("3f4");
/// 253/60: -B'/A' = (253/60)(-1 + u).
const C253_60: Fp = Fp::from_hex("11c4ff711ec210c74cec7f673684c72cc8eb1e458445999c64615cbacab4a8324828bbbad70a777747a173333332f8e8");
/// 253/300: B'/(Z A') = (253/300)(-1 + 3u).
const C253_300: Fp = Fp::from_hex("185b749ecdc0557018456c7340bd7ee8788e75ab76dec752003a87d9544b4cf3c091bf2452787e4ad652b0a3d709ed84");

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

/// `(t, t^2 + t)` with `t = Z u^2`, so `t^2 + t = Z^2 u^4 + Z u^2`.
fn t_and_den(u: &Fp2) -> (Fp2, Fp2) {
    let t = mul_by_z(&u.square());
    (t, t.square().add(&t))
}

/// Checks the hints and returns the E2' point `(x, y)`, or `None`.
///
/// Soundness: for t = Z u^2 != 0, g(t x1) = t^3 g(x1) and t^3 is a non-square
/// (Z is), so at most one candidate has a non-zero square g; `y^2 == g(x1)` is
/// tested first, matching the RFC's `is_square(gx1)` preference (also when
/// g(x1) = 0). In the exceptional case (u = 0) the RFC guarantees g(x1) is
/// square, so only x1 is accepted.
pub fn verify(u: &Fp2, y: &Fp2, inv: &Fp2) -> Option<(Fp2, Fp2)> {
    let (t, den) = t_and_den(u);
    let exceptional = den.is_zero();
    if exceptional {
        if !inv.is_zero() {
            return None;
        }
    } else if den.mul(inv) != Fp2::ONE {
        return None;
    }
    let x1 = x1(inv);
    let yy = y.square();
    let x = if yy == g(&x1) {
        x1
    } else {
        if exceptional {
            return None;
        }
        // x2 = t x1, with g(x2) = t^3 g(x1).
        let x2 = t.mul(&x1);
        if yy != g(&x2) {
            return None;
        }
        x2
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
    let (t, den) = t_and_den(u);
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
