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

/// Z * a with Z = -(2+u): (b - 2a) + (-a - 2b)u. No multiplications.
pub fn mul_by_z(a: &Fp2) -> Fp2 {
    Fp2 {
        c0: Fp::lincomb([(&a.c1, 1), (&a.c0, -2)]),
        c1: Fp::lincomb([(&a.c0, -1), (&a.c1, -2)]),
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
        // with s0 = tv1.c0 + 1, s1 = tv1.c1.
        let (t0, t1, one) = (&tv1.c0, &tv1.c1, &Fp::ONE);
        Fp2 {
            c0: Fp::lincomb([(t0, -1), (t1, -1), (one, -1)]).mul(&C253_60),
            c1: Fp::lincomb([(t0, 1), (t1, -1), (one, 1)]).mul(&C253_60),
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

/// Affine addition on E2' checked against the slope hint: `Some(None)` for
/// the point at infinity, `None` if the slope is wrong.
///
/// The slope is uniquely determined: (y1 - y0)/(x1 - x0) for x0 != x1,
/// (3 x0^2 + A')/(2 y0) for P0 = P1 with y0 != 0, and 0 when P1 = -P0 (the
/// sum is infinity). `slope * (x1 - x0) == y1 - y0` with x1 != x0 fixes it.
pub fn add_verify(p0: &(Fp2, Fp2), p1: &(Fp2, Fp2), slope: &Fp2) -> Option<Option<(Fp2, Fp2)>> {
    let ((x0, y0), (x1, y1)) = (p0, p1);
    let dx = x1.sub(x0);
    if !dx.is_zero() {
        if slope.mul(&dx) != y1.sub(y0) {
            return None;
        }
    } else if y0 == y1 && !y0.is_zero() {
        let xx = x0.square();
        let num = xx.add(&xx).add(&xx).add(&A);
        if slope.mul(&y0.add(y0)) != num {
            return None;
        }
    } else {
        // P1 = -P0.
        return if slope.is_zero() { Some(None) } else { None };
    }
    let x2 = slope.square().sub(x0).sub(x1);
    let y2 = slope.mul(&x0.sub(&x2)).sub(y0);
    Some(Some((x2, y2)))
}

/// Compute mode: the slope hint for [`add_verify`].
#[cfg(feature = "std")]
pub fn add_slope(p0: &(Fp2, Fp2), p1: &(Fp2, Fp2)) -> Fp2 {
    let ((x0, y0), (x1, y1)) = (p0, p1);
    if x0 != x1 {
        y1.sub(y0).mul(&x1.sub(x0).invert())
    } else if y0 == y1 && !y0.is_zero() {
        let xx = x0.square();
        xx.add(&xx).add(&xx).add(&A).mul(&y0.add(y0).invert())
    } else {
        Fp2::ZERO
    }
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

#[cfg(all(test, feature = "std"))]
mod add_tests {
    use super::*;
    use rand::{rngs::StdRng, RngCore, SeedableRng};

    fn rand_point(rng: &mut StdRng) -> (Fp2, Fp2) {
        let mut b = [0u8; 64];
        rng.fill_bytes(&mut b);
        let c0 = Fp::from_u512_be(&b);
        rng.fill_bytes(&mut b);
        let u = Fp2 {
            c0,
            c1: Fp::from_u512_be(&b),
        };
        let (x, y, _) = compute(&u);
        (x, y)
    }

    /// Textbook affine addition on E2' with field inversions.
    fn reference(p: &(Fp2, Fp2), q: &(Fp2, Fp2)) -> Option<(Fp2, Fp2)> {
        let (x0, y0) = p;
        let (x1, y1) = q;
        let l = if x0 != x1 {
            y1.sub(y0).mul(&x1.sub(x0).invert())
        } else if y0 == y1 && !y0.is_zero() {
            let xx = x0.square();
            xx.add(&xx).add(&xx).add(&A).mul(&y0.add(y0).invert())
        } else {
            return None;
        };
        let x2 = l.square().sub(x0).sub(x1);
        Some((x2, l.mul(&x0.sub(&x2)).sub(y0)))
    }

    #[test]
    fn add_matches_reference() {
        let mut rng = StdRng::seed_from_u64(30);
        for _ in 0..30 {
            let p = rand_point(&mut rng);
            let q = rand_point(&mut rng);
            let neg = (p.0, p.1.neg());
            for (a, b) in [(p, q), (q, p), (p, p), (p, neg)] {
                let s = add_slope(&a, &b);
                let want = reference(&a, &b);
                assert_eq!(add_verify(&a, &b, &s), Some(want));
                if let Some((x, y)) = want {
                    assert_eq!(g(&x), y.square(), "sum on E2'");
                } else {
                    assert!(s.is_zero(), "infinity takes slope 0");
                }
                // Any other slope is rejected.
                assert_eq!(add_verify(&a, &b, &s.add(&Fp2::ONE)), None);
            }
        }
    }

    /// P1 = P0 with y0 = y1 = 0 is a 2-torsion point and the sum is infinity
    /// (slope 0). E2' has no such point over Fp2: #E2'(Fp2) = #E2(Fp2) =
    /// p^2 + 1 - (t^2 - 2p) is odd (t = 1 + x_BLS, x_BLS = -0xd201000000010000),
    /// so there is no rational 2-torsion. add_verify does not check the curve
    /// equation, so the branch is exercised with off-curve (x, 0) inputs.
    #[test]
    fn add_verify_two_torsion_is_infinity() {
        let mut rng = StdRng::seed_from_u64(31);
        for _ in 0..10 {
            let (x, _) = rand_point(&mut rng);
            let p = (x, Fp2::ZERO);
            assert_eq!(add_slope(&p, &p), Fp2::ZERO);
            assert_eq!(add_verify(&p, &p, &Fp2::ZERO), Some(None));
            assert_eq!(add_verify(&p, &p, &Fp2::ONE), None);
        }
    }

    /// A zero slope is only valid for P1 = -P0; for a finite sum (distinct x,
    /// or doubling with y != 0) it is rejected.
    #[test]
    fn add_verify_rejects_zero_slope_for_finite_sum() {
        let mut rng = StdRng::seed_from_u64(32);
        for _ in 0..10 {
            let p = rand_point(&mut rng);
            let q = rand_point(&mut rng);
            assert_ne!(p.0, q.0);
            for (a, b) in [(p, q), (q, p), (p, p)] {
                assert!(!add_slope(&a, &b).is_zero());
                assert_eq!(add_verify(&a, &b, &Fp2::ZERO), None);
            }
        }
    }
}
