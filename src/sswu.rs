//! RFC 9380 §6.6.2 simplified SWU onto E2': y^2 = x^3 + A'x + B' with
//! A' = 240u, B' = 1012(1+u), Z = -(2+u). The verify path takes the
//! point (x, y) as hints.

use crate::{Fp, Fp2};

/// 240 (Montgomery form).
const C240: Fp = Fp::from_hex("f0");
/// 1012.
const C1012: Fp = Fp::from_hex("3f4");
/// 253/60: -B'/A' = (253/60)(-1 + u).
const C253_60: Fp = Fp::from_hex(
    "11c4ff711ec210c74cec7f673684c72cc8eb1e458445999c64615cbacab4a8324828bbbad70a777747a173333332f8e8",
);
/// 253/300: B'/(Z A') = (253/300)(-1 + 3u).
const C253_300: Fp = Fp::from_hex(
    "185b749ecdc0557018456c7340bd7ee8788e75ab76dec752003a87d9544b4cf3c091bf2452787e4ad652b0a3d709ed84",
);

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
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
fn t_and_den(u: &Fp2) -> (Fp2, Fp2) {
    let t = mul_by_z(&u.square());
    (t, t.square().add(&t))
}

/// Checks the point hint `(x, y)` and its branch bit against `u` and
/// returns the point, or `None`.
///
/// With t = Z u^2 and den = t^2 + t, the RFC's candidates are
/// `x1 = (-B'/A')(1 + 1/den)` and `x2 = t x1`. Clearing denominators,
/// `x == x1` iff `den (A'x + B') == -B'`, and (dividing out t != 0)
/// `x == x2` iff `(t + 1)(A'x + B't) == -B'`. A'x and B't are linear
/// combinations (A' = 240u, B' = 1012(1+u)), so the branch the hint names
/// costs two multiplications for x1 (t^2 and one product) and one for x2,
/// plus u^2. Then `y^2 == g(x)`.
///
/// Soundness: t is a non-square (Z is), so g(x2) = t^3 g(x1) means at most
/// one candidate has a non-zero square g, and `y^2 == g(x2)` with y != 0
/// proves g(x1) is not a square: the RFC's `is_square(gx1)` choice. If
/// g(x1) = 0 the RFC takes x1 (0 is square), so x2 with y = 0 is
/// rejected. The candidates never coincide (x1 = x2 needs t = 1 or
/// x1 = 0, i.e. t^2 + t + 1 = 0, and 1 and the cube roots of unity, which
/// lie in Fp, are squares in Fp2), so exactly one branch bit passes and
/// the hints stay unique. den = 0 only for u = 0 (t = -1 is a square), the
/// RFC's exceptional case: x1 = B'/(Z A'), whose g is square, so only x1
/// is accepted.
pub fn verify(u: &Fp2, y: &Fp2, x: &Fp2, is_x2: bool) -> Option<(Fp2, Fp2)> {
    if y.square() != g(x) {
        return None;
    }
    verify_except_curve(u, y, x, is_x2)
}

/// [`verify`] without `y^2 == g(x)`: the x candidate, its branch and the
/// sign rule. The caller must establish `y^2 == g(x)` some other way (see
/// `sum_to_iso` in the crate root, which derives it for the second point
/// from the first point and the syscall's on-curve check of R).
pub fn verify_except_curve(u: &Fp2, y: &Fp2, x: &Fp2, is_x2: bool) -> Option<(Fp2, Fp2)> {
    let t = mul_by_z(&u.square());
    let ok = if t.is_zero() {
        !is_x2 && *x == x1(&Fp2::ZERO)
    } else if is_x2 {
        is_x2_candidate(&t, x)
    } else {
        is_x1_candidate(&t, x)
    };
    if !ok {
        return None;
    }
    if y.is_zero() {
        // sgn0(-0) = sgn0(0): y = 0 passes the sign rule regardless of u.
        if is_x2 {
            return None;
        }
    } else if y.sgn0() != u.sgn0() {
        return None;
    }
    Some((*x, *y))
}

/// `-1012 = p - 1012`.
const MINUS_1012: Fp = Fp::from_hex(
    "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffa6b7",
);

/// `-B'`.
const MINUS_B: Fp2 = Fp2 {
    c0: MINUS_1012,
    c1: MINUS_1012,
};

/// `x == x1` for t != 0: `(t^2 + t)(A'x + B') == -B'`.
fn is_x1_candidate(t: &Fp2, x: &Fp2) -> bool {
    let one = &Fp::ONE;
    let v = Fp2 {
        c0: Fp::lincomb([(&x.c1, -240), (one, 1012)]),
        c1: Fp::lincomb([(&x.c0, 240), (one, 1012)]),
    };
    t.square().add(t).mul(&v) == MINUS_B
}

/// `x == x2` for t != 0: `(t + 1)(A'x + B't) == -B'`.
fn is_x2_candidate(t: &Fp2, x: &Fp2) -> bool {
    let v = Fp2 {
        c0: Fp::lincomb([(&x.c1, -240), (&t.c0, 1012), (&t.c1, -1012)]),
        c1: Fp::lincomb([(&x.c0, 240), (&t.c0, 1012), (&t.c1, 1012)]),
    };
    let mut t1 = *t;
    t1.c0 = t1.c0.add(&Fp::ONE);
    t1.mul(&v) == MINUS_B
}

/// Compute mode: the branch bit for [`verify`], given the RFC's x for `u`.
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
pub fn is_x2(u: &Fp2, x: &Fp2) -> bool {
    let t = mul_by_z(&u.square());
    !t.is_zero() && is_x2_candidate(&t, x)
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
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
#[inline(never)]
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

/// Compute mode: RFC 9380 §6.6.2's `(x, y)` for one field element.
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
pub fn compute(u: &Fp2) -> (Fp2, Fp2) {
    compute_pair(&[*u, *u])[0]
}

/// Compute mode: RFC 9380 §6.6.2's `(x, y)` for both of hash_to_field's
/// elements, sharing one inversion between their x1 candidates.
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
#[inline(never)]
pub fn compute_pair(u: &[Fp2; 2]) -> [(Fp2, Fp2); 2] {
    let (t0, d0) = t_and_den(&u[0]);
    let (t1, d1) = t_and_den(&u[1]);
    let [x0, x1] = x1_pair(&d0, &d1);
    [finish(&u[0], &t0, &x0), finish(&u[1], &t1, &x1)]
}

/// The x1 candidates for `den0`, `den1` with one Fp inversion: with
/// `n_i = N(den_i)`, `c = 253/60` and `k = c / (n0 n1)` (the constant
/// folded into the exponentiation's fix-up), `c inv0(den_i) =
/// conj(den_i) n_(1-i) k`, and `x1 = c(-1+u) + (-1+u) c inv0(den)` is
/// additions. A zero den takes the RFC's exceptional x1 and stands in as 1
/// in the product.
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
#[inline(never)]
fn x1_pair(d0: &Fp2, d1: &Fp2) -> [Fp2; 2] {
    let norm = |d: &Fp2| if d.is_zero() { Fp::ONE } else { d.norm() };
    let (n0, n1) = (norm(d0), norm(d1));
    let k = n0.mul(&n1).pow(&crate::fp::Exp::P_MINUS_2_C253_60);
    let x1 = |d: &Fp2, s: Fp| {
        if d.is_zero() {
            return x1(&Fp2::ZERO);
        }
        // (c inv0(d)) = conj(d) s, then (-1+u)(a + bu) = (-a - b) + (a - b)u.
        let (a, b) = (d.c0.mul(&s), d.c1.mul(&s).neg());
        Fp2 {
            c0: Fp::lincomb([(&a, -1), (&b, -1), (&C253_60, -1)]),
            c1: Fp::lincomb([(&a, 1), (&b, -1), (&C253_60, 1)]),
        }
    };
    [x1(d0, n1.mul(&k)), x1(d1, n0.mul(&k))]
}

/// [`map_root`] and the sign fix (`sgn0(y) = sgn0(u)`).
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
#[inline(never)]
fn finish(u: &Fp2, t: &Fp2, x1: &Fp2) -> (Fp2, Fp2) {
    let (x, y) = map_root(u, t, x1);
    let y = if y.sgn0() != u.sgn0() { y.neg() } else { y };
    (x, y)
}

/// The RFC's `(x, y)` before the sign fix, in two Fp exponentiations (and
/// the inversion behind x1).
///
/// `g(x1)` is a square in Fp2 iff `n1 = N(g(x1))` is one in Fp, which
/// `s = n1^((p-3)/4)` settles (`(n1 s)^2 = ±n1`) while giving
/// `sqrt(n1) = n1 s`. Otherwise x2 = t x1 with t = Z u^2, and
/// `g(x2) = t^3 g(x1) = (t u)^2 Z g(x1)`, so `y = t u sqrt(Z g(x1))`:
/// `Z g(x1)` is a square (Z and `g(x1)` both are not) and the root of its
/// norm `N(Z) n1 = 5 n1` is `sqrt(-5) sqrt(-n1) = sqrt(-5) n1 s`. The same
/// `s` serves both branches and `g(x2)` is never evaluated; one more
/// exponentiation in [`Fp2::root_given_norm_root`] finishes either.
///
/// The roots are not re-squared: the branch conditions guarantee that the
/// radicand is a square and that its norm root is right, and the tests
/// check every step against the RFC.
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
#[inline(never)]
fn map_root(u: &Fp2, t: &Fp2, x1: &Fp2) -> (Fp2, Fp2) {
    let gx1 = g(x1);
    let n1 = gx1.norm();
    let s = n1.pow(&crate::fp::Exp::P_MINUS_3_DIV_4);
    let root_n1 = n1.mul(&s);
    if root_n1.square() == n1 {
        let y = gx1
            .root_given_norm_root(&root_n1)
            .expect("N(g(x1)) is a square, so g(x1) is");
        return (*x1, y);
    }
    // n1 is a non-residue: (n1 s)^2 = n1^((p+1)/2) = -n1. Here den != 0, as
    // RFC 9380 picks Z so that the exceptional x1 = B'/(Z A') has g(x1)
    // square, so x2 = t x1 and g(x2) = t^3 g(x1) hold.
    let r = mul_by_z(&gx1)
        .root_given_norm_root(&root_n1.mul(&crate::fp::SQRT_MINUS_5))
        .expect("Z g(x1) is square when g(x1) is not");
    (t.mul(x1), r.mul(&t.mul(u)))
}

/// Compute mode: `p0 + p1` on E2' (`None`: the point at infinity).
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
#[inline(never)]
pub fn add_compute(p0: &(Fp2, Fp2), p1: &(Fp2, Fp2)) -> Option<(Fp2, Fp2)> {
    let ((x0, y0), (x1, y1)) = (p0, p1);
    let l = if x0 != x1 {
        y1.sub(y0).mul(&x1.sub(x0).invert())
    } else if y0 == y1 && !y0.is_zero() {
        let xx = x0.square();
        xx.add(&xx).add(&xx).add(&A).mul(&y0.add(y0).invert())
    } else {
        return None;
    };
    let x2 = l.square().sub(x0).sub(x1);
    let y2 = l.mul(&x0.sub(&x2)).sub(y0);
    Some((x2, y2))
}

#[cfg(all(test, not(target_os = "solana")))]
mod add_tests {
    use super::*;
    use rand::{RngCore, SeedableRng, rngs::StdRng};

    fn rand_point(rng: &mut StdRng) -> (Fp2, Fp2) {
        let mut b = [0u8; 64];
        rng.fill_bytes(&mut b);
        let c0 = Fp::from_u512_be(&b);
        rng.fill_bytes(&mut b);
        let u = Fp2 {
            c0,
            c1: Fp::from_u512_be(&b),
        };
        let (x, y) = compute(&u);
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
    fn minus_b() {
        assert_eq!(MINUS_B, B.neg());
    }

    /// compute_pair's shared inversion: every output passes the
    /// independent `verify` check, including when one element is 0 (den = 0,
    /// the RFC's exceptional x1) and must not disturb the other.
    #[test]
    fn compute_pair_matches_verify() {
        let mut rng = StdRng::seed_from_u64(33);
        let mut rand_u = || {
            let mut b = [0u8; 64];
            rng.fill_bytes(&mut b);
            let c0 = Fp::from_u512_be(&b);
            rng.fill_bytes(&mut b);
            Fp2 {
                c0,
                c1: Fp::from_u512_be(&b),
            }
        };
        for _ in 0..20 {
            let (a, b) = (rand_u(), rand_u());
            for u in [[a, b], [Fp2::ZERO, a], [a, Fp2::ZERO], [Fp2::ZERO; 2]] {
                for (ui, (x, y)) in u.iter().zip(compute_pair(&u)) {
                    assert_eq!(verify(ui, &y, &x, is_x2(ui, &x)), Some((x, y)));
                    assert_eq!(verify(ui, &y, &x, !is_x2(ui, &x)), None);
                }
            }
        }
        let (x, _) = compute(&Fp2::ZERO);
        assert_eq!(x, x1(&Fp2::ZERO), "u = 0 takes the exceptional x1");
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
                assert_eq!(add_compute(&a, &b), want);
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
