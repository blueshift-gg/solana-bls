//! RFC 9380 Appendix E.3: the 3-isogeny E2' -> E2.
//!
//! Every RFC constant k_(i,j) is a small rational times 1, u, (1+u) or
//! (1-u), e.g. k_(1,3) = 1/9, k_(1,2) = (4/3)(1-u), k_(3,0) = (752/27)(1+u).
//! Scaling x_num by 9 and y_num by 27 leaves only small integers, so all four
//! polynomials cost x'^2, x'^3 and additions / small-integer multiples:
//!
//! ```text
//! 9 x_num  =  x^3 + 12 (1-u) x^2 -  24 u x + 304 (1+u)
//!   x_den  =  x^2 + 12 (1-u) x   -  72 u
//! 27 y_num = -x^3 - 18 (1-u) x^2 + 264 u x + 752 (1+u)
//!   y_den  =  x^3 + 18 (1-u) x^2 - 216 u x - 432 (1+u)
//! ```
//!
//! In w = x + 6(1-u) the denominators are x_den = w^2 and y_den = w^3, and
//! in partial fractions of `I = 1/(3w)` the map needs no polynomial
//! evaluation at all (see [`image`]). Verify mode takes I as a hint and
//! checks it with one multiplication; compute mode inverts 3w. Outputs are
//! scaled by R^-1, ready to encode without leaving Montgomery form (see
//! [`crate::Fp::from_mont_bytes_be`]).

use crate::{Fp, Fp2};

/// `(9 x_num, 9 x_den, 27 y_num, 27 y_den)` at x', from the polynomials in
/// `w = x' + 6(1-u)`: x_den = w^2, y_den = w^3,
/// `9 x_num = w^3 + 6(-1+u) w^2 + 48u w + 16(1+u)` and
/// `27 y_num = -w^3 + 48u w + 32(1+u)`. The reference for [`image`].
#[cfg(test)]
fn eval(x: &Fp2) -> (Fp2, Fp2, Fp2, Fp2) {
    let one = &Fp::ONE;
    let w = Fp2 {
        c0: Fp::lincomb([(&x.c0, 1), (one, 6)]),
        c1: Fp::lincomb([(&x.c1, 1), (one, -6)]),
    };
    let w2 = w.square();
    let w3 = w2.mul(&w);
    let (a0, a1, b0, b1, c0, c1) = (&w.c0, &w.c1, &w2.c0, &w2.c1, &w3.c0, &w3.c1);
    // (-1+u) v = (-v0 - v1) + (v0 - v1) u, u v = -v1 + v0 u.
    let xnum = Fp2 {
        c0: Fp::lincomb([(c0, 1), (b0, -6), (b1, -6), (a1, -48), (one, 16)]),
        c1: Fp::lincomb([(c1, 1), (b0, 6), (b1, -6), (a0, 48), (one, 16)]),
    };
    let ynum = Fp2 {
        c0: Fp::lincomb([(c0, -1), (a1, -48), (one, 32)]),
        c1: Fp::lincomb([(c1, -1), (a0, 48), (one, 32)]),
    };
    let k = |v: &Fp2, k: i64| Fp2 {
        c0: Fp::lincomb([(&v.c0, k)]),
        c1: Fp::lincomb([(&v.c1, k)]),
    };
    (xnum, k(&w2, 9), ynum, k(&w3, 27))
}

/// R^-1 / 9 and -R^-1 / 27 (R = 2^406).
const R_INV_9: Fp = Fp::from_hex(
    "5b205eaf78961b3fef49f63f5d279494fd414fd5ffdace8d7357622b2c68ed4a629a37f7010e35234a8bc77a51d6a4c",
);
const MINUS_R_INV_27: Fp = Fp::from_hex(
    "6c503ffc0a781a21962581b6f286684b18bbcd7dbd7cc9cdaa91ed4c14e226fd2d61ed515c1098f2c721682c8f61575",
);

/// `3w = 3x' + 18(1-u)`; zero exactly at the kernel's x = -6(1-u).
fn three_w(x: &Fp2) -> Fp2 {
    let one = &Fp::ONE;
    Fp2 {
        c0: Fp::lincomb([(&x.c0, 3), (one, 18)]),
        c1: Fp::lincomb([(&x.c1, 3), (one, -18)]),
    }
}

/// The image of the finite E2' point (x', y') as R^-1-scaled coordinates,
/// given `i = 1/(3w)`.
///
/// With `1/w = 3I` the constant terms cancel:
///
/// ```text
/// X = (w^3 + 6(-1+u) w^2 + 48u w + 16(1+u)) / (9 w^2)
///   = x'/9 + 16u I + 16(1+u) I^2
/// Y = y' (-w^3 + 48u w + 32(1+u)) / (27 w^3)
///   = y' (-1/27 + 16u I^2 + 32(1+u) I^3)
/// ```
///
/// Scaled by R^-1 through `K = I R^-1`, `J = I^2 R^-1` and `L = I^3 R^-1`,
/// the rest is additions: three multiplications and two by an Fp
/// constant.
#[inline(never)]
pub fn image(x: &Fp2, y: &Fp2, i: &Fp2) -> (Fp2, Fp2) {
    let k = i.mul_fp(&Fp::R_INV);
    let j = k.mul(i);
    let l = j.mul(i);
    let xs = x.mul_fp(&R_INV_9);
    // u v = -v1 + v0 u, (1+u) v = (v0 - v1) + (v0 + v1) u.
    let xo = Fp2 {
        c0: Fp::lincomb([(&xs.c0, 1), (&k.c1, -16), (&j.c0, 16), (&j.c1, -16)]),
        c1: Fp::lincomb([(&xs.c1, 1), (&k.c0, 16), (&j.c0, 16), (&j.c1, 16)]),
    };
    let inner = Fp2 {
        c0: Fp::lincomb([
            (&MINUS_R_INV_27, 1),
            (&j.c1, -16),
            (&l.c0, 32),
            (&l.c1, -32),
        ]),
        c1: Fp::lincomb([(&j.c0, 16), (&l.c0, 32), (&l.c1, 32)]),
    };
    (xo, y.mul(&inner))
}

/// Verify mode: the image of the finite E2' point (x', y') given the hint
/// `i`, which must be `inv0(3w)`. Outer `None`: wrong hint; inner `None`:
/// the image is the point at infinity (w = 0, which requires `i = 0`).
/// Otherwise `i (3w) == 1` pins `i` down with one multiplication.
pub fn verify(x: &Fp2, y: &Fp2, i: &Fp2) -> Option<Option<(Fp2, Fp2)>> {
    let w3 = three_w(x);
    if w3.is_zero() {
        return i.is_zero().then_some(None);
    }
    (i.mul(&w3) == Fp2::ONE).then(|| Some(image(x, y, i)))
}

/// Compute mode: the hint for [`verify`], `inv0(3w)`.
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
pub fn inverse(x: &Fp2) -> Fp2 {
    three_w(x).invert()
}

/// Compute mode: the image of the finite E2' point (x', y') as R^-1-scaled
/// coordinates, or `None` for the point at infinity (w = 0).
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
#[inline(never)]
pub fn compute(x: &Fp2, y: &Fp2) -> Option<(Fp2, Fp2)> {
    let w3 = three_w(x);
    if w3.is_zero() {
        return None;
    }
    Some(image(x, y, &w3.invert()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{RngCore, SeedableRng, rngs::StdRng};

    /// RFC 9380 E.3 constants verbatim (k_(i,j) = c0 + c1 u).
    fn k(c0: &str, c1: &str) -> Fp2 {
        let f = |s: &str| {
            if s == "0" { Fp::ZERO } else { Fp::from_hex(s) }
        };
        Fp2 {
            c0: f(c0),
            c1: f(c1),
        }
    }

    fn poly(cs: &[Fp2], x: &Fp2) -> Fp2 {
        cs.iter().rev().fold(Fp2::ZERO, |acc, c| acc.mul(x).add(c))
    }

    #[test]
    fn eval_matches_rfc_constants() {
        let xnum = [
            k(
                "5c759507e8e333ebb5b7a9a47d7ed8532c52d39fd3a042a88b58423c50ae15d5c2638e343d9c71c6238aaaaaaaa97d6",
                "5c759507e8e333ebb5b7a9a47d7ed8532c52d39fd3a042a88b58423c50ae15d5c2638e343d9c71c6238aaaaaaaa97d6",
            ),
            k(
                "0",
                "11560bf17baa99bc32126fced787c88f984f87adf7ae0c7f9a208c6b4f20a4181472aaa9cb8d555526a9ffffffffc71a",
            ),
            k(
                "11560bf17baa99bc32126fced787c88f984f87adf7ae0c7f9a208c6b4f20a4181472aaa9cb8d555526a9ffffffffc71e",
                "8ab05f8bdd54cde190937e76bc3e447cc27c3d6fbd7063fcd104635a790520c0a395554e5c6aaaa9354ffffffffe38d",
            ),
            k(
                "171d6541fa38ccfaed6dea691f5fb614cb14b4e7f4e810aa22d6108f142b85757098e38d0f671c7188e2aaaaaaaa5ed1",
                "0",
            ),
        ];
        let xden = [
            k(
                "0",
                "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaa63",
            ),
            k(
                "c",
                "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaa9f",
            ),
            Fp2::ONE,
        ];
        let ynum = [
            k(
                "1530477c7ab4113b59a4c18b076d11930f7da5d4a07f649bf54439d87d27e500fc8c25ebf8c92f6812cfc71c71c6d706",
                "1530477c7ab4113b59a4c18b076d11930f7da5d4a07f649bf54439d87d27e500fc8c25ebf8c92f6812cfc71c71c6d706",
            ),
            k(
                "0",
                "5c759507e8e333ebb5b7a9a47d7ed8532c52d39fd3a042a88b58423c50ae15d5c2638e343d9c71c6238aaaaaaaa97be",
            ),
            k(
                "11560bf17baa99bc32126fced787c88f984f87adf7ae0c7f9a208c6b4f20a4181472aaa9cb8d555526a9ffffffffc71c",
                "8ab05f8bdd54cde190937e76bc3e447cc27c3d6fbd7063fcd104635a790520c0a395554e5c6aaaa9354ffffffffe38f",
            ),
            k(
                "124c9ad43b6cf79bfbf7043de3811ad0761b0f37a1e26286b0e977c69aa274524e79097a56dc4bd9e1b371c71c718b10",
                "0",
            ),
        ];
        let yden = [
            k(
                "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffa8fb",
                "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffa8fb",
            ),
            k(
                "0",
                "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffa9d3",
            ),
            k(
                "12",
                "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaa99",
            ),
            Fp2::ONE,
        ];
        let mut rng = StdRng::seed_from_u64(20);
        for _ in 0..50 {
            let mut b = [0u8; 64];
            rng.fill_bytes(&mut b);
            let c0 = Fp::from_u512_be(&b);
            rng.fill_bytes(&mut b);
            let x = Fp2 {
                c0,
                c1: Fp::from_u512_be(&b),
            };
            let (n1, d1, n2, d2) = eval(&x);
            assert_eq!(n1, poly(&xnum, &x).mul_small(9));
            assert_eq!(d1, poly(&xden, &x).mul_small(9));
            assert_eq!(n2, poly(&ynum, &x).mul_small(27));
            assert_eq!(d2, poly(&yden, &x).mul_small(27));
        }
    }

    /// x_den = (x + 6(1-u))^2, so x = -6(1-u) is the x-coordinate of the
    /// isogeny's kernel: d1 = 0 and the image is the point at infinity,
    /// which is then the only accepted hint. (The 3-isogeny's kernel is
    /// Galois-stable, so x is in Fp2, but its y is not; the branch is
    /// defensive for verify-mode inputs.)
    #[cfg(not(target_os = "solana"))]
    #[test]
    fn iso_zero_denominator_is_infinity() {
        let six = Fp::from_hex("6");
        let x = Fp2 {
            c0: six.neg(),
            c1: six,
        };
        let (_, d1, _, _) = eval(&x);
        assert!(d1.is_zero(), "x = -6(1-u) is a root of x_den");
        // g'(x) is not a square in Fp2: the kernel points (x, +-y) are only
        // defined over Fp4, so no E2' point over Fp2 reaches this branch.
        // The infinity branch does not read y, so any y exercises it.
        assert_eq!(crate::sswu::g(&x).sqrt(), None);
        let y = Fp2 {
            c0: Fp::from_hex("7"),
            c1: Fp::from_hex("3"),
        };
        assert_eq!(compute(&x, &y), None);
        assert_eq!(inverse(&x), Fp2::ZERO);
        assert_eq!(verify(&x, &y, &Fp2::ZERO), Some(None));
        assert_eq!(verify(&x, &y.neg(), &Fp2::ZERO), Some(None));
        assert_eq!(verify(&x, &y, &Fp2::ONE), None);
    }

    /// verify accepts exactly `inv0(3w)` and then yields the RFC's image;
    /// any other hint, including 0 (claiming infinity), is rejected.
    #[cfg(not(target_os = "solana"))]
    #[test]
    fn verify_accepts_only_the_inverse() {
        let mut rng = StdRng::seed_from_u64(21);
        for _ in 0..20 {
            let mut b = [0u8; 64];
            rng.fill_bytes(&mut b);
            let u = Fp2 {
                c0: Fp::from_u512_be(&b),
                c1: Fp::from_u512_be(&{
                    rng.fill_bytes(&mut b);
                    b
                }),
            };
            let (x, y) = crate::sswu::compute(&u);
            let i = inverse(&x);
            let img = verify(&x, &y, &i).expect("the inverse verifies");
            assert_eq!(img, compute(&x, &y));
            // The scaled outputs encode to the RFC's isogeny image.
            let (n1, d1, n2, d2) = eval(&x);
            let want = crate::encode_g2(&n1.mul(&d1.invert()), &y.mul(&n2).mul(&d2.invert()));
            let (xs, ys) = img.unwrap();
            assert_eq!(crate::encode_g2_scaled(&xs, &ys), want);
            for bad in [i.add(&Fp2::ONE), i.neg(), Fp2::ZERO, Fp2::ONE] {
                assert_eq!(verify(&x, &y, &bad), None);
            }
        }
    }
}
