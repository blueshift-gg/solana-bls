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
//! The same factors scale the denominators, and the hint carries an
//! extra R^-1 so the outputs come out scaled by R^-1, i.e. ready to encode
//! without leaving Montgomery form (see [`crate::Fp::from_mont_bytes_be`]).

use crate::{encode_g2_scaled, Fp, Fp2, INFINITY};

/// `(9 x_num, 9 x_den, 27 y_num, 27 y_den)` at x': each coordinate is one
/// small-integer linear combination of x, x^2, x^3 (see the module docs).
pub fn eval(x: &Fp2) -> (Fp2, Fp2, Fp2, Fp2) {
    let x2 = x.square();
    let x3 = x2.mul(x);
    let (a0, a1, b0, b1, c0, c1) = (&x.c0, &x.c1, &x2.c0, &x2.c1, &x3.c0, &x3.c1);
    let one = &Fp::ONE;
    // (1-u) v = (v0 + v1) + (v1 - v0) u, u v = -v1 + v0 u.
    let xnum = Fp2 {
        c0: Fp::lincomb([(c0, 1), (b0, 12), (b1, 12), (a1, 24), (one, 304)]),
        c1: Fp::lincomb([(c1, 1), (b1, 12), (b0, -12), (a0, -24), (one, 304)]),
    };
    let xden = Fp2 {
        c0: Fp::lincomb([(b0, 9), (a0, 108), (a1, 108)]),
        c1: Fp::lincomb([(b1, 9), (a1, 108), (a0, -108), (one, -648)]),
    };
    let ynum = Fp2 {
        c0: Fp::lincomb([(c0, -1), (b0, -18), (b1, -18), (a1, -264), (one, 752)]),
        c1: Fp::lincomb([(c1, -1), (b1, -18), (b0, 18), (a0, 264), (one, 752)]),
    };
    let yden = Fp2 {
        c0: Fp::lincomb([(c0, 27), (b0, 486), (b1, 486), (a1, 5832), (one, -11664)]),
        c1: Fp::lincomb([(c1, 27), (b1, 486), (b0, -486), (a0, -5832), (one, -11664)]),
    };
    (xnum, xden, ynum, yden)
}

/// Maps the E2' point (x', y') to E2 given the hint
/// `inv = inv0(R * 9 x_den * 27 y_den)` (R = 2^406, the Montgomery radix),
/// returning BE Zcash uncompressed bytes (infinity if a denominator is 0),
/// or `None` if the hint is wrong.
///
/// With d1 = 9 x_den, d2 = 27 y_den and a = d2 inv = 1/(R d1):
/// `d1 a == R^-1` checks the hint (iff d1 d2 != 0), `9 x_num * a = x/R` and
/// `y' * 27 y_num * (d1 inv) = y/R`, the R^-1-scaled outputs.
pub fn verify(x: &Fp2, y: &Fp2, inv: &Fp2) -> Option<[u8; 192]> {
    let (xnum, d1, ynum, d2) = eval(x);
    let a = d2.mul(inv);
    if d1.mul(&a) != Fp2::R_INV {
        // d1 a = d1 d2 inv is 0 when a denominator is 0; otherwise the hint
        // is not the inverse.
        return if (d1.is_zero() || d2.is_zero()) && inv.is_zero() {
            Some(INFINITY)
        } else {
            None
        };
    }
    let xo = xnum.mul(&a);
    let yo = y.mul(&ynum).mul(&d1.mul(inv));
    Some(encode_g2_scaled(&xo, &yo))
}

/// Compute mode: the hint `inv0(R * 9 x_den * 27 y_den)` at x'.
#[cfg(feature = "std")]
pub fn compute_hint(x: &Fp2) -> Fp2 {
    let (_, d1, _, d2) = eval(x);
    d1.mul(&d2).mul_fp(&Fp::R).invert()
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, RngCore, SeedableRng};

    /// RFC 9380 E.3 constants verbatim (k_(i,j) = c0 + c1 u).
    fn k(c0: &str, c1: &str) -> Fp2 {
        let f = |s: &str| {
            if s == "0" {
                Fp::ZERO
            } else {
                Fp::from_hex(s)
            }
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
            k("5c759507e8e333ebb5b7a9a47d7ed8532c52d39fd3a042a88b58423c50ae15d5c2638e343d9c71c6238aaaaaaaa97d6", "5c759507e8e333ebb5b7a9a47d7ed8532c52d39fd3a042a88b58423c50ae15d5c2638e343d9c71c6238aaaaaaaa97d6"),
            k("0", "11560bf17baa99bc32126fced787c88f984f87adf7ae0c7f9a208c6b4f20a4181472aaa9cb8d555526a9ffffffffc71a"),
            k("11560bf17baa99bc32126fced787c88f984f87adf7ae0c7f9a208c6b4f20a4181472aaa9cb8d555526a9ffffffffc71e", "8ab05f8bdd54cde190937e76bc3e447cc27c3d6fbd7063fcd104635a790520c0a395554e5c6aaaa9354ffffffffe38d"),
            k("171d6541fa38ccfaed6dea691f5fb614cb14b4e7f4e810aa22d6108f142b85757098e38d0f671c7188e2aaaaaaaa5ed1", "0"),
        ];
        let xden = [
            k("0", "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaa63"),
            k("c", "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaa9f"),
            Fp2::ONE,
        ];
        let ynum = [
            k("1530477c7ab4113b59a4c18b076d11930f7da5d4a07f649bf54439d87d27e500fc8c25ebf8c92f6812cfc71c71c6d706", "1530477c7ab4113b59a4c18b076d11930f7da5d4a07f649bf54439d87d27e500fc8c25ebf8c92f6812cfc71c71c6d706"),
            k("0", "5c759507e8e333ebb5b7a9a47d7ed8532c52d39fd3a042a88b58423c50ae15d5c2638e343d9c71c6238aaaaaaaa97be"),
            k("11560bf17baa99bc32126fced787c88f984f87adf7ae0c7f9a208c6b4f20a4181472aaa9cb8d555526a9ffffffffc71c", "8ab05f8bdd54cde190937e76bc3e447cc27c3d6fbd7063fcd104635a790520c0a395554e5c6aaaa9354ffffffffe38f"),
            k("124c9ad43b6cf79bfbf7043de3811ad0761b0f37a1e26286b0e977c69aa274524e79097a56dc4bd9e1b371c71c718b10", "0"),
        ];
        let yden = [
            k("1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffa8fb", "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffa8fb"),
            k("0", "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffa9d3"),
            k("12", "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaa99"),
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
    /// isogeny's kernel: d1 = 0 and the image is the point at infinity. Only
    /// the all-zero hint is accepted there. (The 3-isogeny's kernel is
    /// Galois-stable, so x is in Fp2, but its y is not; the branch is
    /// defensive for verify-mode inputs.)
    #[cfg(feature = "std")]
    #[test]
    fn iso_zero_denominator_requires_zero_inv() {
        let six = Fp::from_hex("6");
        let x = Fp2 {
            c0: six.neg(),
            c1: six,
        };
        let (_, d1, _, _) = eval(&x);
        assert!(d1.is_zero(), "x = -6(1-u) is a root of x_den");
        // g'(x) is not a square in Fp2: the kernel points (x, +-y) are only
        // defined over Fp4, so no E2' point over Fp2 reaches this branch.
        // verify's infinity branch does not read y, so any y exercises it.
        assert_eq!(crate::sswu::g(&x).sqrt(), None);
        let y = Fp2 {
            c0: Fp::from_hex("7"),
            c1: Fp::from_hex("3"),
        };
        assert_eq!(compute_hint(&x), Fp2::ZERO);
        assert_eq!(verify(&x, &y, &Fp2::ZERO), Some(INFINITY));
        assert_eq!(verify(&x, &y, &Fp2::ONE), None);
        assert_eq!(verify(&x, &y.neg(), &Fp2::ZERO), Some(INFINITY));
    }
}
