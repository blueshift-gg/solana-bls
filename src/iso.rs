//! RFC 9380 Appendix E.3: the 3-isogeny E2' -> E2. Coefficients are the RFC's
//! k_(i,j) (Montgomery form); several have the shapes c(1+u), cu or c(1-u),
//! which are multiplied with 2 (or 0) Fp multiplications instead of 3.

use crate::{encode_g2, Fp, Fp2, INFINITY};

/// k_(1,0) = K10 (1 + u)
const K10: Fp = Fp::from_hex("5c759507e8e333ebb5b7a9a47d7ed8532c52d39fd3a042a88b58423c50ae15d5c2638e343d9c71c6238aaaaaaaa97d6");
/// k_(1,1) = K11 u
const K11: Fp = Fp::from_hex("11560bf17baa99bc32126fced787c88f984f87adf7ae0c7f9a208c6b4f20a4181472aaa9cb8d555526a9ffffffffc71a");
/// k_(1,2).c0
const K12_0: Fp = Fp::from_hex("11560bf17baa99bc32126fced787c88f984f87adf7ae0c7f9a208c6b4f20a4181472aaa9cb8d555526a9ffffffffc71e");
/// k_(1,2).c1
const K12_1: Fp = Fp::from_hex("8ab05f8bdd54cde190937e76bc3e447cc27c3d6fbd7063fcd104635a790520c0a395554e5c6aaaa9354ffffffffe38d");
/// k_(1,3) = K13
const K13: Fp = Fp::from_hex("171d6541fa38ccfaed6dea691f5fb614cb14b4e7f4e810aa22d6108f142b85757098e38d0f671c7188e2aaaaaaaa5ed1");
/// k_(2,0) = K20 u (k_(2,1) = 12 (1 - u))
const K20: Fp = Fp::from_hex("1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaa63");
/// k_(3,0) = K30 (1 + u)
const K30: Fp = Fp::from_hex("1530477c7ab4113b59a4c18b076d11930f7da5d4a07f649bf54439d87d27e500fc8c25ebf8c92f6812cfc71c71c6d706");
/// k_(3,1) = K31 u
const K31: Fp = Fp::from_hex("5c759507e8e333ebb5b7a9a47d7ed8532c52d39fd3a042a88b58423c50ae15d5c2638e343d9c71c6238aaaaaaaa97be");
/// k_(3,2).c0
const K32_0: Fp = Fp::from_hex("11560bf17baa99bc32126fced787c88f984f87adf7ae0c7f9a208c6b4f20a4181472aaa9cb8d555526a9ffffffffc71c");
/// k_(3,2).c1
const K32_1: Fp = Fp::from_hex("8ab05f8bdd54cde190937e76bc3e447cc27c3d6fbd7063fcd104635a790520c0a395554e5c6aaaa9354ffffffffe38f");
/// k_(3,3) = K33
const K33: Fp = Fp::from_hex("124c9ad43b6cf79bfbf7043de3811ad0761b0f37a1e26286b0e977c69aa274524e79097a56dc4bd9e1b371c71c718b10");
/// k_(4,0) = K40 (1 + u)
const K40: Fp = Fp::from_hex("1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffa8fb");
/// k_(4,1) = K41 u (k_(4,2) = 18 (1 - u))
const K41: Fp = Fp::from_hex("1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffa9d3");

const K12: Fp2 = Fp2 {
    c0: K12_0,
    c1: K12_1,
};
const K32: Fp2 = Fp2 {
    c0: K32_0,
    c1: K32_1,
};

/// n * c(1 - u) * (a + bu) / c = n((a + b) + (b - a)u) for small n, via additions.
fn mul_1mu_small(a: &Fp2, n: u32) -> Fp2 {
    let s = a.c0.add(&a.c1);
    let d = a.c1.sub(&a.c0);
    // MSB-first double-and-add.
    let times = |v: Fp| {
        let mut acc = Fp::ZERO;
        for bit in (0..32 - n.leading_zeros()).rev() {
            acc = acc.add(&acc);
            if (n >> bit) & 1 == 1 {
                acc = acc.add(&v);
            }
        }
        acc
    };
    Fp2 {
        c0: times(s),
        c1: times(d),
    }
}

/// Adds `c(1 + u)` to `a`.
fn add_1u(a: &Fp2, c: &Fp) -> Fp2 {
    Fp2 {
        c0: a.c0.add(c),
        c1: a.c1.add(c),
    }
}

/// `(x_num, x_den, y_num, y_den)` at x' (21 Fp multiplications).
pub fn eval(x: &Fp2) -> (Fp2, Fp2, Fp2, Fp2) {
    let x2 = x.square();
    let x3 = x2.mul(x);
    let xnum = add_1u(
        &x.mul_fp_u(&K11).add(&x2.mul(&K12)).add(&x3.mul_fp(&K13)),
        &K10,
    );
    let mut xden = x2.add(&mul_1mu_small(x, 12));
    xden.c1 = xden.c1.add(&K20);
    let ynum = add_1u(
        &x.mul_fp_u(&K31).add(&x2.mul(&K32)).add(&x3.mul_fp(&K33)),
        &K30,
    );
    let yden = add_1u(
        &x3.add(&mul_1mu_small(&x2, 18)).add(&x.mul_fp_u(&K41)),
        &K40,
    );
    (xnum, xden, ynum, yden)
}

/// Maps the E2' point (x', y') to E2 given `inv = inv0(x_den * y_den)`,
/// returning BE Zcash uncompressed bytes (infinity if the denominator is 0),
/// or `None` if the hint is wrong.
pub fn verify(x: &Fp2, y: &Fp2, inv: &Fp2) -> Option<[u8; 192]> {
    let (xnum, xden, ynum, yden) = eval(x);
    let d = xden.mul(&yden);
    if d.is_zero() {
        return if inv.is_zero() { Some(INFINITY) } else { None };
    }
    if d.mul(inv) != Fp2::ONE {
        return None;
    }
    // 1/x_den = y_den * inv, 1/y_den = x_den * inv.
    let xo = xnum.mul(&yden.mul(inv));
    let yo = y.mul(&ynum).mul(&xden.mul(inv));
    Some(encode_g2(&xo, &yo))
}

/// Compute mode: `inv0(x_den * y_den)` at x'.
#[cfg(feature = "std")]
pub fn compute_hint(x: &Fp2) -> Fp2 {
    let (_, xden, _, yden) = eval(x);
    xden.mul(&yden).invert()
}
