//! RFC 9380 Appendix E.3: the 3-isogeny E2' -> E2. Coefficients are the RFC's
//! k_(i,j) (Montgomery form); several have the shapes c(1+u), cu or c(1-u),
//! which are multiplied with 2 (or 0) Fp multiplications instead of 3.

use crate::{encode_g2, Fp, Fp2, INFINITY};

/// k_(1,0) = K10 (1 + u)
const K10: Fp = Fp([
    0x47f671c71ce05e62,
    0x06dd57071206393e,
    0x7c80cd2af3fd71a2,
    0x048103ea9e6cd062,
    0xc54516acc8d037f6,
    0x13808f550920ea41,
]);
/// k_(1,1) = K11 u
const K11: Fp = Fp([
    0x5fe55555554c71d0,
    0x873fffdd236aaaa3,
    0x6a6b4619b26ef918,
    0x21c2888408874945,
    0x2836cda7028cabc5,
    0x0ac73310a7fd5abd,
]);
/// k_(1,2).c0
const K12_0: Fp = Fp([
    0x0a0c5555555971c3,
    0xdb0c00101f9eaaae,
    0xb1fb2f941d797997,
    0xd3960742ef416e1c,
    0xb70040e2c20556f4,
    0x149d7861e581393b,
]);
/// k_(1,2).c1
const K12_1: Fp = Fp([
    0xaff2aaaaaaa638e8,
    0x439fffee91b55551,
    0xb535a30cd9377c8c,
    0x90e144420443a4a2,
    0x941b66d3814655e2,
    0x0563998853fead5e,
]);
/// k_(1,3) = K13
const K13: Fp = Fp([
    0x40aac71c71c725ed,
    0x190955557a84e38e,
    0xd817050a8f41abc3,
    0xd86485d4c87f6fb1,
    0x696eb479f885d059,
    0x198e1a74328002d2,
]);
/// k_(2,0) = K20 u (k_(2,1) = 12 (1 - u))
const K20: Fp = Fp([
    0x1f3affffff13ab97,
    0xf25bfc611da3ff3e,
    0xca3757cb3819b208,
    0x3e6427366f8cec18,
    0x03977bc86095b089,
    0x04f69db13f39a952,
]);
/// k_(3,0) = K30 (1 + u)
const K30: Fp = Fp([
    0x96d8f684bdfc77be,
    0xb530e4f43b66d0e2,
    0x184a88ff379652fd,
    0x57cb23ecfae804e1,
    0x0fd2e39eada3eba9,
    0x08c8055e31c5d5c3,
]);
/// k_(3,1) = K31 u
const K31: Fp = Fp([
    0xbf0a71c71c91b406,
    0x4d6d55d28b7638fd,
    0x9d82f98e5f205aee,
    0xa27aa27b1d1a18d5,
    0x02c3b2b2d2938e86,
    0x0c7d13420b09807f,
]);
/// k_(3,2).c0
const K32_0: Fp = Fp([
    0xd7f9555555531c74,
    0x21cffff748daaaa8,
    0x5a9ad1866c9bbe46,
    0x4870a2210221d251,
    0x4a0db369c0a32af1,
    0x02b1ccc429ff56af,
]);
/// k_(3,2).c1
const K32_1: Fp = Fp([
    0xe205aaaaaaac8e37,
    0xfcdc000768795556,
    0x0c96011a8a1537dd,
    0x1c06a963f163406e,
    0x010df44c82a881e6,
    0x174f45260f808feb,
]);
/// k_(3,3) = K33
const K33: Fp = Fp([
    0xa470bda12f67f35c,
    0xc0fe38e23327b425,
    0xc9d3d0f2c6f0678d,
    0x1c55c9935b5a982e,
    0x27f6c0e2f0746764,
    0x117c5e6e28aa9054,
]);
/// k_(4,0) = K40 (1 + u)
const K40: Fp = Fp([
    0x0162fffffa765adf,
    0x8f7bea480083fb75,
    0x561b3c2259e93611,
    0x11e19fc1a9c875d5,
    0xca713efc00367660,
    0x03c6a03d41da1151,
]);
/// k_(4,1) = K41 u (k_(4,2) = 18 (1 - u))
const K41: Fp = Fp([
    0x5db0fffffd3b02c5,
    0xd713f52358ebfdba,
    0x5ea60761a84d161a,
    0xbb2c75a34ea6c44a,
    0x0ac6735921c1119b,
    0x0ee3d913bdacfbf6,
]);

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
