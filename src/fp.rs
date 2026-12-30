//! BLS12-381 base field Fp: Montgomery form (R = 2^406) in 14 x 29-bit limbs.
//!
//! SBPF v3 has no 64x64 -> 128 high multiply, so products are kept below
//! 2^58 (29-bit limbs) and column sums accumulate in a u64 without carries
//! (see `gen/fp29.py`). Every `Fp` is normalized: limbs < 2^29 and value < p,
//! so equality is limb equality.

#[rustfmt::skip]
#[path = "fp29_gen.rs"]
mod kernels;

use kernels::{P, mont_mul, mont_redc, mont_sqr, prod, prod_kara, redc_cross, redc_diff};

const W: u32 = 29;
const M: u64 = (1 << W) - 1;
const N: usize = 14;

#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub struct Fp(pub(crate) [u64; N]);

/// Runs `$body` with `$i` bound to the constants 0..14.
macro_rules! unroll14 {
    ($i:ident, $body:block) => {
        unroll14!(@ $i, $body, 0 1 2 3 4 5 6 7 8 9 10 11 12 13)
    };
    (@ $i:ident, $body:block, $($n:literal)*) => {
        $({
            const $i: usize = $n;
            $body
        })*
    };
}

/// a >= p, for normalized limbs.
#[inline(always)]
fn geq_p(a: &[u64; N]) -> bool {
    let mut i = N;
    while i > 0 {
        i -= 1;
        if a[i] != P[i] {
            return a[i] > P[i];
        }
    }
    true
}

/// `a - p` for normalized `a >= p`.
#[inline(always)]
fn sub_p_in_place(a: &mut [u64; N]) {
    let mut borrow = 0u64;
    for i in 0..N {
        let v = a[i].wrapping_sub(P[i]).wrapping_sub(borrow);
        borrow = v >> 63;
        a[i] = v & M;
    }
}

/// Normalized `a` (< 2p) to `a mod p`.
#[inline(always)]
fn reduce_once(mut a: [u64; N]) -> [u64; N] {
    if geq_p(&a) {
        sub_p_in_place(&mut a);
    }
    a
}

/// 384-bit little-endian u64 words to 29-bit limbs (value must be < 2^406).
const fn limbs_from_u64s(x: &[u64; 6]) -> [u64; N] {
    let mut r = [0u64; N];
    let mut i = 0;
    while i < N {
        let bit = i * W as usize;
        let (w, s) = (bit / 64, bit % 64);
        let mut v = if w < 6 { x[w] >> s } else { 0 };
        if s + W as usize > 64 && w + 1 < 6 {
            v |= x[w + 1] << (64 - s);
        }
        r[i] = v & M;
        i += 1;
    }
    r
}

/// Normalized limbs (value < 2^384) to little-endian u64 words.
#[inline(always)]
fn u64s_from_limbs(l: &[u64; N]) -> [u64; 6] {
    let mut r = [0u64; 6];
    for (i, &v) in l.iter().enumerate() {
        let bit = i * W as usize;
        let (w, s) = (bit / 64, bit % 64);
        r[w] |= v << s;
        if s + W as usize > 64 && w + 1 < 6 {
            r[w + 1] |= v >> (64 - s);
        }
    }
    r
}

fn u64s_from_be(b: &[u8; 48]) -> [u64; 6] {
    let mut l = [0u64; 6];
    for (i, v) in l.iter_mut().enumerate() {
        *v = u64::from_be_bytes(b[40 - 8 * i..48 - 8 * i].try_into().unwrap());
    }
    l
}

fn be_from_u64s(l: &[u64; 6]) -> [u8; 48] {
    let mut o = [0u8; 48];
    for (i, v) in l.iter().enumerate() {
        o[40 - 8 * i..48 - 8 * i].copy_from_slice(&v.to_be_bytes());
    }
    o
}

/// Compile-time Montgomery multiplication (loop form; constants only).
const fn mont_mul_const(a: &[u64; N], b: &[u64; N]) -> [u64; N] {
    let mut t = [0u64; 2 * N];
    let mut i = 0;
    while i < N {
        let mut j = 0;
        while j < N {
            t[i + j] += a[i] * b[j];
            j += 1;
        }
        i += 1;
    }
    let mut i = 0;
    while i < N {
        let m = t[i].wrapping_mul(kernels::PINV) & M;
        let mut j = 0;
        while j < N {
            t[i + j] += m * P[j];
            j += 1;
        }
        t[i + 1] += t[i] >> W;
        i += 1;
    }
    let mut r = [0u64; N];
    let mut c = 0u64;
    let mut i = 0;
    while i < N {
        let v = t[N + i] + c;
        r[i] = v & M;
        c = v >> W;
        i += 1;
    }
    // Conditional subtraction of p.
    let mut s = [0u64; N];
    let mut borrow = 0u64;
    let mut i = 0;
    while i < N {
        let v = r[i].wrapping_sub(P[i]).wrapping_sub(borrow);
        borrow = v >> 63;
        s[i] = v & M;
        i += 1;
    }
    if borrow == 0 { s } else { r }
}

const fn hex_digit(c: u8) -> u64 {
    match c {
        b'0'..=b'9' => (c - b'0') as u64,
        b'a'..=b'f' => (c - b'a' + 10) as u64,
        b'A'..=b'F' => (c - b'A' + 10) as u64,
        _ => panic!("bad hex digit"),
    }
}

/// R^2 mod p.
const R2: [u64; N] = [
    364836782, 271699214, 48075752, 153248547, 242101458, 292048298, 292611547, 143533489,
    456549273, 475230023, 220175548, 41465471, 514222635, 12,
];

/// Signed REDC output (value in (-p, 2p), limb 13 signed) to `Fp`.
#[inline(always)]
fn normalize_signed(r: [i64; N]) -> Fp {
    let mut o = [0u64; N];
    if r[N - 1] < 0 {
        let mut c = 0i64;
        for i in 0..N {
            let v = r[i] + P[i] as i64 + c;
            o[i] = v as u64 & M;
            c = v >> W;
        }
        Fp(o)
    } else {
        for i in 0..N {
            o[i] = r[i] as u64;
        }
        Fp(reduce_once(o))
    }
}

/// `(a0 + a1 u)(b0 + b1 u)` with u^2 = -1: Karatsuba on unreduced column
/// products, two Montgomery reductions instead of three.
pub(crate) fn fp2_mul(a0: &Fp, a1: &Fp, b0: &Fp, b1: &Fp) -> (Fp, Fp) {
    let t0 = prod_kara(&a0.0, &b0.0);
    let t1 = prod_kara(&a1.0, &b1.0);
    // Limbs < 2^30, so columns stay < 14 * 2^60 (schoolbook: Karatsuba's
    // half sums would exceed 2^64).
    let sa: [u64; N] = core::array::from_fn(|i| a0.0[i] + a1.0[i]);
    let sb: [u64; N] = core::array::from_fn(|i| b0.0[i] + b1.0[i]);
    let t2 = prod(&sa, &sb);
    (
        normalize_signed(redc_diff(&t0, &t1)),
        Fp(reduce_once(redc_cross(&t0, &t1, &t2))),
    )
}

/// `(a0 + a1 u)^2 = (a0 + a1)(a0 - a1) + 2 a0 a1 u`. The sum and the
/// doubling are left unreduced (limbs < 2^30, value < 2p): the fused
/// multiply's columns stay < 42 * 2^58 and its output < 2p.
pub(crate) fn fp2_sqr(a0: &Fp, a1: &Fp) -> (Fp, Fp) {
    let s: [u64; N] = core::array::from_fn(|i| a0.0[i] + a1.0[i]);
    let d2: [u64; N] = core::array::from_fn(|i| a0.0[i] << 1);
    let diff = a0.sub(a1);
    (
        Fp(reduce_once(mont_mul(&s, &diff.0))),
        Fp(reduce_once(mont_mul(&d2, &a1.0))),
    )
}

impl Fp {
    pub const ZERO: Fp = Fp([0; N]);
    /// Montgomery form of 1 (R mod p).
    pub const ONE: Fp = Fp(mont_mul_const(&R2, &{
        let mut one = [0u64; N];
        one[0] = 1;
        one
    }));

    /// R = 2^406 mod p, the Montgomery radix, as a field element.
    pub const R: Fp = Fp(R2);
    /// R^-1 mod p (its Montgomery representative is 1).
    pub const R_INV: Fp = Fp({
        let mut one = [0u64; N];
        one[0] = 1;
        one
    });

    /// The element `v` (compile time).
    pub const fn from_u64(v: u64) -> Fp {
        Fp(mont_mul_const(&limbs_from_u64s(&[v, 0, 0, 0, 0, 0]), &R2))
    }

    /// The canonical element with big-endian hex digits `s` (compile time).
    pub const fn from_hex(s: &str) -> Fp {
        let s = s.as_bytes();
        let mut x = [0u64; 6];
        let mut i = 0;
        while i < s.len() {
            let d = hex_digit(s[s.len() - 1 - i]);
            x[i / 16] |= d << (4 * (i % 16));
            i += 1;
        }
        let l = limbs_from_u64s(&x);
        // Must be < p.
        let mut k = N;
        while k > 0 {
            k -= 1;
            if l[k] != P[k] {
                assert!(l[k] < P[k], "constant >= p");
                break;
            }
            assert!(k > 0, "constant >= p");
        }
        Fp(mont_mul_const(&l, &R2))
    }

    pub fn add(&self, o: &Fp) -> Fp {
        let mut r = [0u64; N];
        let mut c = 0u64;
        for i in 0..N {
            let v = self.0[i] + o.0[i] + c;
            r[i] = v & M;
            c = v >> W;
        }
        // p < 2^381, so the sum fits the 406-bit limbs (c == 0).
        if geq_p(&r) {
            sub_p_in_place(&mut r);
        }
        Fp(r)
    }

    pub fn sub(&self, o: &Fp) -> Fp {
        let mut r = [0u64; N];
        let mut borrow = 0u64;
        for i in 0..N {
            let v = self.0[i].wrapping_sub(o.0[i]).wrapping_sub(borrow);
            borrow = v >> 63;
            r[i] = v & M;
        }
        if borrow != 0 {
            let mut c = 0u64;
            for i in 0..N {
                let v = r[i] + P[i] + c;
                r[i] = v & M;
                c = v >> W;
            }
        }
        Fp(r)
    }

    pub fn neg(&self) -> Fp {
        if self.is_zero() {
            return *self;
        }
        let mut r = [0u64; N];
        let mut borrow = 0u64;
        for i in 0..N {
            let v = P[i].wrapping_sub(self.0[i]).wrapping_sub(borrow);
            borrow = v >> 63;
            r[i] = v & M;
        }
        Fp(r)
    }

    pub fn mul(&self, o: &Fp) -> Fp {
        Fp(reduce_once(mont_mul(&self.0, &o.0)))
    }

    pub fn square(&self) -> Fp {
        Fp(reduce_once(mont_sqr(&self.0)))
    }

    pub fn is_zero(&self) -> bool {
        self.0 == [0; N]
    }

    /// `self * k` for a small integer `k < 2^20`, without a Montgomery
    /// multiplication.
    #[cfg(test)]
    pub(crate) fn mul_small(&self, k: u64) -> Fp {
        assert!(k < 1 << 20);
        Fp::lincomb([(self, k as i64)])
    }

    /// `sum k_i v_i` for small signed `|k_i|` with `sum |k_i| < 2^20`: one
    /// pass of limb products, then a single reduction (offset by a multiple
    /// of p to make it non-negative, one quotient estimate from the top
    /// limbs, at most three final subtractions).
    #[inline(always)]
    pub(crate) fn lincomb<const K: usize>(terms: [(&Fp, i64); K]) -> Fp {
        let b: i64 = terms.iter().map(|(_, k)| k.abs()).sum();
        debug_assert!(b < 1 << 20);
        // value + b p in [0, 2 b p): |limb sums| < 2^50, and after carrying
        // the value < 2^402 fits the limbs. Unrolled so that constant
        // coefficients become immediates.
        let mut t = [0u64; N];
        let mut c = 0i64;
        unroll14!(I, {
            let mut v = b * P[I] as i64 + c;
            for (x, k) in terms.iter() {
                v += k * x.0[I] as i64;
            }
            t[I] = v as u64 & M;
            c = v >> W;
        });
        debug_assert_eq!(c, 0);
        // q <= v / p, short by at most 2 (top 53 bits over p's top 33 bits,
        // rounded up).
        let q = ((t[N - 1] << W) | t[N - 2]) / ((P[N - 1] << W) + P[N - 2] + 1);
        let mut c = 0i64;
        unroll14!(I, {
            let v = t[I] as i64 - (q * P[I]) as i64 + c;
            t[I] = v as u64 & M;
            c = v >> W;
        });
        debug_assert_eq!(c, 0);
        while geq_p(&t) {
            sub_p_in_place(&mut t);
        }
        Fp(t)
    }

    /// The canonical integer (out of Montgomery form), as 29-bit limbs.
    fn canonical_limbs(&self) -> [u64; N] {
        reduce_once(mont_redc(&self.0))
    }

    /// Parse a canonical big-endian element; `None` if >= p.
    pub fn from_bytes_be(b: &[u8; 48]) -> Option<Fp> {
        let l = limbs_from_u64s(&u64s_from_be(b));
        if geq_p(&l) {
            return None;
        }
        Some(Fp(reduce_once(mont_mul(&l, &R2))))
    }

    pub fn to_bytes_be(&self) -> [u8; 48] {
        be_from_u64s(&u64s_from_limbs(&self.canonical_limbs()))
    }

    /// Reduce a 512-bit big-endian integer mod p (for hash_to_field, L = 64).
    pub fn from_u512_be(b: &[u8; 64]) -> Fp {
        let mut w = [0u64; 9];
        for (i, v) in w.iter_mut().take(8).enumerate() {
            *v = u64::from_be_bytes(b[56 - 8 * i..64 - 8 * i].try_into().unwrap());
        }
        let mut v = [0u64; 18];
        for (i, l) in v.iter_mut().enumerate() {
            let bit = i * W as usize;
            let (k, s) = (bit / 64, bit % 64);
            let mut x = w[k] >> s;
            if s + W as usize > 64 {
                x |= w[k + 1] << (64 - s);
            }
            *l = x & M;
        }
        // Output <= 2p.
        let r = reduce_once(kernels::mont_from_u512(&v));
        Fp(reduce_once(r))
    }

    /// Parses the canonical big-endian encoding of the Montgomery
    /// representative `x * R mod p` (as written by
    /// [`to_mont_bytes_be`](Self::to_mont_bytes_be)) without a multiplication;
    /// `None` if >= p. A bijection on canonical encodings, like
    /// [`from_bytes_be`](Self::from_bytes_be).
    ///
    /// Equivalently: for canonical bytes of `v`, returns `v * R^-1`. Linear
    /// maps (sums, products with true constants) commute with that scaling,
    /// which lets cofactor clearing work on syscall outputs without leaving
    /// and re-entering Montgomery form.
    pub fn from_mont_bytes_be(b: &[u8; 48]) -> Option<Fp> {
        let l = limbs_from_u64s(&u64s_from_be(b));
        if geq_p(&l) {
            return None;
        }
        Some(Fp(l))
    }

    /// Canonical big-endian bytes of `self * R mod p` (no multiplication).
    pub fn to_mont_bytes_be(&self) -> [u8; 48] {
        be_from_u64s(&u64s_from_limbs(&self.0))
    }

    /// RFC 9380 sgn0 for m = 1: parity of the canonical integer.
    pub fn sgn0(&self) -> bool {
        self.canonical_limbs()[0] & 1 == 1
    }

    /// `self^e` through the `sol_big_mod_exp` syscall (SIMD-0012), on the
    /// raw Montgomery representative (see [`Exp`]).
    #[cfg(all(target_os = "solana", feature = "big-mod-exp"))]
    pub(crate) fn pow(&self, e: &Exp) -> Fp {
        /// `BigModExpParams` (solana-big-mod-exp): VM pointers and lengths.
        #[repr(C)]
        struct Params {
            base: *const u8,
            base_len: u64,
            exponent: *const u8,
            exponent_len: u64,
            modulus: *const u8,
            modulus_len: u64,
        }
        /// p, little-endian.
        const P_LE: [u8; 48] = [
            0xab, 0xaa, 0xff, 0xff, 0xff, 0xff, 0xfe, 0xb9, 0xff, 0xff, 0x53, 0xb1, 0xfe, 0xff,
            0xab, 0x1e, 0x24, 0xf6, 0xb0, 0xf6, 0xa0, 0xd2, 0x30, 0x67, 0xbf, 0x12, 0x85, 0xf3,
            0x84, 0x4b, 0x77, 0x64, 0xd7, 0xac, 0x4b, 0x43, 0xb6, 0xa7, 0x1b, 0x4b, 0x9a, 0xe6,
            0x7f, 0x39, 0xea, 0x11, 0x01, 0x1a,
        ];
        // SBF is little-endian, so the LE u64 words are the LE bytes the
        // syscall takes: no byte encoding or reversal.
        const _: () = assert!(cfg!(target_endian = "little"));
        let base = u64s_from_limbs(&self.0);
        let params = Params {
            base: base.as_ptr() as *const u8,
            base_len: 48,
            exponent: e.le.as_ptr(),
            exponent_len: 48,
            modulus: P_LE.as_ptr(),
            modulus_len: 48,
        };
        let mut out = [0u64; 6];
        // SAFETY: `params` points at three live 48-byte buffers and `out`
        // has room for the 48-byte (modulus-length) result.
        let rc = unsafe {
            solana_define_syscall::definitions::sol_big_mod_exp(
                &params as *const Params as *const u8,
                out.as_mut_ptr() as *mut u8,
            )
        };
        assert!(rc == 0, "sol_big_mod_exp failed");
        // The result is reduced mod p, so it is a canonical Montgomery
        // representative as it stands.
        Fp(limbs_from_u64s(&out)).mul(&e.fix)
    }

    /// `self^e`, square-and-multiply.
    #[cfg(not(target_os = "solana"))]
    pub(crate) fn pow(&self, e: &Exp) -> Fp {
        let mut r = Fp::ONE;
        for i in (0..6).rev() {
            for bit in (0..64).rev() {
                r = r.square();
                if (e.limbs[i] >> bit) & 1 == 1 {
                    r = r.mul(self);
                }
            }
        }
        match &e.post {
            Some(k) => r.mul(k),
            None => r,
        }
    }

    /// Inverse via Fermat (p-2); zero maps to zero. Compute mode only.
    #[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
    #[inline(never)]
    pub fn invert(&self) -> Fp {
        self.pow(&Exp::P_MINUS_2)
    }

    /// Square root (p = 3 mod 4: a^((p+1)/4)); `None` for non-residues.
    #[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
    #[inline(never)]
    pub fn sqrt(&self) -> Option<Fp> {
        let r = self.pow(&Exp::P_PLUS_1_DIV_4);
        if r.square() == *self { Some(r) } else { None }
    }
}

/// A fixed exponent for [`Fp::pow`]: limbs for the software path, the
/// little-endian bytes `sol_big_mod_exp` takes, and the Montgomery fix-up.
///
/// The syscall exponentiates the raw Montgomery representative `aR`, giving
/// `(aR)^e`, which as a Montgomery representative is the value
/// `a^e R^(e-1)`; one multiplication by `fix = R^(1-e)` yields `a^e` with no
/// conversion into or out of Montgomery form.
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
pub(crate) struct Exp {
    #[cfg_attr(target_os = "solana", allow(dead_code))]
    limbs: [u64; 6],
    #[cfg_attr(not(target_os = "solana"), allow(dead_code))]
    le: [u8; 48],
    #[cfg_attr(not(target_os = "solana"), allow(dead_code))]
    fix: Fp,
    /// A constant factor applied to the result, `self^e * post`. Onchain it
    /// is folded into `fix`, so it costs nothing.
    #[cfg_attr(target_os = "solana", allow(dead_code))]
    post: Option<Fp>,
}

#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
impl Exp {
    /// `p - 2`: Fermat inversion.
    pub(crate) const P_MINUS_2: Exp = Exp {
        limbs: [
            0xb9feffffffffaaa9,
            0x1eabfffeb153ffff,
            0x6730d2a0f6b0f624,
            0x64774b84f38512bf,
            0x4b1ba7b6434bacd7,
            0x1a0111ea397fe69a,
        ],
        le: [
            0xa9, 0xaa, 0xff, 0xff, 0xff, 0xff, 0xfe, 0xb9, 0xff, 0xff, 0x53, 0xb1, 0xfe, 0xff,
            0xab, 0x1e, 0x24, 0xf6, 0xb0, 0xf6, 0xa0, 0xd2, 0x30, 0x67, 0xbf, 0x12, 0x85, 0xf3,
            0x84, 0x4b, 0x77, 0x64, 0xd7, 0xac, 0x4b, 0x43, 0xb6, 0xa7, 0x1b, 0x4b, 0x9a, 0xe6,
            0x7f, 0x39, 0xea, 0x11, 0x01, 0x1a,
        ],
        fix: Fp::from_hex(
            "19ea66a2b13c5b3fb47e72f38a6de8fb36639944712d8c5c3976e2d09b54e6e2cd249131918b764fa20639a1d5bef7ae",
        ),
        post: None,
    };
    /// `(p + 1) / 4`: square root (p = 3 mod 4).
    pub(crate) const P_PLUS_1_DIV_4: Exp = Exp {
        limbs: [
            0xee7fbfffffffeaab,
            0x07aaffffac54ffff,
            0xd9cc34a83dac3d89,
            0xd91dd2e13ce144af,
            0x92c6e9ed90d2eb35,
            0x0680447a8e5ff9a6,
        ],
        le: [
            0xab, 0xea, 0xff, 0xff, 0xff, 0xbf, 0x7f, 0xee, 0xff, 0xff, 0x54, 0xac, 0xff, 0xff,
            0xaa, 0x07, 0x89, 0x3d, 0xac, 0x3d, 0xa8, 0x34, 0xcc, 0xd9, 0xaf, 0x44, 0xe1, 0x3c,
            0xe1, 0xd2, 0x1d, 0xd9, 0x35, 0xeb, 0xd2, 0x90, 0xed, 0xe9, 0xc6, 0x92, 0xa6, 0xf9,
            0x5f, 0x8e, 0x7a, 0x44, 0x80, 0x06,
        ],
        fix: Fp::from_hex(
            "1a0111ea397fe69a4b1ba7b6434bacd764774b84f3850abf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaaab",
        ),
        post: None,
    };
    /// `(p - 3) / 4`: `a^((p-3)/4)` gives the square root (`a·s`), the
    /// Legendre symbol (`a·s²`) and, for residues, the inverse square root.
    pub(crate) const P_MINUS_3_DIV_4: Exp = Exp {
        limbs: [
            0xee7fbfffffffeaaa,
            0x07aaffffac54ffff,
            0xd9cc34a83dac3d89,
            0xd91dd2e13ce144af,
            0x92c6e9ed90d2eb35,
            0x0680447a8e5ff9a6,
        ],
        le: [
            0xaa, 0xea, 0xff, 0xff, 0xff, 0xbf, 0x7f, 0xee, 0xff, 0xff, 0x54, 0xac, 0xff, 0xff,
            0xaa, 0x07, 0x89, 0x3d, 0xac, 0x3d, 0xa8, 0x34, 0xcc, 0xd9, 0xaf, 0x44, 0xe1, 0x3c,
            0xe1, 0xd2, 0x1d, 0xd9, 0x35, 0xeb, 0xd2, 0x90, 0xed, 0xe9, 0xc6, 0x92, 0xa6, 0xf9,
            0x5f, 0x8e, 0x7a, 0x44, 0x80, 0x06,
        ],
        fix: Fp::from_hex(
            "11cbb6b49d2e65bf995238aa399284d6cc0af3833198e3d9564e1cd0bd67a0987ba2d57175e2d829df22315848ef4beb",
        ),
        post: None,
    };
    /// `p - 2` with the result times 253/60: `a^(p-2) * 253/60`, the SSWU
    /// constant `-B'/A' = (253/60)(-1 + u)` folded into the inversion
    /// behind x1 (see `sswu::compute_pair`).
    pub(crate) const P_MINUS_2_C253_60: Exp = Exp {
        limbs: Exp::P_MINUS_2.limbs,
        le: Exp::P_MINUS_2.le,
        fix: Fp::from_hex(
            "7dc7bfa68f65b48364b78c4a3640dec50b91fc07cd6f1673532a08cef04eb7c4743ecc9500032e1eb26aebfbcc469b6",
        ),
        post: Some(Fp::from_hex(
            "11c4ff711ec210c74cec7f673684c72cc8eb1e458445999c64615cbacab4a8324828bbbad70a777747a173333332f8e8",
        )),
    };
    /// `(p - 3) / 4` with the result halved and the base taken as `2a`:
    /// `(2a)^((p-3)/4) * HALF_POW = a^((p-3)/4) / 2`, with
    /// `HALF_POW = 2^(-(p+1)/4)`. Lets the Fp2 square root work on
    /// `2 delta` and get `t/2` directly, with no multiplications by 1/2.
    pub(crate) const P_MINUS_3_DIV_4_HALVED: Exp = Exp {
        limbs: Exp::P_MINUS_3_DIV_4.limbs,
        le: Exp::P_MINUS_3_DIV_4.le,
        fix: Fp::from_hex(
            "14fed3f5120529f5deeaf2e6dc6ad7147da77167b60a5a56c64f25fbf8eae921a8d0cd4380f466c96940cff9b88728dc",
        ),
        post: Some(HALF_POW),
    };
}

/// `2^(-(p+1)/4)`; see [`Exp::P_MINUS_3_DIV_4_HALVED`].
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
const HALF_POW: Fp = Fp::from_hex(
    "6af0e0437ff400b6831e36d6bd17ffe48395dabc2d3435e77f76e17009241c5ee67992f72ec05f4c81084fbede3cc09",
);

/// `5^((p+1)/4)`: 5 = N(Z) is a non-residue, so this squares to `-5`.
#[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
pub(crate) const SQRT_MINUS_5: Fp = Fp::from_hex(
    "19cfaba0c258165d092f6bca9a081871e62a126c499340dc71c0e9527f923f3b299592a7a9503066cc5362484d96dd7",
);

#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::BigUint;
    use rand::{RngCore, SeedableRng, rngs::StdRng};

    pub(crate) const P_HEX: &str = "1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaaab";

    fn p() -> BigUint {
        BigUint::parse_bytes(P_HEX.as_bytes(), 16).unwrap()
    }

    fn to48(x: &BigUint) -> [u8; 48] {
        let v = x.to_bytes_be();
        let mut o = [0u8; 48];
        o[48 - v.len()..].copy_from_slice(&v);
        o
    }

    fn big(a: &Fp) -> BigUint {
        BigUint::from_bytes_be(&a.to_bytes_be())
    }

    /// Internal invariants: normalized limbs, value < p.
    fn check_inv(a: &Fp) {
        assert!(a.0.iter().all(|&l| l <= M), "limb overflow {:?}", a.0);
        assert!(!geq_p(&a.0), "not reduced");
    }

    pub(crate) fn rand_fp(rng: &mut StdRng) -> Fp {
        let mut b = [0u8; 64];
        rng.fill_bytes(&mut b);
        Fp::from_u512_be(&b)
    }

    /// The edge values 0, 1, 2, p-1, p-2, then `N - 5` random elements.
    fn samples<const N: usize>(seed: u64) -> [Fp; N] {
        let mut rng = StdRng::seed_from_u64(seed);
        let pm = |k: u8| Fp::from_bytes_be(&to48(&(p() - k))).unwrap();
        let edges = [Fp::ZERO, Fp::ONE, Fp::ONE.add(&Fp::ONE), pm(1), pm(2)];
        core::array::from_fn(|i| edges.get(i).copied().unwrap_or_else(|| rand_fp(&mut rng)))
    }

    #[test]
    fn mul_square_match_bigint() {
        let p = p();
        let s = samples::<305>(1);
        for a in &s {
            for b in s.iter().take(40) {
                let r = a.mul(b);
                check_inv(&r);
                assert_eq!(big(&r), big(a) * big(b) % &p);
            }
            let sq = a.square();
            check_inv(&sq);
            assert_eq!(big(&sq), big(a) * big(a) % &p);
        }
        let pm1 = Fp::from_bytes_be(&to48(&(&p - 1u8))).unwrap();
        assert_eq!(pm1.square(), Fp::ONE);
        assert_eq!(pm1.mul(&pm1), Fp::ONE);
    }

    #[test]
    fn add_sub_neg_match_bigint() {
        let p = p();
        let s = samples::<205>(2);
        for a in &s {
            for b in s.iter().take(40) {
                let (ba, bb) = (big(a), big(b));
                for (r, want) in [
                    (a.add(b), (&ba + &bb) % &p),
                    (a.sub(b), (&ba + &p - &bb) % &p),
                ] {
                    check_inv(&r);
                    assert_eq!(big(&r), want);
                }
            }
            let n = a.neg();
            check_inv(&n);
            assert_eq!(big(&n), (&p - big(a)) % &p);
        }
        assert!(Fp::ZERO.neg().is_zero());
    }

    #[test]
    fn bytes_roundtrip_bigint() {
        let mut rng = StdRng::seed_from_u64(10);
        let p = p();
        for _ in 0..2000 {
            let mut b = [0u8; 48];
            rng.fill_bytes(&mut b);
            b[0] &= 0x1f;
            let x = BigUint::from_bytes_be(&b);
            match Fp::from_bytes_be(&b) {
                Some(a) => {
                    assert!(x < p);
                    check_inv(&a);
                    assert_eq!(a.to_bytes_be(), b);
                }
                None => assert!(x >= p),
            }
        }
    }

    #[test]
    fn from_u512_reduces() {
        let mut rng = StdRng::seed_from_u64(3);
        let p = p();
        for _ in 0..2000 {
            let mut b = [0u8; 64];
            rng.fill_bytes(&mut b);
            let x = BigUint::from_bytes_be(&b) % &p;
            let a = Fp::from_u512_be(&b);
            check_inv(&a);
            assert_eq!(a.to_bytes_be(), to48(&x));
        }
        for fill in [0x00u8, 0xff] {
            assert_eq!(
                Fp::from_u512_be(&[fill; 64]).to_bytes_be(),
                to48(&(BigUint::from_bytes_be(&[fill; 64]) % &p))
            );
        }
    }

    #[test]
    fn from_hex_matches_bytes() {
        let a = Fp::from_hex(
            "11c4ff711ec210c74cec7f673684c72cc8eb1e458445999c64615cbacab4a8324828bbbad70a777747a173333332f8e8",
        );
        let b = BigUint::parse_bytes(b"11c4ff711ec210c74cec7f673684c72cc8eb1e458445999c64615cbacab4a8324828bbbad70a777747a173333332f8e8", 16).unwrap();
        assert_eq!(a.to_bytes_be(), to48(&b));
        assert_eq!(Fp::from_hex("1"), Fp::ONE);
        assert_eq!(Fp::from_hex("0"), Fp::ZERO);
    }

    #[test]
    fn mont_bytes_match_bigint() {
        let p = p();
        let r = BigUint::from(1u8) << 406;
        for a in samples::<505>(14) {
            let m = a.to_mont_bytes_be();
            assert_eq!(BigUint::from_bytes_be(&m), big(&a) * &r % &p);
            assert_eq!(Fp::from_mont_bytes_be(&m), Some(a));
            // v -> v R^-1 on canonical bytes.
            let v = a.to_bytes_be();
            let s = Fp::from_mont_bytes_be(&v).unwrap();
            check_inv(&s);
            assert_eq!(big(&s) * &r % &p, big(&a));
        }
        assert!(Fp::from_mont_bytes_be(&to48(&p)).is_none());
        assert!(Fp::from_mont_bytes_be(&[0xff; 48]).is_none());
        let pm1 = to48(&(&p - 1u8));
        assert_eq!(
            Fp::from_mont_bytes_be(&pm1).unwrap().to_mont_bytes_be(),
            pm1
        );
    }

    #[test]
    fn mul_small_matches_bigint() {
        let p = p();
        let ks = [0u64, 1, 2, 9, 12, 27, 216, 264, 11664, (1 << 20) - 1];
        for a in samples::<305>(15) {
            for k in ks.iter().copied().chain([a.0[0] & 0xfffff, a.0[1] & 0xfff]) {
                let r = a.mul_small(k);
                check_inv(&r);
                assert_eq!(big(&r), big(&a) * k % &p, "k = {k}");
            }
        }
    }

    /// The bound is a hard assert, not only a debug_assert.
    #[test]
    #[should_panic]
    fn mul_small_rejects_large_k() {
        Fp::ONE.mul_small(1 << 20);
    }

    #[test]
    fn lincomb_matches_bigint() {
        let p = p();
        let s = samples::<205>(16);
        for w in s.windows(4) {
            let ks = [
                [1i64, -1, 0, 0],
                [27, 486, -5832, -11664],
                [-1, -18, 264, 752],
                [-(1 << 18), (1 << 18) - 1, 1 << 17, -(1 << 17) + 1],
            ];
            for k in ks {
                let r = Fp::lincomb([(&w[0], k[0]), (&w[1], k[1]), (&w[2], k[2]), (&w[3], k[3])]);
                check_inv(&r);
                let mut want = BigUint::from(0u8);
                for (x, k) in w.iter().zip(k) {
                    let kk = BigUint::from(k.unsigned_abs());
                    want += if k < 0 {
                        (&p - big(x)) * kk
                    } else {
                        big(x) * kk
                    };
                }
                assert_eq!(big(&r), want % &p, "{k:?}");
            }
        }
    }

    #[test]
    fn small_constants() {
        assert_eq!(Fp::from_u64(304), Fp::from_hex("130"));
        assert_eq!(Fp::from_u64(1), Fp::ONE);
        assert_eq!(Fp::R.mul(&Fp::R_INV), Fp::ONE);
        let r = BigUint::from(1u8) << 406;
        assert_eq!(big(&Fp::R), &r % p());
    }

    #[test]
    fn rejects_non_canonical() {
        let pb = to48(&p());
        assert!(Fp::from_bytes_be(&pb).is_none());
        assert!(Fp::from_bytes_be(&[0xff; 48]).is_none());
        let pm1 = to48(&(p() - 1u8));
        assert_eq!(Fp::from_bytes_be(&pm1).unwrap().to_bytes_be(), pm1);
    }

    #[test]
    fn one_and_zero() {
        let mut one = [0u8; 48];
        one[47] = 1;
        assert_eq!(Fp::ONE.to_bytes_be(), one);
        assert_eq!(Fp::from_bytes_be(&one).unwrap(), Fp::ONE);
        assert_eq!(Fp::ZERO.to_bytes_be(), [0u8; 48]);
        assert!(Fp::ONE.sgn0());
        assert!(!Fp::ZERO.sgn0());
    }

    #[test]
    fn sgn0_matches_parity() {
        for a in samples::<505>(11) {
            assert_eq!(a.sgn0(), big(&a).bit(0));
        }
    }

    #[cfg(not(target_os = "solana"))]
    #[test]
    fn invert_and_sqrt() {
        let mut rng = StdRng::seed_from_u64(4);
        for _ in 0..50 {
            let a = rand_fp(&mut rng);
            assert_eq!(a.mul(&a.invert()), Fp::ONE);
            let s = a.square();
            let r = s.sqrt().unwrap();
            assert_eq!(r.square(), s);
        }
        // -1 is a non-residue mod p (p = 3 mod 4)
        assert!(Fp::ONE.neg().sqrt().is_none());
    }

    /// The scaled exponents' constants: `HALF_POW = 2^(-(p+1)/4)` and
    /// 253/60, each folded into the onchain fix-up, and
    /// `(2a)^e * HALF_POW = a^e / 2`.
    #[cfg(not(target_os = "solana"))]
    #[test]
    fn scaled_exponent_constants() {
        let two = Fp::ONE.add(&Fp::ONE);
        assert_eq!(two.pow(&Exp::P_PLUS_1_DIV_4).mul(&HALF_POW), Fp::ONE);
        assert_eq!(
            Exp::P_MINUS_3_DIV_4.fix.mul(&HALF_POW),
            Exp::P_MINUS_3_DIV_4_HALVED.fix
        );
        // 253/60, folded into the inversion's onchain fix-up.
        let c = Exp::P_MINUS_2_C253_60.post.unwrap();
        assert_eq!(c.mul(&Fp::from_hex("3c")), Fp::from_hex("fd"));
        assert_eq!(Exp::P_MINUS_2.fix.mul(&c), Exp::P_MINUS_2_C253_60.fix);
        let mut rng = StdRng::seed_from_u64(5);
        for _ in 0..10 {
            let a = rand_fp(&mut rng);
            let half = a.pow(&Exp::P_MINUS_3_DIV_4).mul(&two.invert());
            assert_eq!(a.add(&a).pow(&Exp::P_MINUS_3_DIV_4_HALVED), half);
        }
    }
}
