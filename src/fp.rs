//! BLS12-381 base field Fp (Montgomery form, 6x64-bit limbs).

#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub struct Fp(pub(crate) [u64; 6]);

const P: [u64; 6] = [
    0xb9feffffffffaaab,
    0x1eabfffeb153ffff,
    0x6730d2a0f6b0f624,
    0x64774b84f38512bf,
    0x4b1ba7b6434bacd7,
    0x1a0111ea397fe69a,
];
/// -p^{-1} mod 2^64.
const INV: u64 = 0x89f3fffcfffcfffd;
/// R mod p, R = 2^384.
const R1: [u64; 6] = [
    0x760900000002fffd,
    0xebf4000bc40c0002,
    0x5f48985753c758ba,
    0x77ce585370525745,
    0x5c071a97a256ec6d,
    0x15f65ec3fa80e493,
];
/// R^2 mod p.
const R2: [u64; 6] = [
    0xf4df1f341c341746,
    0x0a76e6a609d104f1,
    0x8de5476c4c95b6d5,
    0x67eb88a9939d83c0,
    0x9a793e85b519952d,
    0x11988fe592cae3aa,
];

#[inline(always)]
fn adc(a: u64, b: u64, carry: u64) -> (u64, u64) {
    let t = a as u128 + b as u128 + carry as u128;
    (t as u64, (t >> 64) as u64)
}

#[inline(always)]
fn sbb(a: u64, b: u64, borrow: u64) -> (u64, u64) {
    let t = (a as u128).wrapping_sub(b as u128 + borrow as u128);
    (t as u64, (t >> 127) as u64)
}

/// a >= p (as plain integers).
fn geq_p(a: &[u64; 6]) -> bool {
    let mut i = 6;
    while i > 0 {
        i -= 1;
        if a[i] != P[i] {
            return a[i] > P[i];
        }
    }
    true
}

fn sub_p(a: &[u64; 6]) -> [u64; 6] {
    let mut r = [0u64; 6];
    let mut b = 0;
    for i in 0..6 {
        let (v, nb) = sbb(a[i], P[i], b);
        r[i] = v;
        b = nb;
    }
    r
}

/// CIOS Montgomery multiplication: a*b*R^{-1} mod p, for a*b < p*R.
fn mont_mul(a: &[u64; 6], b: &[u64; 6]) -> [u64; 6] {
    let mut t = [0u64; 8];
    for i in 0..6 {
        let mut c = 0u64;
        for j in 0..6 {
            let v = t[j] as u128 + (a[j] as u128) * (b[i] as u128) + c as u128;
            t[j] = v as u64;
            c = (v >> 64) as u64;
        }
        let (v, c2) = adc(t[6], c, 0);
        t[6] = v;
        t[7] = c2;

        let m = t[0].wrapping_mul(INV);
        let v = t[0] as u128 + (m as u128) * (P[0] as u128);
        let mut c = (v >> 64) as u64;
        for j in 1..6 {
            let v = t[j] as u128 + (m as u128) * (P[j] as u128) + c as u128;
            t[j - 1] = v as u64;
            c = (v >> 64) as u64;
        }
        let (v, c2) = adc(t[6], c, 0);
        t[5] = v;
        t[6] = t[7] + c2;
    }
    let r = [t[0], t[1], t[2], t[3], t[4], t[5]];
    if t[6] != 0 || geq_p(&r) {
        sub_p(&r)
    } else {
        r
    }
}

impl Fp {
    pub const ZERO: Fp = Fp([0; 6]);
    /// Montgomery form of 1.
    pub const ONE: Fp = Fp(R1);

    pub fn add(&self, o: &Fp) -> Fp {
        let mut r = [0u64; 6];
        let mut c = 0;
        for i in 0..6 {
            let (v, nc) = adc(self.0[i], o.0[i], c);
            r[i] = v;
            c = nc;
        }
        // p < 2^381 so the sum never overflows 384 bits.
        if geq_p(&r) {
            r = sub_p(&r);
        }
        Fp(r)
    }

    pub fn sub(&self, o: &Fp) -> Fp {
        let mut r = [0u64; 6];
        let mut b = 0;
        for i in 0..6 {
            let (v, nb) = sbb(self.0[i], o.0[i], b);
            r[i] = v;
            b = nb;
        }
        if b != 0 {
            let mut c = 0;
            for i in 0..6 {
                let (v, nc) = adc(r[i], P[i], c);
                r[i] = v;
                c = nc;
            }
        }
        Fp(r)
    }

    pub fn neg(&self) -> Fp {
        Fp::ZERO.sub(self)
    }

    pub fn mul(&self, o: &Fp) -> Fp {
        Fp(mont_mul(&self.0, &o.0))
    }

    pub fn square(&self) -> Fp {
        self.mul(self)
    }

    pub fn is_zero(&self) -> bool {
        self.0 == [0; 6]
    }

    /// Big-endian canonical bytes to limbs (little-endian u64s).
    fn limbs_from_be(b: &[u8; 48]) -> [u64; 6] {
        let mut l = [0u64; 6];
        for i in 0..6 {
            let mut w = [0u8; 8];
            w.copy_from_slice(&b[40 - 8 * i..48 - 8 * i]);
            l[i] = u64::from_be_bytes(w);
        }
        l
    }

    /// Parse a canonical big-endian element; `None` if >= p.
    pub fn from_bytes_be(b: &[u8; 48]) -> Option<Fp> {
        let l = Self::limbs_from_be(b);
        if geq_p(&l) {
            return None;
        }
        Some(Fp(mont_mul(&l, &R2)))
    }

    fn to_limbs(&self) -> [u64; 6] {
        mont_mul(&self.0, &[1, 0, 0, 0, 0, 0])
    }

    pub fn to_bytes_be(&self) -> [u8; 48] {
        let l = self.to_limbs();
        let mut o = [0u8; 48];
        for i in 0..6 {
            o[40 - 8 * i..48 - 8 * i].copy_from_slice(&l[i].to_be_bytes());
        }
        o
    }

    /// Reduce a 512-bit big-endian integer mod p (for hash_to_field, L = 64).
    pub fn from_u512_be(b: &[u8; 64]) -> Fp {
        let mut lo = [0u8; 48];
        lo.copy_from_slice(&b[16..]);
        let lo = Self::limbs_from_be(&lo);
        let mut hi = [0u64; 6];
        hi[1] = u64::from_be_bytes(b[0..8].try_into().unwrap());
        hi[0] = u64::from_be_bytes(b[8..16].try_into().unwrap());
        // lo < 2^384 and R2 < p, so lo*R2 < p*R: mont_mul yields Mont(lo mod p).
        let lo_m = Fp(mont_mul(&lo, &R2));
        // Mont(hi), then multiply by Mont(R) = R2 to get Mont(hi * 2^384).
        let hi_m = Fp(mont_mul(&hi, &R2));
        let hi_shifted = hi_m.mul(&Fp(R2));
        lo_m.add(&hi_shifted)
    }

    /// RFC 9380 sgn0 for m = 1: parity of the canonical integer.
    pub fn sgn0(&self) -> bool {
        self.to_limbs()[0] & 1 == 1
    }

    #[cfg(feature = "std")]
    fn pow(&self, e: &[u64; 6]) -> Fp {
        let mut r = Fp::ONE;
        for i in (0..6).rev() {
            for bit in (0..64).rev() {
                r = r.square();
                if (e[i] >> bit) & 1 == 1 {
                    r = r.mul(self);
                }
            }
        }
        r
    }

    /// Inverse via Fermat (p-2); zero maps to zero. Compute mode only.
    #[cfg(feature = "std")]
    pub fn invert(&self) -> Fp {
        const E: [u64; 6] = [
            0xb9feffffffffaaa9,
            0x1eabfffeb153ffff,
            0x6730d2a0f6b0f624,
            0x64774b84f38512bf,
            0x4b1ba7b6434bacd7,
            0x1a0111ea397fe69a,
        ];
        self.pow(&E)
    }

    /// Square root (p = 3 mod 4: a^((p+1)/4)); `None` for non-residues.
    #[cfg(feature = "std")]
    pub fn sqrt(&self) -> Option<Fp> {
        const E: [u64; 6] = [
            0xee7fbfffffffeaab,
            0x07aaffffac54ffff,
            0xd9cc34a83dac3d89,
            0xd91dd2e13ce144af,
            0x92c6e9ed90d2eb35,
            0x0680447a8e5ff9a6,
        ];
        let r = self.pow(&E);
        if r.square() == *self {
            Some(r)
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use num_bigint::BigUint;
    use rand::{rngs::StdRng, RngCore, SeedableRng};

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

    pub(crate) fn rand_fp(rng: &mut StdRng) -> Fp {
        let mut b = [0u8; 64];
        rng.fill_bytes(&mut b);
        Fp::from_u512_be(&b)
    }

    #[test]
    fn mul_matches_bigint() {
        let mut rng = StdRng::seed_from_u64(1);
        let p = p();
        for _ in 0..1000 {
            let (a, b) = (rand_fp(&mut rng), rand_fp(&mut rng));
            let ab = BigUint::from_bytes_be(&a.to_bytes_be())
                * BigUint::from_bytes_be(&b.to_bytes_be())
                % &p;
            assert_eq!(a.mul(&b).to_bytes_be(), to48(&ab));
            assert_eq!(a.square(), a.mul(&a));
        }
    }

    #[test]
    fn add_sub_neg_match_bigint() {
        let mut rng = StdRng::seed_from_u64(2);
        let p = p();
        for _ in 0..1000 {
            let (a, b) = (rand_fp(&mut rng), rand_fp(&mut rng));
            let (ba, bb) = (
                BigUint::from_bytes_be(&a.to_bytes_be()),
                BigUint::from_bytes_be(&b.to_bytes_be()),
            );
            assert_eq!(a.add(&b).to_bytes_be(), to48(&((&ba + &bb) % &p)));
            assert_eq!(a.sub(&b).to_bytes_be(), to48(&((&ba + &p - &bb) % &p)));
            assert_eq!(a.neg().to_bytes_be(), to48(&((&p - &ba) % &p)));
        }
        assert!(Fp::ZERO.neg().is_zero());
    }

    #[test]
    fn from_u512_reduces() {
        let mut rng = StdRng::seed_from_u64(3);
        let p = p();
        for _ in 0..1000 {
            let mut b = [0u8; 64];
            rng.fill_bytes(&mut b);
            let x = BigUint::from_bytes_be(&b) % &p;
            assert_eq!(Fp::from_u512_be(&b).to_bytes_be(), to48(&x));
        }
        assert_eq!(
            Fp::from_u512_be(&[0xff; 64]).to_bytes_be(),
            to48(&(((BigUint::from(1u8) << 512) - 1u8) % &p))
        );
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
    }

    #[cfg(feature = "std")]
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
}
