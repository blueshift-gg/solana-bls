//! BLS12-381 quadratic extension Fp2 = Fp[u]/(u^2 + 1).
use crate::fp::Fp;

#[derive(Copy, Clone, PartialEq, Eq, Debug)]
pub struct Fp2 {
    pub c0: Fp,
    pub c1: Fp,
}

impl Fp2 {
    pub const ZERO: Fp2 = Fp2 {
        c0: Fp::ZERO,
        c1: Fp::ZERO,
    };
    pub const ONE: Fp2 = Fp2 {
        c0: Fp::ONE,
        c1: Fp::ZERO,
    };

    /// R^-1 (see [`Fp::R_INV`]).
    pub const R_INV: Fp2 = Fp2 {
        c0: Fp::R_INV,
        c1: Fp::ZERO,
    };

    pub fn add(&self, o: &Fp2) -> Fp2 {
        Fp2 {
            c0: self.c0.add(&o.c0),
            c1: self.c1.add(&o.c1),
        }
    }

    pub fn sub(&self, o: &Fp2) -> Fp2 {
        Fp2 {
            c0: self.c0.sub(&o.c0),
            c1: self.c1.sub(&o.c1),
        }
    }

    pub fn neg(&self) -> Fp2 {
        Fp2 {
            c0: self.c0.neg(),
            c1: self.c1.neg(),
        }
    }

    /// Karatsuba with u^2 = -1 (lazy reduction, see [`crate::fp::fp2_mul`]).
    pub fn mul(&self, o: &Fp2) -> Fp2 {
        let (c0, c1) = crate::fp::fp2_mul(&self.c0, &self.c1, &o.c0, &o.c1);
        Fp2 { c0, c1 }
    }

    /// (a+b)(a-b) + 2ab*u.
    pub fn square(&self) -> Fp2 {
        let (c0, c1) = crate::fp::fp2_sqr(&self.c0, &self.c1);
        Fp2 { c0, c1 }
    }

    /// `self * k` for a small integer `k < 2^20` (no multiplications).
    #[cfg(test)]
    pub(crate) fn mul_small(&self, k: u64) -> Fp2 {
        Fp2 {
            c0: self.c0.mul_small(k),
            c1: self.c1.mul_small(k),
        }
    }

    /// `self * u = -c1 + c0 u`.
    pub fn mul_u(&self) -> Fp2 {
        Fp2 {
            c0: self.c1.neg(),
            c1: self.c0,
        }
    }

    /// `self * (1 - u) = (c0 + c1) + (c1 - c0) u`.
    pub fn mul_1mu(&self) -> Fp2 {
        Fp2 {
            c0: self.c0.add(&self.c1),
            c1: self.c1.sub(&self.c0),
        }
    }

    /// Multiply by a base-field element (2 Fp multiplications).
    pub fn mul_fp(&self, c: &Fp) -> Fp2 {
        Fp2 {
            c0: self.c0.mul(c),
            c1: self.c1.mul(c),
        }
    }

    /// Multiply by `c * u` (2 Fp multiplications).
    pub fn mul_fp_u(&self, c: &Fp) -> Fp2 {
        Fp2 {
            c0: self.c1.mul(c).neg(),
            c1: self.c0.mul(c),
        }
    }

    /// Frobenius endomorphism: `c0 - c1 u`.
    pub fn conjugate(&self) -> Fp2 {
        Fp2 {
            c0: self.c0,
            c1: self.c1.neg(),
        }
    }

    pub fn is_zero(&self) -> bool {
        self.c0.is_zero() && self.c1.is_zero()
    }

    /// `c0 || c1`, each canonical 48-byte big-endian; `None` if either >= p.
    pub fn from_bytes_be(b: &[u8; 96]) -> Option<Fp2> {
        let c0 = Fp::from_bytes_be(b[..48].try_into().unwrap())?;
        let c1 = Fp::from_bytes_be(b[48..].try_into().unwrap())?;
        Some(Fp2 { c0, c1 })
    }

    pub fn to_bytes_be(&self) -> [u8; 96] {
        let mut o = [0u8; 96];
        o[..48].copy_from_slice(&self.c0.to_bytes_be());
        o[48..].copy_from_slice(&self.c1.to_bytes_be());
        o
    }

    /// RFC 9380 sgn0 for m = 2.
    pub fn sgn0(&self) -> bool {
        // Short-circuits: c1's parity (a conversion) only when c0 == 0.
        self.c0.sgn0() || (self.c0.is_zero() && self.c1.sgn0())
    }

    /// Inverse via the norm; zero maps to zero. Compute mode only.
    #[cfg(feature = "std")]
    pub fn invert(&self) -> Fp2 {
        let t = self.c0.square().add(&self.c1.square()).invert();
        Fp2 {
            c0: self.c0.mul(&t),
            c1: self.c1.mul(&t).neg(),
        }
    }

    /// Square root by the complex method. Compute mode only.
    #[cfg(feature = "std")]
    pub fn sqrt(&self) -> Option<Fp2> {
        let (a0, a1) = (self.c0, self.c1);
        if a1.is_zero() {
            return match a0.sqrt() {
                Some(s) => Some(Fp2 {
                    c0: s,
                    c1: Fp::ZERO,
                }),
                None => a0.neg().sqrt().map(|s| Fp2 {
                    c0: Fp::ZERO,
                    c1: s,
                }),
            };
        }
        let alpha = a0.square().add(&a1.square()).sqrt()?;
        let two_inv = Fp::ONE.add(&Fp::ONE).invert();
        let mut delta = a0.add(&alpha).mul(&two_inv);
        let x0 = match delta.sqrt() {
            Some(x) => x,
            None => {
                delta = a0.sub(&alpha).mul(&two_inv);
                delta.sqrt()?
            }
        };
        let x1 = a1.mul(&x0.add(&x0).invert());
        let r = Fp2 { c0: x0, c1: x1 };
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
    use rand::{rngs::StdRng, RngCore, SeedableRng};

    fn small(n: u8) -> Fp {
        let mut b = [0u8; 48];
        b[47] = n;
        Fp::from_bytes_be(&b).unwrap()
    }

    fn rand_fp2(rng: &mut StdRng) -> Fp2 {
        let mut b = [0u8; 64];
        rng.fill_bytes(&mut b);
        let c0 = Fp::from_u512_be(&b);
        rng.fill_bytes(&mut b);
        Fp2 {
            c0,
            c1: Fp::from_u512_be(&b),
        }
    }

    #[test]
    fn u_squared_is_minus_one() {
        let u = Fp2 {
            c0: Fp::ZERO,
            c1: Fp::ONE,
        };
        assert_eq!(u.square(), Fp2::ONE.neg());
        assert_eq!(u.mul(&u), Fp2::ONE.neg());
    }

    /// Lazy-reduced mul vs the textbook formula on Fp, including edge values.
    #[test]
    fn mul_matches_fp_formula() {
        let mut rng = StdRng::seed_from_u64(12);
        let pm1 = Fp::ONE.neg();
        let mut v = std::vec![Fp::ZERO, Fp::ONE, pm1, pm1.add(&pm1)];
        v.extend((0..12).map(|_| rand_fp2(&mut rng).c0));
        for a0 in &v {
            for a1 in &v {
                for (b0, b1) in [(a1, a0), (&pm1, &pm1), (a0, &Fp::ZERO), (&Fp::ZERO, a1)] {
                    let (a, b) = (Fp2 { c0: *a0, c1: *a1 }, Fp2 { c0: *b0, c1: *b1 });
                    let want = Fp2 {
                        c0: a0.mul(b0).sub(&a1.mul(b1)),
                        c1: a0.mul(b1).add(&a1.mul(b0)),
                    };
                    assert_eq!(a.mul(&b), want);
                }
            }
        }
    }

    #[test]
    fn square_matches_fp_formula() {
        let mut rng = StdRng::seed_from_u64(13);
        let pm1 = Fp::ONE.neg();
        let mut v = std::vec![Fp::ZERO, Fp::ONE, pm1, pm1.add(&pm1)];
        v.extend((0..20).map(|_| rand_fp2(&mut rng).c0));
        for a0 in &v {
            for a1 in &v {
                let a = Fp2 { c0: *a0, c1: *a1 };
                let want = Fp2 {
                    c0: a0.square().sub(&a1.square()),
                    c1: a0.mul(a1).add(&a0.mul(a1)),
                };
                assert_eq!(a.square(), want);
            }
        }
    }

    #[test]
    fn ring_laws() {
        let mut rng = StdRng::seed_from_u64(5);
        for _ in 0..200 {
            let (a, b, c) = (rand_fp2(&mut rng), rand_fp2(&mut rng), rand_fp2(&mut rng));
            assert_eq!(a.mul(&b), b.mul(&a));
            assert_eq!(a.mul(&b.add(&c)), a.mul(&b).add(&a.mul(&c)));
            assert_eq!(a.square(), a.mul(&a));
            assert_eq!(a.sub(&b).add(&b), a);
            assert_eq!(a.add(&a.neg()), Fp2::ZERO);
            assert_eq!(a.mul(&Fp2::ONE), a);
        }
    }

    #[test]
    fn const_mul_helpers() {
        let mut rng = StdRng::seed_from_u64(9);
        for _ in 0..50 {
            let (a, c) = (rand_fp2(&mut rng), rand_fp2(&mut rng).c0);
            let re = Fp2 {
                c0: c,
                c1: Fp::ZERO,
            };
            let im = Fp2 {
                c0: Fp::ZERO,
                c1: c,
            };
            assert_eq!(a.mul_fp(&c), a.mul(&re));
            assert_eq!(a.mul_fp_u(&c), a.mul(&im));
            let u = Fp2 {
                c0: Fp::ZERO,
                c1: Fp::ONE,
            };
            assert_eq!(a.mul_u(), a.mul(&u));
            assert_eq!(a.mul_1mu(), a.mul(&Fp2::ONE.sub(&u)));
            let nine = Fp2 {
                c0: Fp::from_u64(9),
                c1: Fp::ZERO,
            };
            assert_eq!(a.mul_small(9), a.mul(&nine));
            let b = rand_fp2(&mut rng);
            assert_eq!(a.mul(&b).conjugate(), a.conjugate().mul(&b.conjugate()));
            assert_eq!(a.conjugate().conjugate(), a);
        }
    }

    #[test]
    #[should_panic]
    fn mul_small_rejects_large_k() {
        Fp2::ONE.mul_small(1 << 20);
    }

    #[test]
    fn bytes_roundtrip() {
        let mut rng = StdRng::seed_from_u64(6);
        let a = rand_fp2(&mut rng);
        let b = a.to_bytes_be();
        assert_eq!(&b[..48], &a.c0.to_bytes_be());
        assert_eq!(&b[48..], &a.c1.to_bytes_be());
        assert_eq!(Fp2::from_bytes_be(&b).unwrap(), a);
        assert!(Fp2::from_bytes_be(&[0xff; 96]).is_none());
    }

    #[cfg(feature = "std")]
    #[test]
    fn fp2_mul_identity() {
        let mut rng = StdRng::seed_from_u64(7);
        for _ in 0..50 {
            let (a, b) = (rand_fp2(&mut rng), rand_fp2(&mut rng));
            assert_eq!(a.mul(&b).mul(&b.invert()), a);
        }
    }

    #[cfg(feature = "std")]
    #[test]
    fn sqrt_roundtrip() {
        let mut rng = StdRng::seed_from_u64(8);
        for _ in 0..50 {
            let a = rand_fp2(&mut rng);
            let s = a.square();
            assert_eq!(s.sqrt().unwrap().square(), s);
        }
        // pure-imaginary and pure-real edge cases
        let m1 = Fp2::ONE.neg();
        assert_eq!(m1.sqrt().unwrap().square(), m1);
        let two = Fp2 {
            c0: small(2),
            c1: Fp::ZERO,
        };
        assert_eq!(two.sqrt().map(|r| r.square()).unwrap_or(two), two);
        assert_eq!(Fp2::ZERO.sqrt().unwrap(), Fp2::ZERO);
    }

    #[test]
    fn sgn0_vectors() {
        assert!(Fp2 {
            c0: Fp::ZERO,
            c1: Fp::ONE
        }
        .sgn0());
        assert!(!Fp2 {
            c0: small(2),
            c1: Fp::ONE
        }
        .sgn0());
        assert!(Fp2 {
            c0: Fp::ONE,
            c1: Fp::ZERO
        }
        .sgn0());
        assert!(!Fp2::ZERO.sgn0());
    }
}
