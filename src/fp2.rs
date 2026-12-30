//! BLS12-381 quadratic extension `Fp2 = Fp[u]/(u^2 + 1)`.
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

    /// Karatsuba with u^2 = -1 (lazy reduction, see `fp::fp2_mul`).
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
    #[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
    #[inline(never)]
    pub fn invert(&self) -> Fp2 {
        let t = self.c0.square().add(&self.c1.square()).invert();
        Fp2 {
            c0: self.c0.mul(&t),
            c1: self.c1.mul(&t).neg(),
        }
    }

    /// Square root by the complex (norm) method, `None` for non-squares.
    /// Two Fp exponentiations ([`Fp2::sqrt_with_norm_root`]). Compute mode
    /// only.
    #[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
    #[inline(never)]
    pub fn sqrt(&self) -> Option<Fp2> {
        if self.c1.is_zero() {
            return self.sqrt_real();
        }
        let n = self.norm();
        let alpha = n.mul(&n.pow(&crate::fp::Exp::P_MINUS_3_DIV_4));
        if alpha.square() != n {
            return None;
        }
        self.sqrt_with_norm_root(&alpha)
    }

    /// `a0^2 + a1^2`, the norm to Fp.
    pub fn norm(&self) -> Fp {
        self.c0.square().add(&self.c1.square())
    }

    /// Square root given `alpha` with `alpha^2 = norm(self)` (either sign),
    /// `None` if `self` is not a square. One Fp exponentiation:
    /// `t = delta^((p-3)/4)` for `delta = (a0 + alpha)/2` gives both
    /// `sqrt(delta) = delta t` and `1/sqrt(delta) = t` when `delta` is a
    /// residue. When it is not, the other candidate
    /// `delta' = (a0 - alpha)/2 = -a1^2/(4 delta)` is, and its root
    /// `a1 t / 2` (as `t^2 = -1/delta`) comes from the same `t`.
    #[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
    #[inline(never)]
    pub fn sqrt_with_norm_root(&self, alpha: &Fp) -> Option<Fp2> {
        self.root_given_norm_root(alpha)
            .filter(|r| r.square() == *self)
    }

    /// [`Fp2::sqrt_with_norm_root`] without the final `r^2 == self` check:
    /// the root when `self` is a square and `alpha^2 = norm(self)`, which
    /// the caller guarantees; otherwise an arbitrary value. `None` only from
    /// the Fp case ([`Fp2::sqrt_real`]).
    ///
    /// Works on `2 delta = a0 + alpha` with
    /// [`Exp::P_MINUS_3_DIV_4_HALVED`](crate::fp::Exp::P_MINUS_3_DIV_4_HALVED),
    /// which returns `t/2` directly: then `delta t = (2 delta)(t/2)` and
    /// `a1 t / 2 = a1 (t/2)`, with no multiplications by 1/2.
    #[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
    #[inline(never)]
    pub(crate) fn root_given_norm_root(&self, alpha: &Fp) -> Option<Fp2> {
        if self.c1.is_zero() {
            return self.sqrt_real();
        }
        // a1 != 0 makes delta * delta' = -a1^2/4 non-zero, so delta != 0.
        let delta2 = self.c0.add(alpha);
        let half_t = delta2.pow(&crate::fp::Exp::P_MINUS_3_DIV_4_HALVED);
        let x0 = delta2.mul(&half_t);
        let half_a1_t = self.c1.mul(&half_t);
        let xx = x0.square();
        Some(if xx.add(&xx) == delta2 {
            // x0 t = delta^((p-1)/2) = 1, so a1 / (2 x0) = a1 t / 2.
            Fp2 {
                c0: x0,
                c1: half_a1_t,
            }
        } else {
            // sqrt(delta') = a1 t / 2 and a1 / (2 sqrt(delta')) = 1/t = -delta t.
            Fp2 {
                c0: half_a1_t,
                c1: x0.neg(),
            }
        })
    }

    /// Square root of an element of Fp (c1 = 0): `r = a0^((p+1)/4)` is the
    /// root of `a0` if it is a residue, else of `-a0`, making `r u` the root.
    #[cfg(any(not(target_os = "solana"), feature = "big-mod-exp"))]
    fn sqrt_real(&self) -> Option<Fp2> {
        let a0 = self.c0;
        let r = a0.mul(&a0.pow(&crate::fp::Exp::P_MINUS_3_DIV_4));
        let rr = r.square();
        if rr == a0 {
            Some(Fp2 {
                c0: r,
                c1: Fp::ZERO,
            })
        } else if rr == a0.neg() {
            Some(Fp2 {
                c0: Fp::ZERO,
                c1: r,
            })
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{RngCore, SeedableRng, rngs::StdRng};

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
        let edges = [Fp::ZERO, Fp::ONE, pm1, pm1.add(&pm1)];
        let v: [Fp; 16] = core::array::from_fn(|i| {
            edges
                .get(i)
                .copied()
                .unwrap_or_else(|| rand_fp2(&mut rng).c0)
        });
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
        let edges = [Fp::ZERO, Fp::ONE, pm1, pm1.add(&pm1)];
        let v: [Fp; 24] = core::array::from_fn(|i| {
            edges
                .get(i)
                .copied()
                .unwrap_or_else(|| rand_fp2(&mut rng).c0)
        });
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

    #[cfg(not(target_os = "solana"))]
    #[test]
    fn fp2_mul_identity() {
        let mut rng = StdRng::seed_from_u64(7);
        for _ in 0..50 {
            let (a, b) = (rand_fp2(&mut rng), rand_fp2(&mut rng));
            assert_eq!(a.mul(&b).mul(&b.invert()), a);
        }
    }

    /// Squares (with both residue and non-residue `delta`), non-squares, and
    /// the c0 = 0 / c1 = 0 edge cases, against a square-and-compare oracle.
    #[cfg(not(target_os = "solana"))]
    #[test]
    fn sqrt_squares_and_non_squares() {
        let mut rng = StdRng::seed_from_u64(81);
        let (mut squares, mut non_squares) = (0, 0);
        for i in 0..400 {
            let mut a = rand_fp2(&mut rng);
            match i % 8 {
                0 => a.c1 = Fp::ZERO,
                1 => a.c0 = Fp::ZERO,
                _ => {}
            }
            let s = a.square();
            let r = s.sqrt().expect("a square has a root");
            assert_eq!(r.square(), s);
            squares += 1;
            // Exactly half of Fp2* are squares; a random element is tested
            // for consistency with its norm's Legendre symbol.
            let n = a.norm();
            let is_sq = a.is_zero() || n.sqrt().is_some();
            match a.sqrt() {
                Some(r) => assert!(is_sq && r.square() == a),
                None => {
                    assert!(!is_sq);
                    non_squares += 1;
                }
            }
        }
        assert!(squares > 0 && non_squares > 100);
        assert_eq!(Fp2::ZERO.sqrt(), Some(Fp2::ZERO));
    }

    /// `sqrt_with_norm_root` accepts either sign of the norm root.
    #[cfg(not(target_os = "solana"))]
    #[test]
    fn sqrt_with_either_norm_root() {
        let mut rng = StdRng::seed_from_u64(82);
        for _ in 0..50 {
            let s = rand_fp2(&mut rng).square();
            let alpha = s.norm().sqrt().unwrap();
            for a in [alpha, alpha.neg()] {
                assert_eq!(s.sqrt_with_norm_root(&a).unwrap().square(), s);
            }
        }
    }

    #[test]
    #[cfg(not(target_os = "solana"))]
    fn sqrt_minus_5_constant() {
        let five = small(5);
        assert_eq!(crate::fp::SQRT_MINUS_5.square(), five.neg());
    }

    #[cfg(not(target_os = "solana"))]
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
        assert!(
            Fp2 {
                c0: Fp::ZERO,
                c1: Fp::ONE
            }
            .sgn0()
        );
        assert!(
            !Fp2 {
                c0: small(2),
                c1: Fp::ONE
            }
            .sgn0()
        );
        assert!(
            Fp2 {
                c0: Fp::ONE,
                c1: Fp::ZERO
            }
            .sgn0()
        );
        assert!(!Fp2::ZERO.sgn0());
    }
}
