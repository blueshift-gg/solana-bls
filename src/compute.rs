//! Compute mode (std only): hint generation, an affine [`G2Add`] that mirrors
//! the `sol_curve_group_op` G2 BE ADD syscall, and full hash_to_g2.

use crate::xmd::{hash_to_field_fp2, Sha2};
use crate::{
    decode_g2, encode_g2, hash_to_g2_verify, iso, sswu, Fp, Fp2, G2Add, Hints, MapHints, INFINITY,
};

/// 4 (Montgomery form); E2: y^2 = x^3 + 4(1+u).
const C4: Fp = Fp::from_hex("4");

fn on_curve(x: &Fp2, y: &Fp2) -> bool {
    let rhs = x.square().mul(x).add(&Fp2 { c0: C4, c1: C4 });
    y.square() == rhs
}

/// Pure affine G2 addition: rejects malformed or off-curve inputs (no
/// subgroup check), handles infinity, doubling and P + (-P) like the syscall.
pub struct AffineAdd;

impl G2Add for AffineAdd {
    fn add(a: &[u8; 192], b: &[u8; 192]) -> Option<[u8; 192]> {
        let pa = decode_g2(a)?;
        let pb = decode_g2(b)?;
        for (x, y) in pa.iter().chain(pb.iter()) {
            if !on_curve(x, y) {
                return None;
            }
        }
        let ((x1, y1), (x2, y2)) = match (pa, pb) {
            (None, _) => return Some(*b),
            (_, None) => return Some(*a),
            (Some(p), Some(q)) => (p, q),
        };
        let lambda = if x1 == x2 {
            if y1.add(&y2).is_zero() {
                return Some(INFINITY);
            }
            let xx = x1.square();
            xx.add(&xx).add(&xx).mul(&y1.add(&y1).invert())
        } else {
            y2.sub(&y1).mul(&x2.sub(&x1).invert())
        };
        let x3 = lambda.square().sub(&x1).sub(&x2);
        let y3 = lambda.mul(&x1.sub(&x3)).sub(&y1);
        Some(encode_g2(&x3, &y3))
    }
}

/// Hints for `hash_to_g2_verify(msg, dst, _)`.
pub fn compute_hints(msg: &[u8], dst: &[u8]) -> Hints {
    let u = hash_to_field_fp2::<Sha2>(msg, dst);
    let (x0, y0, i0) = sswu::compute(&u[0]);
    let (x1, y1, i1) = sswu::compute(&u[1]);
    let (q0, q1) = ((x0, y0), (x1, y1));
    let slope = sswu::add_slope(&q0, &q1);
    let inv_iso = match sswu::add_verify(&q0, &q1, &slope).expect("computed slope verifies") {
        Some((x, _)) => iso::compute_hint(&x),
        None => Fp2::ZERO,
    };
    Hints {
        maps: [
            MapHints {
                y: y0,
                inv_sswu: i0,
            },
            MapHints {
                y: y1,
                inv_sswu: i1,
            },
        ],
        slope,
        inv_iso,
    }
}

/// RFC 9380 hash_to_curve to G2 (BE Zcash uncompressed).
pub fn hash_to_g2(msg: &[u8], dst: &[u8]) -> [u8; 192] {
    hash_to_g2_verify::<Sha2, AffineAdd>(msg, dst, &compute_hints(msg, dst))
        .expect("computed hints always verify")
}
