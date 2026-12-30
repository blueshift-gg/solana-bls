use bls12_381::hash_to_curve::{ExpandMsgXmd, HashToCurve};
use bls12_381::{G2Affine, G2Projective};
use rand::{Rng, RngCore, SeedableRng, rngs::StdRng};
use solana_bls::compute::{AffineAdd, compute_hints, hash_to_g2};
use solana_bls::xmd::Sha2;
use solana_bls::{G2Add, hash_to_g2_verify};
use std::sync::atomic::{AtomicUsize, Ordering};

const DST_POP: &[u8] = b"BLS_SIG_BLS12381G2_XMD:SHA-256_SSWU_RO_POP_";

fn reference(msg: &[u8], dst: &[u8]) -> [u8; 192] {
    let p = <G2Projective as HashToCurve<ExpandMsgXmd<sha2_09::Sha256>>>::hash_to_curve(msg, dst);
    G2Affine::from(p).to_uncompressed()
}

#[test]
fn matches_bls12_381_crate() {
    let mut rng = StdRng::seed_from_u64(9);
    for _ in 0..200 {
        let len = rng.gen_range(0..=300);
        let mut msg = vec![0u8; len];
        rng.fill_bytes(&mut msg);
        assert_eq!(hash_to_g2(&msg, DST_POP), reference(&msg, DST_POP));
    }
}

fn g2(p: G2Projective) -> [u8; 192] {
    G2Affine::from(p).to_uncompressed()
}

#[test]
fn affine_add_matches_bls12_381_crate() {
    use bls12_381::Scalar;
    let g = G2Projective::generator();
    let a = g * Scalar::from(123456789u64);
    let b = g * Scalar::from(987654321u64);
    let inf = g2(G2Projective::identity());
    assert_eq!(inf[0], 0x40);
    assert!(inf[1..].iter().all(|&x| x == 0));
    let cases = [
        (a, b),
        (a, a),
        (a, -a),
        (a, G2Projective::identity()),
        (G2Projective::identity(), b),
        (G2Projective::identity(), G2Projective::identity()),
    ];
    for (p, q) in cases {
        assert_eq!(AffineAdd::add(&g2(p), &g2(q)), Some(g2(p + q)));
    }
    // Off-curve, flagged and malformed inputs are rejected like the syscall.
    let mut off = g2(a);
    off[191] ^= 1;
    assert_eq!(AffineAdd::add(&off, &g2(b)), None);
    let mut flagged = g2(a);
    flagged[0] |= 0x80;
    assert_eq!(AffineAdd::add(&flagged, &g2(b)), None);
    let mut sorted = g2(a);
    sorted[0] |= 0x20;
    assert_eq!(AffineAdd::add(&sorted, &g2(b)), None);
    let mut bad_inf = inf;
    bad_inf[191] = 1;
    assert_eq!(AffineAdd::add(&bad_inf, &g2(b)), None);
    assert_eq!(AffineAdd::add(&[0xff; 192], &g2(b)), None);
}

static ADDS: AtomicUsize = AtomicUsize::new(0);
struct Counting;
impl G2Add for Counting {
    fn add(a: &[u8; 192], b: &[u8; 192]) -> Option<[u8; 192]> {
        ADDS.fetch_add(1, Ordering::Relaxed);
        AffineAdd::add(a, b)
    }
}

#[test]
fn g2_add_call_count() {
    let msg = b"count me";
    let h = compute_hints(msg, DST_POP);
    ADDS.store(0, Ordering::Relaxed);
    let p = hash_to_g2_verify::<Sha2, Counting>(msg, DST_POP, &h).unwrap();
    assert_eq!(p, reference(msg, DST_POP));
    let n = ADDS.load(Ordering::Relaxed);
    println!("G2Add calls per hash_to_g2_verify: {n}");
    // 141 for clear_cofactor; Q0 + Q1 is added on E2' before the isogeny.
    assert_eq!(n, 141);
}

/// The one-pass, hint-free `hash_to_g2_compute` agrees with the reference
/// (and so with compute-then-verify).
#[test]
fn hash_to_g2_compute_matches_bls12_381_crate() {
    let mut rng = StdRng::seed_from_u64(10);
    for _ in 0..200 {
        let len = rng.gen_range(0..=300);
        let mut msg = vec![0u8; len];
        rng.fill_bytes(&mut msg);
        assert_eq!(
            solana_bls::hash_to_g2_compute::<Sha2, AffineAdd>(&msg, DST_POP),
            Some(reference(&msg, DST_POP))
        );
    }
}
