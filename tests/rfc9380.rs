use solana_bls::xmd::{Sha2, hash_to_field_fp2};
use solana_bls::{Fp2, iso};

const DST: &[u8] = b"QUUX-V01-CS02-with-BLS12381G2_XMD:SHA-256_SSWU_RO_";

fn hex(s: &str) -> [u8; 48] {
    let mut o = [0u8; 48];
    for i in 0..48 {
        o[i] = u8::from_str_radix(&s[2 * i..2 * i + 2], 16).unwrap();
    }
    o
}

fn check(u: &Fp2, c0: &str, c1: &str) {
    assert_eq!(u.c0.to_bytes_be(), hex(c0));
    assert_eq!(u.c1.to_bytes_be(), hex(c1));
}

#[test]
fn hash_to_field_rfc_vectors() {
    // (msg, u0.c0, u0.c1, u1.c0, u1.c1) from RFC 9380 J.10.1
    let cases: &[(&str, &str, &str, &str, &str)] = &[
        (
            "",
            "03dbc2cce174e91ba93cbb08f26b917f98194a2ea08d1cce75b2b9cc9f21689d80bd79b594a613d0a68eb807dfdc1cf8",
            "05a2acec64114845711a54199ea339abd125ba38253b70a92c876df10598bd1986b739cad67961eb94f7076511b3b39a",
            "02f99798e8a5acdeed60d7e18e9120521ba1f47ec090984662846bc825de191b5b7641148c0dbc237726a334473eee94",
            "145a81e418d4010cc027a68f14391b30074e89e60ee7a22f87217b2f6eb0c4b94c9115b436e6fa4607e95a98de30a435",
        ),
        (
            "abc",
            "15f7c0aa8f6b296ab5ff9c2c7581ade64f4ee6f1bf18f55179ff44a2cf355fa53dd2a2158c5ecb17d7c52f63e7195771",
            "01c8067bf4c0ba709aa8b9abc3d1cef589a4758e09ef53732d670fd8739a7274e111ba2fcaa71b3d33df2a3a0c8529dd",
            "187111d5e088b6b9acfdfad078c4dacf72dcd17ca17c82be35e79f8c372a693f60a033b461d81b025864a0ad051a06e4",
            "08b852331c96ed983e497ebc6dee9b75e373d923b729194af8e72a051ea586f3538a6ebb1e80881a082fa2b24df9f566",
        ),
        (
            "abcdef0123456789",
            "0313d9325081b415bfd4e5364efaef392ecf69b087496973b229303e1816d2080971470f7da112c4eb43053130b785e1",
            "062f84cb21ed89406890c051a0e8b9cf6c575cf6e8e18ecf63ba86826b0ae02548d83b483b79e48512b82a6c0686df8f",
            "1739123845406baa7be5c5dc74492051b6d42504de008c635f3535bb831d478a341420e67dcc7b46b2e8cba5379cca97",
            "01897665d9cb5db16a27657760bbea7951f67ad68f8d55f7113f24ba6ddd82caef240a9bfa627972279974894701d975",
        ),
        (
            "q128_qqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqqq",
            "025820cefc7d06fd38de7d8e370e0da8a52498be9b53cba9927b2ef5c6de1e12e12f188bbc7bc923864883c57e49e253",
            "034147b77ce337a52e5948f66db0bab47a8d038e712123bb381899b6ab5ad20f02805601e6104c29df18c254b8618c7b",
            "0930315cae1f9a6017c3f0c8f2314baa130e1cf13f6532bff0a8a1790cd70af918088c3db94bda214e896e1543629795",
            "10c4df2cacf67ea3cb3108b00d4cbd0b3968031ebc8eac4b1ebcefe84d6b715fde66bef0219951ece29d1facc8a520ef",
        ),
        (
            "a512_aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
            "190b513da3e66fc9a3587b78c76d1d132b1152174d0b83e3c1114066392579a45824c5fa17649ab89299ddd4bda54935",
            "12ab625b0fe0ebd1367fe9fac57bb1168891846039b4216b9d94007b674de2d79126870e88aeef54b2ec717a887dcf39",
            "0e6a42010cf435fb5bacc156a585e1ea3294cc81d0ceb81924d95040298380b164f702275892cedd81b62de3aba3f6b5",
            "117d9a0defc57a33ed208428cb84e54c85a6840e7648480ae428838989d25d97a0af8e3255be62b25c2a85630d2dddd8",
        ),
    ];
    for (msg, a, b, c, d) in cases {
        let u = hash_to_field_fp2::<Sha2>(msg.as_bytes(), DST);
        check(&u[0], a, b);
        check(&u[1], c, d);
    }
}

use solana_bls::compute::{AffineAdd, compute_hints, hash_to_g2};
use solana_bls::{Fp, Hints, hash_to_g2_verify, sswu};

fn hex_bytes(s: &str) -> Vec<u8> {
    (0..s.len() / 2)
        .map(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).unwrap())
        .collect()
}

#[test]
fn hash_to_curve_rfc_vectors() {
    // (msg, P.x.c0, P.x.c1, P.y.c0, P.y.c1) from RFC 9380 J.10.1
    let q128 = format!("q128_{}", "q".repeat(128));
    let a512 = format!("a512_{}", "a".repeat(512));
    let cases: &[(&str, &str, &str, &str, &str)] = &[
        (
            "",
            "0141ebfbdca40eb85b87142e130ab689c673cf60f1a3e98d69335266f30d9b8d4ac44c1038e9dcdd5393faf5c41fb78a",
            "05cb8437535e20ecffaef7752baddf98034139c38452458baeefab379ba13dff5bf5dd71b72418717047f5b0f37da03d",
            "0503921d7f6a12805e72940b963c0cf3471c7b2a524950ca195d11062ee75ec076daf2d4bc358c4b190c0c98064fdd92",
            "12424ac32561493f3fe3c260708a12b7c620e7be00099a974e259ddc7d1f6395c3c811cdd19f1e8dbf3e9ecfdcbab8d6",
        ),
        (
            "abc",
            "02c2d18e033b960562aae3cab37a27ce00d80ccd5ba4b7fe0e7a210245129dbec7780ccc7954725f4168aff2787776e6",
            "139cddbccdc5e91b9623efd38c49f81a6f83f175e80b06fc374de9eb4b41dfe4ca3a230ed250fbe3a2acf73a41177fd8",
            "1787327b68159716a37440985269cf584bcb1e621d3a7202be6ea05c4cfe244aeb197642555a0645fb87bf7466b2ba48",
            "00aa65dae3c8d732d10ecd2c50f8a1baf3001578f71c694e03866e9f3d49ac1e1ce70dd94a733534f106d4cec0eddd16",
        ),
        (
            "abcdef0123456789",
            "121982811d2491fde9ba7ed31ef9ca474f0e1501297f68c298e9f4c0028add35aea8bb83d53c08cfc007c1e005723cd0",
            "190d119345b94fbd15497bcba94ecf7db2cbfd1e1fe7da034d26cbba169fb3968288b3fafb265f9ebd380512a71c3f2c",
            "05571a0f8d3c08d094576981f4a3b8eda0a8e771fcdcc8ecceaf1356a6acf17574518acb506e435b639353c2e14827c8",
            "0bb5e7572275c567462d91807de765611490205a941a5a6af3b1691bfe596c31225d3aabdf15faff860cb4ef17c7c3be",
        ),
        (
            &q128,
            "19a84dd7248a1066f737cc34502ee5555bd3c19f2ecdb3c7d9e24dc65d4e25e50d83f0f77105e955d78f4762d33c17da",
            "0934aba516a52d8ae479939a91998299c76d39cc0c035cd18813bec433f587e2d7a4fef038260eef0cef4d02aae3eb91",
            "14f81cd421617428bc3b9fe25afbb751d934a00493524bc4e065635b0555084dd54679df1536101b2c979c0152d09192",
            "09bcccfa036b4847c9950780733633f13619994394c23ff0b32fa6b795844f4a0673e20282d07bc69641cee04f5e5662",
        ),
        (
            &a512,
            "01a6ba2f9a11fa5598b2d8ace0fbe0a0eacb65deceb476fbbcb64fd24557c2f4b18ecfc5663e54ae16a84f5ab7f62534",
            "11fca2ff525572795a801eed17eb12785887c7b63fb77a42be46ce4a34131d71f7a73e95fee3f812aea3de78b4d01569",
            "0b6798718c8aed24bc19cb27f866f1c9effcdbf92397ad6448b5c9db90d2b9da6cbabf48adc1adf59a1a28344e79d57e",
            "03a47f8e6d1763ba0cad63d6114c0accbef65707825a511b251a660a9b3994249ae4e63fac38b23da0c398689ee2ab52",
        ),
    ];
    for (msg, xc0, xc1, yc0, yc1) in cases {
        // Zcash BE uncompressed: x.c1 || x.c0 || y.c1 || y.c0
        let want = hex_bytes(&format!("{xc1}{xc0}{yc1}{yc0}"));
        let got = hash_to_g2(msg.as_bytes(), DST);
        assert_eq!(got.to_vec(), want, "msg {msg:?}");
        let hints = compute_hints(msg.as_bytes(), DST);
        assert_eq!(
            hash_to_g2_verify::<Sha2, AffineAdd>(msg.as_bytes(), DST, &hints),
            Some(got)
        );
    }
}

fn msgs() -> Vec<Vec<u8>> {
    (0u8..16).map(|i| vec![i; 3 * i as usize]).collect()
}

#[test]
fn hints_roundtrip_bytes() {
    for m in msgs() {
        let h = compute_hints(&m, DST);
        let b = h.to_bytes();
        assert_eq!(b.len(), Hints::LEN);
        // Montgomery representatives, c0 || c1.
        let mont = |v: &Fp2| [v.c0.to_mont_bytes_be(), v.c1.to_mont_bytes_be()].concat();
        let order = [
            h.maps[0].y,
            h.maps[0].x,
            h.maps[1].y,
            h.maps[1].x,
            h.slope,
            h.iso_inv,
        ];
        for (k, v) in order.iter().enumerate() {
            let mut e = b[96 * k..96 * k + 96].to_vec();
            if k == 1 || k == 3 {
                // x hints carry their map's branch in the top bit.
                let is_x2 = h.maps[k / 2].is_x2;
                assert_eq!(e[0] & Hints::BRANCH_BIT != 0, is_x2, "branch bit {k}");
                e[0] &= !Hints::BRANCH_BIT;
            }
            assert_eq!(e, mont(v), "element {k}");
        }
        let h2 = Hints::from_bytes(&b).unwrap();
        assert_eq!(h2.to_bytes(), b);
        // Every field element is checked canonical by from_bytes.
        for off in (0..Hints::LEN).step_by(48) {
            let mut bad = b;
            bad[off] = 0xff;
            assert!(Hints::from_bytes(&bad).is_none(), "element at {off}");
        }
        // The branch bit is only allowed on the two x hints' first bytes.
        for off in (0..Hints::LEN).step_by(48) {
            let mut flagged = b;
            flagged[off] ^= Hints::BRANCH_BIT;
            let decoded = Hints::from_bytes(&flagged);
            if off == 96 || off == 288 {
                let d = decoded.expect("x hint with the branch bit flipped");
                assert_ne!(d.maps[off / 192].is_x2, h.maps[off / 192].is_x2);
                assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &d).is_none());
            } else {
                assert!(decoded.is_none(), "branch bit at {off}");
            }
        }
    }
}

#[test]
fn rejects_wrong_sign_hint() {
    for m in msgs() {
        for i in 0..2 {
            let mut h = compute_hints(&m, DST);
            h.maps[i].y = h.maps[i].y.neg();
            assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
        }
        // -iso_inv: the isogeny hint up to sign.
        let mut h = compute_hints(&m, DST);
        h.iso_inv = h.iso_inv.neg();
        assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
    }
}

/// The other SSWU candidate, with its root if it has one (it never does),
/// is rejected.
#[test]
fn rejects_wrong_branch_hint() {
    let (mut saw_root, mut saw_nonroot) = (0, 0);
    let (mut branch1, mut branch2) = (0, 0);
    for m in msgs() {
        let u = hash_to_field_fp2::<Sha2>(&m, DST);
        for i in 0..2 {
            let mut h = compute_hints(&m, DST);
            let t = sswu::mul_by_z(&u[i].square());
            let x1 = sswu::x1(&t.square().add(&t).invert());
            let x2 = t.mul(&x1);
            let y = h.maps[i].y;
            let other = if h.maps[i].x == x1 {
                assert_eq!(y.square(), sswu::g(&x1));
                assert!(!h.maps[i].is_x2);
                branch1 += 1;
                x2
            } else {
                assert_eq!(h.maps[i].x, x2);
                assert_eq!(y.square(), sswu::g(&x2));
                assert!(h.maps[i].is_x2);
                branch2 += 1;
                x1
            };
            h.maps[i].x = other;
            for is_x2 in [false, true] {
                h.maps[i].is_x2 = is_x2;
                for y in [y, y.neg()] {
                    h.maps[i].y = y;
                    assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
                }
            }
            // The correct point under the wrong branch bit.
            let mut w = compute_hints(&m, DST);
            w.maps[i].is_x2 = !w.maps[i].is_x2;
            assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &w).is_none());
            // `other` under its own branch bit, with its root if it had one.
            h.maps[i].is_x2 = w.maps[i].is_x2;
            h.maps[i].y = match sswu::g(&other).sqrt() {
                Some(r) => {
                    saw_root += 1;
                    if r.sgn0() == u[i].sgn0() { r } else { r.neg() }
                }
                None => {
                    saw_nonroot += 1;
                    y
                }
            };
            assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
        }
    }
    // The two SSWU candidates never both have roots (g(x2) = Z^3 u^6 g(x1)).
    assert_eq!(saw_root, 0);
    assert!(saw_nonroot > 0);
    assert!(branch1 > 0 && branch2 > 0, "both SSWU branches exercised");
}

#[test]
fn rejects_bad_point_hints() {
    let one = Fp2 {
        c0: Fp::ONE,
        c1: Fp::ZERO,
    };
    for m in msgs() {
        for i in 0..2 {
            let mut h = compute_hints(&m, DST);
            h.maps[i].x = h.maps[i].x.add(&one);
            assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
            let mut h = compute_hints(&m, DST);
            h.maps[i].x = Fp2::ZERO;
            assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
        }
        let mut h = compute_hints(&m, DST);
        h.slope = h.slope.add(&one);
        assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
        let mut h = compute_hints(&m, DST);
        h.slope = Fp2::ZERO;
        assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
        // iso_inv: off by one, 0 (claiming infinity), its own inverse.
        let mut h = compute_hints(&m, DST);
        h.iso_inv = h.iso_inv.add(&one);
        assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
        let mut h = compute_hints(&m, DST);
        h.iso_inv = Fp2::ZERO;
        assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
        let mut h = compute_hints(&m, DST);
        h.iso_inv = h.iso_inv.invert();
        assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
    }
}

/// The second SSWU point's curve equation is not checked directly: a `y1`
/// off E2' with a consistent slope and isogeny hint passes every field
/// check, and must be caught by the G2Add on-curve check of R.
#[test]
fn rejects_off_curve_second_point() {
    let mut tested = 0;
    for m in msgs() {
        let u = hash_to_field_fp2::<Sha2>(&m, DST);
        let h0 = compute_hints(&m, DST);
        let q0 = (h0.maps[0].x, h0.maps[0].y);
        let x1 = h0.maps[1].x;
        for k in 1u8..20 {
            let mut fake = h0.maps[1].y;
            for _ in 0..k {
                fake = fake.add(&Fp2::ONE);
            }
            if fake.is_zero() || fake.sgn0() != u[1].sgn0() || q0.0 == x1 {
                continue;
            }
            assert_ne!(fake.square(), sswu::g(&x1));
            let slope = fake.sub(&q0.1).mul(&x1.sub(&q0.0).invert());
            let (x3, y3) = sswu::add_verify(&q0, &(x1, fake), &slope).unwrap().unwrap();
            assert_ne!(x3, q0.0);
            let iso_inv = iso::inverse(&x3);
            // Every field-level check passes...
            assert!(iso::verify(&x3, &y3, &iso_inv).unwrap().is_some());
            let mut h = h0;
            h.maps[1].y = fake;
            h.slope = slope;
            h.iso_inv = iso_inv;
            // ...and the on-curve check of R rejects it.
            assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
            tested += 1;
            break;
        }
    }
    assert!(tested >= 8, "tested {tested}");
}

/// With `x3 = x0` the sum is `-q0`, on E2' whatever `y1` is, so R passes the
/// on-curve check: this case must check `y1` directly. A slope with
/// `slope^2 = 2 x0 + x1` forces it for an arbitrary `y1 = y0 + slope (x1 - x0)`.
#[test]
fn rejects_second_point_forcing_x3_eq_x0() {
    let mut tested = 0;
    for m in msgs() {
        let u = hash_to_field_fp2::<Sha2>(&m, DST);
        let h0 = compute_hints(&m, DST);
        let q0 = (h0.maps[0].x, h0.maps[0].y);
        let x1 = h0.maps[1].x;
        let Some(l) = q0.0.add(&q0.0).add(&x1).sqrt() else {
            continue;
        };
        for slope in [l, l.neg()] {
            let y1 = q0.1.add(&slope.mul(&x1.sub(&q0.0)));
            if y1.is_zero() || y1.sgn0() != u[1].sgn0() || y1 == h0.maps[1].y {
                continue;
            }
            assert_ne!(y1.square(), sswu::g(&x1));
            let (x3, y3) = sswu::add_verify(&q0, &(x1, y1), &slope).unwrap().unwrap();
            assert_eq!((x3, y3), (q0.0, q0.1.neg()), "the sum is -q0, on E2'");
            let mut h = h0;
            h.maps[1].y = y1;
            h.slope = slope;
            h.iso_inv = iso::inverse(&x3);
            assert!(hash_to_g2_verify::<Sha2, AffineAdd>(&m, DST, &h).is_none());
            tested += 1;
        }
    }
    assert!(tested >= 4, "tested {tested}");
}
