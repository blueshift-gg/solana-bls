//! `verify_uncompressed_with_hints` inside an SBF program: the key and signature are
//! sent uncompressed and validated by the pairing syscall alone, with no
//! decompression syscalls. Build the program first (see `tests.rs`).
//!
//! Instruction data is `[mode = 2][pubkey: 96][signature: 192][hints: 576][message]`.

use bls12_381::{G1Affine, G2Affine};
use mollusk_svm::Mollusk;
use mollusk_svm::result::{InstructionResult, ProgramResult};
use solana_address::Address;
use solana_bls::DST_POP;
use solana_bls::compute::compute_hints;
use solana_bls_signatures::{Keypair, PubkeyCompressed, SignatureCompressed};
use solana_instruction::Instruction;
use solana_program_error::ProgramError;

const BAD_SIGNATURE: ProgramError = ProgramError::Custom(2);

fn uncompressed(kp: &Keypair, msg: &[u8]) -> ([u8; 96], [u8; 192]) {
    let pk = PubkeyCompressed::from(*kp.public).0;
    let sig = SignatureCompressed::from(kp.sign(msg)).0;
    (
        G1Affine::from_compressed(&pk).unwrap().to_uncompressed(),
        G2Affine::from_compressed(&sig).unwrap().to_uncompressed(),
    )
}

fn data(pk: &[u8; 96], sig: &[u8; 192], msg: &[u8]) -> Vec<u8> {
    let hints = compute_hints(msg, DST_POP).to_bytes();
    [&[2u8][..], pk, sig, &hints, msg].concat()
}

fn run(data: Vec<u8>) -> InstructionResult {
    let program_id = Address::new_unique();
    let mut mollusk = Mollusk::new(&program_id, "../target/deploy/program");
    mollusk.set_compute_unit_limit(10_000_000);
    let ix = Instruction::new_with_bytes(program_id, &data, vec![]);
    mollusk.process_instruction(&ix, &[])
}

#[test]
fn verifies_uncompressed() {
    let kp = Keypair::new();
    let (mut lo, mut hi) = (u64::MAX, 0);
    for len in [0usize, 1, 32, 64, 100] {
        let msg = vec![len as u8; len];
        let (pk, sig) = uncompressed(&kp, &msg);
        let r = run(data(&pk, &sig, &msg));
        assert!(
            matches!(r.program_result, ProgramResult::Success),
            "{:?}",
            r.program_result
        );
        lo = lo.min(r.compute_units_consumed);
        hi = hi.max(r.compute_units_consumed);
    }
    let msg = [0x42; 32];
    let (pk, sig) = uncompressed(&kp, &msg);
    let r = run(data(&pk, &sig, &msg));
    assert!(matches!(r.program_result, ProgramResult::Success));
    println!("verify_uncompressed_with_hints: {lo}..={hi} CU");
    println!(
        "verify_uncompressed_with_hints (32-byte message): {} CU",
        r.compute_units_consumed
    );
}

/// Identity, off-curve and non-subgroup inputs, rejected by the program's
/// identity check and the pairing syscall's own validation.
#[test]
fn rejects_invalid_uncompressed_points() {
    let kp = Keypair::new();
    let msg = b"alpenglow";
    let (pk, sig) = uncompressed(&kp, msg);
    let fail = |pk: &[u8; 96], sig: &[u8; 192]| {
        let r = run(data(pk, sig, msg));
        assert_eq!(r.program_result, ProgramResult::Failure(BAD_SIGNATURE));
    };
    let (inf1, inf2) = (
        G1Affine::identity().to_uncompressed(),
        G2Affine::identity().to_uncompressed(),
    );
    fail(&inf1, &inf2);
    fail(&inf1, &sig);
    fail(&pk, &inf2);
    // Off the curve.
    let mut off = sig;
    off[191] ^= 1;
    fail(&pk, &off);
    let mut off = pk;
    off[95] ^= 1;
    fail(&off, &sig);
    // On the curve, outside the subgroup (x = 4 on G1, x = 2 on G2; see
    // `tests/verify.rs`).
    let mut c1 = [0u8; 48];
    c1[0] = 0x80;
    c1[47] = 4;
    let mut c2 = [0u8; 96];
    c2[0] = 0x80;
    c2[95] = 2;
    let ng1 = G1Affine::from_compressed_unchecked(&c1)
        .unwrap()
        .to_uncompressed();
    let ng2 = G2Affine::from_compressed_unchecked(&c2)
        .unwrap()
        .to_uncompressed();
    fail(&ng1, &sig);
    fail(&pk, &ng2);
    // Another message's signature.
    let (_, other) = uncompressed(&kp, b"afterglow");
    fail(&pk, &other);
}
