//! Runs `solana_bls::verify_with_hints` inside a real SBF program through Mollusk, on
//! the BLS12-381 syscalls (SIMD-0388), against signatures from Alpenglow's
//! own signer (`solana-bls-signatures`). Build the program first:
//!
//! ```sh
//! cargo build-sbf --manifest-path program/Cargo.toml --arch v3
//! cargo test -p program -- --nocapture --test-threads=1
//! ```
//!
//! Instruction data is `[mode = 0][pubkey: 48][signature: 96][hints: 576][message]`.

use mollusk_svm::Mollusk;
use mollusk_svm::result::{InstructionResult, ProgramResult};
use solana_address::Address;
use solana_bls::DST_POP;
use solana_bls::compute::compute_hints;
use solana_bls_signatures::{Keypair, PubkeyCompressed, SignatureCompressed};
use solana_instruction::Instruction;
use solana_program_error::ProgramError;

const BAD_HINTS: ProgramError = ProgramError::Custom(1);
const BAD_SIGNATURE: ProgramError = ProgramError::Custom(2);

struct Signed {
    pk: [u8; 48],
    sig: [u8; 96],
    hints: [u8; solana_bls::Hints::LEN],
    msg: Vec<u8>,
}

fn sign(kp: &Keypair, msg: &[u8]) -> Signed {
    Signed {
        pk: PubkeyCompressed::from(*kp.public).0,
        sig: SignatureCompressed::from(kp.sign(msg)).0,
        hints: compute_hints(msg, DST_POP).to_bytes(),
        msg: msg.to_vec(),
    }
}

fn data(s: &Signed) -> Vec<u8> {
    [&[0u8][..], &s.pk, &s.sig, &s.hints, &s.msg].concat()
}

fn run(data: Vec<u8>) -> InstructionResult {
    let program_id = Address::new_unique();
    let mut mollusk = Mollusk::new(&program_id, "../target/deploy/program");
    // Far above the 1.4M cap so the true cost is always measured.
    mollusk.set_compute_unit_limit(10_000_000);
    let ix = Instruction::new_with_bytes(program_id, &data, vec![]);
    mollusk.process_instruction(&ix, &[])
}

fn assert_ok(r: &InstructionResult) {
    assert!(
        matches!(r.program_result, ProgramResult::Success),
        "verify failed: {:?} ({} CU)",
        r.program_result,
        r.compute_units_consumed
    );
}

fn assert_err(r: &InstructionResult, e: ProgramError) {
    assert_eq!(r.program_result, ProgramResult::Failure(e));
}

/// Messages of assorted lengths, enough to take both SSWU branches.
fn msgs() -> Vec<Vec<u8>> {
    (0u8..16).map(|i| vec![i; 7 * i as usize]).collect()
}

#[test]
fn verifies_alpenglow_signatures() {
    let kp = Keypair::new();
    let (mut lo, mut hi) = (u64::MAX, 0);
    for m in msgs() {
        let r = run(data(&sign(&kp, &m)));
        assert_ok(&r);
        lo = lo.min(r.compute_units_consumed);
        hi = hi.max(r.compute_units_consumed);
    }
    println!("verify_with_hints: {lo}..={hi} CU");
    assert!(hi < 300_000, "verify_with_hints regressed: {hi} CU");
}

#[test]
fn verify_32_byte_message() {
    let r = run(data(&sign(&Keypair::new(), &[0x42; 32])));
    assert_ok(&r);
    println!(
        "verify_with_hints (32-byte message): {} CU",
        r.compute_units_consumed
    );
}

#[test]
fn rejects_tampered_message() {
    let mut s = sign(&Keypair::new(), b"alpenglow");
    s.msg[0] ^= 1;
    // The hints are for the original message.
    assert_err(&run(data(&s)), BAD_HINTS);
    // With matching hints, it is the pairing that fails.
    s.hints = compute_hints(&s.msg, DST_POP).to_bytes();
    assert_err(&run(data(&s)), BAD_SIGNATURE);
}

#[test]
fn rejects_other_signer() {
    let mut s = sign(&Keypair::new(), b"alpenglow");
    s.pk = PubkeyCompressed::from(*Keypair::new().public).0;
    assert_err(&run(data(&s)), BAD_SIGNATURE);
}

#[test]
fn rejects_signature_over_other_message() {
    let kp = Keypair::new();
    let mut s = sign(&kp, b"alpenglow");
    s.sig = sign(&kp, b"afterglow").sig;
    assert_err(&run(data(&s)), BAD_SIGNATURE);
}

#[test]
fn rejects_tampered_hints() {
    let s = sign(&Keypair::new(), b"alpenglow");
    for off in (0..solana_bls::Hints::LEN).step_by(48) {
        let mut t = Signed {
            hints: s.hints,
            msg: s.msg.clone(),
            ..s
        };
        t.hints[off + 47] ^= 1;
        assert_err(&run(data(&t)), BAD_HINTS);
    }
}

#[test]
fn rejects_malformed_points() {
    let s = sign(&Keypair::new(), b"alpenglow");
    // Identity key and signature (compressed infinity: 0xc0, then zeros).
    let mut inf_pk = [0u8; 48];
    inf_pk[0] = 0xc0;
    let mut inf_sig = [0u8; 96];
    inf_sig[0] = 0xc0;
    // An x with no point on the curve (and a missing compression flag).
    let garbage_pk = [0x11; 48];
    let garbage_sig = [0x11; 96];
    for (pk, sig) in [
        (inf_pk, s.sig),
        (s.pk, inf_sig),
        (garbage_pk, s.sig),
        (s.pk, garbage_sig),
    ] {
        let t = Signed {
            pk,
            sig,
            hints: s.hints,
            msg: s.msg.clone(),
        };
        assert_err(&run(data(&t)), BAD_SIGNATURE);
    }
}

/// On the curve but outside the prime-order subgroup: compressed x = 4 on
/// G1 and x = 2 on G2 (checked in `tests/verify.rs`). Decompression must
/// reject them.
#[test]
fn rejects_points_outside_subgroup() {
    let s = sign(&Keypair::new(), b"alpenglow");
    let mut pk = [0u8; 48];
    pk[0] = 0x80;
    pk[47] = 4;
    let mut sig = [0u8; 96];
    sig[0] = 0x80;
    sig[95] = 2;
    for (pk, sig) in [(pk, s.sig), (s.pk, sig)] {
        let t = Signed {
            pk,
            sig,
            hints: s.hints,
            msg: s.msg.clone(),
        };
        assert_err(&run(data(&t)), BAD_SIGNATURE);
    }
}

#[test]
fn rejects_short_instruction_data() {
    let s = sign(&Keypair::new(), b"");
    let d = data(&s);
    assert_ok(&run(d.clone()));
    assert_err(
        &run(d[..d.len() - 1].to_vec()),
        ProgramError::InvalidInstructionData,
    );
}
