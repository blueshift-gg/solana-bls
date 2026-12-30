//! `solana_bls::verify` (no hints) inside an SBF program, with hash-to-curve's square
//! roots and inversions computed on-chain by `sol_big_mod_exp` (SIMD-0012).
//! Mollusk enables every feature gate, so this runs even though the syscall
//! is not active on any public cluster yet. Build and run with:
//!
//! ```sh
//! cargo build-sbf --manifest-path program/Cargo.toml --arch v3 --features big-mod-exp
//! cargo test -p program --features big-mod-exp -- --nocapture --test-threads=1
//! ```
//!
//! Instruction data is `[mode = 1][pubkey: 48][signature: 96][message]`.
#![cfg(feature = "big-mod-exp")]

use mollusk_svm::Mollusk;
use mollusk_svm::result::{InstructionResult, ProgramResult};
use solana_address::Address;
use solana_bls::DST_POP;
use solana_bls::compute::compute_hints;
use solana_bls_signatures::{Keypair, PubkeyCompressed, SignatureCompressed};
use solana_instruction::Instruction;
use solana_program_error::ProgramError;

const BAD_SIGNATURE: ProgramError = ProgramError::Custom(2);

fn sign(kp: &Keypair, msg: &[u8]) -> ([u8; 48], [u8; 96]) {
    (
        PubkeyCompressed::from(*kp.public).0,
        SignatureCompressed::from(kp.sign(msg)).0,
    )
}

fn no_hints(pk: &[u8; 48], sig: &[u8; 96], msg: &[u8]) -> Vec<u8> {
    [&[1u8][..], pk, sig, msg].concat()
}

fn hinted(pk: &[u8; 48], sig: &[u8; 96], msg: &[u8]) -> Vec<u8> {
    let hints = compute_hints(msg, DST_POP).to_bytes();
    [&[0u8][..], pk, sig, &hints, msg].concat()
}

fn run(data: Vec<u8>) -> InstructionResult {
    let program_id = Address::new_unique();
    let mut mollusk = Mollusk::new(&program_id, "../target/deploy/program");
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
fn verifies_without_hints() {
    let kp = Keypair::new();
    let (mut lo, mut hi) = (u64::MAX, 0);
    let (mut hlo, mut hhi) = (u64::MAX, 0);
    for m in msgs() {
        let (pk, sig) = sign(&kp, &m);
        let r = run(no_hints(&pk, &sig, &m));
        assert_ok(&r);
        lo = lo.min(r.compute_units_consumed);
        hi = hi.max(r.compute_units_consumed);
        let r = run(hinted(&pk, &sig, &m));
        assert_ok(&r);
        hlo = hlo.min(r.compute_units_consumed);
        hhi = hhi.max(r.compute_units_consumed);
    }
    println!("verify (no hints): {lo}..={hi} CU");
    println!("verify_with_hints:    {hlo}..={hhi} CU");
    assert!(
        hi < 1_400_000,
        "over the transaction compute limit: {hi} CU"
    );
}

#[test]
fn verify_no_hints_32_byte_message() {
    let (pk, sig) = sign(&Keypair::new(), &[0x42; 32]);
    let r = run(no_hints(&pk, &sig, &[0x42; 32]));
    assert_ok(&r);
    println!(
        "verify (no hints, 32-byte message): {} CU",
        r.compute_units_consumed
    );
}

#[test]
fn rejects_tampered_message() {
    let (pk, sig) = sign(&Keypair::new(), b"alpenglow");
    assert_err(&run(no_hints(&pk, &sig, b"afterglow")), BAD_SIGNATURE);
}

#[test]
fn rejects_other_signer_and_signature() {
    let kp = Keypair::new();
    let (pk, sig) = sign(&kp, b"alpenglow");
    let (other_pk, _) = sign(&Keypair::new(), b"");
    assert_err(&run(no_hints(&other_pk, &sig, b"alpenglow")), BAD_SIGNATURE);
    let (_, other_sig) = sign(&kp, b"afterglow");
    assert_err(&run(no_hints(&pk, &other_sig, b"alpenglow")), BAD_SIGNATURE);
}

#[test]
fn rejects_identity_garbage_and_non_subgroup_points() {
    let (pk, sig) = sign(&Keypair::new(), b"alpenglow");
    let mut inf_pk = [0u8; 48];
    inf_pk[0] = 0xc0;
    let mut inf_sig = [0u8; 96];
    inf_sig[0] = 0xc0;
    // On the curve, outside the subgroup (see tests/verify.rs).
    let mut ns_pk = [0u8; 48];
    ns_pk[0] = 0x80;
    ns_pk[47] = 4;
    let mut ns_sig = [0u8; 96];
    ns_sig[0] = 0x80;
    ns_sig[95] = 2;
    for (p, s) in [
        (inf_pk, sig),
        (pk, inf_sig),
        ([0x11; 48], sig),
        (pk, [0x11; 96]),
        (ns_pk, sig),
        (pk, ns_sig),
    ] {
        assert_err(&run(no_hints(&p, &s, b"alpenglow")), BAD_SIGNATURE);
    }
}

#[test]
fn rejects_short_instruction_data() {
    let (pk, sig) = sign(&Keypair::new(), b"");
    let d = no_hints(&pk, &sig, b"");
    assert_ok(&run(d.clone()));
    assert_err(
        &run(d[..d.len() - 1].to_vec()),
        ProgramError::InvalidInstructionData,
    );
}
