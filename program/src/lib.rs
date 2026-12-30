#![cfg_attr(target_os = "solana", no_std)]

//! Minimal Solana program demonstrating in-program BLS signature
//! verification with [`solana_bls::verify_with_hints`] under Alpenglow's ciphersuite
//! ([`solana_bls::DST_POP`]).
//!
//! Zero accounts. Instruction data is `[mode: 1][payload]`, the key and
//! signature compressed unless stated:
//!
//! - `mode = 0`: `[pubkey: 48][signature: 96][hints: 576][message]`, the
//!   hints from `solana_bls::compute::compute_hints`.
//! - `mode = 2`: `[pubkey: 96][signature: 192][hints: 576][message]`, the
//!   key and signature uncompressed, via [`solana_bls::verify_uncompressed_with_hints`]
//!   (no decompression syscalls).
//! - `mode = 1` (feature `big-mod-exp`): `[pubkey: 48][signature: 96][message]`,
//!   no hints, via [`solana_bls::verify`]. Needs the
//!   `sol_big_mod_exp` syscall, which is not active on any public cluster yet.
//!
//! Errors: `Custom(1)` bad hints, `Custom(2)` bad signature,
//! `InvalidInstructionData` for an unknown mode or data shorter than the
//! fixed prefix.

use solana_bls::{DST_POP, Hints, VerifyError, verify_with_hints};

#[cfg(target_os = "solana")]
#[panic_handler]
fn panic(_info: &core::panic::PanicInfo) -> ! {
    loop {}
}

pub const PK_LEN: usize = 48;
pub const SIG_LEN: usize = 96;

pub const ERR_BAD_HINTS: u64 = 1;
pub const ERR_BAD_SIGNATURE: u64 = 2;
/// `ProgramError::InvalidInstructionData` as a program return code.
const INVALID_INSTRUCTION_DATA: u64 = 3 << 32;

/// Solana SBF entrypoint. With zero accounts the serialized input is
/// `[u64 num_accounts = 0][u64 ix_data_len][ix_data][program_id]`.
///
/// # Safety
///
/// The Solana runtime guarantees `input` points to a properly laid out,
/// aligned region serialized exactly as above.
#[cfg(target_os = "solana")]
#[unsafe(no_mangle)]
pub unsafe extern "C" fn entrypoint(input: *mut u8) -> u64 {
    if unsafe { core::ptr::read(input as *const u64) } != 0 {
        return INVALID_INSTRUCTION_DATA;
    }
    let len = unsafe { core::ptr::read(input.add(8) as *const u64) } as usize;
    process(unsafe { core::slice::from_raw_parts(input.add(16), len) })
}

/// Dispatches on the mode byte; 0 on success.
#[inline(never)]
pub fn process(data: &[u8]) -> u64 {
    match data.split_first() {
        Some((0, payload)) => process_hinted(payload),
        Some((2, payload)) => process_uncompressed(payload),
        #[cfg(feature = "big-mod-exp")]
        Some((1, payload)) => process_without_hints(payload),
        _ => INVALID_INSTRUCTION_DATA,
    }
}

fn result(r: Result<(), VerifyError>) -> u64 {
    match r {
        Ok(()) => 0,
        Err(VerifyError::BadHints) => ERR_BAD_HINTS,
        Err(VerifyError::BadSignature) => ERR_BAD_SIGNATURE,
    }
}

/// `[pubkey][signature][message]`, no hints.
#[cfg(feature = "big-mod-exp")]
fn process_without_hints(data: &[u8]) -> u64 {
    let Some((pk, rest)) = data.split_first_chunk::<PK_LEN>() else {
        return INVALID_INSTRUCTION_DATA;
    };
    let Some((sig, msg)) = rest.split_first_chunk::<SIG_LEN>() else {
        return INVALID_INSTRUCTION_DATA;
    };
    result(solana_bls::verify(pk, msg, sig, DST_POP))
}

/// `[pubkey][signature][hints][message]`.
fn process_hinted(data: &[u8]) -> u64 {
    let Some((pk, rest)) = data.split_first_chunk::<PK_LEN>() else {
        return INVALID_INSTRUCTION_DATA;
    };
    let Some((sig, rest)) = rest.split_first_chunk::<SIG_LEN>() else {
        return INVALID_INSTRUCTION_DATA;
    };
    let Some((hints, msg)) = rest.split_first_chunk::<{ Hints::LEN }>() else {
        return INVALID_INSTRUCTION_DATA;
    };
    result(verify_with_hints(pk, msg, sig, hints, DST_POP))
}

/// `[pubkey: 96][signature: 192][hints][message]`, uncompressed.
fn process_uncompressed(data: &[u8]) -> u64 {
    let Some((pk, rest)) = data.split_first_chunk::<96>() else {
        return INVALID_INSTRUCTION_DATA;
    };
    let Some((sig, rest)) = rest.split_first_chunk::<192>() else {
        return INVALID_INSTRUCTION_DATA;
    };
    let Some((hints, msg)) = rest.split_first_chunk::<{ Hints::LEN }>() else {
        return INVALID_INSTRUCTION_DATA;
    };
    result(solana_bls::verify_uncompressed_with_hints(
        pk, msg, sig, hints, DST_POP,
    ))
}
