# Solana BLS

[![CI](https://github.com/blueshift-gg/solana-bls/actions/workflows/ci.yml/badge.svg)](https://github.com/blueshift-gg/solana-bls/actions/workflows/ci.yml)
[![Crates.io](https://img.shields.io/crates/v/solana-bls.svg)](https://crates.io/crates/solana-bls)
[![docs.rs](https://docs.rs/solana-bls/badge.svg)](https://docs.rs/solana-bls)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/blueshift-gg/solana-bls/blob/master/LICENSE)

A `no_std`, allocation-free **BLS12-381 signature verifier** for Solana programs, in the scheme Alpenglow validators sign with ([`solana-bls-signatures`](https://crates.io/crates/solana-bls-signatures)): public key in G1, signature in G2, `H(m)` = RFC 9380 `hash_to_curve` (`BLS12381G2_XMD:SHA-256_SSWU_RO_`).

Hashing to G2 needs square roots and inversions that are far too expensive to compute on-chain. The client computes them instead and sends them as 576 bytes of **hints**; the program only checks them. Decompression and the pairing go through the BLS12-381 syscalls ([SIMD-0388](https://github.com/solana-foundation/solana-improvement-documents/pull/388)). Off-chain, every syscall falls through to a reference implementation, so the same API works in host code and tests.

## Quick start

```toml
[dependencies]
solana-bls = "0.0.0"
```

On-chain:

```rust
use solana_bls::{verify_with_hints, VerifyError, DST_POP};

// pubkey: [u8; 48], signature: [u8; 96] (compressed), hints: [u8; 576]
verify_with_hints(&pubkey, msg, &signature, &hints, DST_POP)?;
// Err(VerifyError::BadHints)     the hints do not prove H(msg)
// Err(VerifyError::BadSignature) bad or identity key/signature, or the pairing fails

// Or uncompressed (pubkey: [u8; 96], signature: [u8; 192]): the pairing syscall
// validates them itself, saving the two decompressions (~5,200 CU).
solana_bls::verify_uncompressed_with_hints(&pubkey, msg, &signature, &hints, DST_POP)?;
```

The hint-free `verify` and `verify_uncompressed` exist only behind the `big-mod-exp` feature, which is not deployable yet (see [Hint-free verification](#hint-free-verification-experimental)).

Off-chain (client), produce the hints for the message being signed:

```rust
let hints: [u8; 576] = solana_bls::compute::compute_hints(msg, solana_bls::DST_POP).to_bytes();
```

`compute` is available on every non-Solana target; no features to enable. [`program/`](https://github.com/blueshift-gg/solana-bls/tree/master/program) is a complete, zero-account example program.

## Features

- **`no_std`, allocation-free** on SBF; the only on-chain dependency is `solana-define-syscall`.
- **Hints are unique.** Every hint is fully determined by the message, and the wire encoding rejects non-canonical field elements, so a wrong hint is always rejected and can never produce a different `H(m)`.
- **One isogeny evaluation.** The two SSWU points are added on E2′ and the 3-isogeny is applied once (it is a group homomorphism), so only one isogeny is checked.
- **Subgroup-checked inputs.** The key and signature are decompressed by the syscall, which checks the field, the curve equation and prime-order subgroup membership; identity keys and signatures are rejected up front. With `verify_uncompressed_with_hints` the pairing syscall makes the same checks on its inputs, so no decompression is needed.
- **Works off-chain.** Off Solana, `sol_sha256`, `sol_curve_group_op`, `sol_curve_decompress` and `sol_curve_pairing_map` fall through to `sha2` and the [`bls12_381`](https://crates.io/crates/bls12_381) crate with the same accept/reject behaviour.
- **Any DST.** `DST_POP` is Alpenglow's proof-of-possession ciphersuite; any other DST of 1–255 bytes works too.

## Benchmarks

On-chain compute units for one `verify_with_hints` inside a program instruction (SBF v3), measured with [Mollusk](https://github.com/anza-xyz/mollusk) against signatures from `solana-bls-signatures`:

| Operation | Compute Units |
|---|--:|
| `verify_with_hints` (any message length up to ~100 bytes) | 178,700 – 186,100 |
| `verify_with_hints` (32-byte message) | 182,200 |
| `verify_uncompressed_with_hints` (up to ~100 bytes) | 173,500 – 180,600 |
| `verify_uncompressed_with_hints` (32-byte message) | 176,800 |

The spread comes from which SSWU branch each of the message's two field elements takes. Message length adds only SHA-256 cost. Budget `set_compute_unit_limit(240_000)` per signature, plus whatever else the instruction does.

To reproduce, install `cargo build-sbf` (Solana CLI) and run:

```sh
cargo build-sbf --manifest-path program/Cargo.toml --arch v3
cargo test -p program -- --nocapture --test-threads=1
```

Keep the verifiers out of large stack frames: SBF frames are 4 KiB, and `cargo build-sbf` reports an overflow as a warning while the build still succeeds. Check build logs for `Stack offset` or `overflows` (CI does).

## Hint-free verification (experimental)

With the `big-mod-exp` feature, `verify` and `verify_uncompressed` drop the hints entirely: the square roots and inversions of hash-to-curve are computed on-chain with the `sol_big_mod_exp` syscall ([SIMD-0012](https://github.com/solana-foundation/solana-improvement-documents/pull/12)), at about 5k CU per 381-bit exponentiation.

Hash-to-curve takes seven exponentiations in all. Each `map_to_curve` takes two for its square root: one `n^((p-3)/4)` on the norm of `g(x1)`, which both picks the SSWU branch and yields the norm's square root for either branch, and one that yields the Fp2 square root and its inverse together. The two maps' `x1` inversions share a fifth. The point addition and the isogeny take one inversion each. The syscall runs on the raw Montgomery representative, and a per-exponent constant corrects the result, so nothing is converted in or out of Montgomery form. The same constant also absorbs fixed factors such as 1/2 and 253/60 at no cost.

The rest is arranged to save multiplications. On the second SSWU branch, `y = t·u·sqrt(Z·g(x1))`, so `g(x2)` is never evaluated. The isogeny is evaluated in partial fractions of `1/w`, where its constant terms cancel. Computed values are not re-checked; the tests compare every step with the RFC and with the `bls12_381` crate.

```toml
[dependencies]
solana-bls = { version = "0.0.0", features = ["big-mod-exp"] }
```

```rust
use solana_bls::{verify, DST_POP};

verify(&pubkey, msg, &signature, DST_POP)?; // no hints
```

| Operation | Compute Units | Client sends |
|---|--:|--:|
| `verify_with_hints` | 178,700 – 186,100 | 720 B + message |
| `verify` | 274,100 – 305,300 | 144 B + message |

`verify_uncompressed` saves the same ~5,200 CU of decompression for 144 more bytes.

**Not deployable yet.** `sol_big_mod_exp` is behind the `enable_big_mod_exp_syscall` feature gate (`expH2ppKPW2ANEdEmAjfhSEcnBQJfmoX4FjuNpe9ttg`), which is inactive on mainnet-beta, devnet and testnet. A program built with this feature references the syscall and fails to deploy where it is not active. The numbers above come from Mollusk, which enables every feature gate:

```sh
cargo build-sbf --manifest-path program/Cargo.toml --arch v3 --features big-mod-exp
cargo test -p program --features big-mod-exp -- --nocapture --test-threads=1
```

Without `sol_big_mod_exp`, each square root is a ~381-bit exponentiation in software (~570k–840k CU), and RFC 9380 needs at least four: well over the 1.4M CU transaction limit. Hence the hints.

## Availability

The BLS12-381 syscalls sit behind the `enable_bls12_381_syscall` feature gate (`b1sgUiJ3qu7hYm3tNDyyqZNQd6gLGJmJppnLNa93PCQ`), active on mainnet-beta (since slot 425,952,004), devnet and testnet. On a cluster where it is not active the syscalls are not registered, so a program that calls `verify_with_hints` fails to deploy. Check a cluster with:

```sh
solana feature status b1sgUiJ3qu7hYm3tNDyyqZNQd6gLGJmJppnLNa93PCQ --url mainnet-beta
```

## How it works

Every verifier checks `e(-g1, sig) · e(pk, H(msg)) == 1`. Everything except `H(msg)` is a syscall; `H(msg)` is RFC 9380 `hash_to_curve`:

1. **`hash_to_field`**: `expand_message_xmd` with SHA-256 (the `sol_sha256` syscall) gives two Fp2 elements `u0`, `u1`.
2. **`map_to_curve_simple_swu`** onto E2′ for each: the hint gives the point `(x, y)` and which of the RFC's two candidates `x` is. With `t = Zu²` and `den = t² + t`, `x` is the first candidate iff `den·(A′x + B′) = −B′`, and the second iff `(t + 1)·(A′x + B′t) = −B′`. `A′x` and `B′t` cost no multiplications (`A′ = 240u`, `B′ = 1012(1+u)`), so checking the named branch takes two multiplications for the first candidate and one for the second, with no inverse. The candidates never coincide, so only the true branch bit passes. Then `y² = g(x)` and `sgn0(y) == sgn0(u)`. Since `g(x₂) = t³g(x₁)` with `t³` a non-square, at most one candidate has a root, so the RFC's choice is forced. The second point's `y² = g(x)` is not checked here; see step 5.
3. **E2′ addition** `Q0 + Q1`, checked against the slope hint.
4. **3-isogeny** E2′ → E2 at the sum. Its denominators are `w²` and `w³` with `w = x + 6(1−u)`, and the hint is `I = 1/(3w)`, checked by `I·3w = 1`. In partial fractions of `I` the constant terms cancel (`X = x/9 + 16u·I + 16(1+u)·I²`, `Y = y·(−1/27 + 16u·I² + 32(1+u)·I³)`), so the image `R` costs four multiplications, with no polynomial to evaluate.
5. **Cofactor clearing** (Budroni–Pintore, RFC 9380 Appendix G.3) on `R`, whose coordinates are already scaled for encoding, so its bytes need no multiplication. `psi` and `psi²` come from those coordinates; the 141 group operations go through `sol_curve_group_op`, with signs folded into G2 subtractions.

The syscall's first operation rejects an `R` off E2, and that check stands in for the second SSWU point's curve equation. The isogeny satisfies `Y(x)²·g(x) = X(x)³ + b`, so `R` on E2 puts the sum `(x₃, y₃)` on E2′. The checked slope line through the first point then meets E2′ at `Q0`, at `−(x₃, y₃)`, and at a third point whose x is `x₁`, so `(x₁, y₁)` is on E2′. In the degenerate cases `x₀ = x₁` and `x₃ = x₀`, `y₁` is checked directly. A wrong `y₁` therefore always yields an `R` the syscall rejects, or infinity, which no signature verifies against. This saves about 12,000 CU.

The hint layout is `y0 ‖ x0 ‖ y1 ‖ x1 ‖ slope ‖ I`: six Fp2 values, each `c0 ‖ c1`, and each Fp the canonical big-endian Montgomery representative, so decoding needs no multiplication. Field elements are below 2³⁸¹, so the top bit of each `x` hint's first byte is free; it carries that map's branch (set for the second candidate). Anywhere else that bit makes the element non-canonical and the hints are rejected.

Field arithmetic uses 14×29-bit Montgomery limbs: SBPF v3 has no 64×64→128 multiply, so 29-bit limbs keep every product below 2⁵⁸ and column sums accumulate in a `u64` without carries. The kernels in `src/fp29_gen.rs` are generated by `gen/fp29.py`.

## Test layout

| Suite | Count | Purpose |
|---|--:|---|
| `cargo test --lib` | 39 | Field arithmetic, SSWU, isogeny and cofactor unit tests, including the RFC 9380 isogeny and `psi` constants |
| `cargo test --test rfc9380` | 8 | RFC 9380 J.10.1 vectors for `hash_to_field` and `hash_to_curve`; rejection of wrong-sign, wrong-branch and bad-inverse hints, and of off-curve second points, including the `x₃ = x₀` case |
| `cargo test --test cross` | 4 | Cross-checks of `hash_to_g2`, the hint-free `hash_to_g2_compute` and G2 addition against the [`bls12_381`](https://crates.io/crates/bls12_381) crate |
| `cargo test --test blst` | 3 | Signatures from a standard [`blst`](https://crates.io/crates/blst) `min_pk` signer verify under any DST (including 1- and 255-byte DSTs and a 32-byte digest as the message); a DST mismatch is rejected; blst's `aug` is a message prefix |
| `cargo test --test verify` | 9 | `verify_with_hints` and `verify_uncompressed_with_hints` end-to-end off-chain (+1 with `big-mod-exp` for `verify` and `verify_uncompressed`): valid signatures, wrong key/message/DST, identity, off-curve and out-of-subgroup points, proptest sign/verify and hint bit flips |
| `cargo test -p program` | 11 | `verify_with_hints` and `verify_uncompressed_with_hints` inside an SBF program on the real syscalls, against `solana-bls-signatures` signatures; CU benchmarks |
| `cargo test -p program --features big-mod-exp` | +6 | the hint-free `verify` on SBF through `sol_big_mod_exp`; CU benchmarks |

```sh
cargo test --release -p solana-bls
```

## Fuzzing

The [fuzz/](https://github.com/blueshift-gg/solana-bls/tree/master/fuzz) directory contains three [`cargo-fuzz`](https://rust-fuzz.github.io/book/cargo-fuzz.html) targets:

| Target | What it checks |
|---|---|
| `hash_to_g2_xcheck` | `compute_hints` + `hash_to_g2_verify` equal `bls12_381`'s `hash_to_curve` for arbitrary messages and DSTs |
| `hints_tamper` | XOR-ing any non-zero mask into the hints is always rejected, never another point |
| `verify_xcheck` | `verify_with_hints` agrees with a `bls12_381` reference on arbitrary key and signature bytes, and accepts real signatures |

To run:

```sh
cargo install cargo-fuzz                                # one-time
cd fuzz && cargo +nightly fuzz run verify_xcheck        # runs forever; ctrl-C to stop
```

## Security

**Every operation is variable-time.** That is the right trade-off for verification, where the key, message and signature are all public, and the wrong one for anything involving a secret key. This crate does not sign.

Each verifier checks one signature by one key. For aggregate signatures, aggregate the public keys and check proofs of possession yourself; the `DST_POP` ciphersuite assumes every key's proof of possession has been verified, which prevents rogue-key attacks.

## License

Licensed under the [MIT License](https://github.com/blueshift-gg/solana-bls/blob/master/LICENSE). The license includes the standard "as-is" warranty disclaimer — use at your own risk.
