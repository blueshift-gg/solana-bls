#![no_std]

#[cfg(feature = "std")]
extern crate std;

pub mod fp;
pub mod fp2;

pub use fp::Fp;
pub use fp2::Fp2;
pub mod xmd;
