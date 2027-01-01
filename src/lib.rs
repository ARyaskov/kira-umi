//! Exact molecular identifier processing. Create a [`Hardware`] token before
//! using the runtime-dispatched neighborhood kernels.

#[cfg(feature = "bam")]
pub mod alignment;
pub mod barcode;
pub mod consensus;
pub mod counting;
pub mod grouping;
mod hardware;
pub mod neighbors;
mod sequence;

pub use hardware::{Hardware, UnsupportedHardware};
pub use sequence::{PackedUmi, SequenceError};
