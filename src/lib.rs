//! Exact molecular identifier processing. Create a [`Hardware`] token before
//! using the runtime-dispatched neighborhood kernels.

pub mod grouping;
mod hardware;
pub mod neighbors;
mod sequence;

pub use hardware::{Hardware, UnsupportedHardware};
pub use sequence::{PackedUmi, SequenceError};
