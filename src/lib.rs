//! Exact UMI grouping, barcode processing and molecular counting.
//!
//! Minimum supported compiler: Rust 1.100.1.
//!
//! Disable default features for the library core. Enable `bam` for the
//! `alignment` module. The default `cli` feature includes `bam` and builds
//! the command-line application.
//!
//! ```toml
//! [dependencies]
//! kira-umi = { version = "0.1.0", default-features = false }
//! ```
//!
//! # Count molecules in one cell and gene
//!
//! Each counter belongs to one sample, library, cell and gene. Start a new
//! counter when any of those keys changes. Pass raw support before grouping.
//! These [10x PBMC 1k v3](https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0)
//! observations come from cell `AAAGAACGTCTGCAAT`, gene `ENSG00000205581`.
//! The singleton is one substitution from the UMI observed twice.
//!
//! ```
//! use kira_umi::{Hardware, PackedUmi, counting::MoleculeCounter, grouping::GroupingOptions};
//!
//! let mut counter = MoleculeCounter::new(1000);
//! for (raw, reads) in [(b"TCTTTACTCGTA", 3), (b"TGAATCAGAGGC", 2), (b"TGAATCATAGGC", 1)] {
//!     counter.observe(PackedUmi::encode(raw)?, reads)?;
//! }
//! let counts = counter.count(Hardware::detect()?, GroupingOptions::default())?;
//! assert_eq!(counts.observed_reads, 6);
//! assert_eq!(counts.molecules, 2);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! See [`grouping::group`] for family membership, [`barcode::ReadStructure`]
//! for extracting UMIs and [`consensus::SimplexConsensus`] for combining
//! positionally aligned observations.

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
