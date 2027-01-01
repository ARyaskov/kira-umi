mod align;
mod aligned_consensus;
mod alignment_counts;
mod barcodes;
mod consensus;
mod duplex_group;
mod io;
mod mapping;
mod matrix;
mod molecular_bam;
mod tables;
mod tags;

use clap::{Parser, Subcommand};
use kira_umi::Hardware;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;

#[derive(Parser)]
#[command(version, about)]
pub struct Args {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Extract molecular and cellular barcodes from FASTQ.
    Extract(Box<barcodes::Extract>),
    /// Discover cell barcodes by read rank, distinct UMIs or knee.
    Whitelist(barcodes::Whitelist),
    /// Correct observed barcodes against a fixed whitelist.
    Correct(barcodes::Correct),
    /// Annotate alignment records with molecular family IDs.
    Group(align::Align),
    /// Group duplex templates carrying mate-ordered UMI pairs.
    DuplexGroup(duplex_group::DuplexGroup),
    /// Recompute duplicate flags in inferred molecular families.
    Markdup(align::Align),
    /// Copy a molecular barcode suffix from read names to SAM tags.
    CopyUmi(tags::CopyUmi),
    /// Retain one eligible alignment template per inferred family.
    Dedup(align::Align),
    /// Call single-strand consensus from aligned-in-register observations.
    Simplex(consensus::Consensus),
    /// Call consensus from both independently identified original strands.
    Duplex(consensus::Consensus),
    /// Call reference-aligned consensus from SAM/BAM/CRAM molecular families.
    AlignedConsensus(aligned_consensus::AlignedConsensus),
    /// Prepare coordinate-sorted molecular evidence for pileup.
    MolecularBam(molecular_bam::MolecularBam),
    /// Filter unaligned consensus FASTQ by base calls and quality.
    #[command(alias = "filter")]
    FilterConsensus(consensus::Filter),
    /// Count molecules from sorted, externally assigned observations.
    #[command(alias = "count_tab")]
    CountTab(tables::CountTab),
    /// Count reads or paired fragments using feature tags or genomic annotation.
    Count(Box<alignment_counts::Count>),
    /// Export exact sparse cell counts in feature-by-cell 10x MEX layout.
    Matrix(matrix::Matrix),
}

impl Args {
    pub fn run(self) -> Result<()> {
        let hardware = Hardware::detect()?;
        match self.command {
            Command::Extract(args) => args.run(),
            Command::Whitelist(args) => args.run(),
            Command::Correct(args) => args.run(hardware),
            Command::DuplexGroup(args) => args.run(hardware),
            Command::Group(args) => args.run(hardware, align::Operation::Group),
            Command::Markdup(args) => args.run(hardware, align::Operation::Mark),
            Command::CopyUmi(args) => args.run(),
            Command::Dedup(args) => args.run(hardware, align::Operation::Dedup),
            Command::Simplex(args) => args.run(false),
            Command::MolecularBam(args) => args.run(),
            Command::AlignedConsensus(args) => args.run(),
            Command::Duplex(args) => args.run(true),
            Command::FilterConsensus(args) => args.run(),
            Command::CountTab(args) => args.run(hardware),
            Command::Count(args) => args.run(hardware),
            Command::Matrix(args) => args.run(),
        }
    }
}
