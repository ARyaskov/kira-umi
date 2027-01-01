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
mod qc;
mod tables;
mod tags;

use clap::{Parser, Subcommand};
use kira_umi::Hardware;

type Result<T> = std::result::Result<T, Box<dyn std::error::Error + Send + Sync>>;

#[derive(Parser)]
#[command(version, about)]
pub struct Args {
    /// Write molecular QC for extraction, correction, grouping or counting.
    #[arg(long, global = true)]
    qc_json: Option<std::path::PathBuf>,
    /// Sample label to join stages in a QC bundle.
    #[arg(long, global = true, requires = "qc_json")]
    qc_sample: Option<String>,
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Bundle stage reports and companion kira-qc JSON for one sample.
    Qc(qc::Bundle),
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
    pub fn run(self, matches: &clap::ArgMatches) -> Result<()> {
        let hardware = Hardware::detect()?;
        let report = qc::Report::prepare(matches, self.qc_json, self.qc_sample)?;
        let mut metrics = qc::Metrics::default();
        if report.is_some() && !matches!(self.command, Command::Extract(_) | Command::Correct(_)) {
            metrics.families = Some(qc::Families::default());
        }
        match self.command {
            Command::Qc(args) => args.run(),
            Command::Extract(args) => args.run(&mut metrics),
            Command::Whitelist(args) => args.run(),
            Command::Correct(args) => args.run(hardware, &mut metrics),
            Command::DuplexGroup(args) => args.run(hardware, &mut metrics),
            Command::Group(args) => args.run(hardware, align::Operation::Group, &mut metrics),
            Command::Markdup(args) => args.run(hardware, align::Operation::Mark, &mut metrics),
            Command::CopyUmi(args) => args.run(),
            Command::Dedup(args) => args.run(hardware, align::Operation::Dedup, &mut metrics),
            Command::Simplex(args) => args.run(false),
            Command::MolecularBam(args) => args.run(),
            Command::AlignedConsensus(args) => args.run(),
            Command::Duplex(args) => args.run(true),
            Command::FilterConsensus(args) => args.run(),
            Command::CountTab(args) => args.run(hardware, &mut metrics),
            Command::Count(args) => args.run(hardware, &mut metrics),
            Command::Matrix(args) => args.run(),
        }?;
        if let Some(report) = report {
            report.finish(metrics)?;
        }
        Ok(())
    }
}
