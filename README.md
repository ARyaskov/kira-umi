# kira-umi

`kira-umi` is a CLI and Rust library for counting molecules in sequencing
experiments that use unique molecular identifiers (UMIs). Extract barcodes, group
reads from the same molecule and generate deduplicated counts or consensus
sequences for bulk and single-cell RNA-seq.

## Installation

Install from [crates.io](https://crates.io/crates/kira-umi) with Rust 1.100.1 or newer and a C compiler.

```sh
cargo install kira-umi --locked
kira-umi --help
```

## Build

**Rust >= 1.100.1** is supported. The checkout pins the minimum version for
reproducible builds. The default CLI and the `bam` feature also need a C
compiler for libdeflate. Packed-distance queries use AVX2 or NEON when
available and fall back to a portable scalar implementation.

```sh
cargo build --release --locked
cargo run --release --locked -- --help
```

## Use as a Rust library

For barcode processing, grouping, counting, consensus and neighbor search,
use the library core.

```toml
[dependencies]
kira-umi = { version = "0.1.1", default-features = false }
```

For SAM/BAM alignment primitives, enable `bam` on the same dependency.

```toml
[dependencies]
kira-umi = { version = "0.1.1", default-features = false, features = ["bam"] }
```

The default `cli` feature includes `bam`, the command-line program and
GTF-based assignment through `kira-count`. Library-only builds can count
observations that have already been assigned to a feature. Run
`cargo doc --open --no-deps` for executable examples.

## Extract and group

```sh
kira-umi extract --stdin reads.fq.gz --bc-pattern CCCCCCCCNNNNNNNN   --stdout extracted.fq.gz
kira-umi group --stdin aligned.bam --stdout grouped.bam --umi-tag RX --per-cell
kira-umi dedup --stdin aligned.bam --stdout dedup.bam --umi-tag RX   --per-cell --paired --partitions 32 --temp-dir scratch
```

Use an external aligner between extraction and grouping. See
[barcode workflows](docs/BARCODE_WORKFLOWS.md) for synchronized indexes,
barcode-only mates, correction and SAM comment transfer.
See [large alignment files](docs/EXTERNAL_GROUPING.md) for streaming and spill.
For FASTQ alignment
pipelines that preserve the extracted name suffix, restore `RX` from that suffix
with `copy-umi`. Cellular grouping expects independently resolved `CB` tags.
Use `extract --format ubam` to carry raw barcode sequences and qualities in SAM
tags before alignment.

## Count and export

```sh
kira-umi count --stdin assigned.bam --gene-tag GX --per-cell --stdout counts.tsv
kira-umi count --stdin paired.bam --paired --annotation genes.gtf --ambiguous skip --per-cell --matrix-dir cells --feature-type 'Gene Expression'
kira-umi matrix --stdin counts.tsv --output-dir expression --feature-type 'Gene Expression'
```

`count` uses either feature tags or [annotation assignment](docs/ANNOTATION_COUNTING.md)
for single-end or paired input. See [GEX counting](docs/GEX_COUNTING.md)
for corrected UB and gene conflicts, and [large counts](docs/COUNT_SPILL.md)
for external sorting and direct MEX output.
`count-tab` accepts paired-template observations or any preassigned feature data
as a sorted six-column TSV. Once assigned, observations are grouped by
feature identity independently of alignment coordinates.

## Consensus

[Duplex grouping](docs/DUPLEX_GROUPING.md) assigns strand-specific MI.
[Aligned consensus](docs/ALIGNED_CONSENSUS.md) calls one sequence per
family. Use [molecular BAM](docs/MOLECULAR_PILEUP.md) to prepare inputs
for allele depth calculations.

`simplex` and `duplex` accept a sorted family TSV with pre-oriented,
positionally corresponding observations. They emit unaligned FASTQ.
`filter-consensus` applies called-base and mean quality thresholds.

- [Input schemas, CLI behavior, and compatibility](docs/COMPATIBILITY.md)
- [SAM tags and genomic coordinate conventions](docs/SAM_TAGS.md)
- [KIRA ecosystem integration](https://github.com/ARyaskov/kira-umi/blob/main/docs/KIRA_INTEGRATION.md)
- [Molecular QC and pipeline JSON](docs/MOLECULAR_QC.md)
- [Read-level UMI-tools and fgbio comparisons](https://github.com/ARyaskov/kira-umi/blob/main/docs/DIFFERENTIAL.md)
- [Alignment and KIRA pipeline fixtures](https://github.com/ARyaskov/kira-umi/blob/main/docs/ROUNDTRIP_VALIDATION.md)
- [Matrix, correction, consensus and resource validation](https://github.com/ARyaskov/kira-umi/blob/main/docs/VALIDATION_ORACLES.md)
- [Validation and performance](https://github.com/ARyaskov/kira-umi/blob/main/docs/ENGINEERING_REPORT.md)
- [Build and release process](https://github.com/ARyaskov/kira-umi/blob/main/docs/RELEASING.md)
