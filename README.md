# kira-umi

A Rust library and CLI for molecular barcode extraction, exact UMI grouping,
deduplication, molecular counting, and aligned and tabular consensus.

## Build

Use Rust **1.100.1** and a native C build toolchain for the BGZF dependency from
`kira-bam`. Packed-distance queries use AVX2 or NEON when detected at runtime. The
portable scalar kernel supports other CPUs.

```sh
cargo build --release --locked
cargo run --release --locked -- --help
```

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
- [KIRA ecosystem integration](docs/KIRA_INTEGRATION.md)
- [Molecular QC and pipeline JSON](docs/MOLECULAR_QC.md)
- [Read-level UMI-tools and fgbio comparisons](docs/DIFFERENTIAL.md)
- [Alignment and KIRA pipeline fixtures](docs/ROUNDTRIP_VALIDATION.md)
- [Matrix, correction, consensus and resource validation](docs/VALIDATION_ORACLES.md)
- [Validation and performance](docs/ENGINEERING_REPORT.md)
- [Build and release process](docs/RELEASING.md)
