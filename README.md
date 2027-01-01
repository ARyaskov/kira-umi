# kira-umi

A Rust library and CLI for molecular barcode extraction, exact UMI grouping,
deduplication, molecular counting, and consensus from pre-oriented observations.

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

Use an external aligner between extraction and grouping. For FASTQ alignment
pipelines that preserve the extracted name suffix, restore `RX` from that suffix
with `copy-umi`. Cellular grouping expects independently resolved `CB` tags.
Use `extract --format ubam` to carry raw barcode sequences and qualities in SAM
tags before alignment.

## Count and export

```sh
kira-umi count --stdin assigned.bam --gene-tag GX --per-cell --stdout counts.tsv
kira-umi matrix --stdin counts.tsv --output-dir expression --feature-type 'Gene Expression'
```

`count` uses externally assigned feature tags and accepts single-end alignments.
`count-tab` accepts paired-template observations or any preassigned feature data
as a sorted six-column TSV. Both use feature identity independently of alignment
coordinates.

## Consensus

`simplex` and `duplex` accept a sorted family TSV with pre-oriented,
positionally corresponding observations. They emit unaligned FASTQ.
`filter-consensus` applies called-base and mean quality thresholds.

- [Input schemas, CLI behavior, and compatibility](docs/COMPATIBILITY.md)
- [SAM tags and genomic coordinate conventions](docs/SAM_TAGS.md)
- [KIRA ecosystem integration](docs/KIRA_INTEGRATION.md)
- [Validation and performance](docs/ENGINEERING_REPORT.md)
- [Build and release process](docs/RELEASING.md)
