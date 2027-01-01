# Compatibility

## Commands and formats

| Command | Input | Output |
| --- | --- | --- |
| `extract` | Single, paired, or interleaved FASTQ, including gzip and BGZF | FASTQ, gzip, BGZF, or unaligned BAM |
| `whitelist` | Single FASTQ and a cell extraction pattern | Ranked barcode/read-count TSV |
| `correct` | Fixed whitelist and observed raw barcode/optional quality TSV | Raw and corrected barcode, status, distance and optional posterior TSV |
| `copy-umi` | SAM/BAM/CRAM and read-name suffixes | SAM/BAM/CRAM with RX or OX |
| `group` | Tagged single-end or paired SAM/BAM/CRAM | Annotated alignments |
| `markdup` | Same as `group` | Annotated alignments and updated duplicate flags |
| `dedup` | Same as `group` | One eligible template per molecular family and unprocessed records |
| `count` | Single-end or paired alignments with tags or annotation | Exact molecular counts TSV or MEX |
| `count-tab` / `count_tab` | Sorted preassigned molecular observation TSV | Exact molecular counts TSV |
| `matrix` | Sorted molecular counts TSV produced by `count` or `count-tab` | Feature-by-cell 10x MEX directory |
| `duplex-group` | Mate-ordered duplex UMI pairs | Strand-specific MI alignments |
| `aligned-consensus` | Aligned families with MI | Merged consensus alignments |
| `molecular-bam` | Deduplicated, grouped or consensus reads | Coordinate-sorted molecular evidence |
| `simplex`, `duplex` | Sorted, pre-oriented family observation TSV | Plain unaligned FASTQ |
| `filter-consensus` / `filter` | Consensus FASTQ | Plain FASTQ |

SAM/BAM/CRAM transport uses `kira-bam`. Local integration tests include
SAM/BAM and a reference-backed CRAM round trip. Supply a matching indexed
FASTA for CRAM where needed. Alignment output format is inferred from the
destination extension, with BAM as the default and on stdout.

## FASTQ extraction

Use `--bc-pattern` with `N` for molecular bases, `C` for cell bases, and `X`
for template bases retained with their original qualities. `--three-prime`
anchors fixed patterns at the end. Paired inputs accept a second pattern
and enforce matching canonical read names and synchronized EOF. Use paired
`--read2-in` and `--read2-out`, or `--interleaved`. For uBAM, both mates go
to `--stdout`. `--min-umi-quality` and `--min-cell-quality` discard a read
or read pair below the threshold. Source qualities are Phred+33.

An alternative `--read-structure` uses length-prefixed segments such as
`8C12M+T`. Segment types are `C` cell, `M` molecular, `T` template,
`B` sample, and `S` skipped. A final `+T` consumes the remainder.
Fixed structures cover the complete read.

`--extract-method regex` uses byte regexes matched from the five-prime end.
Named `umi_*`, `cell_*`, and `discard_*` captures are removed from the
template. Segments of each extracted barcode are concatenated by capture
name, then by mate. Unmatched reads and pairs are filtered. Overlap, fuzzy
expressions, lookarounds, and backreferences are rejected.

`whitelist --expected-cells N --min-reads M` sorts by descending read
support and resolves ties lexically. The [barcode workflows](BARCODE_WORKFLOWS.md) also cover knee selection, UMI ranking and posterior correction.
By default, `correct` finds all whitelist entries within the Hamming threshold and
prefers minimum distance. When qualities are supplied, lower mismatch
quality sum breaks distance ties. Equal scores are reported as ambiguous.
The library and packed algorithms currently accept uppercase A/C/G/T
identifiers of 1 through 64 bases. Variable-length observations in the
same group and ambiguous identifier bases are rejected.

## Molecular grouping

The five native methods corresponding to UMI-tools are `unique`,
`percentile`, `cluster`, `adjacency`, and `directional`. Differential
validation compares read-family partitions against
[UMI-tools 1.1.6](https://github.com/CGATOxford/UMI-tools/tree/v1.1.6)
on 150 generated cases, with equal abundances, transitive edges, shared
descendants, and thresholds 1 and 2. Native equal-abundance UMI choices are
lexical, and template quality ties use the earliest original ordinal.
Read-name extraction options, random representative selection, and the
full UMI-tools command outputs and flags remain compatibility gaps.

The molecular clustering methods `fgbio-identity`, `fgbio-edit`, and
`fgbio-adjacency` follow the fixed-length A/C/G/T subset of the assigners
in [fgbio 4.1.1](https://github.com/fulcrumgenomics/fgbio/tree/4.1.1).
Five executable reference runs covered all three methods at their supported
test thresholds. Identity is exact equality. Edit groups Hamming-connected components with
the lexical minimum as representative. Fgbio adjacency admits a child
with at most `floor(parent / 2) + 1` observations. UMI-tools directional
uses `ceil(parent / 2)`. These flags select clustering only. Genomic keys,
template selection, output tags, and consensus are governed by the native
contracts. The fgbio paired assigner, full fgbio/fgumi profiles, and
differential validation against modern Rust competitors remain open.

`--partitions 2..128` enables two-stage external grouping. It joins
records by read name/read group, collects whole templates by exact
molecular context, and replays family decisions in input order. The
`--max-records` cap applies to each read-name or molecular partition
(alignments or templates respectively), or to the entire alignment
set in memory mode. Increase partitions or the cap if a bucket is
oversized. For adaptive splitting and large-group aggregation use
[`--memory-budget`](EXTERNAL_GROUPING.md). The cap counts records. RSS depends on record size and worker count.
Use `--temp-dir` for the working filesystem. `--threads` processes
independent molecular contexts in a local pool and applies decisions in
context order. Serial and parallel modes use the same IDs and output
order within each execution mode.

## Count table and MEX

`count-tab` requires a UTF-8 TSV with this literal header and positive
integer read support. Sort bytes by the first four fields; keep all
observations for a context contiguous. An empty cell field denotes bulk.
Use one resolved feature assignment per row.

```text
sample	library	cell	feature	umi	reads
sample1	lib1	cell1	gene1	ACGT	4
```

Counts output includes `molecules`, `observed_reads`, and `retained_reads`.
See [paired and annotation assignment](ANNOTATION_COUNTING.md),
[GEX counting](GEX_COUNTING.md) and [bounded runs](COUNT_SPILL.md).
By default SAM feature counting uses the selected `--gene-tag` (default GX) and
rejects missing or semicolon/comma-delimited assignments by default.
`--ambiguous skip` excludes such records. A bulk cell field is empty.
Namespace values missing from alignment metadata are printed as `*`.

`matrix` consumes single-cell counts with nonempty cells and emits
`matrix.mtx`, `features.tsv`, `barcodes.tsv`, and `cell_metadata.tsv`. Use
`--gzip` for gzip output (.gz on each file). Cell metadata maps the exported
barcode to the original sample, library and cell in matrix column order. Entries are exact
unsigned counts serialized as decimal Matrix Market integers. Barcodes
use the percent-encoded sample, library, and cell components separated by
colons. With `--feature-type`, feature IDs also serve as names in first-observation
order. Alternatively pass `--feature-map FILE`, a headerless three-column
TSV of ID, name and type in desired row order, including zero rows.
Every observed ID must occur exactly once in the map.
The nonzero stream is spooled to disk and only the feature dictionary is
retained. H5AD, HDF5 and splicing layers remain open. Resolve multi-gene
assignments before export.

## Consensus input and model

```text
family	strand	sequence	quality
family1	A	ACGT	IIII
family1	A	ACGT	IIII
```

The TSV is sorted by family ID. Each observation must already be oriented
to the same ungapped nucleotide coordinate frame. Simplex accepts
strand A. Duplex accepts A and B, independently requires read support on
each original strand, and calls bases only on strand agreement. An
incomplete duplex emits no read. The caller must resolve assay-specific
original strand identity before generating the TSV. R1 and R2 from one
template alone provide one original-strand observation.

Simplex uses a uniform prior, an independent Phred-derived symmetric
substitution model, and log likelihood ratios quantized at a scale of one
million. Uncertain ties and below-depth positions are N with Q0. Confidence
uses the normalized alternate likelihoods, rounded to integer Phred and
capped. Duplex quality is the smaller of the two agreeing strand
qualities. For paired strand assignment see [duplex grouping](DUPLEX_GROUPING.md).
The separate [aligned caller](ALIGNED_CONSENSUS.md) supports aligned
indels, configurable error terms and consensus BAM. Realignment
remains a downstream step.
