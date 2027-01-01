# Scientific validation

Run these comparators on outputs produced independently from the same reads,
reference and annotations. Store the producer versions, command lines, input
checksums and JSON report together. Synthetic fixtures exercise the validator
and selected kira-umi behavior. They cannot establish parity on a biological
dataset.

`scripts/validate_molecules.py` uses the Python standard library. It writes a
versioned JSON result to stdout. Exit 0 indicates agreement, a consensus result
within the requested bounds, or successful workload execution. Exit 1 indicates
a discrepancy or failed workload. Exit 2 indicates malformed input or an
execution error.

## Cell Ranger and STARsolo

Compare equivalent count matrices. Choose the same raw or filtered population,
feature annotation and counting policy for both producers. The comparator joins
by feature ID and cell barcode. It accepts plain or gzip Matrix Market integer
coordinates and plain or compressed axes. Legacy `genes.tsv` is supported.

```sh
python3 scripts/validate_molecules.py mex \
  --reference-mex cellranger/outs/filtered_feature_bc_matrix \
  --candidate-mex kira-mex --cell-map cells.tsv
```

The optional `--cell-map` is a headerless TSV with candidate barcode followed
by reference barcode. This explicitly resolves namespaced KIRA barcodes and
upstream suffix differences. Only one-to-one renaming is allowed. Axis
differences remain visible in the result. Empty axes, negative counts and
invalid coordinates are rejected. Repeated coordinates sum as integers.
Unlisted pairs are zero. The report includes axis differences, per-pair
mismatch examples, signed count deltas across the union of nonzero pairs and
a histogram of total absolute count errors per cell. Sparse entries are
kept in memory.

With STARsolo, also compare the raw and corrected UMI on the same alignment
record. Request `UR` and `UB` from STARsolo in its coordinate-sorted BAM.
Supply SAM converted from that BAM without rewriting tags or read names.

```sh
python3 scripts/validate_molecules.py starsolo \
  --reference-mex starsolo/Solo.out/Gene/raw --candidate-mex kira-mex \
  --reference-sam star.sam --candidate-sam kira-corrected.sam
```

The key consists of read group, QNAME and mate ordinal. Secondary and
supplementary records are ignored. If producers use different raw or corrected
tags, use the corresponding `--reference-raw-tag`, `--reference-umi-tag`,
`--candidate-raw-tag` or `--candidate-umi-tag`. The candidate must carry the
actual corrected UMI for that record. Agreement and disagreement of assigned
UMIs, unassigned records, missing reads and input UMI differences have
separate outcomes. Use `--report-only` to return exit 0 for reported scientific
differences, for example with deliberately different correction algorithms.

To compare the native GEX profile, produce a correction audit with
`count --count-profile cellranger --umi-tag UR --umi-audit candidate.tsv`.
Add `--candidate-audit candidate.tsv` and use the raw-tag alignment file for
`--candidate-sam`. The audit rows carry sample, library, cell, feature, raw
UMI, corrected UMI and contributing read count. An empty corrected UMI marks
a rejected conflict. The comparator projects the audit onto the candidate
SAM using CB, GX and the raw UMI. Use a single sample and library with
unambiguous cell and feature tags for this projection.

See the [Cell Ranger MEX format](https://www.10xgenomics.com/support/software/cell-ranger/7.2/analysis/outputs/cr-outputs-mex-matrices)
and [STARsolo output tags and matrices](https://github.com/alexdobin/STAR/blob/master/docs/STARsolo.md).

## Known-truth consensus

```sh
python3 scripts/validate_molecules.py consensus \
  --truth families.fa --called duplex.fastq \
  --max-error-rate 0.001 --max-no-call-rate 0.05
```

Supply one known sequence per FASTA family. The FASTQ names identify the same
families and the sequences must already share truth orientation, length and
coordinates. This comparator measures substitutions in callable bases. Evaluate
indel accuracy with an independent alignment-aware truth set. A no-call is an
`N` or a base of an absent family. The no-call denominator includes every
truth base. The error denominator includes only A/C/G/T calls. Each reported
Phred bin includes its size, observed error fraction and nominal probability
`10^(-Q/10)`. Zero-error bins leave observed Phred null. Interpret calibration
only with support sufficient for the desired precision.

## Resource measurements

```sh
python3 scripts/validate_molecules.py measure --read-count 300000 \
  --temp-dir scratch -- target/release/kira-umi group \
  --stdin fixture.sam --stdout grouped.bam \
  --memory-budget 268435456 --temp-dir '{scratch}' --qc-json '{qc}'
```

The command receives a private temporary directory through `TMPDIR` and optional
`{scratch}` substitution. It writes workload stdout to stderr. Run the measured
executable directly on macOS or Linux for a peak child RSS value. Scratch usage
is sampled for both apparent and allocated bytes. Very short-lived files,
unlinked open files and files outside scratch are outside that measurement.
Elapsed time includes process launch and exit. Use `--reads FILE` to count FASTQ
records independently before timing. Repeat it for mates. Use `--read-count` for
an independently determined primary SAM/BAM/CRAM read count.
The optional literal `{qc}` argument requests a fresh stage report inside
scratch. Processed reads and throughput come from this report. If its
count disagrees with the input count the comparator exits 1. Without a
report those two measurements are null. Verify
equivalent scientific results before comparing throughput across tools.

## Fixture regressions

```sh
KIRA_UMI_VALIDATION_BIN="$PWD/target/debug/kira-umi" \
  python3 -B scripts/test_validate_molecules.py -v
```

The binary path enables known-truth simplex and duplex checks and a measured
external grouping run that also verifies per-read family membership. The
comparator tests run without the binary.
