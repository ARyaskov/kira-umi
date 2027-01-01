# Alignment, count and QC regression tests

Run `cargo test --offline --locked --test validation_roundtrip`.
The fixtures are small and generated locally.

- The SAM/BAM/CRAM test uses a two-contig indexed reference. The public
  `copy-umi` command sees an existing RX tag that agrees with the query name,
  so it leaves record data intact. The test checks all eleven SAM fields
  and auxiliary tag values after direct BAM and CRAM round trips. It
  includes paired reads, a reverse duplicate, a secondary alignment, signed
  template lengths, nonuniform qualities, mixed CIGAR operations, a read
  group and string, array, character, float and hexadecimal tags. Auxiliary
  tag order is ignored.
- The FASTQ-to-QC test uses 16-base cell barcodes, 40-base UMIs, two cells
  and two expressed genes. `extract` corrects one observed cell barcode
  and writes an unmapped BAM. The fixture reads the BAM through `kira-bam`
  and assigns known coordinates by read ID. This step substitutes for an
  aligner. `group` writes a BAM whose read-family membership is checked
  against known read IDs. `count` assigns features through `kira-count`
  and uses disk spill and two workers to write gzip MEX. `kira-scio`
  reads exact integer counts and calculates per-cell and per-gene QC.
  The same expectations apply to the original and reversed read order.

The molecular fixture yields five families from ten reads. In cell A,
three molecules cover two genes and one third of molecules map to
`MT-ND1`. In cell B, two molecules map to `MT-ND1`. An unobserved gene
in the feature map retains its all-zero row. The test checks the named
gene and cell axes to detect label swaps even when totals agree.

The fixture tests deterministic data transfer and counting. For an
external aligner check, use `scripts/check_aligner_barcodes.py` with the
`kira-ls-aligner` binary.

The external probe runs real paired alignment, group assignment to BAM,
GTF-based fragment counting and MEX export. It checks the corrected cell
label, gene, single matrix coordinate and the QC counts for one family
with two primary reads. Run it with the two existing executables.

```sh
python3 -B scripts/check_aligner_barcodes.py target/release/kira-umi /path/to/kira_ls_aligner
```

The audit regression compares the exact corrected and rejected raw UMIs
in sorted order with in-memory counting and one-entry spill batches. It
also rejects aliases between audit, QC and main output destinations.
