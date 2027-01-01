# Barcode workflows

## Posterior correction

`correct --method distance` keeps the four-column correction table.
`--method bayesian` adds a `posterior` column and requires Phred+33
qualities. The whitelist may include an observed frequency as its
second column. Each prior weight is that frequency plus one. A list
without frequencies uses uniform priors.

For each candidate within the Hamming radius, the model multiplies the
prior by independent per-base likelihoods. With error probability
`p = 10^(-Q/10)`, a match contributes `1-p` and a substitution
contributes `p/3`. Reported posteriors are conditional on the candidate
set. Tied or low-confidence candidates yield `ambiguous`. Exact matches
bypass scoring and leave the posterior blank. The default
`--min-posterior 0.975` requires a strictly higher posterior for a
correction.

`--method cellranger` additionally requires a Hamming radius of one.
Supply dataset-level exact whitelist frequencies for the barcode
correction workflow described in the
[Cell Ranger GEX algorithm](https://www.10xgenomics.com/support/software/cell-ranger/latest/algorithms-overview/cr-gex-algorithm).
This mode covers barcode correction under the model above.

## Barcode discovery

`whitelist --discovery top-reads --expected-cells N` ranks by read
support. `--discovery top-umis --expected-cells N` ranks by exact
distinct UMIs and requires a structure with both cell and UMI segments.
The second output column always reports read support as input for
correction priors.

`--discovery knee` selects the point farthest above the chord joining
the first and last points on a log-rank versus log-read-support plot.
It keeps all barcodes at or above the selected read count. An explicit
`--expected-cells` can cap the result. A flat curve, a curve with no
point above the chord, or fewer than three candidates retains all
candidates. These are barcode ranking methods. Cell calling with an
ambient RNA model requires a feature matrix.

## Barcode-only mates and index reads

For an R1 made entirely of a 16-base cell barcode and a 12-base
UMI, emit only the R2 template.

```sh
kira-umi extract --stdin reads_R1.fq.gz --read2-in reads_R2.fq.gz \
  --read-structure 16C12M --barcode-only r1 --stdout template.fq.gz
```

`--barcode-only r2` selects the opposite direction. Both accept
`--interleaved`. The output uses the single-end route and omits
`--read2-out`. With `--format ubam` it emits an unpaired unmapped record
with raw barcode tags and original barcode qualities.

Add synchronized indexes with `--index1-in`, `--index1-structure`,
`--index2-in` and `--index2-structure`. A structure such as `8B`
extracts eight sample-index bases. Use `S` for bases to discard.
Barcode segments and their qualities concatenate in R1, R2,
I1, I2 order. Index and barcode-only structures consume every base
without retaining a template. Index IDs and record counts must match
the biological FASTQ inputs.

## Passing SAM tags through alignment

Use `extract --barcode-output sam-comment` to keep the original FASTQ
read ID and write a tab-delimited SAM tag comment. This mode replaces
existing FASTQ comments. Run `kira_ls_aligner mem -C` on the resulting
FASTQ files to transfer the fields into aligned records. The output
includes `RX/QX`, `CR/CY` for available cell barcodes, and `BC/QT` for
available sample barcodes. Both mates receive the same barcode tags.

Add `--whitelist` with optional `--correction-method bayesian` or
`--correction-method cellranger` to assign `CB` before alignment.
uBAM supports the same correction options. Raw sequences and qualities
are always preserved. Ambiguous and unmatched corrections retain the
read and omit `CB`. Filter for assigned cells before running a command
that requires `CB`.

For duplex libraries, `--duplex-umi` requires UMI segments from exactly
two input reads. It stores those segments in input order with a
hyphen in `RX` and a space between quality segments in `QX` as defined
by the SAM tag specification. Use uBAM or SAM-comment FASTQ so the
segment boundary can be preserved.

Run the paired-end integration fixture with both binaries available.

```sh
python3 scripts/check_aligner_barcodes.py target/debug/kira-umi /path/to/kira_ls_aligner
```
