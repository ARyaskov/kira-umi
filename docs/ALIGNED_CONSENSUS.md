# Aligned molecular consensus

`kira-umi aligned-consensus --stdin grouped.bam --stdout consensus.bam`
uses primary mapped records carrying MI. Add `--duplex` after
`duplex-group` to combine separate A and B original-strand families by
MI without its suffix. A template is identified by QNAME and RG.
Primary alignments absent MI are skipped. A conflicting template or
namespace is an error.

Consensus is conditional on the supplied alignment. Projected sequence
is already in genomic orientation under SAM. Soft clips are omitted.
Reference skips and uncovered gaps are represented with CIGAR N.
An overlapping pair contributes at most one observation per template
per position. The stronger base quality wins. A base tie between
different calls abstains. Duplex positions require agreement between
original-strand calls.

Indel calls require identical supported events. Deletions must agree at
every position of the full event. Insertions require matching sequences
among reads with callable bases at both flanks. An empty insertion allele
also contributes when both flanks are callable. Low support and
conflicting events suppress the indel. Normalize repeat-associated indels
before grouping for consistency across equivalent alignments.

The substitution model combines symmetric independent sequencing and
post-tagging error probabilities. A shared pre-tagging error limits
confidence once, after strand evidence is combined. Set the Phred-scaled
terms with `--pre-umi-phred` and `--post-umi-phred`. The defaults are 45
and 40. Duplex uses the smaller of the two agreeing strand qualities
before the shared cap. Calibration values are assay-specific. Validate
them against control data with known truth before interpreting them as
empirical error rates. The original TSV commands retain their default
likelihood model.

The output has one alignment per called family and is unsorted. It keeps
MI and a consistent CB. Original RG is retained when all members agree. If a family spans read
groups with the same library, a consensus RG preserves sample and library.
BAM/SAM/CRAM output is selected by filename, with BAM on stdout. The
output flags describe a merged, unpaired observation in reference
orientation. Use the strand metrics for original-strand evidence.

| Tag | Meaning |
| --- | --- |
| `za`, `zb` | Number of input templates by strand |
| `ya`, `yb` | Per-query-base strand depths as unsigned 32-bit arrays |
| `xa`, `xb` | Per-query-base disagreements within each strand |
| `zd` | Count of positions with discordant original-strand calls |

Use `--min-reads` for template support per strand and `--min-depth` for
base support per strand. Set `--max-records`, `--max-record-bases`, and
`--max-projected-bases` to bound the current in-memory path.
