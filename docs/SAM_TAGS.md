# SAM tags and genomic coordinates

| Tag | Use |
| --- | --- |
| RX, QX | Uncorrected extracted UMI and its Phred+33 qualities in uBAM |
| CR, CY | Raw observed cellular barcode and its qualities in uBAM |
| CB | Corrected cell ID used for cell-aware clustering or counting |
| BC, QT | Sample barcode and its qualities in uBAM |
| OX | Optional destination for `copy-umi`; RX is the default |
| RG | Resolves sample (SM) and library (LB). Missing LB falls back to a tagged RG key |
| GX | Default externally resolved feature tag for alignment counting |
| MI | Native molecular family identifier |

Named output files are staged beside the destination and replaced after a
successful write. Streaming stdout can already contain data when an error
occurs. Separate paired FASTQ output files are staged individually.

Genomic identity includes sample/library, optional cell, and one or two
stranded, unclipped five-prime endpoints. Coordinates are one-based and
can be negative after unclipping. Forward reads subtract leading hard
and soft clips. Reverse reads add trailing clips to the inclusive
reference-consuming end. Paired inputs preserve R1 and R2 endpoint
order. Mates are matched by RG and query name and must agree on UMI,
the applicable cell tag, and reciprocal mapping metadata when eligible
for grouping.

Primary unmapped, failed-QC, or below-threshold alignments and templates
are ineligible, retain duplicate flags, and have no native MI. Alternate
alignments follow the corresponding processed template when one is
available. Grouping replaces earlier MI annotations. In-memory family
IDs are sequential within the output. External family IDs derive from
the earliest original ordinal of the winning template and stay stable
when the partition count changes. Use group membership to compare these
execution modes. A representative is selected among templates carrying
the representative UMI by highest summed base quality and then earliest
original ordinal. Existing valid sequence and alignment tags remain
applicable because grouping and deduplication leave sequences and CIGARs
intact.

See the [SAM optional tag specification](https://samtools.github.io/hts-specs/SAMtags.pdf).

## Copying a UMI from a read name

`copy-umi` copies the suffix into `RX` by default or into `OX` when
selected. If the destination already contains the same sequence, its
qualities and `MI` are preserved. Inserting a missing sequence removes
any orphaned companion quality tag (`QX` for `RX`, `BZ` for `OX`).
`--overwrite` allows replacement of a different sequence. Replacement
removes the companion quality and the record's previous `MI` so the
record can be grouped again. The other sequence and quality tag pair
is preserved. The command appends an `@PG` record with the invocation.

## Library identity

`group`, `markdup`, `dedup` and `count` merge read groups sharing the
same sample and explicit library. If LB is absent, the library key is
`@RG:<id>`. An explicit LB starting with `@` gains one leading `@` to
keep these keys distinct. This changes the library labels in counts
and derived matrix barcodes for those two cases. Use the same encoding
when preparing `count-tab` input for comparison.

Without RG, records share the unnamed namespace. Missing sample and
library keys appear as `*` in counts. Unknown RG IDs are errors.
Use `--strict-namespace` to reject eligible templates missing RG, SM or LB.

## Mapping filters

`group`, `markdup`, `dedup` and `count` share these options. The defaults
keep the original primary alignment policy. A threshold of zero disables
MAPQ filtering. With `--mapping-quality N` above zero, numeric MAPQ must be
at least N. Choose the producer explicitly for MAPQ 255.

| `--mapping-profile` | Handling of 255 at a positive threshold |
| --- | --- |
| `sam` (default) | Unavailable, excluded |
| `star` | Pass for STAR's default unique sentinel unless NH is greater than one |
| `cellranger` | Pass for Cell Ranger GEX, including reads reassigned to a unique gene |

These profiles only interpret mapping evidence. They do not implement
Cell Ranger molecule counting or barcode correction. Check the producer's
[STAR parameters](https://github.com/alexdobin/STAR/blob/master/source/parametersDefault)
or [Cell Ranger BAM tags](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-outputs-bam)
before selecting a profile.

- `--multimappers include|exclude|error` handles NH greater than one. In
  the Cell Ranger profile, `mm:i:1` also indicates genomic multimapping.
- `--missing-nh include|exclude|error` controls records lacking NH. Both
  policies default to `include`. To require a known unique placement use
  `--multimappers exclude --missing-nh exclude`.
- `--hit-index N` requires an exact HI match on a primary alignment.
  Missing HI fails this filter. Zero is supported. HI alone does not
  establish uniqueness or promote a secondary alignment to primary.
- `--filter-stats` writes exclusion counts to stderr after successful
  output. Each record contributes at most once, in order of precedence:
  alternate, unmapped, QC failure, missing NH, multimapping, MAPQ, HI,
  then mate exclusion or skipped feature assignment. Malformed tags
  required by a filter are errors.

Counts describe records excluded from independent molecular evidence.
For a pair, both mates must pass. A passing mate whose partner fails
contributes to `mate_filtered`. Alignment commands retain ineligible
templates without MI. Alternate records may inherit a primary decision.
`count` skips filtered records before checking gene and UMI tags.

For example, to count only explicitly unique STAR alignments:

```sh
kira-umi count --stdin assigned.bam --mapping-profile star --mapping-quality 20 \
  --multimappers exclude --missing-nh exclude --filter-stats
```
