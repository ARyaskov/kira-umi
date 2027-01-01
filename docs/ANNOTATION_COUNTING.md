# BAM and annotation molecule counts

The native counting profile can assign features directly using the
`kira-count` annotation parser and overlap index.

```sh
kira-umi count --stdin reads.bam --annotation genes.gtf \
  --paired --per-cell --strandedness reverse --ambiguous skip
```

GTF and GFF3 default to exon rows grouped by `gene_id`. Select a different
type or attribute with `--annotation-feature-type` or `--annotation-group-by`
when required by the annotation. BED uses its name column and SAF uses
`GeneID`. Gzip input and explicit `--annotation-format` are supported.
The aligner's header defines reference IDs. Assignment compares reference
names with the annotation and uses covered CIGAR blocks.

Paired counting requires primary records with complementary end flags
grouped by RG and QNAME. Both mates must pass the existing mapping
filters, have reciprocal mate coordinates and agree on the selected UMI tag.
With `--per-cell` the selected cell tags must also agree. Resolve cell
and UMI tags upstream. With `--annotation`,
the union of both mates' covered blocks must yield one feature. With
preassigned tags, both mates must carry the same resolved feature.
Overlapping ends contribute one observation per fragment. Missing or
ambiguous assignments follow `--ambiguous`. In paired mode the output
columns `observed_reads` and `retained_reads` report fragment support.

`--max-pending-pairs` bounds the number of unmatched primary records
held during collation. Query-name locality reduces memory demand.
Paired counting requires the native profile. For single-end annotation
with the Cell Ranger profile, supply raw UMIs with `--umi-tag UR` or
`--umi-tag RX`. The profile implies per-cell assignment. A corrected UB
is specific to the original gene assignment.

## Single-end transcript assignment

The default `--annotation-policy auto` checks transcript compatibility
for single-end `--per-cell` counts of GTF exons grouped by `gene_id`
when the annotation provides `transcript_id`. This changes the previous
overlap behavior for those inputs. For paired reads, bulk counts, other
formats or groupings, and GTF files without transcript IDs, auto keeps
the union of overlapping features. Use `--annotation-policy overlap`
to request that behavior explicitly, including for mixed annotations.

`--annotation-policy transcript` requires single-end GTF exon input
grouped by gene and can also be selected for bulk counts. In transcript
mode every exon must have a transcript ID. Each transcript must have
one parent gene, one chromosome and nonoverlapping exons. Repeated
identical exon rows are collapsed. Mixed annotations with missing IDs
fail in transcript mode, including when selected by auto.

Each aligned block must fit within an exon of the same transcript.
Every CIGAR N must join consecutive annotated exon boundaries exactly.
Insertions and clips consume no reference bases. Deletions remain in
the exon span. On a stranded run only transcripts of the requested
strand qualify. All compatible transcripts must point to one gene.
Partial overlaps and ambiguous genes follow `--ambiguous`. Use overlap
mode for alignments crossing the origin of a circular sequence.

The mapping filters still apply before assignment. In particular,
`--multimappers exclude` discards reads with multiple genomic hits even
when only one gene could explain those hits. Secondary records do not
supply independent observations.

## Resolving genomic hits to a single gene

Use a complete single-end SAM or BAM with corrected cell tags and raw
UMIs. This example assigns genes without GX or UB and then applies the
[raw GEX counting rules](GEX_COUNTING.md).

```sh
kira-umi count --stdin mapped.bam --annotation genes.gtf \
  --strandedness forward --mapping-profile star --resolve-gene-hits \
  --ambiguous skip --count-profile cellranger --umi-tag UR \
  --matrix-dir counts --feature-type "Gene Expression"
```

`--resolve-gene-hits` requires per-cell transcript assignment. It also
works with native counting and `--per-cell`. It replaces the selection
by `--multimappers`, `--missing-nh` or `--hit-index`. The ordinary
primary-only policy stays in effect when the flag is omitted.

Each mapped, non-supplementary record needs NH and a query name. Within
each read group, a query name must have exactly one primary. For NH > 1,
provide all hits with distinct HI values from 1 through NH, the same NH,
cell barcode and raw UMI. Incomplete or inconsistent sets fail the run.
Coordinate order is supported. The primary determines mapping and xf
eligibility. Secondary hits supply transcript evidence only. Ignore hits
with no compatible transcript. Count one observation if the remaining
transcripts across all hits identify exactly one gene, even if the
primary has no match. Zero or multiple genes follow `--ambiguous`.

The real-data regressions project primary and secondary alignment fields and cell
and UMI tags from [10x Genomics PBMC 1k v3](https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0)
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)) after
realignment against chromosome 21 of GRCh38 using STARsolo 2.7.11b.
Expected gene labels come from Gene GX tags. The fixture retains
overlapping [Ensembl 93 exons](https://ftp.ensembl.org/pub/release-93/gtf/homo_sapiens/),
replaces read names and omits sequences and qualities.
