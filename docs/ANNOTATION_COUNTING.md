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
The paired and annotation paths use native counting. The Cell Ranger
count profile retains its own feature tag and observation contract.
