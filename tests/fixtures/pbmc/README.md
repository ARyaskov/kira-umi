# PBMC 1k v3 feature observations

Source: [10x Genomics PBMC 1k v3](https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0)
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).
The table aggregates six chromosome 21 alignments by raw UR for one CB
and one STARsolo GX assignment (STAR 2.7.11b, GRCh38, Ensembl 93).
Asterisks denote missing sample and library labels.

There are three distinct identifiers. The last two differ by one base.
Directional grouping joins the singleton to the identifier observed twice.
The other three reads form a separate family. These expectations follow
from the raw observations and grouping rule, independent of CLI output.

The SAM file retains the original genomic coordinates, strand, CIGAR,
mapping quality and UR, CB and GX tags. Read names are replaced and bases
and qualities are omitted. The records are reverse-strand 91M alignments,
so their one-based five-prime ends are POS + 90.

The GTF contains one [Ensembl 93 exon](https://ftp.ensembl.org/pub/release-93/gtf/homo_sapiens/)
covering all six reads. The annotation test removes GX before assignment
and uses the original STARsolo label as its expected gene.
