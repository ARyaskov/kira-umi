# Mate-ordered duplex UMI grouping

Run `kira-umi duplex-group --stdin reads.bam --stdout grouped.bam` for a
library whose RX tag records the UMI on the R1 end followed by a hyphen
and the UMI on the R2 end. Both primary mates must carry the same tag.
Opposite-strand templates contain swapped UMI segments and swap the
forward and reverse mating roles. Each segment must contain A/C/G/T
and their total length cannot exceed 64 bases.

Grouping partitions observations by sample, library, optional
`--cell-tag`, inward-facing unclipped endpoints and normalized segment
lengths. It then applies abundance-based adjacency to the normalized
pair with `--edit-distance-threshold` substitutions across both
segments. R1 on the forward end assigns `MI:<family>/A`. R1 on the
reverse end assigns `MI:<family>/B`. This convention requires
mate-ordered tagging and inward-facing mappings. It supports asymmetric
segment lengths. Templates with alternate rather than primary placement
are not used as family evidence.

The command supports the shared mapping filters and `--strict-namespace`.
It holds up to `--max-records` input records and preserves input order.
It replaces existing MI tags. Reads excluded from grouping remain in the
output with no MI tag. Its output can be used as input to duplex
consensus calling. See the
[fgbio paired-grouping contract](https://fulcrumgenomics.github.io/fgbio/tools/latest/GroupReadsByUmi.html)
for the related MI convention.
