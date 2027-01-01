# Gene expression counting

Use `count --count-profile cellranger` on primary, assigned GEX records.
This profile requires cell barcodes (CB) and defaults to corrected UB.
Counting UB uses exact identity even under the native profile. The profile
does not silently substitute raw UMIs. Use `--umi-tag UR` or `--umi-tag RX`
for raw observations. UY or QX is validated when present.

Within a gene, each raw UMI points to its most abundant strictly stronger
Hamming-one neighbor. Lexical order breaks ties between candidate parents.
Pool support at the root. For each corrected UMI across genes, retain only
a unique maximum by pooled support, dropping tied maxima entirely.
Resolve conflicts independently per sample, library and cell. A gene that
loses every molecule retains an audit row with zero retained support.

When present, xf must include bit 1 and exclude bits 2, 4 and 32.
Use `--xf-representatives` with UB to require bit 8 as well. Support then
counts representatives. Use `--ambiguous skip` for absent or multi-gene GX.
The separate `--mapping-profile cellranger` controls MAPQ interpretation.

This implements selected [GEX counting rules](https://www.10xgenomics.com/support/software/cell-ranger/latest/algorithms-overview/cr-gex-algorithm)
and interprets [BAM tags](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-outputs-bam).
It assumes upstream gene assignment and cell correction. Raw tie-breaking
is explicit here. Full pipeline equivalence and probe assays are outside
the profile.
