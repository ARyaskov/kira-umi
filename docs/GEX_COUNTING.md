# Gene expression counting

Use `count --count-profile cellranger` on primary, assigned GEX records.
This profile requires cell barcodes (CB) and defaults to corrected UB.
Count UB by exact identity within each sample, library, cell and gene.
The same corrected UB in two eligible genes counts once in each. The
producer has already resolved gene assignments. Use raw UR or RX if
cross-gene conflict resolution is still needed. The profile
does not silently substitute raw UMIs. Use `--umi-tag UR` or `--umi-tag RX`
for raw observations. UY or QX is validated when present.

For raw input only, compare each UMI with itself and all observed
Hamming-one neighbors in its gene. Select the highest original read
support, breaking ties in favor of the lexicographically greatest DNA
sequence (A < C < G < T). Apply that substitution once, even if the
chosen neighbor itself maps elsewhere. This replaces the previous
strict-abundance rule. QC reports the method as `one-step-abundance`.

Pool support by the resulting sequence. For each corrected UMI across genes, retain only
a unique maximum by pooled support, dropping tied maxima entirely.
Resolve conflicts independently per sample, library and cell. A gene that
loses every molecule retains an audit row with zero retained support.

When present, xf must include bit 1 and exclude bits 2, 4 and 32.
Use `--xf-representatives` with UB to require bit 8 as well. Support then
counts representatives. Use `--ambiguous skip` for absent or multi-gene GX.
The separate `--mapping-profile cellranger` controls MAPQ interpretation.

This implements selected [GEX counting rules](https://www.10xgenomics.com/support/software/cell-ranger/latest/algorithms-overview/cr-gex-algorithm)
and interprets [BAM tags](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-outputs-bam).
It assumes upstream cell correction. With raw UMIs, the profile can
also [assign genes from a reference annotation](ANNOTATION_COUNTING.md)
instead of reading GX. Full pipeline equivalence and probe assays are
outside the profile.


The corrected-UB regression uses eligible observations from chromosome 21
of [10x Genomics PBMC 1k v3](https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0)
(Cell Ranger 3.0.0, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).
The tests project CB, GX, xf and either UB or UR, strip the single GEM
group suffix and replace unrelated alignment fields with placeholders.
The raw regression checks both an equal-support pair and a three-UMI
chain against the observed UB labels without supplying those labels
to the counter.
