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
