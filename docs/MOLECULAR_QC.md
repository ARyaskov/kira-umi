# Molecular QC JSON

Use `--qc-json FILE` on `extract`, `correct`, `group`, `markdup`, `dedup`,
`duplex-group`, `count` or `count-tab`. The report is a separate file.
Use a distinct path for every output. Processing errors leave an existing
report untouched. Each path is published independently after success.
A final report write error can occur after the primary output was committed.

```sh
kira-umi extract --stdin reads.fq --bc-pattern CCCCNNNN --stdout tagged.fq \
  --qc-sample S1 --qc-json extract.json
kira-umi count --stdin assigned.bam --per-cell --stdout counts.tsv \
  --qc-sample S1 --qc-json count.json
kira-umi qc extract.json count.json --fastq-qc S1_fastqc/kira_qc.json \
  --stdout molecular_qc.json
```

The stage envelope contains `tool`, `version`, `schema_version` (currently
`1.0`), `stage`, `sample_name`, input counts, `support_unit`, `barcodes`,
`families`, `exclusions` and `provenance`. Parameters are strings, including
CLI defaults and input paths. Standard input is identified as `-`.
A sample name labels the invocation. It does not filter or split the data.
Use separate invocations for separate library reports. Treat paths, names
and imported upstream JSON as potentially sensitive.

## Units

- FASTQ counts exclude index reads. Two biological mates count as two
  reads and one fragment, even when a barcode-only mate is consumed.
  Alignment input counts primary reads, including filtered primaries.
  Secondary and supplementary records appear separately under `alternate`.
  For preaggregated tables, use `observed_support`. Original read and
  fragment counts are unknown. A null field also denotes a missing
  measurement or an undefined ratio with a zero denominator.
- Extraction rates use all input fragments. One accepted fragment supplies
  one extracted barcode observation. With a whitelist the outcomes are
  exact, corrected, ambiguous and unmatched. Rejected observations include
  failed patterns, low quality and unmatched barcodes. Ambiguous calls
  have their own category. A failed cell assignment can still yield an
  output read without CB. The separate `correct` command uses input rows.
- Distinct UMI counts before grouping are summed across biological contexts.
  For UB input they describe the supplied corrected labels. Duplex input
  uses canonical pairs. The after count is the number of retained families.
  The histogram maps size to number of families. Size counts template
  support before representative selection. Count tables use supplied
  support. The singleton rate divides size-one families by all retained
  families. Saturation is (retained support - families) / retained support.
  Both use aggregate counts rather than averages of context percentages.
- Only `duplex-group` has original-strand evidence. A parent with evidence
  on both A and B counts once as duplex. The remaining parents are simplex.
  The reported fractions describe observed families before consensus filters.
- Mapping exclusion reasons count records, including the eligible mate
  discarded with a failing mate. `family_filter_support` counts observations
  lost during grouping or cross-gene resolution in the stage support unit.
  Raw integer totals are exact, including totals above the u64 range.
  Use an arbitrary precision JSON reader when necessary.

## Pipeline integration

The `qc` command bundles named stage reports under `stages` and preserves
the companion documents under `fastq_qc`. It rejects mixed sample labels,
duplicate stages, unknown schema versions and duplicate mate reports.
It never adds counts across stages. For the `KIRA_QC.out.json` channel in
kira-nextflow, join on `meta.id`, use that ID as `--qc-sample`, and stage
each input in its own directory because mates share the same basename.
Pass one `--fastq-qc` per file, with the upstream labels S1 or S1_R1 and S1_R2.
The companion must be kira-qc schema 1.0 with basic statistics enabled.

The build uses the exact serde_json 1.0.157 version required by the
[published kira-count manifest](https://docs.rs/crate/kira-count/0.2.0/source/Cargo.toml).
