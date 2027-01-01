# Engineering report

## Original validation baseline

The tables and measurements below describe the original release baseline.
See the [current command inventory](COMPATIBILITY.md) for subsequent
changes to grouping, counting, extraction and consensus.

The crate separates barcode extraction and correction, genomic template
identity, feature identity, sequence-level grouping, and consensus.
The public library accepts borrowed reads and packed identifiers or
preaggregated observations. The CLI owns streaming transports, validation,
files, and output provenance. See the [command and format
inventory](COMPATIBILITY.md), [SAM contract](SAM_TAGS.md), and [dependency
review](KIRA_INTEGRATION.md).

| Milestone | Delivered | Open work |
| --- | --- | --- |
| A. Molecular identifiers | Paired/interleaved FASTQ, uBAM, fixed and regex extraction, observed-frequency whitelists, ambiguity-aware correction, packed DNA, exact adaptive neighborhood search, five UMI-tools methods | Knee and UMI-based barcode discovery, IUPAC-preserving identifiers, validated barcode quality calibration, variable lengths beyond the documented contract |
| B. Alignment grouping | SAM/BAM/CRAM, resolved paired templates, namespaces, exact disk partitions, deterministic parallel grouping, duplicate marking and removal | Byte-budget planner and skew handling for oversized molecular groups, additional UMI-tools multimapping and compatibility options, optical duplicates and full QC reports |
| C. Molecular counting | Tagged single-end and externally assigned template counts, exact u64 support, streamed sparse 10x MEX export | Paired feature assignment, H5AD/HDF5 and KIRA-cache writers, RNA layers, richer gene ambiguity resolution |
| D. Consensus | Native position-wise simplex and two-strand agreement from pre-oriented observations, quality and called-base filtering, three fgbio grouping assigners | Paired duplex UMI assignment, automatic strand orientation, CIGAR/indel harmonization, amplification-error modeling, consensus BAM and realignment, comparison with fgbio/fgumi consensus |
| E. Production hardening | Native workflow definitions, RustSec and dependency policy, stable packaging, fuzz harnesses, independent fixtures and reproducible local measurements | Hosted CI and native non-Linux runtime validation, registry activation, fused alignment-to-consensus pipelines, real-sequencing datasets and competitor parity |

There is no measured fgumi or umi-tools-rs performance result. Full command
profiles and byte-for-byte output interoperability remain open. Native
UMI-tools and fgbio differential checks compare partitions, excluding
arbitrary family numbers and representative output ordering.

## Packed DNA and exact search

Uppercase DNA is encoded two bits per nucleotide in a u128, with length
retained explicitly. Hamming distance collapses each pair of XOR bits
to one mismatch bit before counting. AVX2 uses nibble lookups and byte
sums for two packed candidates at a time. NEON uses per-byte population
count and horizontal reduction. Runtime feature checks gate kernels;
single comparisons and SIMD tails use direct packed operations.
The Linux x86_64 host ran the AVX2 oracle. The NEON module compiled for
aarch64. Full aarch64 project cross-compilation requires the native C
cross toolchain for upstream libdeflate; native CI is configured separately.

The planner selects exact identity lookup, packed scans, one-substitution
enumeration, or an exact pigeonhole index. For radius one it switches to
enumeration when the group size exceeds six times the UMI length. At radius
two or three, groups of at least 128 keys use disjoint blocks whenever the
identifier length permits it. The candidate is verified once, at its
earliest matching block. Dense or repetitive buckets can still approach
quadratic query work. These switches are engineering heuristics and have
yet to be tuned on real workloads.

Graph traversals query neighbors lazily. Directional assignment respects
the parent abundance rule and uses a stable abundance/lexical root order.
Adjacency first finds a connected component and covers it with the
shortest abundance-ordered prefix of leads, which can include a lead
already covered by a stronger node. Feature counting and genomic
deduplication share the grouping algorithms and supply their own group
identity. Genomic representatives come from the chosen UMI family by
summed template quality and source order.

## Validation

- Rust 1.100.1 Linux x86_64 ran debug and optimized Rust tests, formatting,
  and Clippy with warnings denied. Public fixtures validate strict mate
  synchronization, reciprocal genomic mates, unclipping, namespaces,
  same memberships across memory modes, stable output across worker
  counts, reference-backed CRAM, and exact MEX counts above 2^24.
- The five UMI-tools methods matched 150 CLI/reference family partitions
  against UMI-tools 1.1.6. Three fgbio 4.1.1 assigners matched in five
  executable runs across four genomic contexts.
- An independent byte-wise oracle checks every adaptive neighborhood
  strategy. An independent direct probability model checks consensus
  base and quality results. Duplex fixtures require separate A and B
  inputs and assert no-calls where the strand consensuses disagree.
- AddressSanitizer-backed fuzzing completed 20,000 runs each for read
  structures and exact neighbor queries. Local LeakSanitizer required
  disabling because tracing is restricted in the host sandbox.
- Cargo Audit and Cargo Deny passed. Cargo Deny reported existing
  transitive duplicate versions of syn, windows-link, and windows-sys.
  Actionlint validated the workflow files. Hosted CI has yet to run.

## Benchmarks

All numbers below are local synthetic measurements on an Intel Core
i7-12700 under Linux. The main comparison used Rust 1.100.1 release
binaries, directional radius one, 5,000 genomic contexts, three
length-three UMIs per context, 300,000 reads/templates and 10,000
molecular families. Every read's assignment agreed with both the
fixture oracle and UMI-tools. Group IDs and compression outputs
differ by tool. Each row is one wall-clock observation.

| Program | Grouping workers | Time (s) | Peak RSS (KiB) | Output BAM (bytes) |
| --- | ---: | ---: | ---: | ---: |
| UMI-tools 1.1.6 | 1 | 1.66 | 316,688 | 1,233,359 |
| kira-umi 0.1.0, AVX2 host | 1 | 0.32 | 195,420 | 819,020 |
| kira-umi 0.1.0, AVX2 host | 4 | 0.33 | 195,880 | 819,020 |

The one-worker run was 5.19 times as fast with 38.3% lower peak RSS on
this fixture. The three-UMI contexts offered little per-context work,
and four workers did not improve wall time. Temporary disk use was
not monitored for this comparison. BAM input was 1,101,583 bytes.

A separate debug fixture with 300,000 single-end SAM reads/templates,
5,000 loci, three disjoint length-three UMIs per locus, and 15,000
families measured the disk-mode tradeoff. Both modes selected the
same 15,000 representative read names in input order.

| Mode | Time (s) | Peak RSS (KiB) | Peak apparent scratch (bytes) |
| --- | ---: | ---: | ---: |
| In memory | 1.22 | 203,392 | 0 |
| 16 partitions, 30,000 item cap | 3.71 | 30,576 | 51,800,517 |

Scratch bytes were sampled at 10 ms intervals. The fixture positions
were `(i * 7919) % 5000 + 1`, the UMI was selected from AAA/CCC/GGG
by `(i / 5000) % 3`, and each read had an 8M alignment with Q40 bases.
These debug results measure a different workload from the release
competitor comparison.

### Adaptive grouping microbenchmark

All rows use 12-base packed identifiers, directional grouping, and
one thread. Recorded query time includes candidate generation,
verification and result ordering. The independent oracle compares
every returned neighbor against a byte-wise scan. Group time includes
index building, queries and graph traversal.

| Unique UMIs | Radius | Queries | Strategy | Index build (ms) | Indexed queries (ms) | Byte oracle (ms) | Full group (ms) | Families | Verified hits |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 1 | 32 | AVX2 scan | 0.001 | 0.007 | 0.004 | 0.012 | 32 | 32 |
| 256 | 1 | 256 | Substitution enumeration | 0.060 | 0.169 | 0.188 | 0.254 | 256 | 256 |
| 8,192 | 1 | 1,024 | Substitution enumeration | 0.947 | 0.391 | 11.255 | 4.734 | 8,192 | 1,024 |
| 65,536 | 1 | 1,024 | Substitution enumeration | 6.689 | 0.549 | 87.846 | 45.891 | 65,536 | 1,024 |
| 65,536 | 2 | 1,024 | Pigeonhole partition | 2.525 | 3.445 | 93.276 | 225.048 | 45,538 | 3,259 |

Independent production counters for candidate evaluations, auxiliary RSS,
verification time and graph-only time are absent. The reported hits count
verified results, including exact self-matches. The radius-one synthetic
keys at this length happen to be isolated.

### Consensus microbenchmark

Each family contains identical 150-base Q30 observations. Duplex uses
two independently supplied accumulators of the stated depth. The
fixture checks every emitted base and Q60-capped quality. Rates are
in-memory model performance, excluding FASTQ and BAM I/O.

| Mode | Families | Depth per strand | Input reads | Consensus reads/s | Consensus bases/s |
| --- | ---: | ---: | ---: | ---: | ---: |
| Simplex | 1,000 | 8 | 8,000 | 152,644 | 22,896,659 |
| Duplex | 1,000 | 8 | 16,000 | 73,440 | 11,015,968 |
| Simplex | 500 | 64 | 32,000 | 46,985 | 7,047,689 |
| Duplex | 500 | 64 | 64,000 | 23,754 | 3,563,076 |
| Simplex | 40 | 1,024 | 40,960 | 3,941 | 591,200 |
| Duplex | 40 | 1,024 | 81,920 | 1,975 | 296,299 |

### Reproduce

```sh
cargo bench --locked --bench molecular
cargo build --release --locked
python scripts/benchmark_group.py target/release/kira-umi /path/to/umi_tools
python scripts/differential_umi_tools.py target/release/kira-umi
python scripts/differential_fgbio.py target/release/kira-umi /path/to/fgbio-4.1.1.jar
```

The benchmark and compatibility scripts require Python, PySAM, and
the selected external reference tools. Production commands use Rust only.

## Release work

The [release workflow](../.github/workflows/release.yml) builds archives,
runs a counting smoke test, generates an SBOM, verifies digests, and
links publication to a version tag. The [release guide](RELEASING.md)
lists the maintainer-owned setup. GitHub Actions runners and the
production registry still need end-to-end release validation. Release
archives remain local until authorized publication.

High-depth profiling should separate block collision rates, candidate
verification, and graph traversal. A byte-aware budget and adaptive
spill planning are needed for extreme partition skew. Representative
real datasets and native NEON measurements are the next performance
and correctness coverage needed before production claims.

## Implementation history

- `87877fc` added the pinned Rust toolchain, exact packed identifiers,
  adaptive neighbors, UMI-tools grouping algorithms, and initial tests.
- `0a1f0e8` added the CLI, KIRA adapters, external alignment grouping,
  count exports, consensus, and public-path validation.
- `fb6ef01` added ordered parallel context execution, CRAM round-trip
  coverage, and expanded benchmarks.
- The release-infrastructure commit adds workflows, audit policy,
  fuzz targets, distribution tooling, and this report.
