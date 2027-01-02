# KIRA integration

Source review used default branch revisions and published sources. The
production alignment and FASTQ dependency direction is from `kira-umi`
to the reader/writer crates. Reverse integration should exchange files
or call a separately owned API to avoid dependency cycles.

| Project | Inspected default revision | Boundary |
| --- | --- | --- |
| [kira-fastq](https://github.com/ARyaskov/kira-fastq) | `4d1ed9b6ea7ff55185b4a81be5a1402227a1373a` | Linked at 0.5.0. Borrowed `FastqRecord`, paired and interleaved readers with ID checking, path/stream readers, and existing FASTQ writers handle parsing, multiline input, and compression. The adapter owns extraction only. |
| [kira-bam](https://github.com/ARyaskov/kira-bam) | `c2c873e05752d8bbeab977b95086c37377931b4d` | Linked at 0.6.5 with its compatible `noodles-sam` 0.96.0 record types. Reuses `BamReader`, `BamWriter`, decoded records, headers, tags, and BGZF. Upstream `mark_duplicates_in_memory` uses coordinate-sorted records and a generic duplicate key. Its private unclipping helper and mate-CIGAR approximations do not provide the full resolved UMI template context. Native grouping owns the molecular key and reuses upstream transports. |
| [kira-ls-aligner](https://github.com/ARyaskov/kira-ls-aligner) | `a5d84356231e7f6f04023f562936d6fcf8d7dbdd` | Use `extract --barcode-output sam-comment` and `mem -C` to transfer typed tags. Run `scripts/check_aligner_barcodes.py` with a local aligner for paired verification. |
| [kira-bio-tools](https://github.com/ARyaskov/kira-bio-tools) | `8854585908dd159692850f0f2bdc690cfe05cd32` | Use `molecular-bam` to prepare family-aware input. The consumer probe checks PBMC allele counts with the published 0.12.4 pileup engine or a local checkout. |
| [kira_kv_engine](https://github.com/ARyaskov/kira_kv_engine) | `0b27a4cbcd716c4805af39e609f0a3f86c10267b` | 0.13.2 exposes exact U64 lookup, MPH variants, PGM, hybrid indexes, and membership policy. A static dictionary remains a candidate for an independently benchmarked optimization. The current index uses exact packed key lookup and may represent identifiers wider than 64 bits. |
| [kira-simd](https://github.com/ARyaskov/kira-simd) | `abc71ac637f9145eecba001db751d8dd6cf80e05` | 0.1.0 exposes byte-based mismatch counting and a generic dispatcher. Packed two-bit batch comparisons use separate AVX2/NEON kernels because the upstream mismatch ABI operates on bytes per base. |
| [kira-intervals](https://github.com/ARyaskov/kira-intervals) | `16c3a2c449757d19047c5114b6664bcf2b5c397f93d5f84987e9888a29baa90d` | 0.1.0 exposes interval formats, alignment adapters and persistent indexing. Feature assignment remains an upstream concern. |
| [kira-reference](https://github.com/ARyaskov/kira-reference) | `d6bb9eac4d53acdbc2fb74c969ce642fbbca4cb779ae31f5348af040e1b86eb9` | 0.1.0 exposes reference building, feature lookups, FASTA indexing, and projections. Existing assigned tags or tables provide the current counting interface. |
| [kira-scio](https://github.com/ARyaskov/kira-scio) | `685992afe445a5a659cb4d3bbfaaa40597adfe5e` | The 0.4.1 reader imports plain and gzip MEX using `read_mtx_counts` or `read_typed::<u64>`. The regression suite also reads integer coordinates with kira-matrix 0.2.0. |
| [kira-shared-sc-cache](https://github.com/ARyaskov/kira-shared-sc-cache) | `e2ad2d043438e695484c3626bd2311f9c7fc5230` | 0.3.0 exposes expression caches, CRC64, and string tables. Exact large integer support and provenance need end-to-end verification before adding a writer. |
| [kira-scg](https://github.com/ARyaskov/kira-scg) | `3b7c934590958acc74d05f096b292464267be9c5` | MEX is the transfer format. Preserve feature symbols with `--feature-map` for prefix-based mitochondrial QC. The 0.6.1 reader handles integer MEX directly. |
| [kira-qc](https://github.com/ARyaskov/kira-qc) | `4b9faf768905f8a35ff32c01c8e1b066361ae181` | 0.4.0 supplies FASTQ-level QC. Molecular saturation uses inferred families and retained support after the grouping method is applied. |
| [kira-biodata-manager](https://github.com/ARyaskov/kira-biodata-manager) | `47c66da226d6c81c33ad04315f6e6ab753b65c9d` | 0.4.0 exposes reproducible acquisition, local stores, and verification. The CLI consumes explicitly supplied inputs and references. |
| [kira-atac](https://github.com/ARyaskov/kira-atac) | `b8cc8f8334c6f30c18a92877b4f7bbc63cf0ad68fe6ffd44b1d27868d2cf3414` | Remote default branch contained no Cargo package at inspection. A local 0.1.0 development checkout was available at `fa1d2731b9815317767c62653522b539fd2e0646ae2269f314d079370f3160d0`. Packed barcode validation and whitelist correction are reusable for assays with compatible identifiers. |
| [kira-count](https://github.com/ARyaskov/kira-count) | `4dddd0006654a9117fd8503455603d81679bf3d7d7a3f405c6acbf05d31eb779` | The published 0.2.1 API supplies annotation parsing, feature indexing and whole-fragment assignment for `count --annotation`. |

The [published kira-count 0.2.1 manifest](https://docs.rs/crate/kira-count/0.2.1/source/Cargo.toml)
requires exact serde_json 1.0.157 and thiserror 2.0.27 versions.
The main and fuzz lockfiles keep those compatible transitive versions.
Both graphs share one noodles-sam version.

Additional direct dependencies are `flate2` 1.2.0, `clap` 4.6.10, `rayon` 1.12.0,
`regex` 1.13.2, and `tempfile` 3.27.0. The lockfile records transitive versions.
Routine runtime use requires no Python, Java, or reference downloads.

The CLI uses `kira-count` with its default features disabled. A downstream
application can enable `kira-count/hts` for CRAM input in the same Cargo
graph. Version 0.2.1 pins the same `kira-bam 0.6.5` used by `kira-umi`.

Run `python3 scripts/check_downstream.py` from the checkout to exercise
this combination in a separate Rust project with a fresh lockfile.
The probe compares read names, cell barcodes and five-prime coordinates
across 19 PBMC alignments decoded from SAM and CRAM.
