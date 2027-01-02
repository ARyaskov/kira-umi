# Molecular evidence for pileup

`molecular-bam` writes coordinate-sorted SAM/BAM/CRAM with explicit
molecular evidence. Choose the input contract as a subcommand.

| Input | Command | Pileup observation |
| --- | --- | --- |
| Representative reads from `dedup` | `molecular-bam dedup` | A representative template per MI. Keep overlap detection enabled. |
| MI-tagged original alignments | `molecular-bam grouped` | A merged, reference-oriented consensus per MI. Add `--duplex` for paired strand IDs. |
| Unpaired, aligned consensus with MI | `molecular-bam consensus` | A validated consensus alignment per MI. |

The first form preserves the original alignment fields and qualities.
It drops primary alignments without MI and verifies that each MI has a
single primary representative template. The consensus form requires
each usable record to have MI. It rejects paired inputs and repeated MI.
These two forms discard unmapped, alternate, QC-failed and duplicate
records before checking molecular identity. The grouped form intentionally
uses primary duplicate reads as family evidence. It requires the same
namespace and cell within a family. Consensus formed across RGs of the
same library receives a shared RG with the original sample and library.

Enable query-name overlap detection in the consumer for representative
paired reads. In kira-bio-tools, leave `--ignore-overlaps` unset.
Set a positive minimum base quality to exclude no-calls from allele
depth. For merged consensus reads, forward/reverse SAM orientation
describes the representation and should not be used to infer molecular
strand bias. Original-strand depth remains in the aligned-consensus
tags. Read depth from uncollapsed BAM and molecular depth have different
units. Compare allele support by named allele at a specified position
with the same reference and base/MAPQ filters.

From the repository root, build the CLI and check either the published
kira-bio-tools 0.12.4 crate or a local checkout with Python 3.11 or later.

```sh
cargo build --locked
python3 scripts/check_molecular_pileup.py target/debug/kira-umi --published
python3 scripts/check_molecular_pileup.py target/debug/kira-umi ../kira-bio-tools
```

The probe builds a disposable Cargo consumer. Published mode checks the
registry source, version and archive checksum before running it. Both modes
verify the three BAM exports and the 10x PBMC consensus at position 111
of the chromosome 21 window (four C families and five T families).
