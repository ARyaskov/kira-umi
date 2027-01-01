# Grouping large alignment files

Use `--memory-budget BYTES` to enable adaptive disk spill. The estimate
accounts for decoded sequence, quality, CIGAR, auxiliary fields, keys and
decision storage. It controls the size of separately processed partitions.
Actual peak RSS also includes allocator, threading, compression and file
buffer overhead. Temporary BAM files are uncompressed and require scratch
space. Place scratch on the desired volume using `--temp-dir`.

The tool chooses the initial partition count from the file size, or uses
eight on stdin. An explicit `--partitions` overrides the initial count.
Oversized name and molecular partitions are split independently by key.
Records for the same read and templates in the same context remain together.
An oversized context can be processed from an aggregate of UMI support
and its best candidate template per UMI. A second pass applies the family
decisions. If one name group or the distinct UMIs in one context exceed
the budget, increase the budget or the record cap. A cap configured with
only `--partitions` keeps its original strict per-partition behavior.

External decisions are buffered and sorted by ordinal so contiguous
decisions share writes. Every disk mode outputs records in input order
and assigns each family the original ordinal of the representative
template, starting at one.

`--stream-sorted` uses one molecular context at a time without scratch.
It accepts single-end primary alignments. Eligible records must be sorted
by sample, encoded library, cell, reference ID, signed unclipped
five-prime position, and strand with forward before reverse. Ineligible
records retain their input position and may appear anywhere. Ordinary
coordinate sorting can differ because of clipping or mixed libraries.
Decreasing context keys cause an error. Set `--max-records` above the
maximum size of one buffered context. Use output files for atomic
replacement when the input order is uncertain.
