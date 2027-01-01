# Counting large datasets

`count --memory-budget 268435456 --temp-dir /tmp --threads 4` uses a
256 MiB target for input batches. Symbols are shared within a batch.
With a budget, reaching the estimated size, `--max-entries` or
`--max-contexts` produces a sorted temporary run. Without a budget the
entry and context caps remain hard errors.

Equal-sized run levels compact with a fan-in of 16. Counts for a given
feature and UMI merge before correction. Native grouping and corrected UB counting operate per
feature context. For raw UMIs the Cell Ranger profile keeps all genes for
one cell together until conflicts are resolved. Either unit must fit in the
target budget. `--max-group-umis` applies even across run boundaries.
The budget estimates context and UMI storage. Worker scratch space,
file buffers, in-flight results, matrix metadata and allocator overhead
are additional. It is not a process RSS limit.

With `--resolve-gene-hits`, the primary name index and summaries of
multi-hit reads remain in memory until the end of the input, outside
the batch budget. `--max-gene-hit-records` limits the number of mapped,
non-supplementary records processed in this mode, including NH=1
(default 4,000,000). Exceeding the limit fails the run. Raise it only
when there is enough memory for the larger index.

Use `--matrix-dir counts --per-cell --gzip --feature-type "Gene Expression"` to stream ordered counts
directly into a new MEX directory. The feature dictionary, modality and
feature cap options are shared with `matrix`. Multithreaded evaluation
preserves sample, library, cell and feature order.
