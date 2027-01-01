# Exact neighbor search

Radius zero uses identity lookup, and sufficiently large radius-one
groups enumerate the three possible substitutions at each position.
The planner considers pigeonhole blocks at any radius between two and
the identifier length. It distributes variable positions across
disjoint blocks and estimates bucket collisions using a sample.
By the pigeonhole principle, every true match shares at least one
of the radius-plus-one block keys. Exact Hamming distance verifies
each candidate, with repeat offsets preserved.

The build-time estimate and a per-query fallback avoid building or
walking dense bucket lists when scanning is cheaper. Dense inputs
can still require quadratic work across all queries, especially when
the number of returned offsets is itself quadratic. A radius at least
as large as the length returns every offset without distance checks.

The molecular benchmark reports bucket lookups, entries visited and
exact distance checks. Its timings exclude counter collection.
