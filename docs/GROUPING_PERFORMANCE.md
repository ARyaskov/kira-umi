# Allocation in molecular grouping

The public grouping API retains deterministic family and member order.
Internal counting uses the same grouping visitor without materializing
family vectors. Reuse `GroupingScratch` across contexts through
`MoleculeCounter::count_with_scratch`. Genomic grouping stores templates in
one contiguous array and indexes the slices belonging to each UMI.

Small groups use direct distance checks. Radius zero has no graph edges
between distinct identifiers. A radius covering every possible difference
allows complete graph assignment directly from the sorted abundance order.
