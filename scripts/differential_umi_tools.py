"""Compare native per-read family membership with UMI-tools 1.1.6 clustering."""

import argparse
from collections import defaultdict
import importlib.metadata
import itertools
from pathlib import Path
import random
import subprocess
import tempfile

from differential_membership import compare_membership, family_membership, read_key, require_equal


def fixture(counts):
    return [
        (f"read-{index}-{ordinal}", umi)
        for index, (umi, count) in enumerate(counts.items())
        for ordinal in range(count)
    ]


def native(executable, reads, method, radius):
    lines = ["@HD\tVN:1.6", "@SQ\tSN:ref\tLN:100"]
    for name, sequence in reads:
        umi = sequence.decode("ascii")
        lines.append(f"{name}\t0\tref\t1\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:{umi}")
    with tempfile.TemporaryDirectory() as tmp:
        output = Path(tmp) / "grouped.sam"
        subprocess.run(
            [
                executable, "group", "--stdout", str(output), "--method", method,
                "--edit-distance-threshold", str(radius),
            ],
            input="\n".join(lines) + "\n",
            text=True,
            check=True,
        )
        records = []
        for line in output.read_text(encoding="ascii").splitlines():
            if line.startswith("@"):
                continue
            fields = line.split("\t")
            family = next(
                (field[5:] for field in fields[11:] if field.startswith("MI:Z:")), None
            )
            records.append((read_key(fields[0], int(fields[1])), family))
        return records


def expected_membership(groups, reads):
    """Expand the reference's UMI clusters by the fixture's read IDs."""
    by_umi = defaultdict(list)
    for name, umi in reads:
        by_umi[umi].append(read_key(name, 0))
    assignment = {}
    for family, umis in enumerate(groups):
        for umi in umis:
            if umi not in by_umi or umi in assignment:
                raise AssertionError(f"reference returned unexpected or repeated UMI {umi!r}")
            assignment[umi] = str(family)
    records = [(key, assignment.get(umi)) for umi, keys in by_umi.items() for key in keys]
    excluded = [key for key, label in records if label is None]
    return family_membership(records, [key for key, _ in records], exclude=excluded), excluded


def cases(random_source):
    candidates = [bytes(umi) for umi in itertools.product(b"ACGT", repeat=4)]
    result = [
        {b"AAA": 12, b"AAC": 6, b"ACC": 3},
        {b"AAA": 12, b"AAC": 2, b"ACC": 12},
        {b"AAA": 1, b"AAC": 100, b"ACA": 100, b"CCC": 250},
    ]
    for size in (8, 32, 56):
        for _ in range(4):
            result.append({
                umi: random_source.randint(1, 9)
                for umi in sorted(random_source.sample(candidates, size))
            })
    result.extend([
        {b"CGTACGATTAAA": 128, b"CGTACGATTAAC": 12, b"CGTACGATTACC": 4,
         b"CGTACGATTAGG": 1, b"GATTCAGTGGCT": 1},
        {b"CGGTTGAACGATACAAAA": 24, b"CGGTTGAACGATACAAAC": 2,
         b"CGGTTGAACGATACAACC": 24, b"AGGTTGAACGATACAACC": 16},
    ])
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("executable")
    args = parser.parse_args()
    from umi_tools.network import UMIClusterer

    require_equal(importlib.metadata.version("umi_tools"), "1.1.6", "UMI-tools version")
    random_source = random.Random(7311)
    checked = 0
    for case, counts in enumerate(cases(random_source), 1):
        reads = fixture(counts)
        shuffled = reads[:]
        random_source.shuffle(shuffled)
        reference_counts = dict(sorted(counts.items()))
        methods = ("unique", "percentile", "cluster", "adjacency", "directional")
        for method in methods:
            for radius in (1, 2):
                expected, excluded = expected_membership(
                    UMIClusterer(method)(reference_counts, threshold=radius), reads
                )
                for order, ordered in (("original", reads), ("shuffled", shuffled)):
                    keys = [read_key(name, 0) for name, _ in ordered]
                    result = family_membership(
                        native(args.executable, ordered, method, radius), keys, exclude=excluded
                    )
                    compare_membership(result, expected, (case, method, radius, order))
                    checked += 1
    print(f"Compared read membership and molecule counts in {checked} runs with UMI-tools 1.1.6.")


if __name__ == "__main__":
    main()
