"""Compare native public alignment grouping with pinned UMI-tools 1.1.6."""

import argparse
import collections
import importlib.metadata
import itertools
from pathlib import Path
import random
import subprocess
import tempfile

from umi_tools.network import UMIClusterer


def normalized(groups):
    return sorted(tuple(sorted(group)) for group in groups)


def native(executable, counts, method, radius):
    lines = ["@HD\tVN:1.6", "@SQ\tSN:ref\tLN:100"]
    for sequence, count in sorted(counts.items()):
        umi = sequence.decode("ascii")
        for ordinal in range(count):
            lines.append(
                f"{umi}.{ordinal}\t0\tref\t1\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:{umi}"
            )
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
        families = collections.defaultdict(set)
        for line in output.read_text(encoding="ascii").splitlines():
            if line.startswith("@"):
                continue
            fields = line.split("\t")
            umi = next(field[5:] for field in fields[11:] if field.startswith("RX:Z:"))
            family = next(
                (field[5:] for field in fields[11:] if field.startswith("MI:Z:")), None
            )
            if family is not None:
                families[family].add(umi.encode("ascii"))
        return normalized(families.values())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("executable")
    args = parser.parse_args()
    assert importlib.metadata.version("umi_tools") == "1.1.6"
    random_source = random.Random(7311)
    population = [bytes(umi) for umi in itertools.product(b"ACGT", repeat=4)]
    cases = [
        {b"AAA": 12, b"AAC": 6, b"ACC": 3},
        {b"AAA": 12, b"AAC": 2, b"ACC": 12},
        {b"AAA": 1, b"AAC": 100, b"ACA": 100, b"CCC": 250},
    ]
    for size in (8, 32, 56):
        for _ in range(4):
            cases.append({
                umi: random_source.randint(1, 9)
                for umi in sorted(random_source.sample(population, size))
            })
    checked = 0
    for counts in cases:
        for method in ("unique", "percentile", "cluster", "adjacency", "directional"):
            for radius in (1, 2):
                expected = normalized(UMIClusterer(method)(counts, threshold=radius))
                result = native(args.executable, counts, method, radius)
                assert result == expected, (method, radius, counts, result, expected)
                checked += 1
    print(f"Compared {checked} public CLI family partitions with UMI-tools 1.1.6.")


if __name__ == "__main__":
    main()
