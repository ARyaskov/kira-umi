"""Compare fixed-length DNA grouping partitions against fgbio 4.1.1."""

import argparse
from pathlib import Path
import subprocess
import tempfile

import pysam


def read_groups(path):
    groups = {}
    with pysam.AlignmentFile(path, "rb") as bam:
        for record in bam:
            groups.setdefault(record.get_tag("MI"), set()).add(record.query_name)
    return sorted(tuple(sorted(names)) for names in groups.values())


def create_input(path):
    cases = [
        {"AAA": 4, "AAC": 3, "ACC": 2},
        {"AAA": 12, "AAC": 2, "ACC": 12},
        {"AAA": 12, "AAC": 6, "ACC": 3},
        {"AAA": 1, "AAC": 1, "ACC": 1, "TTC": 2},
    ]
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 10000}],
              "RG": [{"ID": "sample-run", "SM": "sample", "LB": "library"}]}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for index, case in enumerate(cases, start=1):
            for umi, count in sorted(case.items()):
                for duplicate in range(count):
                    read = pysam.AlignedSegment(bam.header)
                    read.query_name = f"read-{index}-{umi}-{duplicate}"
                    read.reference_id = 0
                    read.reference_start = index * 100
                    read.mapping_quality = 60
                    read.cigarstring = "4M"
                    read.query_sequence = "ACGT"
                    read.query_qualities = pysam.qualitystring_to_array("IIII")
                    read.set_tag("RX", umi)
                    read.set_tag("RG", "sample-run")
                    bam.write(read)
    return sum(sum(case.values()) for case in cases)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("native")
    parser.add_argument("jar")
    args = parser.parse_args()
    reference = ["java", "-jar", args.jar]
    version = subprocess.run([*reference, "--version"], check=True, capture_output=True, text=True)
    if "4.1.1" not in version.stdout + version.stderr:
        raise SystemExit("expected fgbio 4.1.1")
    with tempfile.TemporaryDirectory() as path:
        path = Path(path)
        input_bam = path / "input.bam"
        expected_reads = create_input(input_bam)
        checked = 0
        for strategy in ("identity", "edit", "adjacency"):
            for radius in ((0,) if strategy == "identity" else (1, 2)):
                native = path / f"native-{strategy}-{radius}.bam"
                expected = path / f"fgbio-{strategy}-{radius}.bam"
                subprocess.run(
                    [*reference, "--log-level", "Error", "GroupReadsByUmi", "--input", input_bam,
                     "--output", expected, "--strategy", strategy, "--edits", str(radius)],
                    check=True,
                )
                subprocess.run(
                    [args.native, "group", "--stdin", input_bam, "--stdout", native,
                     "--method", f"fgbio-{strategy}", "--edit-distance-threshold", str(radius)],
                    check=True,
                )
                expected_groups = read_groups(expected)
                assert sum(map(len, expected_groups)) == expected_reads
                assert read_groups(native) == expected_groups, (strategy, radius)
                checked += 1
        print(f"Compared {checked} runs over four genomic contexts with fgbio 4.1.1.")


if __name__ == "__main__":
    main()
