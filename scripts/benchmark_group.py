"""Time exact family grouping on a reproducible tagged BAM fixture (Linux)."""

import argparse
import collections
import os
from pathlib import Path
import subprocess
import tempfile

import pysam


def make_input(path, loci):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "ref", "LN": loci + 100}]}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for position in range(loci):
            for umi, copies in (("AAA", 30), ("AAC", 10), ("TTT", 20)):
                for replica in range(copies):
                    read = pysam.AlignedSegment(bam.header)
                    read.query_name = f"p{position}.{umi}.{replica}"
                    read.reference_id = 0
                    read.reference_start = position
                    read.mapping_quality = 60
                    read.cigarstring = "8M"
                    read.query_sequence = "ACGTACGT"
                    read.query_qualities = pysam.qualitystring_to_array("IIIIIIII")
                    read.set_tag("RX", umi)
                    bam.write(read)


def timed(command, measurement):
    subprocess.run(
        ["/usr/bin/time", "-f", "%e\t%M", "-o", measurement, *command],
        check=True,
    )
    return measurement.read_text(encoding="ascii").strip()


def expected_partition(path, tag):
    counts = collections.Counter()
    owners = {}
    with pysam.AlignmentFile(path, "rb") as bam:
        for read in bam:
            locus, umi, _ = read.query_name.split(".")
            expected = (locus, "AAA" if umi == "AAC" else umi)
            actual = read.get_tag(tag)
            prior = owners.setdefault(actual, expected)
            if expected != prior:
                raise RuntimeError(f"family {actual} merged {prior} and {expected}")
            counts[actual] += 1
    result = {owners[actual]: count for actual, count in counts.items()}
    if len(result) != len(counts):
        raise RuntimeError("an expected family was split")
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("native")
    parser.add_argument("umi_tools")
    parser.add_argument("--loci", type=int, default=5000)
    parser.add_argument("--workers", nargs="+", type=int, default=[1, 4])
    args = parser.parse_args()
    if args.loci < 1 or any(not 1 <= workers <= 128 for workers in args.workers):
        parser.error("use positive loci and 1 to 128 workers")
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory)
        input_bam = path / "fixture.bam"
        reference = path / "reference.bam"
        make_input(input_bam, args.loci)
        # UMI-tools attempts indexed iteration for coordinate-sorted BAM.
        pysam.index(os.fspath(input_bam))
        native_results = []
        for workers in args.workers:
            native = path / f"native-{workers}.bam"
            result = timed(
                [args.native, "group", "--stdin", input_bam, "--stdout", native,
                 "--max-records", str(args.loci * 60), "--method", "directional",
                 "--threads", str(workers)],
                path / f"native-{workers}.time",
            )
            native_results.append((workers, result, native))
        reference_result = timed(
            [args.umi_tools, "group", "--stdin", input_bam, "--stdout", reference,
             "--log", path / "reference.log", "--output-bam", "--extract-umi-method", "tag",
             "--umi-tag", "RX", "--method", "directional"],
            path / "reference.time",
        )
        reference_partition = expected_partition(reference, "UG")
        assert len(reference_partition) == args.loci * 2
        assert sum(reference_partition.values()) == args.loci * 60
        print(f"reads={args.loci * 60} families={len(reference_partition)} input_bytes={input_bam.stat().st_size}")
        print("program\tworkers\tseconds\tpeak_rss_kib\toutput_bytes")
        for workers, result, native in native_results:
            assert expected_partition(native, "MI") == reference_partition
            print(f"kira-umi\t{workers}\t{result}\t{native.stat().st_size}")
        print(f"UMI-tools\t1\t{reference_result}\t{reference.stat().st_size}")


if __name__ == "__main__":
    main()
