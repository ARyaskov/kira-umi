"""Compare fixed-length and duplex read families against fgbio 4.1.1."""

import argparse
from collections import defaultdict
from pathlib import Path
import random
import subprocess
import tempfile

from differential_membership import compare_membership, family_membership, read_key, require_equal


HEADER = {
    "HD": {"VN": "1.6", "SO": "unsorted"},
    "SQ": [{"SN": "chr1", "LN": 10000}],
    "RG": [{"ID": "sample-run", "SM": "sample", "LB": "library"}],
}


def read_groups(pysam, path, expected_keys, *, duplex=False):
    rows = []
    representatives = defaultdict(list)
    with pysam.AlignmentFile(path, "rb") as bam:
        for record in bam:
            key = read_key(record.query_name, record.flag)
            family = record.get_tag("MI") if record.has_tag("MI") else None
            rows.append((key, family))
            if family is not None and not record.is_duplicate:
                representatives[family].append(key)
    members = family_membership(rows, expected_keys, duplex=duplex)
    return members, sorted(tuple(sorted(keys)) for keys in representatives.values())


def single_reads():
    cases = [
        {"AAA": 4, "AAC": 3, "ACC": 2},
        {"AAA": 12, "AAC": 2, "ACC": 12},
        {"AAA": 12, "AAC": 6, "ACC": 3},
        {"AAA": 1, "AAC": 1, "ACC": 1, "TTC": 2},
        {"GCACGGATGAAA": 160, "GCACGGATGAAC": 13, "GCACGGATGACC": 3, "CCCCCCCCCCCC": 2},
    ]
    rows = []
    common_winners = set()
    representative_context = len(cases)
    for case, counts in enumerate(cases, 1):
        for umi, count in sorted(counts.items()):
            for ordinal in range(count):
                name = f"read-{case}-{umi}-{ordinal}"
                quality = 30
                if case == representative_context and ordinal == 1 and umi in ("GCACGGATGAAA", "CCCCCCCCCCCC"):
                    quality = 41
                    common_winners.add((name, 0))
                rows.append((name, 0, case * 100, 0, umi, quality))
    split_context = representative_context + 1
    rows.extend([
        (f"read-{split_context}-lead{index}", 0, split_context * 100, 0, "ATGCTACAATCA", score)
        for index, score in enumerate((29, 35, 27, 26))
    ])
    rows.extend([
        (f"read-{split_context}-child{index}", 0, split_context * 100, 0, "ATGCTACAATCC", score)
        for index, score in enumerate((38, 39))
    ])
    winners = {
        "fgbio": common_winners | {(f"read-{split_context}-child1", 0)},
        "native": common_winners | {(f"read-{split_context}-lead1", 0)},
    }
    return rows, winners, (representative_context, split_context)


def duplex_reads():
    rows = []
    prefix = "AACTACGAAA"
    suffix = "TTGTGCACTT"
    other_prefix = "CCACTAGCCC"
    template_specs = [
        ("a0", False, prefix, suffix, 160),
        ("a1", False, prefix, suffix, 160),
        ("a-error", False, "AACTACGAAC", suffix, 160),
        ("b0", True, prefix, suffix, 160),
        ("b1", True, prefix, suffix, 160),
        ("c0", False, other_prefix, suffix, 160),
        ("d0", False, prefix, suffix, 161),
    ]
    for name, reverse, left_umi, right_umi, end in template_specs:
        left_flag, right_flag = (163, 83) if reverse else (99, 147)
        umi = f"{right_umi}-{left_umi}" if reverse else f"{left_umi}-{right_umi}"
        rows.extend([
            (name, left_flag, 100, end, umi, 41),
            (name, right_flag, end, 100, umi, 41),
        ])
    labels = {
        "a0": "combined/A",
        "a1": "combined/A",
        "a-error": "combined/A",
        "b0": "combined/B",
        "b1": "combined/B",
        "c0": "different-barcode/A",
        "d0": "different-endpoint/A",
    }
    known = [(read_key(name, flag), labels[name]) for name, flag, *_ in rows]
    return rows, family_membership(known, [key for key, _ in known], duplex=True)


def create_input(pysam, path, rows):
    with pysam.AlignmentFile(path, "wb", header=HEADER) as bam:
        for name, flag, start, mate, umi, quality in rows:
            read = pysam.AlignedSegment(bam.header)
            read.query_name = name
            read.flag = flag
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.cigarstring = "4M"
            read.query_sequence = "ACGT"
            read.query_qualities = [quality] * 4
            read.set_tag("RX", umi)
            read.set_tag("RG", "sample-run")
            if mate:
                read.next_reference_id = 0
                read.next_reference_start = mate
                distance = abs(mate - start) + 4
                read.template_length = distance if start < mate else -distance
                read.set_tag("MC", "4M")
                read.set_tag("MQ", 60)
            bam.write(read)
    return [read_key(name, flag) for name, flag, *_ in rows]


def compare(pysam, args, reference, root, rows, order, strategy, radius):
    input_bam = root / "input.bam"
    output = root / "native.bam"
    oracle = root / "fgbio.bam"
    keys = create_input(pysam, input_bam, rows)
    duplex = strategy == "paired"
    subprocess.run(
        [
            *reference, "--log-level", "Error", "GroupReadsByUmi",
            "--input", input_bam, "--output", oracle, "--strategy", strategy,
            "--edits", str(radius), "--min-map-q", "1",
            *(["--mark-duplicates", "true"] if not duplex else []),
        ],
        check=True,
    )
    native_args = ["duplex-group"] if duplex else ["markdup", "--method", f"fgbio-{strategy}"]
    subprocess.run(
        [
            args.native, *native_args, "--stdin", input_bam, "--stdout", output,
            "--edit-distance-threshold", str(radius),
        ],
        check=True,
    )
    expected, reference_winners = read_groups(pysam, oracle, keys, duplex=duplex)
    observed, native_winners = read_groups(pysam, output, keys, duplex=duplex)
    compare_membership(observed, expected, (order, strategy, radius))
    return observed, reference_winners, native_winners


def check_representatives(reference_winners, native_winners, expected_winners, contexts, label):
    prefixes = tuple(f"read-{context}-" for context in contexts)

    def select(winners):
        return {key for group in winners for key in group if key[0].startswith(prefixes)}

    require_equal(
        select(reference_winners), expected_winners["fgbio"], (label, "fgbio representatives")
    )
    require_equal(
        select(native_winners), expected_winners["native"], (label, "native representatives")
    )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("native")
    parser.add_argument("jar")
    parser.add_argument("--java", default="java", help="Java launcher for the reference jar")
    args = parser.parse_args()
    import pysam

    reference = [args.java, "-jar", args.jar]
    version = subprocess.run([*reference, "--version"], check=True, capture_output=True, text=True)
    if "4.1.1" not in version.stdout + version.stderr:
        raise SystemExit("expected fgbio 4.1.1")
    with tempfile.TemporaryDirectory() as path:
        path = Path(path)
        rng = random.Random(2991)
        reads, known_winners, contexts = single_reads()
        pairs, known_duplex = duplex_reads()
        checked = 0
        for order in ("original", "shuffled"):
            if order == "shuffled":
                rng.shuffle(reads)
                rng.shuffle(pairs)
            for strategy in ("identity", "edit", "adjacency"):
                for radius in ((0,) if strategy == "identity" else (1, 2)):
                    _, reference_winners, native_winners = compare(
                        pysam, args, reference, path, reads, order, strategy, radius
                    )
                    if radius == 2:
                        check_representatives(
                            reference_winners, native_winners, known_winners, contexts,
                            (order, strategy, radius),
                        )
                    checked += 1
            observed, _, _ = compare(pysam, args, reference, path, pairs, order, "paired", 1)
            compare_membership(observed, known_duplex, (order, "duplex orientation oracle"))
            checked += 1
        print(f"Compared {checked} fgbio runs with read membership, duplex strand labels and representative checks.")


if __name__ == "__main__":
    main()
