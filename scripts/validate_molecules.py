"""Compare molecular outputs against reference artifacts and measure a workload."""

import argparse
from collections import Counter, defaultdict
import gzip
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time


VERSION = 1
EXAMPLES = 20


def open_text(path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def mex_path(root, *names):
    for name in names:
        for suffix in ("", ".gz"):
            path = root / (name + suffix)
            if path.is_file():
                return path
    raise ValueError(f"{root}: missing {' or '.join(names)}")


def unique_axis(path):
    names = []
    seen = set()
    with open_text(path) as lines:
        for number, line in enumerate(lines, 1):
            name = line.rstrip("\n").split("\t", 1)[0]
            if not name or name in seen:
                raise ValueError(f"{path}:{number}: empty or duplicate axis ID {name!r}")
            names.append(name)
            seen.add(name)
    if not names:
        raise ValueError(f"{path}: empty axis")
    return names


def barcode_map(path):
    rename = {}
    targets = set()
    with open_text(path) as lines:
        for number, line in enumerate(lines, 1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 2 or any(not field for field in fields):
                raise ValueError(f"{path}:{number}: expected two nonempty barcode IDs")
            candidate, reference = fields
            if candidate in rename or reference in targets:
                raise ValueError(f"{path}:{number}: barcode mapping must be one-to-one")
            rename[candidate] = reference
            targets.add(reference)
    return rename


def mex(root, rename=None):
    features = unique_axis(mex_path(root, "features.tsv", "genes.tsv"))
    cells = unique_axis(mex_path(root, "barcodes.tsv"))
    if rename is not None:
        extra = set(rename).difference(cells)
        if extra:
            raise ValueError(f"{root}: mapping contains unknown barcode {min(extra)!r}")
        cells = [rename.get(cell, cell) for cell in cells]
        if len(set(cells)) != len(cells):
            raise ValueError(f"{root}: mapped and unmapped cell IDs collide")
    path = mex_path(root, "matrix.mtx")
    counts = {}
    with open_text(path) as lines:
        if lines.readline().lower().split() != [
            "%%matrixmarket", "matrix", "coordinate", "integer", "general",
        ]:
            raise ValueError(f"{path}: expected coordinate integer general Matrix Market")
        data = (line for line in lines if line.strip() and not line.lstrip().startswith("%"))
        dimensions = next(data, "").split()
        if len(dimensions) != 3:
            raise ValueError(f"{path}: expected matrix dimensions and entry count")
        rows, cols, entries = map(int, dimensions)
        if (rows, cols) != (len(features), len(cells)) or entries < 0:
            raise ValueError(f"{path}: dimensions disagree with feature/barcode axes")
        actual_entries = 0
        for actual_entries, row in enumerate(data, 1):
            if actual_entries > entries:
                raise ValueError(f"{path}: matrix contains extra entries")
            feature, cell, count = map(int, row.split())
            if not 1 <= feature <= rows or not 1 <= cell <= cols or count < 0:
                raise ValueError(f"{path}: invalid coordinate or negative count: {row.rstrip()}")
            key = cells[cell - 1], features[feature - 1]
            counts[key] = counts.get(key, 0) + count
        if actual_entries != entries:
            raise ValueError(f"{path}: declared {entries} entries, found {actual_entries}")
    return set(features), set(cells), {key: value for key, value in counts.items() if value}


def axis_diff(reference, candidate):
    return {
        "reference_count": len(reference),
        "candidate_count": len(candidate),
        "reference_only_count": len(reference - candidate),
        "candidate_only_count": len(candidate - reference),
        "reference_only_examples": sorted(reference - candidate)[:EXAMPLES],
        "candidate_only_examples": sorted(candidate - reference)[:EXAMPLES],
    }


def compare_mex(reference, candidate, rename):
    ref_features, ref_cells, ref = mex(reference)
    cand_features, cand_cells, cand = mex(candidate, rename)
    feature_diff = axis_diff(ref_features, cand_features)
    cell_diff = axis_diff(ref_cells, cand_cells)
    deltas = Counter()
    error_by_cell = Counter()
    examples = []
    pairs = sorted(ref.keys() | cand.keys())
    for cell, feature in pairs:
        before = ref.get((cell, feature), 0)
        after = cand.get((cell, feature), 0)
        delta = after - before
        deltas[delta] += 1
        if delta:
            error_by_cell[cell] += abs(delta)
            if len(examples) < EXAMPLES:
                examples.append({
                    "cell": cell, "feature_id": feature,
                    "reference": before, "candidate": after, "delta": delta,
                })
    matched = ref_features == cand_features and ref_cells == cand_cells and ref == cand
    return {
        "match": matched,
        "features": feature_diff,
        "cells": cell_diff,
        "reference_molecules": sum(ref.values()),
        "candidate_molecules": sum(cand.values()),
        "compared_nonzero_pairs": len(pairs),
        "zero_in_both_pairs": len(ref_features | cand_features) * len(ref_cells | cand_cells) - len(pairs),
        "different_pairs": len(pairs) - deltas[0],
        "absolute_error": sum(abs(delta) * count for delta, count in deltas.items()),
        "delta_histogram": dict(sorted(deltas.items())),
        "absolute_error_by_cell_histogram": dict(sorted(Counter(
            error_by_cell[cell] for cell in ref_cells | cand_cells
        ).items())),
        "mismatch_examples": examples,
    }


def load_audit(path):
    roots, support = {}, Counter()
    namespace = None
    with open_text(path) as lines:
        if lines.readline().rstrip("\n") != "sample\tlibrary\tcell\tfeature\traw\tcorrected\treads":
            raise ValueError(f"{path}: invalid UMI audit header")
        for number, line in enumerate(lines, 2):
            sample, library, cell, gene, raw, root, reads = line.rstrip("\n").split("\t")
            if namespace is None:
                namespace = sample, library
            key = cell, gene, raw
            if namespace != (sample, library):
                raise ValueError(f"{path}: use one sample and library for audit projection")
            if (not all((sample, library, cell, gene, raw)) or key in roots or int(reads) < 1
                    or set(raw + root) - set("ACGT") or (root and len(root) != len(raw))):
                raise ValueError(f"{path}:{number}: invalid or duplicate UMI observation")
            roots[key] = root or None
            support[key] = int(reads)
    if not roots:
        raise ValueError(f"{path}: empty audit")
    return roots, support


def read_primary_umis(path, raw_tag, corrected_tag, audit=None):
    if audit is not None:
        roots, remaining = load_audit(audit)
    selected = {raw_tag, corrected_tag, "RG"} if audit is None else {raw_tag, "CB", "GX", "RG"}
    records = {}
    with open_text(path) as lines:
        for number, line in enumerate(lines, 1):
            if line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11 or not fields[0] or fields[0] == "*":
                raise ValueError(f"{path}:{number}: expected a SAM record with a read name")
            flag = int(fields[1])
            if flag & (0x100 | 0x800):
                continue
            if not 0 <= flag <= 65535 or flag & 0xC0 == 0xC0:
                raise ValueError(f"{path}:{number}: invalid SAM flags")
            tags = {}
            for field in fields[11:]:
                tag, _, value = field.partition(":")
                if tag not in selected:
                    continue
                if tag in tags or not value.startswith("Z:"):
                    raise ValueError(f"{path}:{number}: expected unique string tag {tag}")
                tags[tag] = value[2:]
            key = (tags.get("RG") or "", fields[0], flag & 0xC0)
            if key in records:
                raise ValueError(f"{path}:{number}: duplicate primary read {key!r}")
            if audit is not None:
                context = tags.get("CB"), tags.get("GX"), tags.get(raw_tag)
                if remaining[context] <= 0:
                    raise ValueError(f"{path}:{number}: observation missing or exhausted in audit")
                remaining[context] -= 1
                records[key] = context[2], roots[context]
                continue
            # STARsolo uses '-' when it cannot assign a corrected UMI.
            records[key] = tuple(
                tags.get(tag) if tags.get(tag) not in {None, "", "-", "*"} else None
                for tag in (raw_tag, corrected_tag)
            )
    if audit is not None and any(remaining.values()):
        raise ValueError(f"{path}: audit contains extra observations")
    if not records:
        raise ValueError(f"{path}: no primary SAM records")
    return records


def compare_umis(args):
    ref = read_primary_umis(args.reference_sam, args.reference_raw_tag, args.reference_umi_tag)
    cand = read_primary_umis(args.candidate_sam, args.candidate_raw_tag, args.candidate_umi_tag, args.candidate_audit)
    if not any(umi is not None for _, umi in ref.values()):
        raise ValueError(f"{args.reference_sam}: no usable corrected UMI tags")
    support = Counter()
    mismatches = []
    for read in sorted(ref.keys() | cand.keys()):
        before = ref.get(read)
        after = cand.get(read)
        if before is None:
            status = "candidate_only"
        elif after is None:
            status = "reference_only"
        elif before[0] != after[0]:
            status = "raw_umi_mismatch"
        elif before[1] == after[1]:
            status = "corrected_match" if before[1] is not None else "both_unassigned"
        elif before[1] is None:
            status = "candidate_only_assignment"
        elif after[1] is None:
            status = "reference_only_assignment"
        else:
            status = "corrected_umi_mismatch"
        support[status] += 1
        if status not in {"corrected_match", "both_unassigned"} and len(mismatches) < EXAMPLES:
            group, name, mate = read
            mismatches.append({
                "read_group": group, "read_name": name, "segment": {0: 0, 64: 1, 128: 2}[mate],
                "reference_raw_and_corrected_umi": before, "candidate_raw_and_corrected_umi": after,
                "status": status,
            })
    return {
        "match": sum(support.values()) == support["corrected_match"] + support["both_unassigned"],
        "reference_records": len(ref),
        "candidate_records": len(cand),
        "outcomes": dict(sorted(support.items())),
        "mismatch_examples": mismatches,
    }


def parse_name(header, prefix, path):
    fields = header[1:].split()
    if not header.startswith(prefix) or not fields:
        raise ValueError(f"{path}: expected a named {prefix} record")
    return fields[0]


def fastq(path):
    with open_text(path) as lines:
        for line in lines:
            name = parse_name(line, "@", path)
            sequence_lines = []
            for line in lines:
                if line.startswith("+"):
                    break
                sequence_lines.append(line.rstrip("\n"))
            else:
                raise ValueError(f"{path}: missing '+' for read {name!r}")
            sequence = "".join(sequence_lines).upper()
            if not sequence or not sequence.isascii() or not sequence.isalpha():
                raise ValueError(f"{path}: invalid bases for read {name!r}")
            quality_lines = []
            length = 0
            while length < len(sequence):
                line = next(lines, "").rstrip("\n")
                if not line or any(not 33 <= ord(char) <= 126 for char in line):
                    raise ValueError(f"{path}: invalid or truncated qualities for read {name!r}")
                quality_lines.append(line)
                length += len(line)
            if length != len(sequence):
                raise ValueError(f"{path}: quality length disagrees for read {name!r}")
            yield name, sequence, "".join(quality_lines)


def truth_fasta(path):
    truth = {}
    name = None
    fragments = []
    with open_text(path) as lines:
        for line in lines:
            if line.startswith(">"):
                if name is not None:
                    truth[name] = "".join(fragments).upper()
                name = parse_name(line, ">", path)
                if name in truth:
                    raise ValueError(f"{path}: duplicate truth family {name!r}")
                fragments = []
            elif name is None:
                raise ValueError(f"{path}: expected FASTA header")
            else:
                fragments.append(line.strip())
    if name is not None:
        truth[name] = "".join(fragments).upper()
    if not truth or any(not seq or set(seq) - set("ACGT") for seq in truth.values()):
        raise ValueError(f"{path}: expected nonempty truth sequences with A/C/G/T only")
    return truth


def fraction(numerator, denominator):
    return numerator / denominator if denominator else None


def consensus(args):
    truth = truth_fasta(args.truth)
    seen = set()
    covered_bases = 0
    uncalled = 0
    bins = defaultdict(lambda: [0, 0])
    for family, sequence, qualities in fastq(args.called):
        if family in seen or family not in truth:
            raise ValueError(f"{args.called}: duplicate or unknown family {family!r}")
        seen.add(family)
        expected = truth[family]
        if len(sequence) != len(expected) or set(sequence) - set("ACGTN"):
            raise ValueError(f"{args.called}: expected aligned A/C/G/T/N for {family!r}")
        covered_bases += len(expected)
        for truth_base, observed_base, quality in zip(expected, sequence, qualities):
            if observed_base == "N":
                uncalled += 1
                continue
            phred = ord(quality) - 33
            bins[phred][0] += 1
            bins[phred][1] += int(truth_base != observed_base)
    total_bases = sum(map(len, truth.values()))
    absent_bases = total_bases - covered_bases
    called_bases = covered_bases - uncalled
    errors = sum(errors for _, errors in bins.values())
    error_rate = fraction(errors, called_bases)
    no_call_rate = (absent_bases + uncalled) / total_bases
    calibration = []
    for phred, (count, mistakes) in sorted(bins.items()):
        observed = mistakes / count
        expected = 10.0 ** (-phred / 10)
        calibration.append({
            "phred": phred, "calls": count, "errors": mistakes,
            "observed_error_rate": observed, "expected_error_rate": expected,
            "observed_phred": -10 * math.log10(observed) if mistakes else None,
        })
    within_limits = (
        called_bases > 0
        and (args.max_error_rate is None or error_rate <= args.max_error_rate)
        and (args.max_no_call_rate is None or no_call_rate <= args.max_no_call_rate)
    )
    return {
        "within_limits": within_limits,
        "truth_families": len(truth), "output_families": len(seen),
        "missing_family_examples": sorted(truth.keys() - seen)[:EXAMPLES],
        "truth_bases": total_bases, "called_bases": called_bases,
        "n_bases": uncalled, "missing_family_bases": absent_bases, "errors": errors,
        "error_rate": error_rate, "no_call_rate": no_call_rate,
        "calibration": calibration,
    }


def scratch_usage(path):
    # st_blocks counts allocated bytes. Keep a separate apparent size for sparse
    # files and filesystems that report deferred allocation.
    apparent = allocated = 0
    inodes = set()
    for directory, _, files in os.walk(path):
        for file in files:
            try:
                stat = (Path(directory) / file).lstat()
            except FileNotFoundError:
                continue
            if (stat.st_dev, stat.st_ino) not in inodes:
                apparent += stat.st_size
                allocated += stat.st_blocks * 512
                inodes.add((stat.st_dev, stat.st_ino))
    return apparent, allocated


def measure(args):
    import resource

    if sys.platform not in {"darwin", "linux"}:
        raise ValueError("peak RSS unit is only defined here for macOS and Linux")
    command = args.command[1:] if args.command and args.command[0] == "--" else args.command
    if not command:
        raise ValueError("expected a command after --")
    if args.read_count is None:
        reads = sum(sum(1 for _ in fastq(path)) for path in args.reads)
        read_count_source = "input_fastq_records"
    else:
        reads = args.read_count
        read_count_source = "declared_input_records"
    if not reads:
        raise ValueError("expected at least one read")
    peak_apparent = peak_allocated = 0
    with tempfile.TemporaryDirectory(prefix="kira-umi-benchmark-", dir=args.temp_dir) as temp:
        environment = dict(os.environ, TMPDIR=temp)
        qc = Path(temp) / "measured.json"
        invocation = [part.replace("{scratch}", temp).replace("{qc}", str(qc)) for part in command]
        start = time.perf_counter()
        with subprocess.Popen(invocation, stdout=sys.stderr, env=environment) as process:
            while True:
                apparent, allocated = scratch_usage(temp)
                peak_apparent = max(peak_apparent, apparent)
                peak_allocated = max(peak_allocated, allocated)
                try:
                    status = process.wait(timeout=args.interval)
                    apparent, allocated = scratch_usage(temp)
                    peak_apparent = max(peak_apparent, apparent)
                    peak_allocated = max(peak_allocated, allocated)
                    break
                except subprocess.TimeoutExpired:
                    pass
        seconds = time.perf_counter() - start
        processed = None
        if status == 0 and "{qc}" in command:
            stage = json.loads(qc.read_text(encoding="utf-8"))
            if (not isinstance(stage, dict) or stage.get("tool") != "kira-umi"
                    or stage.get("schema_version") != "1.0" or type(stage.get("input_reads")) is not int):
                raise ValueError("expected a kira-umi report with an input read count")
            processed = stage["input_reads"]
    peak_rss = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    return {
        "command": command, "exit_code": status, "elapsed_seconds": seconds,
        "input_fastq": [str(path) for path in args.reads or []],
        "peak_child_rss_bytes": peak_rss * (1024 if sys.platform == "linux" else 1),
        "sampled_peak_scratch_apparent_bytes": peak_apparent,
        "sampled_peak_scratch_allocated_bytes": peak_allocated,
        "scratch_sampling_interval_seconds": args.interval,
        "input_reads": reads, "input_reads_source": read_count_source,
        "processed_reads": processed,
        "reads_per_second": processed / seconds if processed is not None else None,
    }


def ratio(value):
    number = float(value)
    if not 0 <= number <= 1:
        raise argparse.ArgumentTypeError("expected a finite fraction between 0 and 1")
    return number


def positive_number(value):
    number = float(value)
    if not math.isfinite(number) or number <= 0:
        raise argparse.ArgumentTypeError("expected a finite positive number")
    return number


def nonnegative_integer(value):
    number = int(value)
    if number < 0:
        raise argparse.ArgumentTypeError("expected a nonnegative integer")
    return number


def sam_tag(value):
    if re.fullmatch("[A-Za-z][A-Za-z0-9]", value) is None or value == "RG":
        raise argparse.ArgumentTypeError("expected a two-character SAM tag other than RG")
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    for mode in ("mex", "starsolo"):
        pair = sub.add_parser(mode)
        pair.add_argument("--reference-mex", type=Path, required=True)
        pair.add_argument("--candidate-mex", type=Path, required=True)
        pair.add_argument("--cell-map", type=Path)
        pair.add_argument("--report-only", action="store_true", help="Allow scientific disagreements")
        if mode == "starsolo":
            pair.add_argument("--candidate-audit", type=Path, help="Project a native GEX audit onto raw SAM records")
            for side in ("reference", "candidate"):
                pair.add_argument(f"--{side}-sam", type=Path, required=True)
                pair.add_argument(f"--{side}-raw-tag", type=sam_tag, default="UR")
                pair.add_argument(f"--{side}-umi-tag", type=sam_tag, default="UB")
    calls = sub.add_parser("consensus")
    calls.add_argument("--truth", type=Path, required=True, help="Aligned truth FASTA")
    calls.add_argument("--called", type=Path, required=True, help="Aligned consensus FASTQ")
    calls.add_argument("--max-error-rate", type=ratio)
    calls.add_argument("--max-no-call-rate", type=ratio)
    benchmark = sub.add_parser("measure")
    read_source = benchmark.add_mutually_exclusive_group(required=True)
    read_source.add_argument("--reads", type=Path, action="append", help="Input FASTQ, repeat for mates")
    read_source.add_argument("--read-count", type=nonnegative_integer, help="Known input record count")
    benchmark.add_argument("--temp-dir", type=Path)
    benchmark.add_argument("--interval", type=positive_number, default=0.02)
    benchmark.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    try:
        if args.mode in {"mex", "starsolo"}:
            cells = barcode_map(args.cell_map) if args.cell_map is not None else None
            report = {
                "reference_mex": str(args.reference_mex), "candidate_mex": str(args.candidate_mex),
                "cell_map": str(args.cell_map) if args.cell_map is not None else None,
                "matrix": compare_mex(args.reference_mex, args.candidate_mex, cells),
            }
            passed = report["matrix"]["match"]
            if args.mode == "starsolo":
                report["reference_sam"] = str(args.reference_sam)
                report["candidate_sam"] = str(args.candidate_sam)
                if args.candidate_audit:
                    report["candidate_audit"] = str(args.candidate_audit)
                report["read_umis"] = compare_umis(args)
                passed = report["read_umis"]["match"] and passed
            ok = passed or args.report_only
        elif args.mode == "consensus":
            report = {
                "truth": str(args.truth), "called": str(args.called),
                "max_error_rate": args.max_error_rate, "max_no_call_rate": args.max_no_call_rate,
                **consensus(args),
            }
            ok = report["within_limits"]
        else:
            report = measure(args)
            ok = report["exit_code"] == 0 and report["processed_reads"] in (None, report["input_reads"])
    except (ValueError, OSError, EOFError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")
    print(json.dumps({"schema_version": VERSION, "mode": args.mode, **report}, indent=2, allow_nan=False))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
