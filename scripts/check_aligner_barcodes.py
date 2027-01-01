"""Exercise kira-umi FASTQ comments through an installed kira-ls-aligner."""

import argparse
import random
import subprocess
import tempfile
from pathlib import Path


def run(*args):
    result = subprocess.run(args, capture_output=True, check=False)
    if result.returncode:
        raise RuntimeError(f"{args!r}: {result.stderr.decode(errors='replace')}")
    return result.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("umi", type=Path)
    parser.add_argument("aligner", type=Path)
    args = parser.parse_args()
    rng = random.Random(817)
    reference = "".join(rng.choices("ACGT", k=900))
    seq1 = reference[120:220]
    seq2 = reference[320:420].translate(str.maketrans("ACGT", "TGCA"))[::-1]
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        fasta = root / "reference.fa"
        fasta.write_text(f">ref\n{reference}\n", encoding="ascii")
        whitelist = root / "whitelist.tsv"
        whitelist.write_text("AA\t0\nCC\t99\n", encoding="ascii")
        r1, r2 = root / "r1.fq", root / "r2.fq"
        out1, out2 = root / "out1.fq", root / "out2.fq"
        r1.write_text(f"@read/1 instrument comment\nCATGAC{seq1}\n+\n553456{'I' * 100}\n", encoding="ascii")
        r2.write_text(f"@read/2 instrument comment\n{seq2}\n+\n{'I' * 100}\n", encoding="ascii")
        run(
            args.umi, "extract", "--stdin", r1, "--read2-in", r2,
            "--read-structure", "2C2M2B+T", "--barcode-output", "sam-comment",
            "--whitelist", whitelist, "--correction-method", "bayesian",
            "--stdout", out1, "--read2-out", out2,
        )
        sam = run(args.aligner, "mem", "-x", "short", "-t", "1", "-C", fasta, out1, out2)
        records = [line.split(b"\t") for line in sam.splitlines() if not line.startswith(b"@")]
        assert len(records) == 2, records
        assert {fields[0] for fields in records} == {b"read"}, records
        assert {int(fields[3]) for fields in records} == {121, 321}, records
        expected = {b"RX:Z:TG", b"QX:Z:34", b"CR:Z:CA", b"CY:Z:55", b"BC:Z:AC", b"QT:Z:56", b"CB:Z:CC"}
        for fields in records:
            assert int(fields[1]) & 1 and not int(fields[1]) & 4, fields
            assert expected <= set(fields[11:]), fields

        aligned = root / "aligned.sam"
        aligned.write_bytes(sam)
        grouped = root / "grouped.sam"
        run(args.umi, "group", "--stdin", aligned, "--stdout", grouped, "--paired", "--per-cell")
        rows = [
            line.split(b"\t")
            for line in grouped.read_bytes().splitlines()
            if not line.startswith(b"@")
        ]
        assert len(rows) == 2, rows
        assert [next(tag for tag in row[11:] if tag.startswith(b"MI:Z:")) for row in rows] == [b"MI:Z:1"] * 2


        # A space is part of the QX value and must survive the comment parser.
        r2.write_text(f"@read/2 instrument comment\nGT{seq2}\n+\n98{'I' * 100}\n", encoding="ascii")
        run(
            args.umi, "extract", "--stdin", r1, "--read2-in", r2,
            "--read-structure", "2C2M2B+T", "--read-structure2", "2M+T",
            "--barcode-output", "sam-comment", "--duplex-umi",
            "--stdout", out1, "--read2-out", out2,
        )
        sam = run(args.aligner, "mem", "-x", "short", "-t", "1", "-C", fasta, out1, out2)
        records = [line.split(b"\t") for line in sam.splitlines() if not line.startswith(b"@")]
        assert len(records) == 2, records
        for fields in records:
            assert {b"RX:Z:TG-GT", b"QX:Z:34 98"} <= set(fields[11:]), fields


if __name__ == "__main__":
    main()
