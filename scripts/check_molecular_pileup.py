"""Check molecular BAM through the kira-bio-tools pileup consumer."""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile


DECODE = """use kira_bio_tools::bam::{BamReader, mpileup_engine};

fn main() {
    for path in std::env::args().skip(1) {
        let mut bam = BamReader::open(path).unwrap();
        let mut seen = false;
        mpileup_engine(&mut bam, 0, 13, true, true, |site, _| {
            if site.pos == 10 {
                let sample = &site.per_sample[0];
                assert_eq!(sample.depth, 2);
                assert_eq!(sample.base_counts, [1, 1, 0, 0]);
                seen = true;
            }
        }).unwrap();
        assert!(seen, "the diagnostic position never reached pileup");
    }
}
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kira_umi", type=Path)
    parser.add_argument("kira_bio_tools", type=Path)
    args = parser.parse_args()
    umi = args.kira_umi.resolve()
    pileup = args.kira_bio_tools.resolve()
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        header = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n"
        pair = (
            "p\t147\tchr1\t11\t60\t2M\t=\t10\t-3\tAA\tII\tMI:Z:first\n"
            "p\t99\tchr1\t10\t60\t2M\t=\t11\t3\tAA\tII\tMI:Z:first\n"
        )
        other = "q\t0\tchr1\t11\t60\t1M\t*\t0\t0\tC\tI\tMI:Z:second\n"
        duplicate = "extra\t1024\tchr1\t11\t60\t1M\t*\t0\t0\tA\tI\tMI:Z:first\n"
        untagged = "raw\t0\tchr1\t11\t60\t1M\t*\t0\t0\tG\tI\n"
        source = root / "fixture.sam"
        source.write_text(header + pair + other + duplicate + untagged, encoding="ascii")
        outputs = [root / f"{mode}.bam" for mode in ("dedup", "grouped", "consensus")]
        for mode, input_path, output_path, extra in zip(
            ("dedup", "grouped", "consensus"), (source, source, outputs[1]), outputs,
            ((), ("--min-reads", "1", "--min-depth", "1"), ()),
            strict=True,
        ):
            subprocess.run(
                [umi, "molecular-bam", mode, "--stdin", input_path, "--stdout", output_path, *extra],
                check=True,
            )
        (root / "Cargo.toml").write_text(
            f"""[package]
name = "molecular-pileup-check"
version = "0.0.0"
edition = "2024"

[dependencies]
kira-bio-tools = {{ path = {json.dumps(pileup.as_posix(), ensure_ascii=False)}, default-features = false }}
""",
            encoding="utf-8",
        )
        (root / "src").mkdir()
        (root / "src/main.rs").write_text(DECODE, encoding="utf-8")
        subprocess.run(
            ["cargo", "run", "--manifest-path", root / "Cargo.toml", "--", *outputs],
            check=True,
        )
        print("kira-bio-tools counted two molecules with A=1 and C=1 in all three BAM exports.")


if __name__ == "__main__":
    main()
