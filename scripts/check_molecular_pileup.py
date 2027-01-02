"""Check molecular BAM through the kira-bio-tools pileup consumer."""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile
import tomllib


PBMC = Path(__file__).resolve().parents[1] / "tests/fixtures/pbmc/molecular.sam"
VERSION = "0.12.4"
CHECKSUM = "f371aad753c5df2ed29e9384d6d944bdc787c01b790409add72e19094f1ff474"

DECODE = """use kira_bio_tools::bam::{BamReader, mpileup_engine};

fn check(path: &str, position: u32, depth: u32, counts: [u32; 4]) {
    let mut bam = BamReader::open(path).unwrap();
    let mut seen = false;
    mpileup_engine(&mut bam, 0, 13, true, true, |site, _| {
        if site.ref_id == 0 && site.pos == position {
            assert!(!seen);
            assert_eq!(site.per_sample.len(), 1);
            let sample = &site.per_sample[0];
            assert_eq!(sample.depth, depth);
            assert_eq!(sample.base_counts, counts);
            seen = true;
        }
    }).unwrap();
    assert!(seen, "the diagnostic position never reached pileup");
}

fn main() {
    let paths: Vec<_> = std::env::args().skip(1).collect();
    assert_eq!(paths.len(), 4);
    for path in &paths[..3] {
        check(path, 10, 2, [1, 1, 0, 0]);
    }
    check(&paths[3], 110, 9, [0, 4, 0, 5]);
}
"""


def check_published(lockfile):
    packages = tomllib.loads(lockfile.read_text(encoding="utf-8"))["package"]
    matches = [
        (p["version"], p.get("source"), p.get("checksum"))
        for p in packages if p["name"] == "kira-bio-tools"
    ]
    registry = "registry+https://github.com/rust-lang/crates.io-index"
    if matches != [(VERSION, registry, CHECKSUM)]:
        raise SystemExit(f"Expected the published kira-bio-tools {VERSION} from crates.io")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kira_umi", type=Path)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("kira_bio_tools", type=Path, nargs="?", help="Local checkout")
    source.add_argument("--published", action="store_true", help=f"Use crates.io release {VERSION}")
    args = parser.parse_args()
    umi = args.kira_umi.resolve()
    if args.published:
        dependency = f'version = "={VERSION}"'
    else:
        path = args.kira_bio_tools.resolve().as_posix()
        dependency = f"path = {json.dumps(path, ensure_ascii=False)}"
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
        grouped = root / "pbmc-grouped.bam"
        families = root / "pbmc-families.bam"
        subprocess.run(
            [umi, "group", "--stdin", PBMC, "--stdout", grouped,
             "--per-cell", "--umi-tag", "UR", "--method", "unique"], check=True,
        )
        subprocess.run(
            [umi, "molecular-bam", "grouped", "--stdin", grouped, "--stdout", families],
            check=True,
        )
        (root / "Cargo.toml").write_text(
            f"""[package]
name = "molecular-pileup-check"
version = "0.0.0"
edition = "2024"

[dependencies]
kira-bio-tools = {{ {dependency}, default-features = false }}
""",
            encoding="utf-8",
        )
        (root / "src").mkdir()
        (root / "src/main.rs").write_text(DECODE, encoding="utf-8")
        subprocess.run(["cargo", "generate-lockfile"], cwd=root, check=True)
        if args.published:
            check_published(root / "Cargo.lock")
        subprocess.run(
            ["cargo", "run", "--locked", "--", *outputs, families],
            cwd=root,
            check=True,
        )
        print(f"Verified {dependency}: three exports with A=1 and C=1, PBMC with C=4 and T=5.")


if __name__ == "__main__":
    main()
