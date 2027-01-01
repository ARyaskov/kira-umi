"""Check production dependencies and PBMC behavior for one feature selection."""

import argparse
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
BAM = {"kira-bam", "noodles-sam"}
CLI = {"clap", "flate2", "kira-count", "kira-fastq", "rayon", "serde_json", "tempfile"}


def packages(flags, *extra):
    tree = subprocess.check_output(
        ["cargo", "tree", *flags, "--edges", "normal,build", "--prefix", "none", *extra],
        cwd=ROOT,
        text=True,
    )
    return {line.split()[0] for line in tree.splitlines() if line.strip()} - {"kira-umi"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("core", "bam", "cli"))
    mode = parser.parse_args().mode
    flags = ["--locked", "--no-default-features"]
    expected = {"regex"}
    if mode != "core":
        flags.extend(["--features", mode])
        expected.update(BAM)
    if mode == "cli":
        expected.update(CLI)

    direct = packages(flags, "--depth", "1")
    if direct != expected:
        raise SystemExit(f"{mode} direct dependency mismatch: {sorted(direct ^ expected)}")
    # kira-bam itself depends on clap and flate2.
    forbidden = {"kira-count", "kira-fastq", "serde_json"} if mode == "bam" else BAM | CLI
    if mode != "cli" and (leaks := packages(flags) & forbidden):
        raise SystemExit(f"{mode} unexpected transitive dependencies: {sorted(leaks)}")

    print(f"{mode} production dependencies: {sorted(direct)}", flush=True)
    subprocess.run(["cargo", "build", *flags], cwd=ROOT, check=True)
    subprocess.run(["cargo", "test", *flags, "--test", "pbmc"], cwd=ROOT, check=True)
    subprocess.run(["cargo", "test", *flags, "--doc"], cwd=ROOT, check=True)


if __name__ == "__main__":
    main()
