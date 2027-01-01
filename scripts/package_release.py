"""Assemble a release archive and detached SHA-256 for a native binary."""

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import tarfile
import zipfile


def package_version():
    metadata = subprocess.check_output(
        ["cargo", "metadata", "--locked", "--no-deps", "--format-version", "1"],
        text=True,
    )
    return next(pkg["version"] for pkg in json.loads(metadata)["packages"] if pkg["name"] == "kira-umi")


def smoke(binary, version):
    result = subprocess.check_output([binary.resolve(), "--version"], text=True)
    if result.strip() != f"kira-umi {version}":
        raise SystemExit(f"unexpected binary version: {result.strip()}")
    sample = "sample\tlibrary\tcell\tfeature\tumi\treads\ns\tl\tc\tg\tAAA\t3\ns\tl\tc\tg\tAAC\t1\n"
    counted = subprocess.check_output([binary.resolve(), "count-tab"], input=sample, text=True)
    if counted.splitlines()[-1] != "s\tl\tc\tg\t1\t4\t4":
        raise SystemExit("release binary failed molecular counting smoke test")

    fixture = Path(__file__).resolve().parents[1] / "tests/fixtures/pbmc/umis.tsv"
    result = subprocess.check_output(
        [binary.resolve(), "count-tab", "--stdin", fixture, "--method", "directional"], text=True
    )
    if result.splitlines()[1:] != ["*\t*\tAAAGAACGTCTGCAAT\tENSG00000205581\t2\t6\t6"]:
        raise SystemExit("release binary failed PBMC directional grouping")


def pack(files, destination, windows):
    if windows:
        with zipfile.ZipFile(destination, "x", compression=zipfile.ZIP_DEFLATED) as archive:
            for name, path, _ in files:
                member = zipfile.ZipInfo(name)
                member.compress_type = zipfile.ZIP_DEFLATED
                archive.writestr(member, path.read_bytes())
        return
    with destination.open("xb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as zipped:
        with tarfile.open(fileobj=zipped, mode="w") as archive:
            for name, path, mode in files:
                data = path.read_bytes()
                member = tarfile.TarInfo(name)
                member.mode = mode
                member.size = len(data)
                archive.addfile(member, io.BytesIO(data))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--tag", required=True)
    parser.add_argument("--target", required=True)
    parser.add_argument("--binary", required=True, type=Path)
    parser.add_argument("--sbom", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    version = package_version()
    if not re.fullmatch(r"v(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)\.(0|[1-9][0-9]*)", args.tag) or args.tag != f"v{version}":
        raise SystemExit(f"tag {args.tag!r} must match v{version}")
    smoke(args.binary, version)
    windows = "windows" in args.target
    extension = "zip" if windows else "tar.gz"
    cpu = "neon" if args.target.startswith("aarch64") else "avx2"
    label = f"kira-umi-{args.tag}-{args.target}-{cpu}"
    args.output.mkdir(parents=True, exist_ok=True)
    archive = args.output / f"{label}.{extension}"
    files = [(args.binary.name, args.binary, 0o755), ("LICENSE", Path("LICENSE"), 0o644), ("README.md", Path("README.md"), 0o644)]
    if args.sbom:
        files.append(("sbom.cdx.json", args.sbom, 0o644))
    pack(files, archive, windows)
    with archive.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    archive.with_name(f"{archive.name}.sha256").write_text(f"{digest}  {archive.name}\n", encoding="ascii")


if __name__ == "__main__":
    main()
