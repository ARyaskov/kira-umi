"""Check the verified Cargo archive and run its PBMC tests outside the checkout."""

import json
from pathlib import Path
import re
import subprocess
import tarfile
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    metadata = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--locked", "--no-deps", "--format-version", "1"], cwd=ROOT
    ))
    package = next(p for p in metadata["packages"] if p["name"] == "kira-umi")
    name = f"kira-umi-{package['version']}"
    target = Path(metadata["target_directory"])
    archive = target / "package" / f"{name}.crate"

    with tarfile.open(archive, "r:gz") as crate, tempfile.TemporaryDirectory() as tmp:
        crate.extractall(tmp, filter="data")
        root = Path(tmp) / name
        files = {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}
        required = {"Cargo.toml", "Cargo.lock", "LICENSE", "README.md", "src/lib.rs",
                    "src/main.rs", "tests/pbmc.rs", "tests/fixtures/pbmc/README.md"}
        if missing := required - files:
            raise SystemExit(f"Missing crate files: {sorted(missing)}")
        for path in files:
            if path.startswith(("scripts/", "fuzz/", ".github/")) or path in {
                "deny.toml", "rust-toolchain.toml", "docs/ENGINEERING_REPORT.md"
            }:
                raise SystemExit(f"Unexpected crate file: {path}")
        for link in re.findall(r"\]\((docs/[^)]+)\)", (root / "README.md").read_text(encoding="utf-8")):
            if link not in files:
                raise SystemExit(f"Broken README link: {link}")
        print(f"Testing {name} from {len(files)} archived files", flush=True)
        subprocess.run(
            ["cargo", "test", "--locked", "--manifest-path", root / "Cargo.toml",
             "--target-dir", target, "--test", "pbmc"],
            cwd=ROOT, check=True,
        )


if __name__ == "__main__":
    main()
