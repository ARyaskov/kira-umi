"""Compile an independent consumer without inheriting kira-umi's lockfile."""

import json
import os
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    with tempfile.TemporaryDirectory() as directory:
        project = Path(directory)
        (project / "Cargo.toml").write_text(
            f"""[package]
name = "umi-consumer"
version = "0.0.0"
edition = "2024"

[dependencies]
kira-umi = {{ path = {json.dumps(ROOT.as_posix(), ensure_ascii=False)} }}
kira-bam = "0.6.5"
noodles-sam = "0.96.0"
""",
            encoding="utf-8",
        )
        (project / "src").mkdir()
        (project / "src/main.rs").write_text(
            """use kira_bam::io::Record;
use kira_umi::alignment::{five_prime, string_tag};
use noodles_sam::alignment::record::data::field::Tag;

fn main() {
    let record = Record::default();
    assert!(five_prime(&record).is_err());
    assert_eq!(string_tag(&record, Tag::READ_GROUP).unwrap(), None);
}
""",
            encoding="utf-8",
        )
        env = os.environ.copy()
        env.setdefault("CARGO_TARGET_DIR", str(ROOT / "target"))
        subprocess.run(
            ["cargo", "run", "--manifest-path", project / "Cargo.toml"],
            cwd=ROOT,
            env=env,
            check=True,
        )


if __name__ == "__main__":
    main()
