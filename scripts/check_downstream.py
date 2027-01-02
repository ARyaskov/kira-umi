"""Exercise a downstream application that enables kira-count CRAM support."""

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
kira-count = {{ version = "=0.2.1", default-features = false, features = ["hts"] }}
noodles-sam = "0.96.0"
""",
            encoding="utf-8",
        )
        (project / "src").mkdir()
        (project / "src/main.rs").write_text(
            """use kira_bam::{BamReader, io::Record};
use kira_count::alignment::{Reader, ReaderKind};
use kira_umi::alignment::{five_prime, string_tag};
use noodles_sam::alignment::record::data::field::Tag;

fn main() {
    let record = Record::default();
    assert!(five_prime(&record).is_err());
    assert_eq!(string_tag(&record, Tag::READ_GROUP).unwrap(), None);

    let fixtures = std::path::PathBuf::from(std::env::args_os().nth(1).unwrap());
    let mut sam = BamReader::open(fixtures.join("molecular.sam")).unwrap();
    let path = fixtures.join("molecular.cram");
    let mut cram = Reader::open(Some(&path), None, false).unwrap();
    assert_eq!(cram.kind(), ReaderKind::Cram);
    let mut source = Record::default();
    let mut scratch = Vec::new();
    let mut seen = 0;
    while sam.read_record_buf(&mut source).unwrap() {
        let decoded = cram.next_record(&mut scratch).unwrap().unwrap();
        let name: &[u8] = source.name().unwrap().as_ref();
        assert_eq!(decoded.qname.as_bytes(), name);
        let cell = string_tag(&source, Tag::from(*b"CB")).unwrap().unwrap();
        assert_eq!(decoded.cb.as_deref().unwrap().as_bytes(), cell);
        // These reverse-strand reads have a single 91M block.
        let end = five_prime(&source).unwrap();
        assert!(end.reverse && decoded.flag & 16 != 0);
        assert_eq!(decoded.pos.unwrap() + 91, u64::try_from(end.position).unwrap());
        seen += 1;
    }
    assert_eq!(seen, 19);
    assert!(cram.next_record(&mut scratch).unwrap().is_none());
    println!("Verified {seen} PBMC records with kira-count/hts and kira-umi.");
}
""",
            encoding="utf-8",
        )
        env = os.environ.copy()
        env.setdefault("CARGO_TARGET_DIR", str(ROOT / "target"))
        subprocess.run(
            ["cargo", "run", "--manifest-path", project / "Cargo.toml", "--",
             ROOT / "tests/fixtures/pbmc"],
            cwd=ROOT,
            env=env,
            check=True,
        )


if __name__ == "__main__":
    main()
