#![cfg(feature = "cli")]

use std::{fs, process::Command};

#[test]
fn aligned_duplex_calls_supported_indels_and_reports_strand_conflicts_in_bam() {
    let scratch = tempfile::tempdir().unwrap();
    let input = scratch.path().join("reads.sam");
    let output = scratch.path().join("consensus.bam");
    fs::write(
        &input,
        concat!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n",
            "a1\t0\tchr1\t10\t60\t1S2M1I1M1D1M\t*\t0\t0\tGACGTA\tIIIIII\tMI:Z:m/A\n",
            "a2\t0\tchr1\t10\t60\t2M1I1M1D1M\t*\t0\t0\tACGTA\tIIIII\tMI:Z:m/A\n",
            "b1\t16\tchr1\t10\t60\t2M1I1M1D1M\t*\t0\t0\tACGTC\tIIIII\tMI:Z:m/B\n",
            "b2\t16\tchr1\t10\t60\t2M1I1M1D1M\t*\t0\t0\tACGTC\tIIIII\tMI:Z:m/B\n",
            "c1\t0\tchr1\t20\t60\t2M\t*\t0\t0\tAA\tII\tMI:Z:n/A\n",
            "c2\t0\tchr1\t20\t60\t2M\t*\t0\t0\tAA\tII\tMI:Z:n/A\n",
        ),
    )
    .unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .args(["aligned-consensus", "--duplex", "--stdin"])
        .arg(input)
        .arg("--stdout")
        .arg(&output)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let mut reader = kira_bam::BamReader::open(&output).unwrap();
    let mut record = kira_bam::io::Record::default();
    assert!(reader.read_record_buf(&mut record).unwrap());
    assert_eq!(record.sequence().as_ref(), b"ACGTN");
    assert_eq!(record.alignment_start().unwrap().get(), 10);
    let cigar: Vec<_> = record
        .cigar()
        .as_ref()
        .iter()
        .map(|op| (op.kind(), op.len()))
        .collect();
    use noodles_sam::alignment::{
        record::{cigar::op::Kind, data::field::Tag},
        record_buf::data::field::{Value, value::Array},
    };
    assert_eq!(
        cigar,
        [
            (Kind::Match, 2),
            (Kind::Insertion, 1),
            (Kind::Match, 1),
            (Kind::Deletion, 1),
            (Kind::Match, 1)
        ]
    );
    for tag in [b"ya", b"yb"] {
        assert_eq!(
            record.data().get(&Tag::from(*tag)),
            Some(&Value::Array(Array::UInt32(vec![2; 5])))
        );
    }
    assert_eq!(
        record
            .data()
            .get(&Tag::new(b'z', b'd'))
            .and_then(Value::as_int),
        Some(1)
    );
    assert_eq!(record.quality_scores().as_ref()[4], 0);
    assert!(
        record.quality_scores().as_ref()[..4]
            .iter()
            .all(|&q| q > 30 && q <= 45)
    );
    assert!(!reader.read_record_buf(&mut record).unwrap());
}

#[test]
fn overlapping_mates_count_as_one_template_and_gaps_are_reference_skips() {
    let scratch = tempfile::tempdir().unwrap();
    let input = scratch.path().join("reads.sam");
    let output = scratch.path().join("consensus.sam");
    fs::write(
        &input,
        concat!(
            "@SQ\tSN:chr1\tLN:100\n",
            "p\t99\tchr1\t10\t60\t2M\t=\t11\t3\tAA\tII\tMI:Z:first\n",
            "p\t147\tchr1\t11\t60\t2M\t=\t10\t-3\tAA\tII\tMI:Z:first\n",
            "q\t99\tchr1\t20\t60\t1M\t=\t25\t6\tC\tI\tMI:Z:second\n",
            "q\t147\tchr1\t25\t60\t1M\t=\t20\t-6\tG\tI\tMI:Z:second\n",
        ),
    )
    .unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .args([
            "aligned-consensus",
            "--min-reads",
            "1",
            "--min-depth",
            "1",
            "--stdin",
        ])
        .arg(input)
        .arg("--stdout")
        .arg(&output)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let sam = fs::read_to_string(output).unwrap();
    let mut rows = sam.lines().filter(|line| !line.starts_with('@'));
    let first = rows.next().unwrap();
    assert!(first.contains("\t10\t60\t3M\t"));
    assert!(first.contains("\tya:B:I,1,1,1"));
    let second = rows.next().unwrap();
    assert!(second.contains("\t20\t60\t1M4N1M\t"));
    assert!(second.contains("\tCG\t"));
    assert!(rows.next().is_none());
}
