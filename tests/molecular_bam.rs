#![cfg(feature = "cli")]

use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn run(mode: &str, input: &Path, output: &Path, extra: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .args(["molecular-bam", mode, "--stdin"])
        .arg(input)
        .arg("--stdout")
        .arg(output)
        .args(extra)
        .output()
        .unwrap()
}

#[test]
fn grouped_and_consensus_exports_preserve_sample_and_sort_by_coordinate() {
    let scratch = tempfile::tempdir().unwrap();
    let input = scratch.path().join("input.sam");
    let grouped = scratch.path().join("grouped.sam");
    let consensus = scratch.path().join("consensus.sam");
    fs::write(
        &input,
        concat!(
            "@SQ\tSN:chr1\tLN:100\n",
            "@RG\tID:left\tSM:sample\tLB:library\n",
            "@RG\tID:right\tSM:sample\tLB:library\n",
            "a\t0\tchr1\t20\t60\t1M\t*\t0\t0\tA\tI\tMI:Z:a\tRG:Z:left\n",
            "a2\t0\tchr1\t20\t60\t1M\t*\t0\t0\tA\tI\tMI:Z:a\tRG:Z:right\n",
            "b\t0\tchr1\t10\t60\t1M\t*\t0\t0\tC\tI\tMI:Z:b\tRG:Z:left\n",
        ),
    )
    .unwrap();
    for result in [
        run(
            "grouped",
            &input,
            &grouped,
            &["--min-reads", "1", "--min-depth", "1"],
        ),
        run("consensus", &grouped, &consensus, &[]),
    ] {
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    let sam = fs::read_to_string(consensus).unwrap();
    let mut records = sam.lines().filter(|line| !line.starts_with('@'));
    assert!(sam.starts_with("@HD\tVN:1.6\tSO:coordinate"));
    assert!(sam.lines().any(|line| {
        line.starts_with("@RG\tID:kira-umi.consensus.")
            && line.contains("\tSM:sample")
            && line.contains("\tLB:library")
    }));
    let first = records.next().unwrap();
    let second = records.next().unwrap();
    assert!(first.contains("\tchr1\t10\t") && first.contains("\tMI:Z:b"));
    assert!(second.contains("\tchr1\t20\t") && second.contains("\tMI:Z:a"));
    assert!(second.contains("\tRG:Z:kira-umi.consensus."));
    assert!(records.next().is_none());
}

#[test]
fn dedup_export_excludes_untagged_records_and_rejects_multiple_representatives() {
    let scratch = tempfile::tempdir().unwrap();
    let input = scratch.path().join("input.sam");
    let output = scratch.path().join("output.sam");
    let sam = concat!(
        "@SQ\tSN:chr1\tLN:100\n",
        "p\t147\tchr1\t11\t60\t2M\t=\t10\t-3\tAA\tII\tMI:Z:first\n",
        "p\t99\tchr1\t10\t60\t2M\t=\t11\t3\tAA\tII\tMI:Z:first\n",
        "raw\t0\tchr1\t10\t60\t1M\t*\t0\t0\tC\tI\n",
    );
    fs::write(&input, sam).unwrap();
    let result = run("dedup", &input, &output, &[]);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let prior = fs::read_to_string(&output).unwrap();
    let rows: Vec<_> = prior
        .lines()
        .filter(|line| !line.starts_with('@'))
        .collect();
    assert_eq!(rows.len(), 2);
    assert!(rows[0].starts_with("p\t99\tchr1\t10"));
    assert!(rows[1].starts_with("p\t147\tchr1\t11"));

    fs::write(
        &input,
        format!("{sam}other\t0\tchr1\t10\t60\t1M\t*\t0\t0\tC\tI\tMI:Z:first\n"),
    )
    .unwrap();
    let result = run("dedup", &input, &output, &[]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("multiple representative"));
    assert_eq!(fs::read_to_string(&output).unwrap(), prior);
}
