#![cfg(feature = "cli")]

use std::{
    collections::HashMap,
    fs::{self, File},
    io::Write,
    path::Path,
    process::{Command, Output, Stdio},
};

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r1\tSM:s\tLB:l\n";

fn run(temp: &Path, input: &str, output: &Path, args: &[&str]) -> Output {
    let source = temp.join("input.sam");
    let mut file = File::create(&source).unwrap();
    file.write_all(input.as_bytes()).unwrap();
    drop(file);
    let mut command = Command::new(env!("CARGO_BIN_EXE_kira-umi"));
    command
        .args(args)
        .arg("--stdout")
        .arg(output)
        .stdin(Stdio::from(File::open(source).unwrap()))
        .output()
        .unwrap()
}

fn success(output: Output) {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn rows(output: &Path) -> Vec<String> {
    fs::read_to_string(output)
        .unwrap()
        .lines()
        .filter(|row| !row.starts_with('@'))
        .map(str::to_owned)
        .collect()
}

fn normalize_families(rows: &[String]) -> Vec<String> {
    let mut family_ids = HashMap::new();
    rows.iter()
        .map(|row| {
            row.split('\t')
                .map(|field| {
                    if let Some(id) = field.strip_prefix("MI:Z:") {
                        let count = family_ids.len();
                        format!("MI:Z:{}", family_ids.entry(id).or_insert(count))
                    } else {
                        field.to_owned()
                    }
                })
                .collect::<Vec<_>>()
                .join("\t")
        })
        .collect()
}

#[test]
fn disk_partitions_find_distant_mates_and_preserve_original_record_order() {
    let temp = tempfile::tempdir().unwrap();
    let scratch = temp.path().join("scratch");
    fs::create_dir(&scratch).unwrap();
    let baseline = temp.path().join("in-memory.sam");
    let external = temp.path().join("external.sam");
    let alternate = temp.path().join("alternate-partitions.sam");
    let text = format!(
        "{HEADER}{}",
        concat!(
            "winner\t1171\tchr1\t90\t60\t5M\t=\t10\t-85\tAAAAA\tIIIII\tRX:Z:AAA\tRG:Z:r1\n",
            "loser\t99\tchr1\t10\t60\t5M\t=\t90\t85\tAAAAA\tIIIII\tRX:Z:AAA\tRG:Z:r1\n",
            "corrected\t99\tchr1\t10\t60\t5M\t=\t90\t85\tAAAAA\tIIIII\tRX:Z:AAC\tRG:Z:r1\n",
            "other\t99\tchr1\t11\t60\t5M\t=\t90\t84\tAAAAA\tIIIII\tRX:Z:AAA\tRG:Z:r1\n",
            "loser\t355\tchr1\t18\t60\t5M\t=\t90\t77\tAAAAA\tIIIII\tRG:Z:r1\n",
            "other\t147\tchr1\t90\t60\t5M\t=\t11\t-84\tAAAAA\tIIIII\tRX:Z:AAA\tRG:Z:r1\n",
            "winner\t99\tchr1\t10\t60\t5M\t=\t90\t85\tAAAAA\tIIIII\tRX:Z:AAA\tRG:Z:r1\n",
            "loser\t147\tchr1\t90\t60\t5M\t=\t10\t-85\tAAAAA\tIIIII\tRX:Z:AAA\tRG:Z:r1\n",
            "corrected\t147\tchr1\t90\t60\t5M\t=\t10\t-85\tAAAAA\tIIIII\tRX:Z:AAC\tRG:Z:r1\n",
        )
    );
    for operation in ["group", "markdup", "dedup"] {
        success(run(temp.path(), &text, &baseline, &[operation, "--paired"]));
        success(run(
            temp.path(),
            &text,
            &external,
            &[
                operation,
                "--paired",
                "--partitions",
                "64",
                "--max-records",
                "6",
                "--temp-dir",
                scratch.to_str().unwrap(),
            ],
        ));
        success(run(
            temp.path(),
            &text,
            &alternate,
            &[operation, "--paired", "--partitions", "7"],
        ));

        let selected = rows(&external);
        assert_eq!(selected, rows(&alternate));
        assert_eq!(
            normalize_families(&rows(&baseline)),
            normalize_families(&selected)
        );
        assert!(
            fs::read_to_string(&external)
                .unwrap()
                .contains("SO:unsorted")
        );
        assert_eq!(fs::read_dir(&scratch).unwrap().count(), 0);
        if operation == "dedup" {
            assert_eq!(selected.len(), 4);
            assert!(selected[0].starts_with("winner\t147\t"));
            assert!(selected[1].starts_with("other\t99\t"));
            assert!(selected[2].starts_with("other\t147\t"));
            assert!(selected[3].starts_with("winner\t99\t"));
        } else if operation == "markdup" {
            assert!(selected[4].starts_with("loser\t1379\t"));
            assert!(selected[4].contains("MI:Z:1"));
        }
    }
}

#[test]
fn oversized_molecular_partition_aborts_before_replacing_output() {
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("preserve.sam");
    fs::write(&output, "previous contents").unwrap();
    let mut input = HEADER.to_owned();
    use std::fmt::Write as _;
    for index in 0..16 {
        writeln!(
            input,
            "r{index}\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA"
        )
        .unwrap();
    }
    let result = run(
        temp.path(),
        &input,
        &output,
        &["dedup", "--partitions", "128", "--max-records", "3"],
    );
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("molecular-context partition"));
    assert_eq!(fs::read_to_string(&output).unwrap(), "previous contents");
}

#[test]
fn missing_primary_mate_is_rejected_when_partitioned() {
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("preserve.sam");
    let input = format!("{HEADER}lost\t99\tchr1\t1\t60\t1M\t=\t4\t4\tA\tI\tRX:Z:AAA\tRG:Z:r1\n");
    let result = run(
        temp.path(),
        &input,
        &output,
        &["dedup", "--paired", "--partitions", "4"],
    );
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("missing primary mate for lost"));
    assert!(!output.exists());
}

#[test]
fn disk_percentile_propagates_filters_without_dropping_unrelated_records() {
    let temp = tempfile::tempdir().unwrap();
    let baseline = temp.path().join("baseline.sam");
    let external = temp.path().join("external.sam");
    let mut input = HEADER.to_owned();
    use std::fmt::Write as _;
    for (umi, count) in [("AAA", 100), ("AAC", 100), ("ACC", 1)] {
        for index in 0..count {
            writeln!(
                input,
                "{umi}-{index}\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:{umi}"
            )
            .unwrap();
        }
    }
    input.push_str("ACC-0\t256\tchr1\t5\t60\t1M\t*\t0\t0\tA\tI\n");
    input.push_str("unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n");

    success(run(
        temp.path(),
        &input,
        &baseline,
        &["dedup", "--method", "percentile"],
    ));
    success(run(
        temp.path(),
        &input,
        &external,
        &["dedup", "--method", "percentile", "--partitions", "29"],
    ));
    let selected = rows(&external);
    assert_eq!(
        normalize_families(&rows(&baseline)),
        normalize_families(&selected)
    );
    assert_eq!(selected.len(), 3);
    assert!(selected[0].starts_with("AAA-0\t0\t"));
    assert!(selected[1].starts_with("AAC-0\t0\t"));
    assert!(selected[2].starts_with("unmapped\t4\t"));
}

#[test]
fn parallel_workers_preserve_family_assignments_and_record_order() {
    use std::{
        fs,
        io::Write,
        process::{Command, Stdio},
    };

    let temp = tempfile::tempdir().unwrap();
    let mut sam = String::from("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n");
    for locus in 1..=40 {
        for (index, umi) in ["AAA", "AAA", "AAC", "CCC"].iter().enumerate() {
            use std::fmt::Write as _;
            writeln!(
                sam,
                "r{locus}.{index}\t0\tchr1\t{locus}\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:{umi}"
            )
            .unwrap();
        }
    }
    let run = |threads: &str, partitioned| {
        let path = temp
            .path()
            .join(format!("threads-{threads}-{partitioned}.sam"));
        let mut command = Command::new(env!("CARGO_BIN_EXE_kira-umi"));
        command
            .args(["group", "--threads", threads, "--stdout"])
            .arg(&path);
        if partitioned {
            command.args(["--partitions", "4"]);
        }
        let mut child = command
            .stdin(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        child
            .stdin
            .take()
            .unwrap()
            .write_all(sam.as_bytes())
            .unwrap();
        let result = child.wait_with_output().unwrap();
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        fs::read(path).unwrap()
    };
    assert_eq!(run("1", false), run("4", false));
    assert_eq!(run("1", true), run("4", true));
}

#[test]
fn adaptive_spill_preserves_families_under_name_skew_and_deep_coverage() {
    use std::fmt::Write as _;
    let temp = tempfile::tempdir().unwrap();
    let mut input = HEADER.to_owned();
    for i in 0..96 {
        let position = if i < 64 { 10 } else { 100 + i };
        let umi = if i < 56 { "AAA" } else { "AAC" };
        let quality = if i == 33 { 'I' } else { '5' };
        writeln!(
            input,
            "r{i}\t99\tchr1\t{position}\t60\t1M\t=\t500\t{}\tA\t{quality}\tRX:Z:{umi}\tRG:Z:r1",
            501 - position
        )
        .unwrap();
    }
    for i in (0..96).rev() {
        let position = if i < 64 { 10 } else { 100 + i };
        let umi = if i < 56 { "AAA" } else { "AAC" };
        writeln!(
            input,
            "r{i}\t147\tchr1\t500\t60\t1M\t=\t{position}\t{}\tT\t5\tRX:Z:{umi}\tRG:Z:r1",
            position - 501
        )
        .unwrap();
    }
    input.push_str("r33\t355\tchr1\t50\t60\t1M\t=\t500\t451\tA\t5\tRG:Z:r1\n");
    for command in ["group", "markdup", "dedup"] {
        let expected = temp.path().join("expected.sam");
        let adaptive = temp.path().join("adaptive.sam");
        let automatic = temp.path().join("automatic.sam");
        success(run(temp.path(), &input, &expected, &[command, "--paired"]));
        success(run(
            temp.path(),
            &input,
            &adaptive,
            &[
                command,
                "--paired",
                "--partitions",
                "2",
                "--memory-budget",
                "4096",
            ],
        ));
        success(run(
            temp.path(),
            &input,
            &automatic,
            &[command, "--paired", "--memory-budget", "8192"],
        ));
        assert_eq!(
            normalize_families(&rows(&expected)),
            normalize_families(&rows(&adaptive))
        );
        assert_eq!(rows(&adaptive), rows(&automatic));
        if command == "dedup" {
            let saved = rows(&adaptive);
            assert_eq!(saved.len(), 67);
            assert!(saved[0].starts_with("r33\t99\t"));
            assert!(saved.last().unwrap().starts_with("r33\t355\t"));
        }
    }
}

#[test]
fn stream_sorted_matches_in_memory_and_rejects_repeated_contexts() {
    use std::fmt::Write as _;
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("streamed.sam");
    let expected = temp.path().join("expected.sam");
    let mut input = HEADER.to_owned();
    for i in 1..=24 {
        // A clipped read shares the same unclipped key as its untrimmed sibling.
        writeln!(
            input,
            "a{i}\t0\tchr1\t{i}\t60\t2M\t*\t0\t0\tAA\tII\tRX:Z:AAA\tRG:Z:r1"
        )
        .unwrap();
        if i == 4 {
            input.push_str("u\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n");
        }
        writeln!(
            input,
            "b{i}\t0\tchr1\t{}\t60\t1S1M\t*\t0\t0\tAA\t55\tRX:Z:AAC\tRG:Z:r1",
            i + 1
        )
        .unwrap();
    }
    for command in ["group", "markdup", "dedup"] {
        success(run(temp.path(), &input, &expected, &[command]));
        success(run(
            temp.path(),
            &input,
            &output,
            &[command, "--stream-sorted", "--max-records", "3"],
        ));
        assert_eq!(rows(&output), rows(&expected));
    }
    let before = fs::read_to_string(&output).unwrap();
    input.push_str("repeat\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tRG:Z:r1\n");
    let failure = run(temp.path(), &input, &output, &["group", "--stream-sorted"]);
    assert!(!failure.status.success());
    assert!(String::from_utf8_lossy(&failure.stderr).contains("not sorted by molecular context"));
    assert_eq!(fs::read_to_string(output).unwrap(), before);
}

#[test]
fn adaptive_budget_rejects_unsplittable_name_group() {
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("output.sam");
    let input = format!(
        "{HEADER}{}",
        concat!(
            "paired\t99\tchr1\t10\t60\t1M\t=\t20\t11\tA\tI\tRX:Z:AAA\tRG:Z:r1\n",
            "paired\t147\tchr1\t20\t60\t1M\t=\t10\t-11\tT\tI\tRX:Z:AAA\tRG:Z:r1\n",
        )
    );
    let failed = run(
        temp.path(),
        &input,
        &output,
        &["group", "--paired", "--memory-budget", "1024"],
    );
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("one read-name group exceeds"));
    assert!(!output.exists());
}
