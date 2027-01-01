#![cfg(feature = "cli")]

use std::{collections::BTreeMap, fs, process::Command};

#[test]
fn duplex_group_preserves_segment_boundaries_and_separates_original_strands() {
    let scratch = tempfile::tempdir().unwrap();
    let input = scratch.path().join("duplex.sam");
    let output = scratch.path().join("grouped.sam");
    let mut sam = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n".to_owned();
    use std::fmt::Write;
    for (name, umi, reverse, end) in [
        ("one", "AAA-TT", false, 20),
        ("two", "TT-AAA", true, 20),
        ("three", "AA-ATT", false, 20),
        ("four", "AAA-TT", false, 21),
        ("five", "AAT-TT", false, 20),
    ] {
        let (left_flag, right_flag) = if reverse { (163, 83) } else { (99, 147) };
        writeln!(
            sam,
            "{name}\t{left_flag}\tchr1\t10\t60\t1M\t=\t{end}\t0\tA\tI\tRX:Z:{umi}"
        )
        .unwrap();
        writeln!(
            sam,
            "{name}\t{right_flag}\tchr1\t{end}\t60\t1M\t=\t10\t0\tA\tI\tRX:Z:{umi}"
        )
        .unwrap();
    }
    fs::write(&input, sam).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .arg("duplex-group")
        .arg("--stdin")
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
    let mut labels = BTreeMap::new();
    for row in sam.lines().filter(|row| !row.starts_with('@')) {
        let name = row.split('\t').next().unwrap();
        let mi = row
            .split('\t')
            .find_map(|field| field.strip_prefix("MI:Z:"))
            .unwrap();
        if let Some(previous) = labels.insert(name, mi) {
            assert_eq!(mi, previous);
        }
    }
    let shared = labels["one"].strip_suffix("/A").unwrap();
    assert_eq!(labels["two"].strip_suffix("/B"), Some(shared));
    assert_eq!(labels["five"], labels["one"]);
    assert_ne!(labels["three"], labels["one"]);
    assert_ne!(labels["four"], labels["one"]);
}
