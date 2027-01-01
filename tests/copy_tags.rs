#![cfg(feature = "cli")]

use std::{
    fs,
    io::Write,
    process::{Command, Stdio},
};

fn copy_umi(args: &[&str], records: &str) -> String {
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("copied.sam");
    let mut child = Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .arg("copy-umi")
        .arg("--stdout")
        .arg(&output)
        .args(args)
        .stdin(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut input = child.stdin.take().unwrap();
    write!(
        input,
        "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n@PG\tID:kira-umi.copy-umi\tPN:previous\n{records}"
    )
    .unwrap();
    drop(input);
    let status = child.wait_with_output().unwrap();
    assert!(
        status.status.success(),
        "{}",
        String::from_utf8_lossy(&status.stderr)
    );
    fs::read_to_string(output).unwrap()
}

fn tags<'a>(output: &'a str, name: &str) -> Vec<&'a str> {
    output
        .lines()
        .find_map(|line| {
            let mut fields = line.split('\t');
            (fields.next() == Some(name)).then(|| fields.skip(10).collect())
        })
        .unwrap_or_else(|| panic!("missing SAM record {name}"))
}

#[test]
fn replacing_rx_drops_qx_and_mi_and_keeps_the_raw_umi_pair() {
    let output = copy_umi(
        &["--overwrite"],
        "read_ACGT\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tQX:Z:III\tMI:Z:family\tOX:Z:AGG\tBZ:Z:HHH\n",
    );
    let record = tags(&output, "read_ACGT");
    assert_eq!(record.len(), 3);
    for expected in ["RX:Z:ACGT", "OX:Z:AGG", "BZ:Z:HHH"] {
        assert!(record.contains(&expected), "{record:?}");
    }
}

#[test]
fn replacing_ox_drops_bz_even_at_the_same_length_and_records_provenance() {
    let output = copy_umi(
        &["--umi-tag", "OX", "--umi-separator", ":", "--overwrite"],
        "read:ACGT\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tOX:Z:AAAA\tBZ:Z:IIII\tMI:Z:family\tRX:Z:ACGA\tQX:Z:HHHH\n",
    );
    let record = tags(&output, "read:ACGT");
    assert_eq!(record.len(), 3);
    for expected in ["OX:Z:ACGT", "RX:Z:ACGA", "QX:Z:HHHH"] {
        assert!(record.contains(&expected), "{record:?}");
    }
    let program = output
        .lines()
        .find(|line| line.starts_with("@PG\tID:kira-umi.copy-umi-1\t"))
        .unwrap();
    let fields = program.split('\t').collect::<Vec<_>>();
    assert!(fields.contains(&"PN:kira-umi"));
    assert!(fields.contains(&concat!("VN:", env!("CARGO_PKG_VERSION"))));
    assert!(fields.contains(&"PP:kira-umi.copy-umi"));
    let command_line = fields
        .iter()
        .find_map(|field| field.strip_prefix("CL:"))
        .unwrap();
    for argument in [
        "copy-umi",
        "--umi-tag",
        "OX",
        "--umi-separator",
        ":",
        "--overwrite",
    ] {
        assert!(
            command_line
                .split_whitespace()
                .any(|field| field == format!("{argument:?}")),
            "{command_line}"
        );
    }
}

#[test]
fn inserting_umi_drops_orphan_qualities_and_a_matching_umi_keeps_its_tags() {
    let output = copy_umi(
        &[],
        concat!(
            "missing_ACGT\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tQX:Z:IIII\tMI:Z:original\n",
            "matching_ACGT\t0\tchr1\t11\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:ACGT\tQX:Z:HHHH\tMI:Z:unchanged\n",
        ),
    );
    let mut inserted = tags(&output, "missing_ACGT");
    inserted.sort_unstable();
    assert_eq!(inserted, ["MI:Z:original", "RX:Z:ACGT"]);
    let mut unchanged = tags(&output, "matching_ACGT");
    unchanged.sort_unstable();
    assert_eq!(unchanged, ["MI:Z:unchanged", "QX:Z:HHHH", "RX:Z:ACGT"]);
}
