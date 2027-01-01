use std::{
    fs,
    process::{Command, Output},
};

fn run(rows: &[(&str, &str, &str, u32)], args: &[&str]) -> Output {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("in.sam");
    let mut sam = String::from("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n");
    for (i, (cell, gene, tags, xf)) in rows.iter().enumerate() {
        sam.push_str(&format!("r{i}\t0\tchr1\t1\t255\t1M\t*\t0\t0\tA\tI\tCB:Z:{cell}\tGX:Z:{gene}\t{tags}\txf:i:{xf}\n"));
    }
    fs::write(&path, sam).unwrap();
    Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .args(["count", "--stdin"])
        .arg(path)
        .args(args)
        .output()
        .unwrap()
}
fn data(output: Output) -> String {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout)
        .unwrap()
        .lines()
        .skip(1)
        .collect::<Vec<_>>()
        .join("\n")
}
#[test]
fn corrected_umis_are_never_recursively_corrected_and_xf_is_respected() {
    let rows = [
        ("a", "g", "UB:Z:AAA", 9),
        ("a", "g", "UB:Z:AAC", 1),
        ("a", "g", "UB:Z:AAA", 1),
        ("a", "g", "UB:Z:ACA", 3),
        ("a", "g", "UB:Z:TCA", 5),
        ("a", "g", "UB:Z:TCT", 33),
        ("a", "g", "UB:Z:GCA", 8),
    ];
    assert_eq!(
        data(run(&rows, &["--count-profile", "cellranger"])),
        "*\t*\ta\tg\t2\t3\t3"
    );
    assert_eq!(
        data(run(
            &rows,
            &["--count-profile", "cellranger", "--xf-representatives"]
        )),
        "*\t*\ta\tg\t1\t1\t1"
    );
    assert_eq!(
        data(run(&rows[..3], &["--umi-tag", "UB"])),
        "*\t*\t\tg\t2\t3\t3"
    );
    assert!(
        !run(&rows, &["--umi-tag", "UB", "--method", "directional"])
            .status
            .success()
    );
}
#[test]
fn resolve_after_raw_correction_and_drop_cross_gene_ties_per_cell() {
    let rows = [
        ("a", "x", "UR:Z:AAA", 1),
        ("a", "x", "UR:Z:AAC\tUY:Z:III", 1),
        ("a", "x", "UR:Z:AAA", 1),
        ("a", "y", "UR:Z:AAA", 1),
        ("a", "y", "UR:Z:AAA", 1),
        ("a", "y", "UR:Z:TTT", 1),
        ("a", "z", "UR:Z:TTT", 1),
        ("b", "y", "UR:Z:AAA", 1),
        ("b", "y", "UR:Z:AAT", 1),
    ];
    let args = ["--count-profile", "cellranger", "--umi-tag", "UR"];
    assert_eq!(
        data(run(&rows, &args)),
        "*\t*\ta\tx\t1\t3\t3\n*\t*\ta\ty\t0\t3\t0\n*\t*\ta\tz\t0\t1\t0\n*\t*\tb\ty\t2\t2\t2"
    );
    assert!(
        !run(&[("a", "x", "UR:Z:AAA\tUY:Z:II", 1)], &args)
            .status
            .success()
    );
    assert!(
        !run(&rows, &["--count-profile", "cellranger"])
            .status
            .success()
    );
}
