#![cfg(feature = "cli")]

use std::{fs, process::Command};
#[test]
fn multi_level_runs_preserve_counts_order_and_direct_mex() {
    let root = tempfile::tempdir().unwrap();
    let path = root.path().join("records.sam");
    let scratch = root.path().join("scratch");
    fs::create_dir(&scratch).unwrap();
    let mut sam = String::from("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n");
    for i in 0..60 {
        let cell = 5 - i % 6;
        let (gene, umi) = match i / 6 {
            0..=4 => ("b", "AAA"),
            5 => ("b", "AAC"),
            _ => ("a", "AAA"),
        };
        sam.push_str(&format!(
            "r{i}\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\tCB:Z:c{cell}\tGX:Z:{gene}\tRX:Z:{umi}\n"
        ));
    }
    fs::write(&path, sam).unwrap();
    let run = |profile: &str, args: &[&str]| {
        let result = Command::new(env!("CARGO_BIN_EXE_kira-umi"))
            .args(["count", "--stdin"])
            .arg(&path)
            .args(["--per-cell", "--count-profile", profile, "--umi-tag", "RX"])
            .args(args)
            .output()
            .unwrap();
        assert_eq!(fs::read_dir(&scratch).unwrap().count(), 0);
        result
    };
    let spill = [
        "--memory-budget",
        "4096",
        "--temp-dir",
        scratch.to_str().unwrap(),
        "--max-entries",
        "1",
        "--threads",
        "3",
    ];
    for profile in ["native", "cellranger"] {
        let plain = run(profile, &[]);
        let disk = run(profile, &spill);
        assert!(plain.status.success());
        assert!(
            disk.status.success(),
            "{}",
            String::from_utf8_lossy(&disk.stderr)
        );
        assert_eq!(plain.stdout, disk.stdout);
        let data = String::from_utf8(plain.stdout).unwrap();
        assert!(data.contains("*\t*\tc5\tb\t1\t6\t6"));
        assert_eq!(
            data.contains("*\t*\tc0\ta\t0\t4\t0"),
            profile == "cellranger"
        );
        let budget = run(
            profile,
            &[
                "--memory-budget",
                "1024",
                "--temp-dir",
                scratch.to_str().unwrap(),
            ],
        );
        assert!(
            budget.status.success(),
            "{}",
            String::from_utf8_lossy(&budget.stderr)
        );
        assert_eq!(budget.stdout, disk.stdout);
    }
    let mex = root.path().join("mex");
    let direct = run(
        "cellranger",
        &[
            &spill[..],
            &[
                "--matrix-dir",
                mex.to_str().unwrap(),
                "--gzip",
                "--feature-type",
                "Gene Expression",
            ],
        ]
        .concat(),
    );
    assert!(
        direct.status.success(),
        "{}",
        String::from_utf8_lossy(&direct.stderr)
    );
    assert!(direct.stdout.is_empty());
    let input = kira_scio::Reader::new(&mex).read_typed::<u64>().unwrap();
    assert_eq!(input.metadata.gene_ids, ["a", "b"]);
    assert_eq!(input.matrix.row_idx(), [1; 6]);
    assert_eq!(input.matrix.values(), [1; 6]);
    let out = root.path().join("old.tsv");
    fs::write(&out, "preserve").unwrap();
    let failed = run(
        "native",
        &[
            &spill[..],
            &["--max-group-umis", "1", "--stdout", out.to_str().unwrap()],
        ]
        .concat(),
    );
    assert!(!failed.status.success());
    assert!(String::from_utf8_lossy(&failed.stderr).contains("distinct UMI cap"));
    assert_eq!(fs::read_to_string(out).unwrap(), "preserve");
}
