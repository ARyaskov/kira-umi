#![cfg(feature = "cli")]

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
        "*\t*\ta\tx\t1\t3\t3\n*\t*\ta\ty\t0\t3\t0\n*\t*\ta\tz\t0\t1\t0\n*\t*\tb\ty\t1\t2\t2"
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

// CB, GX, UB and xf projected from the six eligible reads in the four
// discordant entries of the 10x Genomics PBMC 1k v3 chromosome 21 BAM.
// The published filtered matrix has one molecule in each named entry.
#[test]
fn pbmc_corrected_ub_is_final_within_each_assigned_gene() {
    let rows = [
        (
            "TAGATCGTCACAACCA",
            "ENSG00000280433",
            "UB:Z:ACCATTTACACT",
            25,
        ),
        (
            "TAGATCGTCACAACCA",
            "ENSG00000280433",
            "UB:Z:ACCATTTACACT",
            17,
        ),
        (
            "TAGATCGTCACAACCA",
            "ENSG00000160218",
            "UB:Z:ACCATTTACACT",
            25,
        ),
        (
            "TAGATCGTCACAACCA",
            "ENSG00000160218",
            "UB:Z:ACCATTTACACT",
            17,
        ),
        (
            "CAGATTGAGAACGTGC",
            "ENSG00000182871",
            "UB:Z:GTTACTATTCGC",
            25,
        ),
        (
            "CAGATTGAGAACGTGC",
            "ENSG00000173638",
            "UB:Z:GTTACTATTCGC",
            25,
        ),
    ];
    let args = ["--count-profile", "cellranger"];
    let expected = concat!(
        "*\t*\tCAGATTGAGAACGTGC\tENSG00000173638\t1\t1\t1\n",
        "*\t*\tCAGATTGAGAACGTGC\tENSG00000182871\t1\t1\t1\n",
        "*\t*\tTAGATCGTCACAACCA\tENSG00000160218\t1\t2\t2\n",
        "*\t*\tTAGATCGTCACAACCA\tENSG00000280433\t1\t2\t2",
    );
    assert_eq!(data(run(&rows, &args)), expected);
    let tmp = tempfile::tempdir().unwrap();
    let qc = tmp.path().join("qc.json");
    let mut spill = args.to_vec();
    spill.extend([
        "--threads",
        "2",
        "--memory-budget",
        "1024",
        "--max-entries",
        "1",
        "--qc-json",
        qc.to_str().unwrap(),
    ]);
    assert_eq!(data(run(&rows, &spill)), expected);
    let report: serde_json::Value = serde_json::from_slice(&fs::read(qc).unwrap()).unwrap();
    assert_eq!(
        report["families"]["size_histogram"],
        serde_json::json!({"1":2,"2":2})
    );
    assert_eq!(report["exclusions"]["family_filter_support"], 0);
    let mut representatives = args.to_vec();
    representatives.push("--xf-representatives");
    assert_eq!(
        data(run(&rows, &representatives)),
        expected.replace("\t2\t2", "\t1\t1")
    );
    // Removing one supporting read must not eliminate the lower-support gene.
    assert_eq!(
        data(run(&rows[..3], &args)),
        concat!(
            "*\t*\tTAGATCGTCACAACCA\tENSG00000160218\t1\t1\t1\n",
            "*\t*\tTAGATCGTCACAACCA\tENSG00000280433\t1\t2\t2",
        )
    );
}

// Raw observations and expected UB labels from PBMC 1k v3, chromosome 21.
// Only the input fields are supplied to the CLI, never the corrected tags.
#[test]
fn pbmc_equal_support_and_one_step_corrections_match_the_read_labels() {
    let mut rows = [
        (
            "GAGGCAAAGTCACGAG",
            "ENSG00000275895",
            "UR:Z:GTAAAAGGACAA",
            25,
        ),
        (
            "GAGGCAAAGTCACGAG",
            "ENSG00000275895",
            "UR:Z:GTACAAGGACAA",
            17,
        ),
        (
            "TTACAGGGTGATTCTG",
            "ENSG00000142168",
            "UR:Z:TAGTAAAGCCTT",
            25,
        ),
        (
            "TTACAGGGTGATTCTG",
            "ENSG00000142168",
            "UR:Z:TCGTAAAGCCTT",
            25,
        ),
        (
            "TTACAGGGTGATTCTG",
            "ENSG00000142168",
            "UR:Z:TCGTCAAGCCTT",
            17,
        ),
    ];
    let tmp = tempfile::tempdir().unwrap();
    let audit = tmp.path().join("audit.tsv");
    for extra in [
        &[][..],
        &[
            "--threads",
            "2",
            "--memory-budget",
            "2048",
            "--max-entries",
            "1",
        ],
    ] {
        let mut args = vec![
            "--count-profile",
            "cellranger",
            "--umi-tag",
            "UR",
            "--umi-audit",
            audit.to_str().unwrap(),
        ];
        args.extend(extra);
        assert_eq!(
            data(run(&rows, &args)),
            concat!(
                "*\t*\tGAGGCAAAGTCACGAG\tENSG00000275895\t1\t2\t2\n",
                "*\t*\tTTACAGGGTGATTCTG\tENSG00000142168\t2\t3\t3"
            )
        );
        let labels = fs::read_to_string(&audit).unwrap();
        let pairs: Vec<_> = labels
            .lines()
            .skip(1)
            .map(|l| l.split('\t').skip(4).collect::<Vec<_>>())
            .collect();
        assert_eq!(
            pairs,
            [
                ["GTAAAAGGACAA", "GTACAAGGACAA", "1"],
                ["GTACAAGGACAA", "GTACAAGGACAA", "1"],
                ["TAGTAAAGCCTT", "TCGTAAAGCCTT", "1"],
                ["TCGTAAAGCCTT", "TCGTCAAGCCTT", "1"],
                ["TCGTCAAGCCTT", "TCGTCAAGCCTT", "1"],
            ]
        );
        rows.reverse();
    }
}
