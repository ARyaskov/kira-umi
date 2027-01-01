#![cfg(feature = "cli")]

use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

// Two complete PBMC 1k v3 STAR hit sets. The first has a gene only on
// its secondary alignment. The second has a gene only on its primary.
// GX from STARsolo supplies the expected answer and is omitted from SAM.
const GTF: &str = concat!(
    "21\t.\texon\t44222991\t44229044\t.\t-\t.\tgene_id \"ENSG00000160223\"; transcript_id \"ENST00000407780\";\n",
    "21\t.\texon\t44251127\t44251520\t.\t+\t.\tgene_id \"ENSG00000232010\"; transcript_id \"ENST00000442785\";\n",
);
const READS: [&str; 4] = [
    "b\t272\t21\t5012058\t3\t91M\t*\t0\t0\t*\t*\tNH:i:2\tHI:i:2\tCB:Z:TAGTGCACAGAGGAAA\tUR:Z:GGTAATTCATCT\n",
    "a\t0\t21\t5038703\t3\t91M\t*\t0\t0\t*\t*\tNH:i:2\tHI:i:1\tCB:Z:TTGTTCACACTTGTGA\tUR:Z:ATATCACTTTCA\n",
    "a\t272\t21\t44224868\t3\t91M\t*\t0\t0\t*\t*\tNH:i:2\tHI:i:2\tCB:Z:TTGTTCACACTTGTGA\tUR:Z:ATATCACTTTCA\n",
    "b\t0\t21\t44251349\t3\t91M\t*\t0\t0\t*\t*\tNH:i:2\tHI:i:1\tCB:Z:TAGTGCACAGAGGAAA\tUR:Z:GGTAATTCATCT\n",
];
fn run(d: &Path, reads: &str, gtf: &str, extra: &[&str]) -> Output {
    fs::write(
        d.join("reads.sam"),
        format!("@SQ\tSN:21\tLN:46709983\n{reads}"),
    )
    .unwrap();
    fs::write(d.join("features.gtf"), gtf).unwrap();
    Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .current_dir(d)
        .args([
            "count",
            "--stdin",
            "reads.sam",
            "--annotation",
            "features.gtf",
            "--per-cell",
            "--strandedness",
            "forward",
            "--umi-tag",
            "UR",
            "--mapping-profile",
            "star",
            "--ambiguous",
            "skip",
        ])
        .args(extra)
        .output()
        .unwrap()
}
fn rows(r: Output) -> Vec<String> {
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    String::from_utf8(r.stdout)
        .unwrap()
        .lines()
        .skip(1)
        .map(str::to_owned)
        .collect()
}
#[test]
fn pbmc_recovers_a_secondary_only_gene_and_counts_each_read_once() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let expected = [
        "*\t*\tTAGTGCACAGAGGAAA\tENSG00000232010\t1\t1\t1",
        "*\t*\tTTGTTCACACTTGTGA\tENSG00000160223\t1\t1\t1",
    ];
    let input = READS.concat();
    assert!(rows(run(d, &input, GTF, &["--multimappers", "exclude"])).is_empty());
    assert_eq!(rows(run(d, &input, GTF, &[])), expected[..1]);
    assert_eq!(
        rows(run(
            d,
            &input,
            GTF,
            &["--resolve-gene-hits", "--qc-json", "qc.json"]
        )),
        expected
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(d.join("qc.json")).unwrap()).unwrap();
    assert_eq!(report["input_reads"], 2);
    assert_eq!(report["families"]["observed_support"], 2);
    assert_eq!(report["exclusions"]["ambiguous_feature"], 0);
    let mut reversed = READS;
    reversed.reverse();
    assert_eq!(
        rows(run(
            d,
            &reversed.concat(),
            GTF,
            &[
                "--count-profile",
                "cellranger",
                "--resolve-gene-hits",
                "--threads",
                "2",
                "--max-entries",
                "1",
                "--memory-budget",
                "2048"
            ]
        )),
        expected
    );
}

#[test]
fn consensus_is_per_read_and_ambiguity_dominates_any_unique_hit() {
    let dir = tempfile::tempdir().unwrap();
    let args = ["--resolve-gene-hits"];
    let pair = READS[1..3].concat();
    let exon = "21\t.\texon\t5038700\t5038870\t.\t+\t.\tgene_id \"ENSG00000160223\"; transcript_id \"additional\";\n";
    let same = format!("{GTF}{exon}");
    assert_eq!(
        rows(run(dir.path(), &pair, &same, &args)),
        ["*\t*\tTTGTTCACACTTGTGA\tENSG00000160223\t1\t1\t1"]
    );
    let other = exon
        .replace("ENSG00000160223", "other")
        .replace("additional", "other_tx");
    for gtf in [format!("{GTF}{other}"), format!("{same}{other}")] {
        assert!(rows(run(dir.path(), &pair, &gtf, &args)).is_empty());
    }
    let low = run(
        dir.path(),
        &pair,
        GTF,
        &["--resolve-gene-hits", "--mapping-quality", "4"],
    );
    assert!(rows(low).is_empty());
    let xf = pair.replace("HI:i:1", "HI:i:1\txf:i:3");
    assert!(
        rows(run(
            dir.path(),
            &xf,
            GTF,
            &[
                "--resolve-gene-hits",
                "--count-profile",
                "cellranger",
                "--qc-json",
                "qc.json"
            ]
        ))
        .is_empty()
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(dir.path().join("qc.json")).unwrap()).unwrap();
    assert_eq!(report["exclusions"]["xf"], 1);
    assert_eq!(report["exclusions"]["ambiguous_feature"], 0);
}

#[test]
fn invalid_or_partial_groups_fail_before_publishing_counts() {
    let dir = tempfile::tempdir().unwrap();
    let pair = READS[1..3].concat();
    let single = READS[1].replace("NH:i:2", "NH:i:1");
    for (input, reason) in [
        (READS[1].to_owned(), "incomplete"),
        (pair.replace("HI:i:2", "HI:i:1"), "duplicate"),
        (pair.replace("\tHI:i:2", ""), "missing HI"),
        (pair.replace("\tNH:i:2", ""), "missing NH"),
        (pair.replacen("NH:i:2", "NH:i:3", 1), "inconsistent NH"),
        (
            pair.replacen("ATATCACTTTCA", "ATATCACTTTCC", 1),
            "inconsistent NH",
        ),
        (
            pair.replacen("TTGTTCACACTTGTGA", "different", 1),
            "inconsistent NH",
        ),
        (format!("{pair}{single}"), "multiple primary"),
        (format!("{pair}{}", READS[2]), "duplicate"),
        (single.repeat(2), "multiple primary"),
    ] {
        let out = dir.path().join("counts.tsv");
        fs::write(&out, "prior").unwrap();
        let r = run(
            dir.path(),
            &input,
            GTF,
            &["--resolve-gene-hits", "--stdout", "counts.tsv"],
        );
        assert!(
            !r.status.success() && String::from_utf8_lossy(&r.stderr).contains(reason),
            "{r:?}"
        );
        assert_eq!(fs::read_to_string(out).unwrap(), "prior");
    }
    for extra in [
        ["--max-gene-hit-records", "1"],
        ["--multimappers", "exclude"],
        ["--hit-index", "1"],
        ["--annotation-policy", "overlap"],
    ] {
        let r = run(
            dir.path(),
            &pair,
            GTF,
            &["--resolve-gene-hits", extra[0], extra[1]],
        );
        assert!(!r.status.success());
    }
}

#[test]
fn repeated_names_in_distinct_read_groups_are_independent() {
    let dir = tempfile::tempdir().unwrap();
    let mut sam = String::from("@RG\tID:first\tSM:s1\tLB:l\n@RG\tID:second\tSM:s2\tLB:l\n");
    for rg in ["first", "second"] {
        for line in &READS[1..3] {
            sam.push_str(&format!("{}\tRG:Z:{rg}\n", line.trim_end()));
        }
    }
    let output = rows(run(dir.path(), &sam, GTF, &["--resolve-gene-hits"]));
    assert_eq!(output.len(), 2);
    assert!(output[0].starts_with("s1\t"));
    assert!(output[1].starts_with("s2\t"));
}
