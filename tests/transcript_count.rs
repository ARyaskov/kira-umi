#![cfg(feature = "cli")]

use std::{
    fs,
    process::{Command, Output},
};

fn count(gtf: &str, reads: &str, args: &[&str]) -> Output {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("genes.gtf");
    fs::write(&path, gtf).unwrap();
    let input = tmp.path().join("reads.sam");
    fs::write(
        &input,
        format!("@SQ\tSN:2\tLN:242193529\n@SQ\tSN:21\tLN:46709983\n{reads}"),
    )
    .unwrap();
    Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .arg("count")
        .arg("--stdin")
        .arg(input)
        .arg("--annotation")
        .arg(path)
        .args([
            "--per-cell",
            "--umi-tag",
            "UR",
            "--strandedness",
            "forward",
            "--ambiguous",
            "skip",
            "--multimappers",
            "exclude",
            "--mapping-profile",
            "star",
        ])
        .args(args)
        .output()
        .unwrap()
}

fn rows(output: Output) -> Vec<String> {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout)
        .unwrap()
        .lines()
        .skip(1)
        .map(str::to_owned)
        .collect()
}

// Real PBMC 1k v3 primary alignments. The GTF retains overlapping Ensembl
// 93 exons. Expected assignments come from STARsolo 2.7.11b Gene GX tags.
const EXONS: &str = concat!(
    "21\t.\texon\t8761276\t8761335\t.\t+\t.\tgene_id \"ENSG00000279579\"; transcript_id \"ENST00000623794\";\n",
    "21\t.\texon\t8759077\t8759861\t.\t+\t.\tgene_id \"ENSG00000279579\"; transcript_id \"ENST00000623794\";\n",
    "21\t.\texon\t8761276\t8761335\t.\t+\t.\tgene_id \"ENSG00000279579\"; transcript_id \"ENST00000624813\";\n",
    "21\t.\texon\t9368466\t9368775\t.\t+\t.\tgene_id \"ENSG00000278932\"; transcript_id \"ENST00000622961\";\n",
    "21\t.\texon\t14818843\t14824415\t.\t-\t.\tgene_id \"ENSG00000235609\"; transcript_id \"ENST00000432230\";\n",
    "21\t.\texon\t14823118\t14823309\t.\t-\t.\tgene_id \"ENSG00000281903\"; transcript_id \"ENST00000630354\";\n",
);
const READS: &str = concat!(
    "splice\t0\t21\t8759823\t255\t39M1414N52M\t*\t0\t0\t*\t*\tNH:i:1\tCB:Z:CTGCAGGAGCCATTGT\tUR:Z:TCCGACTGTTTG\n",
    "partial\t0\t21\t9368380\t255\t91M\t*\t0\t0\t*\t*\tNH:i:1\tCB:Z:ACCTGAACATGAGAAT\tUR:Z:TTCCTTTTATCT\n",
    "reverse\t16\t21\t14823067\t255\t91M\t*\t0\t0\t*\t*\tNH:i:1\tCB:Z:GCTTCACCAACACGAG\tUR:Z:CATAAATCTGGA\n",
);
#[test]
fn pbmc_requires_a_compatible_transcript_before_gene_disambiguation() {
    assert_eq!(
        rows(count(EXONS, READS, &[])),
        [
            "*\t*\tCTGCAGGAGCCATTGT\tENSG00000279579\t1\t1\t1",
            "*\t*\tGCTTCACCAACACGAG\tENSG00000235609\t1\t1\t1",
        ]
    );
    assert_eq!(
        rows(count(EXONS, READS, &["--annotation-policy", "overlap"])),
        [
            "*\t*\tACCTGAACATGAGAAT\tENSG00000278932\t1\t1\t1",
            "*\t*\tCTGCAGGAGCCATTGT\tENSG00000279579\t1\t1\t1",
        ]
    );
}

#[test]
fn spliced_blocks_must_follow_one_transcript_and_exact_junctions() {
    let read = READS.lines().next().unwrap().to_owned() + "\n";
    let args = ["--annotation-policy", "transcript"];
    for cigar in ["38M1415N53M", "39M1415N51M", "39M1414D52M"] {
        assert!(
            rows(count(EXONS, &read.replace("39M1414N52M", cigar), &args)).is_empty(),
            "{cigar}"
        );
    }
    let mixed = EXONS.replacen("ENST00000623794", "different", 1);
    assert!(rows(count(&mixed, &read, &args)).is_empty());
    let skipped = format!(
        "{EXONS}21\t.\texon\t8760000\t8760100\t.\t+\t.\tgene_id \"ENSG00000279579\"; transcript_id \"ENST00000623794\";\n"
    );
    assert!(rows(count(&skipped, &read, &args)).is_empty());
    let indels = read.replace("39M1414N52M", "3S12=1I6X1D20M1414N52M");
    let expected = ["*\t*\tCTGCAGGAGCCATTGT\tENSG00000279579\t1\t1\t1"];
    let other = EXONS
        .lines()
        .take(2)
        .map(|line| line.replace("ENST00000623794", "other") + "\n")
        .collect::<String>();
    assert_eq!(
        rows(count(&format!("{EXONS}{other}"), &indels, &args)),
        expected
    );
    let other_gene = other.replace("ENSG00000279579", "other_gene");
    assert!(rows(count(&format!("{EXONS}{other_gene}"), &read, &args)).is_empty());
}

#[test]
fn missing_transcript_models_and_conflicting_parents_are_explicit() {
    let gene_only = "21\t.\texon\t9368466\t9368775\t.\t+\t.\tgene_id \"gene\";\n";
    assert_eq!(
        rows(count(gene_only, READS, &[])),
        ["*\t*\tACCTGAACATGAGAAT\tgene\t1\t1\t1"]
    );
    for (annotation, args, reason) in [
        (
            gene_only.to_owned(),
            vec!["--annotation-policy", "transcript"],
            "transcript_id",
        ),
        (format!("{EXONS}{gene_only}"), vec![], "transcript_id"),
        (
            EXONS.replacen("ENSG00000279579", "other_gene", 1),
            vec![],
            "inconsistent gene",
        ),
        (
            EXONS.to_owned(),
            vec!["--paired", "--annotation-policy", "transcript"],
            "single-end",
        ),
    ] {
        let r = count(&annotation, READS, &args);
        assert!(!r.status.success());
        assert!(String::from_utf8_lossy(&r.stderr).contains(reason), "{r:?}");
    }
}

#[test]
fn adjacent_exons_keep_their_boundaries_and_duplicates_are_harmless() {
    let read = READS.lines().next().unwrap().to_owned() + "\n";
    let adjacent = format!(
        "{EXONS}21\t.\texon\t8759862\t8759870\t.\t+\t.\tgene_id \"ENSG00000279579\"; transcript_id \"ENST00000623794\";\n"
    );
    assert!(rows(count(&adjacent, &read, &[])).is_empty());
    let invalid = count(&adjacent.replace("8759862", "8759861"), &read, &[]);
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("overlapping exons"));
    assert_eq!(rows(count(&EXONS.repeat(2), &read, &[])).len(), 1);
}
