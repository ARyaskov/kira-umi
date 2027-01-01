#![cfg(feature = "cli")]

use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

const ANNOTATION: &str = concat!(
    "chrA\tfixture\texon\t10\t23\t.\t+\t.\tgene_id \"alpha\";\n",
    "chrA\tfixture\texon\t55\t70\t.\t+\t.\tgene_id \"other\";\n",
    "chrB\tfixture\texon\t10\t23\t.\t+\t.\tgene_id \"beta\";\n",
    "chrB\tfixture\texon\t31\t33\t.\t+\t.\tgene_id \"splice\";\n",
    "chrB\tfixture\texon\t41\t43\t.\t+\t.\tgene_id \"splice\";\n",
    "chrB\tfixture\texon\t35\t37\t.\t+\t.\tgene_id \"gap\";\n",
);

fn count(root: &Path, input: &str, args: &[&str]) -> Output {
    let source = root.join("input.sam");
    fs::write(&source, input).unwrap();
    let features = root.join("features.gtf");
    fs::write(&features, ANNOTATION).unwrap();
    Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .args(["count", "--stdin"])
        .arg(source)
        .arg("--annotation")
        .arg(features)
        .args(args)
        .output()
        .unwrap()
}

fn rows(result: Output) -> Vec<String> {
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    String::from_utf8(result.stdout)
        .unwrap()
        .lines()
        .skip(1)
        .map(str::to_owned)
        .collect()
}

#[test]
fn reordered_headers_and_splice_gaps_preserve_gene_assignment() {
    const INPUT: &str = concat!(
        "a\t0\tchrA\t11\t60\t2M\t*\t0\t0\tAA\tII\tRX:Z:AAA\n",
        "b\t0\tchrB\t11\t60\t2M\t*\t0\t0\tAA\tII\tRX:Z:AAA\n",
        "split\t0\tchrB\t31\t60\t3M7N3M\t*\t0\t0\tAAAAAA\tIIIIII\tRX:Z:AAA\n",
        "reverse\t16\tchrA\t61\t60\t2M\t*\t0\t0\tAA\tII\tRX:Z:AAA\n",
        "unknown\t0\tchrZ\t11\t60\t2M\t*\t0\t0\tAA\tII\tRX:Z:AAA\n",
    );
    let temp = tempfile::tempdir().unwrap();
    for order in [["chrA", "chrB"], ["chrB", "chrA"]] {
        let header = format!(
            "@SQ\tSN:{}\tLN:100\n@SQ\tSN:{}\tLN:100\n@SQ\tSN:chrZ\tLN:100\n",
            order[0], order[1]
        );
        let observed = rows(count(
            temp.path(),
            &format!("{header}{INPUT}"),
            &["--ambiguous", "skip", "--strandedness", "forward"],
        ));
        assert_eq!(
            observed,
            [
                "*\t*\t\talpha\t1\t1\t1",
                "*\t*\t\tbeta\t1\t1\t1",
                "*\t*\t\tsplice\t1\t1\t1",
            ]
        );
        let observed = rows(count(
            temp.path(),
            &format!("{header}{INPUT}"),
            &["--ambiguous", "skip", "--strandedness", "reverse"],
        ));
        assert_eq!(observed, ["*\t*\t\tother\t1\t1\t1"]);
    }
}

const PAIRS: &str = concat!(
    "@SQ\tSN:chrA\tLN:100\n",
    "@RG\tID:r1\tSM:s\tLB:l\n",
    "@RG\tID:r2\tSM:s\tLB:l\n",
    "same\t99\tchrA\t11\t60\t4M\t=\t13\t6\tAAAA\tIIII\tRX:Z:AAA\tCB:Z:C1\tRG:Z:r1\n",
    "same\t147\tchrA\t13\t60\t4M\t=\t11\t-6\tTTTT\tIIII\tRX:Z:CCC\tCB:Z:C1\tRG:Z:r2\n",
    "both\t99\tchrA\t11\t60\t4M\t=\t60\t53\tAAAA\tIIII\tRX:Z:GGG\tCB:Z:C1\tRG:Z:r1\n",
    "same\t99\tchrA\t11\t60\t4M\t=\t13\t6\tAAAA\tIIII\tRX:Z:CCC\tCB:Z:C1\tRG:Z:r2\n",
    "both\t147\tchrA\t60\t60\t4M\t=\t11\t-53\tTTTT\tIIII\tRX:Z:GGG\tCB:Z:C1\tRG:Z:r1\n",
    "same\t147\tchrA\t13\t60\t4M\t=\t11\t-6\tTTTT\tIIII\tRX:Z:AAA\tCB:Z:C1\tRG:Z:r1\n",
);

#[test]
fn overlapping_mates_count_once_and_cross_gene_fragments_are_ambiguous() {
    let temp = tempfile::tempdir().unwrap();
    let args = ["--paired", "--per-cell", "--strandedness", "forward"];
    let rejected = count(temp.path(), PAIRS, &args);
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("ambiguous feature assignment"));

    let accepted = count(
        temp.path(),
        PAIRS,
        &[
            "--paired",
            "--per-cell",
            "--strandedness",
            "forward",
            "--ambiguous",
            "skip",
            "--filter-stats",
        ],
    );
    assert!(String::from_utf8_lossy(&accepted.stderr).contains("ambiguous_feature=2"));
    assert_eq!(rows(accepted), ["s\tl\tC1\talpha\t2\t2\t2"]);
}

#[test]
fn paired_count_checks_cap_reciprocal_metadata_and_tags() {
    let temp = tempfile::tempdir().unwrap();
    let args = ["--paired", "--per-cell", "--ambiguous", "skip"];
    let capped = count(
        temp.path(),
        PAIRS,
        &["--paired", "--max-pending-pairs", "1"],
    );
    assert!(!capped.status.success());
    assert!(String::from_utf8_lossy(&capped.stderr).contains("--max-pending-pairs"));
    for (invalid, expected) in [
        (
            PAIRS.replacen("=\t13\t6", "=\t14\t6", 1),
            "inconsistent mate metadata",
        ),
        (
            PAIRS.replacen("CB:Z:C1", "CB:Z:C2", 1),
            "different cell tags",
        ),
        (
            PAIRS.replacen("RX:Z:AAA", "RX:Z:AAC", 1),
            "different UMI tags",
        ),
        (
            PAIRS.lines().take(8).collect::<Vec<_>>().join("\n") + "\n",
            "missing primary mate",
        ),
    ] {
        let result = count(temp.path(), &invalid, &args);
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(
            !result.status.success() && stderr.contains(expected),
            "{stderr}"
        );
    }
}

#[test]
fn preassigned_pairs_use_agreeing_feature_tags() {
    let temp = tempfile::tempdir().unwrap();
    let source = temp.path().join("tagged.sam");
    let mut text = String::new();
    for line in PAIRS.lines() {
        if line.starts_with('@') {
            text.push_str(line);
        } else if line.starts_with("same\t") {
            text.push_str(line);
            text.push_str("\tGX:Z:preassigned");
        } else {
            continue;
        }
        text.push('\n');
    }
    fs::write(&source, text).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .args(["count", "--paired", "--per-cell", "--stdin"])
        .arg(source)
        .output()
        .unwrap();
    assert_eq!(rows(result), ["s\tl\tC1\tpreassigned\t2\t2\t2"]);
}
