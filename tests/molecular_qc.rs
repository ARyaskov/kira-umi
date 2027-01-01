#![cfg(feature = "cli")]

use serde_json::{Value, json};
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

fn invoke(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}
fn run(dir: &Path, args: &[&str]) -> Output {
    let result = invoke(dir, args);
    assert!(
        result.status.success(),
        "{args:?} {}",
        String::from_utf8_lossy(&result.stderr)
    );
    result
}
fn load(dir: &Path, name: &str) -> Value {
    serde_json::from_slice(&fs::read(dir.join(name)).unwrap()).unwrap()
}
fn stage(dir: &Path, args: &[&str]) -> Value {
    let result = run(
        dir,
        &[args, &["--qc-sample", "s", "--qc-json", "qc.json"]].concat(),
    );
    let control = run(dir, args);
    assert_eq!(result.stdout, control.stdout);
    load(dir, "qc.json")
}

#[test]
fn barcode_denominators_and_mate_reports_are_kept_separate() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("wl"), "AAA\nACC\n").unwrap();
    let (mut a, mut b) = (String::new(), String::new());
    for (i, bc) in ["AAA", "AAT", "AAC", "GGG", "AAA"].iter().enumerate() {
        let qual = if i == 4 { "!!!" } else { "III" };
        a.push_str(&format!("@r{i}/1\n{bc}T\n+\n{qual}I\n"));
        b.push_str(&format!("@r{i}/2\nGCA\n+\nIII\n"));
    }
    fs::write(d.join("a.fq"), a).unwrap();
    fs::write(d.join("b.fq"), b).unwrap();
    let qc = stage(
        d,
        &[
            "extract",
            "--stdin",
            "a.fq",
            "--read2-in",
            "b.fq",
            "--barcode-only",
            "r1",
            "--read-structure",
            "3C1M",
            "--min-cell-quality",
            "10",
            "--whitelist",
            "wl",
            "--barcode-output",
            "sam-comment",
        ],
    );
    assert_eq!(qc["input_reads"], 10);
    assert_eq!(qc["input_fragments"], 5);
    assert_eq!(
        qc["barcodes"],
        json!({"observations":5,"extracted":4,"extracted_fraction":0.8,"exact":1,"corrected":1,"corrected_fraction":0.2,"ambiguous":1,"ambiguous_fraction":0.2,"rejected":2,"rejected_fraction":0.4})
    );
    assert_eq!(qc["exclusions"]["low_quality"], 1);
    assert_eq!(qc["exclusions"]["not_in_whitelist"], 1);
    fs::rename(d.join("qc.json"), d.join("extract.json")).unwrap();
    fs::write(d.join("bc"), "AAA\nAAC\n").unwrap();
    let correction = stage(d, &["correct", "--whitelist", "wl", "--stdin", "bc"]);
    assert_eq!(correction["barcodes"]["ambiguous_fraction"], 0.5);
    assert!(correction["input_reads"].is_null());
    for name in ["s_R1", "s_R2", "other"] {
        fs::write(d.join(name),json!({"tool":"kira-qc","version":"0.5.1","schema_version":"1.0","sample_name":name,"basic_statistics":{"total_sequences":5}}).to_string()).unwrap();
    }
    let result = run(
        d,
        &[
            "qc",
            "qc.json",
            "extract.json",
            "--fastq-qc",
            "s_R1",
            "--fastq-qc",
            "s_R2",
        ],
    );
    let bundle: Value = serde_json::from_slice(&result.stdout).unwrap();
    assert_eq!(bundle["stages"]["extract"], qc);
    assert_eq!(bundle["stages"]["correct"], correction);
    assert_eq!(bundle["fastq_qc"].as_array().unwrap().len(), 2);
    for bad in [
        &["qc", "qc.json", "--fastq-qc", "other"][..],
        &["qc", "qc.json", "qc.json"],
        &["qc", "qc.json", "--fastq-qc", "s_R1", "--fastq-qc", "s_R1"],
    ] {
        assert!(!invoke(d, bad).status.success());
    }
}

#[test]
fn family_sizes_count_support_once_in_memory_streaming_and_spill() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut sam = "@SQ\tSN:chr1\tLN:100\n".to_owned();
    for i in 0..65 {
        let umi = match i {
            0..=60 => "AAAAAAAAAAAA",
            61..=63 => "AAAAAAAAAAAC",
            _ => "GGGGGGGGGGGG",
        };
        sam.push_str(&format!(
            "q{i}\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:{umi}\tGX:Z:g\n"
        ));
    }
    sam.push_str("bad\t0\tchr1\t1\t1\t1M\t*\t0\t0\tA\tI\n");
    fs::write(d.join("a.sam"), sam).unwrap();
    for (cmd, extra) in [
        ("group", &["--threads", "2"][..]),
        ("markdup", &["--stream-sorted"]),
        ("dedup", &["--memory-budget", "8192"]),
        ("group", &["--partitions", "3"]),
        (
            "count",
            &[
                "--memory-budget",
                "2048",
                "--max-entries",
                "1",
                "--threads",
                "2",
            ],
        ),
    ] {
        let args = [
            &[
                cmd,
                "--stdin",
                "a.sam",
                "--mapping-quality",
                "10",
                "--stdout",
                "out.sam",
                "--qc-json",
                "qc.json",
            ][..],
            extra,
        ]
        .concat();
        run(d, &args);
        let report = load(d, "qc.json");
        assert_eq!(report["input_reads"], 66);
        assert_eq!(report["exclusions"]["low_mapq"], 1);
        let f = &report["families"];
        assert_eq!(f["size_histogram"], json!({"1":1,"64":1}), "{cmd}");
        assert_eq!(f["singleton_fraction"], 0.5);
        assert_eq!(f["unique_umis_before"], 3);
        assert_eq!(f["unique_umis_after"], 2);
        assert_eq!(f["saturation"], 63.0 / 65.0);
        assert!(f["strands"].is_null());
    }
}

#[test]
fn duplex_rates_are_per_parent_and_pair_filters_count_both_ends() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut sam = "@SQ\tSN:chr1\tLN:100\n".to_owned();
    for (name, left, right, umi, mapq) in [
        ("a", 99, 147, "AAA-TT", 60),
        ("b", 163, 83, "TT-AAA", 60),
        ("c", 99, 147, "GGG-CC", 60),
        ("d", 99, 147, "TTT-CC", 0),
    ] {
        sam.push_str(&format!("{name}\t{left}\tchr1\t10\t{mapq}\t1M\t=\t20\t0\tA\tI\tRX:Z:{umi}\n{name}\t{right}\tchr1\t20\t60\t1M\t=\t10\t0\tA\tI\tRX:Z:{umi}\n"));
    }
    fs::write(d.join("pairs.sam"), sam).unwrap();
    run(
        d,
        &[
            "duplex-group",
            "--stdin",
            "pairs.sam",
            "--mapping-quality",
            "10",
            "--qc-json",
            "qc.json",
            "--stdout",
            "out.sam",
        ],
    );
    let qc = load(d, "qc.json");
    assert_eq!(qc["input_reads"], 8);
    assert_eq!(qc["input_fragments"], 4);
    assert_eq!(qc["exclusions"]["mate_filtered"], 1);
    assert_eq!(qc["families"]["size_histogram"], json!({"1":1,"2":1}));
    assert_eq!(
        qc["families"]["strands"],
        json!({"simplex":1,"duplex":1,"simplex_fraction":0.5,"duplex_fraction":0.5})
    );
}

#[test]
fn gex_counts_retained_families_after_gene_conflicts_and_explains_exclusions() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let mut sam = "@SQ\tSN:chr1\tLN:100\n".to_owned();
    for (i, (gene, umi, xf)) in [
        ("g1", "AAA", 1),
        ("g1", "AAA", 1),
        ("g1", "AAC", 1),
        ("g2", "AAA", 1),
        ("g2", "TTT", 1),
        ("g3", "TTT", 1),
        ("g3", "GCG", 3),
        ("g1;g2", "CGC", 1),
    ]
    .iter()
    .enumerate()
    {
        sam.push_str(&format!(
            "r{i}\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\tCB:Z:c\tUR:Z:{umi}\tGX:Z:{gene}\txf:i:{xf}\n"
        ));
    }
    fs::write(d.join("a.sam"), sam).unwrap();
    let report = stage(
        d,
        &[
            "count",
            "--count-profile",
            "cellranger",
            "--umi-tag",
            "UR",
            "--ambiguous",
            "skip",
            "--stdin",
            "a.sam",
            "--threads",
            "2",
            "--memory-budget",
            "2048",
            "--max-entries",
            "1",
        ],
    );
    assert_eq!(report["families"]["size_histogram"], json!({"3":1}));
    assert_eq!(report["families"]["unique_umis_before"], 5);
    assert_eq!(report["families"]["unique_umis_after"], 1);
    assert_eq!(report["exclusions"]["family_filter_support"], 3);
    assert_eq!(report["exclusions"]["ambiguous_feature"], 1);
    assert_eq!(report["exclusions"]["xf"], 1);
    assert_eq!(
        report["provenance"]["parameters"]["method"],
        "one-step-abundance"
    );
}

#[test]
fn no_evidence_means_null_ratios_and_bad_input_never_replaces_a_report() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let header = "sample\tlibrary\tcell\tfeature\tumi\treads\n";
    let file = d.join("in.tsv");
    fs::write(&file, header).unwrap();
    let report = stage(d, &["count-tab", "--stdin", "in.tsv"]);
    assert!(report["families"]["saturation"].is_null());
    assert!(report["families"]["singleton_fraction"].is_null());
    assert_eq!(report["schema_version"], "1.0");
    assert_eq!(report["version"], env!("CARGO_PKG_VERSION"));
    fs::write(
        &file,
        format!("{header}s\tl\tc\tg\tAAA\t100\ns\tl\tc\tg\tAAA\t1\ns\tl\tc\tg\tCCC\t1\n"),
    )
    .unwrap();
    let report = stage(d, &["count-tab", "--stdin", "in.tsv"]);
    assert_eq!(report["families"]["size_histogram"], json!({"1":1,"101":1}));
    let saved = fs::read(d.join("qc.json")).unwrap();
    let bad = ["count-tab", "--stdin", "in.tsv", "--qc-json", "qc.json"];
    assert!(
        !invoke(d, &[&bad[..], &["--stdout", "./qc.json"]].concat())
            .status
            .success()
    );
    fs::write(&file, "bad input").unwrap();
    assert!(!invoke(d, &bad).status.success());
    assert_eq!(fs::read(d.join("qc.json")).unwrap(), saved);
    assert!(
        !invoke(
            d,
            &["count-tab", "--stdin", "in.tsv", "--qc-json", "./in.tsv"]
        )
        .status
        .success()
    );
    assert_eq!(fs::read_to_string(file).unwrap(), "bad input");
}

#[test]
fn aliases_follow_the_destination_filesystem_even_for_new_files() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let input = "sample\tlibrary\tcell\tfeature\tumi\treads\ns\tl\tc\tg\tAAA\t1\n";
    fs::write(d.join("input.tsv"), input).unwrap();
    let folded = d.join("INPUT.tsv").exists();
    for path in ["INPUT.tsv", "RESULT.tsv"] {
        let run = invoke(
            d,
            &[
                "count-tab",
                "--stdin",
                "input.tsv",
                "--stdout",
                "result.tsv",
                "--qc-json",
                path,
            ],
        );
        assert_eq!(run.status.success(), !folded);
        assert_eq!(fs::read_to_string(d.join("input.tsv")).unwrap(), input);
        if folded {
            assert!(!d.join("result.tsv").exists());
        }
    }
}

#[test]
fn qc_preserves_exact_totals_larger_than_u64() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    fs::write(d.join("large.tsv"),"sample\tlibrary\tcell\tfeature\tumi\treads\ns\tl\tc\tg\tAAA\t18446744073709551615\ns\tl\tc\th\tAAA\t2\n").unwrap();
    let report = stage(d, &["count-tab", "--stdin", "large.tsv"]);
    assert_eq!(
        report["families"]["observed_support"].to_string(),
        "18446744073709551617"
    );
    assert_eq!(
        report["families"]["size_histogram"]["18446744073709551615"],
        1
    );
}

#[cfg(unix)]
#[test]
fn report_cannot_replace_the_target_of_an_input_symlink() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let fq = "@name\nACTG\n+\nIIII\n";
    fs::write(d.join("reads.fq"), fq).unwrap();
    std::os::unix::fs::symlink("reads.fq", d.join("link.fq")).unwrap();
    let result = invoke(
        d,
        &[
            "extract",
            "--stdin",
            "link.fq",
            "--bc-pattern",
            "NN",
            "--qc-json",
            "reads.fq",
        ],
    );
    assert!(!result.status.success());
    assert_eq!(fs::read_to_string(d.join("reads.fq")).unwrap(), fq);
}

#[test]
fn report_does_not_overwrite_a_cram_reference_index() {
    let tmp = tempfile::tempdir().unwrap();
    let d = tmp.path();
    let index = "chr1\t4\t6\t4\t5\n";
    fs::write(d.join("ref.fa"), ">chr1\nACGT\n").unwrap();
    fs::write(d.join("ref.fa.fai"), index).unwrap();
    fs::write(
        d.join("a.sam"),
        "@SQ\tSN:chr1\tLN:4\nr\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:ACGT\n",
    )
    .unwrap();
    let result = invoke(
        d,
        &[
            "group",
            "--stdin",
            "a.sam",
            "--stdout",
            "out.cram",
            "--reference",
            "ref.fa",
            "--qc-json",
            "ref.fa.fai",
        ],
    );
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("reference index"));
    assert_eq!(fs::read_to_string(d.join("ref.fa.fai")).unwrap(), index);
    assert!(!d.join("out.cram").exists());
}
