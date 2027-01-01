#![cfg(feature = "cli")]

use std::{
    fs,
    io::Write,
    path::Path,
    process::{Command, Output, Stdio},
};

fn call(args: &[&str], input: &str) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input.as_bytes())
        .unwrap();
    child.wait_with_output().unwrap()
}

fn successful(output: Output) -> String {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

fn path(path: &Path) -> &str {
    path.to_str().unwrap()
}

#[test]
fn extract_supports_fastq_gzip_pairs_and_preserves_qualities() {
    let temp = tempfile::tempdir().unwrap();
    let r2 = temp.path().join("r2.fq");
    let one = temp.path().join("out1.fq.gz");
    let two = temp.path().join("out2.fq.bgz");
    fs::write(&r2, "@p/2 mate\nGTGGT\n+\n56789\n").unwrap();
    successful(call(
        &[
            "extract",
            "--bc-pattern",
            "CNCX",
            "--bc-pattern2",
            "NN",
            "--read2-in",
            path(&r2),
            "--stdout",
            path(&one),
            "--read2-out",
            path(&two),
        ],
        "@p/1 mate\nAACGAT\n+\n123456\n",
    ));
    let mut first = kira_fastq::FastqReader::from_path_auto(&one).unwrap();
    let read = first.next().unwrap().unwrap();
    assert_eq!(read.header(), b"p_AC_AGT/1 mate");
    assert_eq!(read.seq(), b"GAT");
    assert_eq!(read.qual(), b"456");
    let mut second = kira_fastq::FastqReader::from_path_auto(&two).unwrap();
    let read = second.next().unwrap().unwrap();
    assert_eq!(read.header(), b"p_AC_AGT/2 mate");
    assert_eq!(read.seq(), b"GGT");
    assert_eq!(read.qual(), b"789");
    let result = successful(call(
        &["extract", "--bc-pattern", "NX", "--three-prime"],
        "@r\nGCCA\n+\n1234\n",
    ));
    assert_eq!(result, "@r_C\nGCA\n+\n124\n");
}

#[test]
fn malformed_pair_preserves_existing_outputs() {
    let temp = tempfile::tempdir().unwrap();
    let r2 = temp.path().join("r2.fq");
    let out1 = temp.path().join("out1.fq");
    let out2 = temp.path().join("out2.fq");
    fs::write(&r2, "@different/2\nGG\n+\nII\n").unwrap();
    fs::write(&out1, "prior contents").unwrap();
    let result = call(
        &[
            "extract",
            "--bc-pattern",
            "N",
            "--read2-in",
            path(&r2),
            "--stdout",
            path(&out1),
            "--read2-out",
            path(&out2),
        ],
        "@p/1\nAA\n+\nII\n",
    );
    assert!(!result.status.success());
    assert_eq!(fs::read_to_string(out1).unwrap(), "prior contents");
    assert!(!out2.exists());
}

#[test]
fn whitelist_ranking_and_quality_sensitive_correction() {
    let output = successful(call(
        &["whitelist", "--bc-pattern", "CC", "--expected-cells", "2"],
        "@r1\nAAT\n+\nIII\n@r2\nCAT\n+\nIII\n@r3\nAAT\n+\nIII\n",
    ));
    assert_eq!(output, "AA\t2\nCA\t1\n");
    let temp = tempfile::tempdir().unwrap();
    let whitelist = temp.path().join("whitelist.tsv");
    fs::write(&whitelist, "AA\t5\nCC\t5\n").unwrap();
    let output = successful(call(
        &["correct", "--whitelist", path(&whitelist)],
        "CA\nCA\t!I\nCA\tI!\nAA\nGG\n",
    ));
    assert_eq!(
        output,
        concat!(
            "raw\tcorrected\tstatus\tdistance\n",
            "CA\t\tambiguous\t\n",
            "CA\tAA\tcorrected\t1\n",
            "CA\tCC\tcorrected\t1\n",
            "AA\tAA\texact\t0\n",
            "GG\t\tunmatched\t\n",
        )
    );
}

#[test]
fn tab_counting_keeps_library_cell_and_feature_namespaces() {
    let header = "sample\tlibrary\tcell\tfeature\tumi\treads\n";
    let data = format!(
        "{header}s\tl1\tA\tg\tAAA\t3\ns\tl1\tA\tg\tAAC\t1\ns\tl1\tA\th\tAAA\t5\ns\tl1\tB\tg\tAAA\t2\ns\tl2\tA\tg\tAAA\t1\n"
    );
    let output = successful(call(&["count_tab"], &data));
    assert_eq!(
        output,
        concat!(
            "sample\tlibrary\tcell\tfeature\tmolecules\tobserved_reads\tretained_reads\n",
            "s\tl1\tA\tg\t1\t4\t4\n",
            "s\tl1\tA\th\t1\t5\t5\n",
            "s\tl1\tB\tg\t1\t2\t2\n",
            "s\tl2\tA\tg\t1\t1\t1\n"
        )
    );
    let result = call(&["count-tab", "--max-group-umis", "1"], &data);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("distinct UMI cap"));
    let reversed = format!("{header}s\tl2\tA\tg\tAAA\t1\ns\tl1\tA\tg\tAAA\t1\n");
    assert!(!call(&["count-tab"], &reversed).status.success());
}

#[test]
fn genomic_grouping_uses_unclipped_coordinates_and_preserves_namespaces() {
    let temp = tempfile::tempdir().unwrap();
    let bam = temp.path().join("reads.bam");
    let marked = temp.path().join("marked.sam");
    let dedup = temp.path().join("dedup.sam");
    let input = concat!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n",
        "@RG\tID:r1\tSM:sample\tLB:lib1\n",
        "@RG\tID:r2\tSM:sample\tLB:lib2\n",
        "high\t0\tchr1\t10\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\tRX:Z:AAA\tRG:Z:r1\tCB:Z:cell1\n",
        "other_library\t0\tchr1\t10\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\tRX:Z:AAA\tRG:Z:r2\tCB:Z:cell1\n",
        "other_cell\t0\tchr1\t10\t60\t5M\t*\t0\t0\tAAAAA\tIIIII\tRX:Z:AAA\tRG:Z:r1\tCB:Z:cell2\n",
        "clipped\t0\tchr1\t12\t60\t2S3M\t*\t0\t0\tAAAAA\t!!!!!\tRX:Z:AAA\tRG:Z:r1\tCB:Z:cell1\n",
        "clipped\t256\tchr1\t28\t60\t5M\t*\t0\t0\tAAAAA\t!!!!!\tRG:Z:r1\n",
    );
    successful(call(
        &["group", "--per-cell", "--stdout", path(&bam)],
        input,
    ));
    successful(call(
        &[
            "markdup",
            "--stdin",
            path(&bam),
            "--stdout",
            path(&marked),
            "--per-cell",
        ],
        "",
    ));
    let marked_text = fs::read_to_string(marked).unwrap();
    let marked_rows = marked_text
        .lines()
        .filter(|line| !line.starts_with('@'))
        .collect::<Vec<_>>();
    assert_eq!(marked_rows.len(), 5);
    assert!(marked_rows[3].starts_with("clipped\t1024\t"));
    assert!(marked_rows[4].starts_with("clipped\t1280\t"));
    assert_eq!(family_id(marked_rows[0]), family_id(marked_rows[3]));
    assert_eq!(family_id(marked_rows[0]), family_id(marked_rows[4]));
    assert_ne!(family_id(marked_rows[0]), family_id(marked_rows[1]));
    assert_ne!(family_id(marked_rows[0]), family_id(marked_rows[2]));
    successful(call(
        &[
            "dedup",
            "--stdin",
            path(&bam),
            "--stdout",
            path(&dedup),
            "--per-cell",
        ],
        "",
    ));
    let text = fs::read_to_string(dedup).unwrap();
    assert_eq!(
        text.lines().filter(|line| !line.starts_with('@')).count(),
        3
    );
    assert!(!text.contains("clipped\t"));
}

#[test]
fn paired_dedup_keeps_both_ends_and_requires_reciprocal_mates() {
    let temp = tempfile::tempdir().unwrap();
    let out = temp.path().join("paired.sam");
    let input = concat!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n",
        "low\t99\tchr1\t1\t60\t2H2S3M\t=\t90\t94\tAAAAA\t!!!!!\tRX:Z:AAA\n",
        "high\t99\tchr1\t1\t60\t2H2S3M\t=\t90\t94\tAAAAA\tIIIII\tRX:Z:AAA\n",
        "high\t147\tchr1\t90\t60\t3M2S\t=\t1\t-94\tAAAAA\tIIIII\tRX:Z:AAA\n",
        "low\t147\tchr1\t90\t60\t3M2S\t=\t1\t-94\tAAAAA\t!!!!!\tRX:Z:AAA\n",
    );
    successful(call(&["dedup", "--paired", "--stdout", path(&out)], input));
    let text = fs::read_to_string(&out).unwrap();
    let saved = text
        .lines()
        .filter(|line| !line.starts_with('@'))
        .collect::<Vec<_>>();
    assert_eq!(saved.len(), 2);
    assert!(saved[0].starts_with("high\t99\t"));
    assert!(saved[1].starts_with("high\t147\t"));
    assert_eq!(family_id(saved[0]), family_id(saved[1]));
    let invalid = input.replacen("=\t90", "=\t91", 1);
    assert!(
        !call(&["dedup", "--paired", "--stdout", path(&out)], &invalid)
            .status
            .success()
    );
    assert_eq!(fs::read_to_string(out).unwrap(), text);
}

fn family_id(row: &str) -> &str {
    row.split('\t')
        .find_map(|field| field.strip_prefix("MI:Z:"))
        .unwrap()
}

#[test]
fn simplex_and_duplex_use_distinct_strand_support_and_preserve_no_calls() {
    let header = "family\tstrand\tsequence\tquality\n";
    let simplex_input = format!("{header}one\tA\tACA\t555\none\tA\tATN\t555\n");
    let result = successful(call(&["simplex"], &simplex_input));
    assert_eq!(result, "@one\nANN\n+\nN!!\n");
    let duplex_input = format!(
        "{header}full\tA\tAC\t55\nfull\tB\tAT\t55\nfull\tA\tAC\t55\nfull\tB\tAT\t55\nmissing\tA\tAC\t55\nmissing\tA\tAC\t55\n"
    );
    let result = successful(call(&["duplex"], &duplex_input));
    assert_eq!(result, "@full\nAN\n+\nN!\n");
    let result = successful(call(
        &["duplex", "--min-called-percent", "75"],
        &duplex_input,
    ));
    assert!(result.is_empty());
    let invalid = format!("{header}one\tA\tAA\t55\none\tA\tA\t5\n");
    assert!(!call(&["simplex"], &invalid).status.success());
}

#[test]
fn matrix_market_export_preserves_large_integer_counts_and_namespace() {
    let temp = tempfile::tempdir().unwrap();
    let out = temp.path().join("mex");
    let input = concat!(
        "sample\tlibrary\tcell\tfeature\tmolecules\tobserved_reads\tretained_reads\n",
        "sample:1\tlib\tc\talpha\t16777217\t16777217\t16777217\n",
        "sample:1\tlib\tc\tbeta\t0\t0\t0\n",
        "sample:1\tlib2\tc\tbeta\t2\t3\t2\n",
    );
    successful(call(
        &[
            "matrix",
            "--output-dir",
            path(&out),
            "--feature-type",
            "Gene Expression",
        ],
        input,
    ));
    assert_eq!(
        fs::read_to_string(out.join("matrix.mtx")).unwrap(),
        "%%MatrixMarket matrix coordinate integer general\n2 2 2\n1 1 16777217\n2 2 2\n"
    );
    assert_eq!(
        fs::read_to_string(out.join("barcodes.tsv")).unwrap(),
        "sample%3A1:lib:c\nsample%3A1:lib2:c\n"
    );
    assert_eq!(
        fs::read_to_string(out.join("features.tsv")).unwrap(),
        "alpha\talpha\tGene Expression\nbeta\tbeta\tGene Expression\n"
    );
}

#[test]
fn tagged_counting_groups_across_loci_and_can_skip_ambiguous_features() {
    let input = concat!(
        "@SQ\tSN:chr1\tLN:1000\n@RG\tID:r1\tSM:sample\tLB:lib\n",
        "a\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tRG:Z:r1\tCB:Z:c\tGX:Z:g\n",
        "b\t0\tchr1\t200\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tRG:Z:r1\tCB:Z:c\tGX:Z:g\n",
        "c\t0\tchr1\t201\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:CCC\tRG:Z:r1\tCB:Z:c\tGX:Z:g;h\n",
    );
    assert!(!call(&["count", "--per-cell"], input).status.success());
    let counted = successful(call(&["count", "--per-cell", "--ambiguous", "skip"], input));
    assert_eq!(
        counted.lines().nth(1).unwrap(),
        "sample\tlib\tc\tg\t1\t2\t2"
    );
    assert_eq!(counted.lines().count(), 2);
}

#[test]
fn copy_umi_preserves_name_and_reads_the_canonical_suffix() {
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("copied.sam");
    let input = concat!(
        "@SQ\tSN:chr1\tLN:100\n",
        "original_ACGT/1\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\n"
    );
    successful(call(&["copy-umi", "--stdout", path(&output)], input));
    let copied = fs::read_to_string(&output).unwrap();
    assert!(copied.contains("original_ACGT/1\t0\t"));
    assert!(copied.contains("\tRX:Z:ACGT"));
    let conflict = format!("{}\tRX:Z:TTTT\n", input.trim_end());
    assert!(
        !call(&["copy-umi", "--stdout", path(&output)], &conflict)
            .status
            .success()
    );
    assert_eq!(fs::read_to_string(&output).unwrap(), copied);
}

#[test]
fn consensus_filter_applies_called_fraction_and_quality_thresholds() {
    let input = "@pass\nAC\n+\nII\n@ambiguous\nAN\n+\nI!\n@lowquality\nAT\n+\n!!\n";
    let filtered = successful(call(
        &[
            "filter-consensus",
            "--min-called-percent",
            "75",
            "--min-mean-quality",
            "20",
        ],
        input,
    ));
    assert_eq!(filtered, "@pass\nAC\n+\nII\n");
}

#[test]
fn cram_round_trip_preserves_family_and_alignment_information() {
    let temp = tempfile::tempdir().unwrap();
    let fasta = temp.path().join("reference.fa");
    let fai = temp.path().join("reference.fa.fai");
    let cram = temp.path().join("grouped.cram");
    let sam = temp.path().join("dedup.sam");
    fs::write(&fasta, format!(">chr1\n{}\n", "A".repeat(100))).unwrap();
    fs::write(&fai, "chr1\t100\t6\t100\t101\n").unwrap();
    let input = concat!(
        "@SQ\tSN:chr1\tLN:100\n",
        "better\t0\tchr1\t10\t60\t4M\t*\t0\t0\tAAAA\tIIII\tRX:Z:AAA\n",
        "worse\t0\tchr1\t10\t60\t4M\t*\t0\t0\tAAAA\t!!!!\tRX:Z:AAA\n",
    );
    successful(call(
        &[
            "group",
            "--reference",
            path(&fasta),
            "--stdout",
            path(&cram),
        ],
        input,
    ));
    successful(call(
        &[
            "dedup",
            "--reference",
            path(&fasta),
            "--stdin",
            path(&cram),
            "--stdout",
            path(&sam),
        ],
        "",
    ));
    let result = fs::read_to_string(sam).unwrap();
    let rows = result
        .lines()
        .filter(|line| !line.starts_with('@'))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 1);
    assert!(rows[0].starts_with("better\t0\tchr1\t10\t60\t4M\t*\t0\t0\tAAAA\tIIII"));
    assert!(rows[0].contains("\tRX:Z:AAA"));
    assert!(!family_id(rows[0]).is_empty());
}

#[test]
fn fallback_read_groups_never_alias_explicit_libraries() {
    let sam = concat!(
        "@SQ\tSN:chr1\tLN:100\n",
        "@RG\tID:lane1\tSM:S\tLB:libA\n",
        "@RG\tID:lane2\tSM:S\tLB:libA\n",
        "@RG\tID:libA\tSM:S\n",
        "@RG\tID:literal\tSM:S\tLB:@RG:libA\n",
        "a\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tGX:Z:g\tRG:Z:lane1\n",
        "b\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tH\tRX:Z:AAA\tGX:Z:g\tRG:Z:lane2\n",
        "c\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tH\tRX:Z:AAA\tGX:Z:g\tRG:Z:libA\n",
        "d\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tH\tRX:Z:AAA\tGX:Z:g\tRG:Z:literal\n",
    );
    let temp = tempfile::tempdir().unwrap();
    let output = temp.path().join("out.sam");
    for mode in ["group", "markdup", "dedup"] {
        for extra in [&[][..], &["--partitions", "3"]] {
            let mut args = vec![mode, "--stdout", path(&output)];
            args.extend_from_slice(extra);
            successful(call(&args, sam));
            let text = fs::read_to_string(&output).unwrap();
            let rows: Vec<_> = text.lines().filter(|s| !s.starts_with('@')).collect();
            if mode == "dedup" {
                assert_eq!(
                    rows.iter().map(|s| s.as_bytes()[0]).collect::<Vec<_>>(),
                    b"acd"
                );
            } else {
                assert_eq!(rows.len(), 4);
                assert_eq!(family_id(rows[0]), family_id(rows[1]));
                assert_eq!(
                    rows[1].split('\t').nth(1),
                    Some(if mode == "markdup" { "1024" } else { "0" })
                );
            }
            let ids: std::collections::HashSet<_> = rows.iter().map(|s| family_id(s)).collect();
            assert_eq!(ids.len(), 3, "{mode} {extra:?}");
        }
    }
    let counts = successful(call(&["count"], sam));
    assert_eq!(
        counts.lines().skip(1).collect::<Vec<_>>(),
        [
            "S\t@@RG:libA\t\tg\t1\t1\t1",
            "S\t@RG:libA\t\tg\t1\t1\t1",
            "S\tlibA\t\tg\t1\t2\t2",
        ]
    );
}

#[test]
fn strict_namespace_requires_all_three_metadata_fields() {
    for (header, tag, missing) in [
        ("", "", "RG"),
        ("@RG\tID:r\tLB:L\n", "\tRG:Z:r", "SM"),
        ("@RG\tID:r\tSM:S\n", "\tRG:Z:r", "LB"),
        ("@RG\tID:r\tSM:S\tLB:L\n", "\tRG:Z:r", ""),
    ] {
        let input = format!(
            "@SQ\tSN:chr1\tLN:100\n{header}a\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tGX:Z:g{tag}\n"
        );
        for args in [
            &["count", "--strict-namespace"][..],
            &["group", "--strict-namespace", "--partitions", "2"],
        ] {
            let result = call(args, &input);
            let error = String::from_utf8_lossy(&result.stderr);
            assert_eq!(result.status.success(), missing.is_empty(), "{error}");
            if !missing.is_empty() {
                assert!(error.contains(&format!("requires {missing}")), "{error}");
            }
        }
    }
}

const MAPPING_INPUT: &str = concat!(
    "@SQ\tSN:chr1\tLN:100\n",
    "unique\t0\tchr1\t10\t255\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tGX:Z:a\tNH:i:1\tHI:i:1\n",
    "multiple\t0\tchr1\t10\t255\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tGX:Z:b\tNH:i:2\tHI:i:1\tmm:i:1\n",
    "multiple\t256\tchr1\t30\t0\t1M\t*\t0\t0\tA\tI\tGX:Z:b\tNH:i:2\tHI:i:2\n",
    "rescued\t0\tchr1\t10\t255\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tGX:Z:c\tNH:i:1\tHI:i:1\tmm:i:1\n",
    "unknown\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tGX:Z:d\n",
    "boundary\t0\tchr1\t10\t20\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tGX:Z:e\tNH:i:1\tHI:i:0\n",
    "low\t0\tchr1\t10\t19\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tGX:Z:f\tNH:i:1\tHI:i:1\n",
);

#[test]
fn mapping_profiles_select_named_features_and_keep_default_behavior() {
    for (extra, expected) in [
        (&[][..], "abcdef"),
        (&["--mapping-quality", "20"], "de"),
        (
            &["--mapping-quality", "20", "--mapping-profile", "star"],
            "acde",
        ),
        (
            &["--mapping-quality", "20", "--mapping-profile", "cellranger"],
            "abcde",
        ),
        (
            &[
                "--mapping-profile",
                "cellranger",
                "--multimappers",
                "exclude",
            ],
            "adef",
        ),
        (
            &["--multimappers", "exclude", "--missing-nh", "exclude"],
            "acef",
        ),
        (&["--hit-index", "0"], "e"),
        (&["--hit-index", "1"], "abcf"),
        (&["--hit-index", "2"], ""),
    ] {
        let mut args = vec!["count"];
        args.extend_from_slice(extra);
        let counts = successful(call(&args, MAPPING_INPUT));
        let features: String = counts
            .lines()
            .skip(1)
            .map(|line| {
                assert!(line.ends_with("\t1\t1\t1"));
                line.split('\t').nth(3).unwrap()
            })
            .collect();
        assert_eq!(features, expected, "{args:?}");
    }
}

#[test]
fn shared_mapping_filters_apply_once_in_memory_and_on_disk() {
    let temp = tempfile::tempdir().unwrap();
    let out = temp.path().join("filtered.sam");
    let filters = [
        "--mapping-profile",
        "star",
        "--mapping-quality",
        "20",
        "--multimappers",
        "exclude",
        "--missing-nh",
        "exclude",
        "--hit-index",
        "1",
        "--filter-stats",
    ];
    let expected = "alternate=1 unmapped=0 qc_fail=0 low_mapq=1 unknown_mapq=0 multimapper=1 missing_nh=1 hit_index=1 mate_filtered=0 ambiguous_feature=0";
    for command in ["count", "group", "markdup", "dedup"] {
        for disk in [false, true] {
            if disk && command == "count" {
                continue;
            }
            let mut args = vec![command];
            args.extend(filters);
            if disk {
                args.extend(["--partitions", "3"]);
            }
            if command != "count" {
                args.extend(["--stdout", path(&out)]);
            }
            let result = call(&args, MAPPING_INPUT);
            let stats = String::from_utf8_lossy(&result.stderr);
            assert!(stats.contains(expected), "{args:?} {stats}");
            let counts = successful(result);
            if command == "count" {
                assert_eq!(
                    counts.lines().skip(1).collect::<Vec<_>>(),
                    ["*\t*\t\ta\t1\t1\t1", "*\t*\t\tc\t1\t1\t1"]
                );
                continue;
            }
            let text = fs::read_to_string(&out).unwrap();
            let rows: Vec<_> = text.lines().filter(|s| !s.starts_with('@')).collect();
            let processed: Vec<_> = rows
                .iter()
                .filter(|s| s.contains("\tMI:Z:"))
                .map(|s| s.split('\t').next().unwrap())
                .collect();
            if command == "dedup" {
                assert_eq!(processed, ["unique"]);
                assert_eq!(rows.len(), 6);
            } else {
                assert_eq!(processed, ["unique", "rescued"]);
                assert_eq!(rows.len(), 7);
                if command == "markdup" {
                    assert!(rows[3].starts_with("rescued\t1024\t"));
                }
            }
        }
    }
}

#[test]
fn paired_mapping_failures_exclude_the_whole_template() {
    let input = concat!(
        "@SQ\tSN:chr1\tLN:100\n",
        "pair\t99\tchr1\t10\t255\t1M\t=\t20\t11\tA\tI\tNH:i:1\tRX:Z:AAA\n",
        "pair\t147\tchr1\t20\t60\t1M\t=\t10\t-11\tA\tI\tNH:i:2\tRX:Z:AAA\n",
    );
    let temp = tempfile::tempdir().unwrap();
    let out = temp.path().join("pairs.sam");
    for extra in [&[][..], &["--partitions", "2"]] {
        let mut args = vec![
            "group",
            "--paired",
            "--mapping-profile",
            "star",
            "--mapping-quality",
            "20",
            "--multimappers",
            "exclude",
            "--filter-stats",
            "--stdout",
            path(&out),
        ];
        args.extend_from_slice(extra);
        let result = call(&args, input);
        let stats = String::from_utf8_lossy(&result.stderr);
        assert!(
            stats.contains("multimapper=1") && stats.contains("mate_filtered=1"),
            "{stats}"
        );
        successful(result);
        let text = fs::read_to_string(&out).unwrap();
        assert_eq!(text.lines().filter(|s| !s.starts_with('@')).count(), 2);
        assert!(!text.contains("\tMI:Z:"));
    }
}

#[test]
fn mapping_errors_are_explicit_and_do_not_replace_output() {
    let temp = tempfile::tempdir().unwrap();
    let out = temp.path().join("previous.sam");
    fs::write(&out, "previous").unwrap();
    for (option, value, tag, expected) in [
        ("--multimappers", "error", "NH:i:2", "multimapping"),
        ("--missing-nh", "error", "HI:i:1", "missing NH"),
        ("--multimappers", "exclude", "NH:i:0", "NH"),
        ("--hit-index", "1", "HI:Z:foo", "HI"),
    ] {
        let input = format!(
            "@SQ\tSN:chr1\tLN:100\na\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tRX:Z:AAA\tGX:Z:g\t{tag}\n"
        );
        for command in ["count", "group"] {
            let result = call(&[command, option, value, "--stdout", path(&out)], &input);
            assert!(!result.status.success());
            let message = String::from_utf8_lossy(&result.stderr);
            assert!(message.contains(expected), "{message}");
            assert_eq!(fs::read_to_string(&out).unwrap(), "previous");
        }
    }
}

#[test]
fn count_reports_one_exclusion_per_record_before_feature_assignment() {
    let input = concat!(
        "@SQ\tSN:chr1\tLN:100\n",
        "unmapped\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n",
        "failed\t512\tchr1\t10\t0\t1M\t*\t0\t0\tA\tI\n",
        "missing\t0\tchr1\t10\t255\t1M\t*\t0\t0\tA\tI\n",
        "ambiguous\t0\tchr1\t10\t60\t1M\t*\t0\t0\tA\tI\tGX:Z:a;b\n",
    );
    let result = call(
        &[
            "count",
            "--mapping-quality",
            "20",
            "--ambiguous",
            "skip",
            "--filter-stats",
        ],
        input,
    );
    let stats = String::from_utf8_lossy(&result.stderr);
    assert!(
        stats.contains("unmapped=1 qc_fail=1 low_mapq=0 unknown_mapq=1"),
        "{stats}"
    );
    assert!(stats.contains("ambiguous_feature=1"), "{stats}");
    assert_eq!(successful(result).lines().count(), 1);
}
