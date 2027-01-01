#![cfg(feature = "cli")]

use std::{
    io::Write,
    process::{Command, Output, Stdio},
};

use kira_umi::barcode::{BarcodeError, ExtractedRead, ReadStructure};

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

#[test]
fn regex_extracts_named_segments_and_keeps_quality_in_the_same_order() {
    let expression = r"(?P<umi_2>A)C(?P<cell_1>G)(?P<discard_1>T)(?P<umi_1>T)";
    let structure = ReadStructure::regex(expression).unwrap();
    let mut output = ExtractedRead::default();
    structure
        .extract_into(b"ACGTTGCA", b"12345678", &mut output)
        .unwrap();
    assert_eq!(output.umi, b"TA");
    assert_eq!(output.umi_quality, b"51");
    assert_eq!(output.cell, b"G");
    assert_eq!(output.cell_quality, b"3");
    assert_eq!(output.template, b"CGCA");
    assert_eq!(output.template_quality, b"2678");
    let result = call(
        &[
            "extract",
            "--extract-method",
            "regex",
            "--bc-pattern",
            expression,
        ],
        "@read description\nACGTTGCA\n+\n12345678\n@later\nTACGTTAA\n+\n12345678\n",
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(result.stdout, b"@read_G_TA description\nCGCA\n+\n2678\n");
    assert!(String::from_utf8_lossy(&result.stderr).contains("discarded 1"));
}

#[test]
fn regex_failures_are_explicit() {
    assert!(matches!(
        ReadStructure::regex(r"(?P<unrelated>AC)"),
        Err(BarcodeError::MissingRegexGroups)
    ));
    let result = call(
        &[
            "extract",
            "--extract-method",
            "regex",
            "--bc-pattern",
            r"(?P<umi_1>AC){s<=1}",
        ],
        "",
    );
    assert!(!result.status.success());
    assert!(
        String::from_utf8_lossy(&result.stderr).contains("unsupported or invalid barcode regex")
    );
    let result = call(
        &[
            "extract",
            "--extract-method",
            "regex",
            "--bc-pattern",
            r"(?P<umi_1>A(?P<discard_1>C))",
        ],
        "@read\nACGT\n+\nIIII\n",
    );
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("captures must not overlap"));
}

#[test]
fn regex_filters_entire_pairs_and_whitelist_uses_the_same_matching_contract() {
    let result = call(
        &[
            "extract",
            "--extract-method",
            "regex",
            "--interleaved",
            "--bc-pattern",
            r"(?P<cell_1>[AC])",
            "--bc-pattern2",
            r"(?P<umi_1>GG)",
        ],
        "@skip/1\nAA\n+\nII\n@skip/2\nAGG\n+\nIII\n@keep/1\nCC\n+\nII\n@keep/2\nGGT\n+\nIII\n",
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(
        result.stdout,
        b"@keep_C_GG/1\nC\n+\nI\n@keep_C_GG/2\nT\n+\nI\n"
    );

    let result = call(
        &[
            "whitelist",
            "--extract-method",
            "regex",
            "--bc-pattern",
            r"(?P<cell_1>[AC]{2})T",
            "--expected-cells",
            "2",
        ],
        "@one\nACT\n+\nIII\n@two\nTAC\n+\nIII\n@three\nACT\n+\nIII\n",
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(result.stdout, b"AC\t2\n");
}

#[test]
fn paired_ubam_records_keep_mates_and_raw_barcode_tags() {
    use noodles_sam::alignment::{record::data::field::Tag, record_buf::data::field::Value};
    use noodles_sam::header::record::value::map::read_group::tag as rg_tag;

    let directory = tempfile::tempdir().unwrap();
    let read2 = directory.path().join("read2.fq");
    let bam = directory.path().join("unmapped.bam");
    std::fs::write(&read2, "@q/2 comment\nTTA\n+\n789\n").unwrap();
    let result = call(
        &[
            "extract",
            "--format",
            "ubam",
            "--read-structure",
            "1B1C2M+T",
            "--bc-pattern2",
            "N",
            "--read2-in",
            read2.to_str().unwrap(),
            "--stdout",
            bam.to_str().unwrap(),
            "--read-group",
            "group1",
            "--sample-name",
            "sample1",
            "--library-name",
            "library1",
        ],
        "@q/1 comment\nGATCAC\n+\n123456\n",
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );

    let mut reader = kira_bam::BamReader::open(bam).unwrap();
    let group = reader
        .header()
        .read_groups()
        .get(b"group1".as_slice())
        .unwrap();
    assert_eq!(
        group
            .other_fields()
            .get(&rg_tag::SAMPLE)
            .unwrap()
            .as_slice(),
        b"sample1"
    );
    assert_eq!(
        group
            .other_fields()
            .get(&rg_tag::LIBRARY)
            .unwrap()
            .as_slice(),
        b"library1"
    );
    let mut record = kira_bam::io::Record::default();
    for (flags, bases, scores) in [(77, b"AC", [20, 21]), (141, b"TA", [23, 24])] {
        assert!(reader.read_record_buf(&mut record).unwrap());
        assert_eq!(u16::from(record.flags()), flags);
        assert_eq!(AsRef::<[u8]>::as_ref(record.name().unwrap()), b"q");
        assert!(record.reference_sequence_id().is_none());
        assert_eq!(record.sequence().as_ref(), bases);
        assert_eq!(record.quality_scores().as_ref(), scores);
        for (tag, expected) in [
            (Tag::UMI_SEQUENCE, b"TCT".as_slice()),
            (Tag::UMI_QUALITY_SCORES, b"347".as_slice()),
            (Tag::CELL_BARCODE_SEQUENCE, b"A".as_slice()),
            (Tag::CELL_BARCODE_QUALITY_SCORES, b"2".as_slice()),
            (Tag::SAMPLE_BARCODE_SEQUENCE, b"G".as_slice()),
            (Tag::SAMPLE_BARCODE_QUALITY_SCORES, b"1".as_slice()),
            (Tag::READ_GROUP, b"group1".as_slice()),
        ] {
            let Some(Value::String(value)) = record.data().get(&tag) else {
                panic!("missing string tag {tag:?}");
            };
            assert_eq!(value.as_slice(), expected);
        }
        assert!(record.data().get(&Tag::CELL_BARCODE_ID).is_none());
    }
    assert!(!reader.read_record_buf(&mut record).unwrap());
}

#[test]
fn rejected_ubam_template_preserves_the_previous_file() {
    let directory = tempfile::tempdir().unwrap();
    let output = directory.path().join("output.bam");
    std::fs::write(&output, "original data").unwrap();
    let result = call(
        &[
            "extract",
            "--format",
            "ubam",
            "--bc-pattern",
            "N",
            "--stdout",
            output.to_str().unwrap(),
        ],
        "@valid\nACT\n+\nIII\n@invalid\nAC-\n+\nIII\n",
    );
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("nonempty IUPAC DNA template"));
    assert_eq!(std::fs::read(&output).unwrap(), b"original data");
}

#[test]
fn a_three_prime_pattern_can_be_applied_only_to_mate_two() {
    let result = call(
        &[
            "extract",
            "--interleaved",
            "--three-prime",
            "--bc-pattern2",
            "N",
        ],
        "@read/1\nAC\n+\n12\n@read/2\nTG\n+\n34\n",
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(result.stdout, b"@read_G/1\nAC\n+\n12\n@read_G/2\nT\n+\n3\n");
}

#[test]
fn barcode_posterior_uses_prior_mass_and_respects_threshold() {
    let temp = tempfile::tempdir().unwrap();
    let whitelist = temp.path().join("whitelist.tsv");
    // P(AA | CA) = 100 / 101 when both bases have the same quality.
    std::fs::write(&whitelist, "CC\t0\nAA\t99\n").unwrap();
    let args = ["correct", "--whitelist", whitelist.to_str().unwrap()];
    let reads = "CA\t55\nAA\t55\nTT\t55\n";
    let posterior = |method, threshold| {
        let result = call(
            &[
                &args[..],
                &["--method", method, "--min-posterior", threshold],
            ]
            .concat(),
            reads,
        );
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        String::from_utf8(result.stdout).unwrap()
    };
    let accepted = posterior("cellranger", "0.975");
    let mut rows = accepted.lines();
    assert_eq!(
        rows.next(),
        Some("raw\tcorrected\tstatus\tdistance\tposterior")
    );
    let update = rows.next().unwrap();
    let (call_fields, p) = update.rsplit_once('\t').unwrap();
    assert_eq!(call_fields, "CA\tAA\tcorrected\t1");
    assert!((p.parse::<f64>().unwrap() - 100.0 / 101.0).abs() < 1e-12);
    assert_eq!(rows.next(), Some("AA\tAA\texact\t0\t"));
    assert_eq!(rows.next(), Some("TT\t\tunmatched\t\t"));
    assert!(posterior("bayesian", "0.995").contains("CA\t\tambiguous\t\t0.990099009901"));
    let legacy = call(&args, reads);
    assert!(legacy.status.success());
    assert_eq!(
        String::from_utf8(legacy.stdout).unwrap().lines().nth(1),
        Some("CA\t\tambiguous\t")
    );
}

#[test]
fn equal_posterior_ties_and_requires_real_qualities() {
    let temp = tempfile::tempdir().unwrap();
    let whitelist = temp.path().join("whitelist.tsv");
    std::fs::write(&whitelist, "AA\nCC\n").unwrap();
    let args = [
        "correct",
        "--whitelist",
        whitelist.to_str().unwrap(),
        "--method",
        "bayesian",
        "--min-posterior",
        "0",
    ];
    let result = call(&args, "CA\t55\nCA\t5I\n");
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let out = String::from_utf8(result.stdout).unwrap();
    assert!(out.contains("CA\t\tambiguous\t\t0.500000000000"));
    assert!(out.contains("CA\tAA\tcorrected\t1\t"));
    assert!(!call(&args, "CA\n").status.success());
}

fn ranked_fastq(observations: &[(&str, usize)]) -> String {
    use std::fmt::Write as _;

    let mut reads = String::new();
    let mut ordinal = 0;
    for &(barcode, copies) in observations {
        for _ in 0..copies {
            ordinal += 1;
            writeln!(
                reads,
                "@r{ordinal}\n{barcode}\n+\n{}",
                "I".repeat(barcode.len())
            )
            .unwrap();
        }
    }
    reads
}

#[test]
fn barcode_discovery_distinguishes_reads_from_distinct_umi_support() {
    let input = ranked_fastq(&[("AAA", 10), ("CAA", 2), ("CCA", 1), ("CGA", 1)]);
    let base = ["whitelist", "--bc-pattern", "CN", "--expected-cells", "1"];
    let by_reads = call(&base, &input);
    let by_umis = call(&[&base[..], &["--discovery", "top-umis"]].concat(), &input);
    assert!(by_reads.status.success());
    assert!(
        by_umis.status.success(),
        "{}",
        String::from_utf8_lossy(&by_umis.stderr)
    );
    assert_eq!(by_reads.stdout, b"A\t10\n");
    assert_eq!(by_umis.stdout, b"C\t4\n");
    assert!(
        !call(
            &[
                "whitelist",
                "--bc-pattern",
                "C",
                "--discovery",
                "top-umis",
                "--expected-cells",
                "1"
            ],
            &input
        )
        .status
        .success()
    );
}

#[test]
fn barcode_knee_retains_the_high_read_support_plateau() {
    let input = ranked_fastq(&[("AAA", 100), ("CAA", 100), ("GAA", 100), ("TAA", 1)]);
    let args = ["whitelist", "--bc-pattern", "C", "--discovery", "knee"];
    let result = call(&args, &input);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(result.stdout, b"A\t100\nC\t100\nG\t100\n");
    let flat = ranked_fastq(&[("AAA", 2), ("CAA", 2), ("GAA", 2), ("TAA", 2)]);
    let result = call(&args, &flat);
    assert!(result.status.success());
    assert_eq!(result.stdout, b"A\t2\nC\t2\nG\t2\nT\t2\n");
}

#[test]
fn barcode_only_mate_and_indexes_are_consumed_without_emitting_empty_records() {
    use kira_bam::{BamReader, io::Record};
    use noodles_sam::alignment::record::data::field::Tag;
    use noodles_sam::alignment::record_buf::data::field::Value;

    let temp = tempfile::tempdir().unwrap();
    let r2 = temp.path().join("r2.fq");
    let i1 = temp.path().join("i1.fq");
    let i2 = temp.path().join("i2.fq");
    let ubam = temp.path().join("single.bam");
    std::fs::write(&r2, "@q/2\nTGCA\n+\nHHHH\n").unwrap();
    std::fs::write(&i1, "@q\nAC\n+\n45\n").unwrap();
    std::fs::write(&i2, "@q\nGT\n+\n67\n").unwrap();
    let r1 = "@q/1\nACGT\n+\n1234\n";
    let args = [
        "extract",
        "--read2-in",
        r2.to_str().unwrap(),
        "--barcode-only",
        "r1",
        "--read-structure",
        "2C2M",
        "--index1-in",
        i1.to_str().unwrap(),
        "--index1-structure",
        "2B",
        "--index2-in",
        i2.to_str().unwrap(),
        "--index2-structure",
        "2B",
    ];
    let fastq = call(&args, r1);
    assert!(
        fastq.status.success(),
        "{}",
        String::from_utf8_lossy(&fastq.stderr)
    );
    assert_eq!(fastq.stdout, b"@q_ACGT_AC_GT/2\nTGCA\n+\nHHHH\n");

    let bam = call(
        &[
            &args[..],
            &["--format", "ubam", "--stdout", ubam.to_str().unwrap()],
        ]
        .concat(),
        r1,
    );
    assert!(
        bam.status.success(),
        "{}",
        String::from_utf8_lossy(&bam.stderr)
    );
    let mut reader = BamReader::open(&ubam).unwrap();
    let mut record = Record::default();
    assert!(reader.read_record_buf(&mut record).unwrap());
    assert!(record.flags().is_unmapped());
    assert!(!record.flags().is_segmented());
    assert_eq!(record.sequence().as_ref(), b"TGCA");
    for (tag, expected) in [
        (Tag::CELL_BARCODE_SEQUENCE, b"AC".as_slice()),
        (Tag::CELL_BARCODE_QUALITY_SCORES, b"12"),
        (Tag::UMI_SEQUENCE, b"GT"),
        (Tag::UMI_QUALITY_SCORES, b"34"),
        (Tag::SAMPLE_BARCODE_SEQUENCE, b"ACGT"),
        (Tag::SAMPLE_BARCODE_QUALITY_SCORES, b"4567"),
    ] {
        assert_eq!(
            record.data().get(&tag),
            Some(&Value::String(expected.into()))
        );
    }
    assert!(!reader.read_record_buf(&mut record).unwrap());
}

#[test]
fn index_ids_and_eof_are_validated_before_publishing_output() {
    let temp = tempfile::tempdir().unwrap();
    let index = temp.path().join("index.fq");
    let out = temp.path().join("out.fq");
    std::fs::write(&out, "previous").unwrap();
    let args = [
        "extract",
        "--bc-pattern",
        "N",
        "--stdout",
        out.to_str().unwrap(),
        "--index1-in",
        index.to_str().unwrap(),
        "--index1-structure",
        "1B",
    ];
    for (content, reason) in [
        ("@wrong\nA\n+\nI\n", "does not match"),
        ("", "ended before"),
        ("@q\nA\n+\nI\n@extra\nA\n+\nI\n", "records after"),
    ] {
        std::fs::write(&index, content).unwrap();
        let result = call(&args, "@q\nACT\n+\nIII\n");
        assert!(!result.status.success());
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(stderr.contains(reason), "{stderr}");
        assert_eq!(std::fs::read_to_string(&out).unwrap(), "previous");
    }
}

#[test]
fn interleaved_barcode_only_second_mate_keeps_the_first_template() {
    let result = call(
        &[
            "extract",
            "--interleaved",
            "--barcode-only",
            "r2",
            "--read-structure2",
            "2C2M",
        ],
        "@q/1\nTC\n+\nIJ\n@q/2\nACGT\n+\nIIII\n",
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(result.stdout, b"@q_AC_GT/1\nTC\n+\nIJ\n");
}

#[test]
fn sam_comments_keep_raw_quality_and_only_add_confident_cell_ids() {
    let temp = tempfile::tempdir().unwrap();
    let whitelist = temp.path().join("whitelist.tsv");
    std::fs::write(&whitelist, "AA\t0\nCC\t99\n").unwrap();
    let result = call(
        &[
            "extract",
            "--read-structure",
            "2C2M2B+T",
            "--barcode-output",
            "sam-comment",
            "--whitelist",
            whitelist.to_str().unwrap(),
            "--correction-method",
            "bayesian",
        ],
        concat!(
            "@read description\nCATGACGT\n+\n55345678\n",
            "@unmatched\nGGTGACGT\n+\n55345678\n",
        ),
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(
        result.stdout,
        concat!(
            "@read RX:Z:TG\tQX:Z:34\tCR:Z:CA\tCY:Z:55\tBC:Z:AC\tQT:Z:56\tCB:Z:CC\nGT\n+\n78\n",
            "@unmatched RX:Z:TG\tQX:Z:34\tCR:Z:GG\tCY:Z:55\tBC:Z:AC\tQT:Z:56\nGT\n+\n78\n",
        )
        .as_bytes()
    );
}

#[test]
fn duplex_fastq_comments_preserve_segment_order_and_quality_boundaries() {
    let result = call(
        &[
            "extract",
            "--interleaved",
            "--read-structure",
            "2M+T",
            "--read-structure2",
            "3M+T",
            "--duplex-umi",
            "--barcode-output",
            "sam-comment",
        ],
        "@q/1\nACG\n+\n123\n@q/2\nGTAC\n+\n4567\n",
    );
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    assert_eq!(
        result.stdout,
        b"@q/1 RX:Z:AC-GTA\tQX:Z:12 456\nG\n+\n3\n@q/2 RX:Z:AC-GTA\tQX:Z:12 456\nC\n+\n7\n"
    );
    let one_segment = call(
        &[
            "extract",
            "--read-structure",
            "2M+T",
            "--duplex-umi",
            "--barcode-output",
            "sam-comment",
        ],
        "@q\nACG\n+\n123\n",
    );
    assert!(!one_segment.status.success());
    assert!(String::from_utf8_lossy(&one_segment.stderr).contains("two UMI-bearing source reads"));
}
