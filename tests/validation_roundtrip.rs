#![cfg(feature = "cli")]

use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
    fs,
    path::Path,
    process::Command,
};

use kira_bam::{BamReader, io::Record};
use kira_scio::{Marginals, Reader};
use kira_umi::alignment::string_tag;
use noodles_sam::alignment::record::data::field::Tag;

fn run(root: &Path, args: &[&str]) {
    let result = Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .args(args)
        .current_dir(root)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
}

#[test]
fn alignment_roundtrip_preserves_core_fields_and_auxiliary_payload() {
    let scratch = tempfile::tempdir().unwrap();
    let root = scratch.path();
    let reference = "A".repeat(100);
    fs::write(
        root.join("ref.fa"),
        format!(">chr1\n{reference}\n>chr2\n{reference}\n"),
    )
    .unwrap();
    fs::write(
        root.join("ref.fa.fai"),
        "chr1\t100\t6\t100\t101\nchr2\t100\t113\t100\t101\n",
    )
    .unwrap();
    let input = concat!(
        "@HD\tVN:1.6\tSO:unsorted\n",
        "@SQ\tSN:chr1\tLN:100\n",
        "@SQ\tSN:chr2\tLN:100\n",
        "@RG\tID:lane\tSM:sample\tLB:library\n",
        "pair_ACGT\t99\tchr1\t10\t47\t1S2M1I2M1D1M\t=\t30\t24\tTAAAAAA\tABCDEFG\t",
        "RX:Z:ACGT\tQX:Z:ABCD\tCB:Z:CTAG\tRG:Z:lane\tMI:Z:family\tNM:i:2\tMD:Z:4^A1\t",
        "XA:B:s,-5,25\tXB:A:p\tXC:f:1.25\tXD:H:00AB\n",
        "pair_ACGT\t1171\tchr1\t30\t29\t4M\t=\t10\t-24\tAAAA\tDCBA\t",
        "RX:Z:ACGT\tQX:Z:ABCD\tCB:Z:CTAG\tRG:Z:lane\tMI:Z:family\tNM:i:0\tMD:Z:4\n",
        "alternate_TGCA\t256\tchr2\t12\t12\t1M\t*\t0\t0\tA\t5\t",
        "RX:Z:TGCA\tQX:Z:DEFG\tRG:Z:lane\tNM:i:0\tMD:Z:1\n",
    );
    fs::write(root.join("source.sam"), input).unwrap();
    let mut output_sam = ["after-bam.sam", "after-cram.sam"].into_iter();
    for (source, destination) in [
        ("source.sam", "first.bam"),
        ("first.bam", output_sam.next().unwrap()),
        ("after-bam.sam", "middle.cram"),
        ("middle.cram", "last.bam"),
        ("last.bam", output_sam.next().unwrap()),
    ] {
        // RX already matches the name. This exercises the public, idempotent
        // copy path without intentionally modifying any alignment fields.
        run(
            root,
            &[
                "copy-umi",
                "--stdin",
                source,
                "--stdout",
                destination,
                "--reference",
                "ref.fa",
            ],
        );
    }
    let expected = sam_records(input);
    for file in ["after-bam.sam", "after-cram.sam"] {
        let actual = fs::read_to_string(root.join(file)).unwrap();
        assert_eq!(sam_records(&actual), expected, "{file}");
        assert!(
            actual
                .lines()
                .any(|line| line == "@RG\tID:lane\tSM:sample\tLB:library")
        );
    }
}

type SamRow<'a> = (&'a str, BTreeSet<&'a str>);

fn sam_records(sam: &str) -> Vec<SamRow<'_>> {
    sam.lines()
        .filter(|line| !line.starts_with('@'))
        .map(|line| {
            let mut fields = line.splitn(12, '\t');
            let core_width = fields.by_ref().take(11).map(str::len).sum::<usize>() + 10;
            let tags = fields.next().unwrap().split('\t').collect();
            (&line[..core_width], tags)
        })
        .collect()
}

const CELL_A: &str = "ACGTACGTACGTACGT";
const CELL_A_ERROR: &str = "TCGTACGTACGTACGT";
const CELL_B: &str = "TGCATGCATGCATGCA";
const UMI: &str = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
const UMI_ERROR: &str = "TCGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
const OTHER_UMI: &str = "GGGGACGTACGTACGTACGTACGTACGTACGTACGTACGT";

const READS: [(&str, &str, &str, usize); 10] = [
    ("a_mt1", CELL_A, UMI, 10),
    ("a_mt2", CELL_A, UMI, 10),
    ("a_mt3", CELL_A_ERROR, UMI, 10),
    ("a_mt_error", CELL_A, UMI_ERROR, 10),
    ("a_act1", CELL_A, UMI, 40),
    ("a_act2", CELL_A, UMI, 40),
    ("a_act3", CELL_A, OTHER_UMI, 40),
    ("b_mt1", CELL_B, UMI, 10),
    ("b_mt2", CELL_B, UMI, 10),
    ("b_mt3", CELL_B, OTHER_UMI, 10),
];

#[test]
fn fastq_to_molecular_counts_and_named_qc_survives_input_reordering() {
    let expected_families = BTreeSet::from([
        family(["a_mt1", "a_mt2", "a_mt3", "a_mt_error"]),
        family(["a_act1", "a_act2"]),
        family(["a_act3"]),
        family(["b_mt1", "b_mt2"]),
        family(["b_mt3"]),
    ]);
    for reverse in [false, true] {
        let scratch = tempfile::tempdir().unwrap();
        let root = scratch.path();
        let mut records = READS;
        if reverse {
            records.reverse();
        }
        let mut fastq = String::new();
        let tag_quality = "I".repeat(56);
        for (name, cell, umi, _) in records {
            writeln!(fastq, "@{name}\n{cell}{umi}ACGT\n+\n{tag_quality}FABC").unwrap();
        }
        fs::write(root.join("reads.fq"), fastq).unwrap();
        fs::write(root.join("whitelist.tsv"), format!("{CELL_B}\n{CELL_A}\n")).unwrap();
        fs::write(
            root.join("genes.gtf"),
            concat!(
                "chr1\tfixture\texon\t40\t49\t.\t+\t.\tgene_id \"g-act\";\n",
                "chr1\tfixture\texon\t10\t19\t.\t+\t.\tgene_id \"g-mt\";\n",
            ),
        )
        .unwrap();
        fs::write(
            root.join("features.tsv"),
            concat!(
                "g-mt\tMT-ND1\tGene Expression\n",
                "g-zero\tUNOBSERVED\tGene Expression\n",
                "g-act\tACTB\tGene Expression\n",
            ),
        )
        .unwrap();
        run(
            root,
            &[
                "extract",
                "--stdin",
                "reads.fq",
                "--stdout",
                "unmapped.bam",
                "--read-structure",
                "16C40M+T",
                "--format",
                "ubam",
                "--whitelist",
                "whitelist.tsv",
                "--read-group",
                "lane",
                "--sample-name",
                "sample",
                "--library-name",
                "library",
            ],
        );
        place_fixture_reads(root, &records);
        run(
            root,
            &[
                "group",
                "--stdin",
                "placed.sam",
                "--stdout",
                "grouped.bam",
                "--per-cell",
                "--strict-namespace",
            ],
        );
        assert_eq!(family_members(root), expected_families, "reverse={reverse}");
        run(
            root,
            &[
                "count",
                "--stdin",
                "grouped.bam",
                "--annotation",
                "genes.gtf",
                "--per-cell",
                "--strict-namespace",
                "--matrix-dir",
                "matrix",
                "--feature-map",
                "features.tsv",
                "--gzip",
                "--threads",
                "2",
                "--memory-budget",
                "4096",
                "--max-entries",
                "2",
            ],
        );
        assert_matrix_and_qc(root);
    }
}

fn place_fixture_reads(root: &Path, expected: &[(&str, &str, &str, usize)]) {
    let mut reader = BamReader::open(root.join("unmapped.bam")).unwrap();
    let mut record = Record::default();
    let mut sam =
        String::from("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n@RG\tID:lane\tSM:sample\tLB:library\n");
    for &(name, raw_cell, umi, position) in expected {
        assert!(
            reader.read_record_buf(&mut record).unwrap(),
            "expected {name}"
        );
        assert_eq!(record.name().unwrap(), name.as_bytes());
        assert!(record.flags().is_unmapped());
        assert_eq!(record.sequence().as_ref(), b"ACGT");
        assert_eq!(record.quality_scores().as_ref(), &[37, 32, 33, 34]);
        let barcode =
            |tag| std::str::from_utf8(string_tag(&record, tag).unwrap().unwrap()).unwrap();
        let corrected = barcode(Tag::CELL_BARCODE_ID);
        let raw_umi = barcode(Tag::UMI_SEQUENCE);
        assert_eq!(barcode(Tag::READ_GROUP), "lane");
        assert_eq!(barcode(Tag::CELL_BARCODE_SEQUENCE), raw_cell);
        assert_eq!(barcode(Tag::CELL_BARCODE_QUALITY_SCORES), "I".repeat(16));
        assert_eq!(
            corrected,
            if raw_cell == CELL_A_ERROR {
                CELL_A
            } else {
                raw_cell
            }
        );
        assert_eq!(raw_umi, umi);
        assert_eq!(barcode(Tag::UMI_QUALITY_SCORES), "I".repeat(40));
        // Insert known coordinate truth while carrying over the extracted tags.
        // Every read has the same template, so an aligner cannot infer these loci.
        writeln!(
            sam,
            "{name}\t0\tchr1\t{position}\t60\t4M\t*\t0\t0\tACGT\tFABC\tRG:Z:lane\tRX:Z:{raw_umi}\tCB:Z:{corrected}",
        )
        .unwrap();
    }
    assert!(!reader.read_record_buf(&mut record).unwrap());
    fs::write(root.join("placed.sam"), sam).unwrap();
}

fn family<const N: usize>(names: [&str; N]) -> BTreeSet<String> {
    names.into_iter().map(str::to_owned).collect()
}

fn family_members(root: &Path) -> BTreeSet<BTreeSet<String>> {
    let mut groups = BTreeMap::<Vec<u8>, BTreeSet<String>>::new();
    let mut names = BTreeSet::new();
    let mut reader = BamReader::open(root.join("grouped.bam")).unwrap();
    let mut record = Record::default();
    while reader.read_record_buf(&mut record).unwrap() {
        let name = record.name().unwrap().to_string();
        let id = string_tag(&record, Tag::UMI_ID).unwrap().unwrap();
        assert!(names.insert(name.clone()), "repeated read in grouped BAM");
        groups.entry(id.to_vec()).or_default().insert(name);
    }
    groups.into_values().collect()
}

fn assert_matrix_and_qc(root: &Path) {
    let data = Reader::new(root.join("matrix"))
        .read_typed::<u64>()
        .unwrap();
    let matrix = &data.matrix;
    assert_eq!((matrix.n_genes(), matrix.n_cells()), (3, 2));
    assert_eq!(data.metadata.gene_ids, ["g-mt", "g-zero", "g-act"]);
    assert_eq!(data.metadata.gene_symbols, ["MT-ND1", "UNOBSERVED", "ACTB"]);
    let marginals = Marginals::from_matrix(matrix);
    let mito_fraction = Marginals::fraction_in_gene_set(
        matrix,
        &data
            .metadata
            .gene_symbols
            .iter()
            .map(|symbol| symbol.starts_with("MT-"))
            .collect::<Vec<_>>(),
    )
    .unwrap();
    let mut observed = BTreeMap::new();
    for (col, cell) in data.metadata.barcodes.iter().enumerate() {
        let start = matrix.col_ptr()[col] as usize;
        let end = matrix.col_ptr()[col + 1] as usize;
        let pairs = (start..end)
            .map(|i| {
                let gene = data.metadata.gene_ids[matrix.row_idx()[i] as usize].as_str();
                (gene, matrix.values()[i])
            })
            .collect::<BTreeMap<_, _>>();
        let total = marginals.exact_cell_totals.as_ref().unwrap()[col];
        observed.insert(
            cell.as_str(),
            (
                pairs,
                total,
                marginals.cell_n_features[col],
                mito_fraction[col],
            ),
        );
    }
    let a = format!("sample:library:{CELL_A}");
    let b = format!("sample:library:{CELL_B}");
    assert_eq!(
        observed,
        BTreeMap::from([
            (
                a.as_str(),
                (BTreeMap::from([("g-mt", 1), ("g-act", 2)]), 3, 2, 1.0 / 3.0)
            ),
            (b.as_str(), (BTreeMap::from([("g-mt", 2)]), 2, 1, 1.0)),
        ]),
    );
    assert_eq!(marginals.exact_gene_totals.unwrap(), [3, 0, 2]);
    assert_eq!(marginals.gene_n_cells, [2, 0, 1]);
}

#[test]
fn raw_umi_audit_is_order_independent_and_marks_lost_gene_conflicts() {
    let root = tempfile::tempdir().unwrap();
    let d = root.path();
    let header = "@SQ\tSN:chr1\tLN:100\n";
    let mut rows: Vec<_> = [
        ("a", "AAA"),
        ("a", "AAA"),
        ("a", "AAC"),
        ("b", "AAA"),
        ("b", "CCC"),
    ]
    .into_iter()
    .enumerate()
    .map(|(i, (gene, umi))| {
        format!("q{i}\t0\tchr1\t1\t60\t1M\t*\t0\t0\tA\tI\tCB:Z:c\tGX:Z:{gene}\tUR:Z:{umi}\n")
    })
    .collect();
    let args = [
        "count",
        "--stdin",
        "raw.sam",
        "--count-profile",
        "cellranger",
        "--umi-tag",
        "UR",
        "--umi-audit",
        "audit.tsv",
    ];
    for mode in [
        &[][..],
        &[
            "--threads",
            "2",
            "--max-entries",
            "1",
            "--memory-budget",
            "2048",
        ],
    ] {
        fs::write(d.join("raw.sam"), format!("{header}{}", rows.concat())).unwrap();
        run(d, &[&args[..], mode].concat());
        assert_eq!(
            fs::read_to_string(d.join("audit.tsv")).unwrap(),
            concat!(
                "sample\tlibrary\tcell\tfeature\traw\tcorrected\treads\n",
                "*\t*\tc\ta\tAAA\tAAA\t2\n",
                "*\t*\tc\ta\tAAC\tAAA\t1\n",
                "*\t*\tc\tb\tAAA\t\t1\n",
                "*\t*\tc\tb\tCCC\tCCC\t1\n"
            )
        );
        rows.reverse();
    }
    let prior = fs::read(d.join("audit.tsv")).unwrap();
    for destination in ["--qc-json", "--stdout"] {
        let result = Command::new(env!("CARGO_BIN_EXE_kira-umi"))
            .current_dir(d)
            .args(args)
            .args([destination, "./audit.tsv"])
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert_eq!(fs::read(d.join("audit.tsv")).unwrap(), prior);
    }
}
