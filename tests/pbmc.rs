use kira_umi::{
    Hardware, PackedUmi,
    counting::MoleculeCounter,
    grouping::{GroupingMethod, GroupingOptions},
};

const TABLE: &str = include_str!("fixtures/pbmc/umis.tsv");

#[test]
fn pbmc_library_counts_raw_and_directional_families() {
    let mut counter = MoleculeCounter::new(3);
    for row in TABLE.lines().skip(1) {
        let fields: Vec<_> = row.split('\t').collect();
        assert_eq!(&fields[2..4], ["AAAGAACGTCTGCAAT", "ENSG00000205581"]);
        counter
            .observe(
                PackedUmi::encode(fields[4].as_bytes()).unwrap(),
                fields[5].parse().unwrap(),
            )
            .unwrap();
    }
    for (method, molecules) in [
        (GroupingMethod::Unique, 3),
        (GroupingMethod::Directional, 2),
    ] {
        let counts = counter
            .count(
                Hardware::detect().unwrap(),
                GroupingOptions { method, radius: 1 },
            )
            .unwrap();
        assert_eq!(
            (
                counts.observed_reads,
                counts.retained_reads,
                counts.molecules
            ),
            (6, 6, molecules)
        );
    }
}

#[cfg(feature = "cli")]
#[test]
fn pbmc_cli_keeps_the_cell_and_feature_on_count_tab() {
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .args([
            "count-tab",
            "--stdin",
            "tests/fixtures/pbmc/umis.tsv",
            "--method",
            "directional",
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    assert_eq!(
        String::from_utf8(output.stdout)
            .unwrap()
            .lines()
            .skip(1)
            .collect::<Vec<_>>(),
        ["*\t*\tAAAGAACGTCTGCAAT\tENSG00000205581\t2\t6\t6"]
    );
}

#[cfg(feature = "bam")]
#[test]
fn pbmc_alignment_api_recovers_the_observed_umis_and_reverse_ends() {
    use kira_umi::alignment::{five_prime, required_tag};
    use noodles_sam::alignment::record::data::field::Tag;
    use std::collections::BTreeMap;

    let mut reader = kira_bam::BamReader::open("tests/fixtures/pbmc/reads.sam").unwrap();
    let mut record = kira_bam::io::Record::default();
    let mut support = BTreeMap::new();
    let mut positions = Vec::new();
    while reader.read_record_buf(&mut record).unwrap() {
        let end = five_prime(&record).unwrap();
        assert!(end.reverse);
        positions.push(end.position);
        let tag = |name| required_tag(&record, Tag::from(name)).unwrap();
        assert_eq!(tag(*b"CB"), b"AAAGAACGTCTGCAAT");
        assert_eq!(tag(*b"GX"), b"ENSG00000205581");
        *support
            .entry(PackedUmi::encode(tag(*b"UR")).unwrap())
            .or_insert(0) += 1;
    }
    assert_eq!(
        positions,
        [39342457, 39342508, 39342519, 39342519, 39342536, 39342557]
    );
    let expected: BTreeMap<_, u32> = TABLE
        .lines()
        .skip(1)
        .map(|line| {
            let (umi, n) = line.rsplit_once('\t').unwrap();
            (
                PackedUmi::encode(umi.rsplit('\t').next().unwrap().as_bytes()).unwrap(),
                n.parse().unwrap(),
            )
        })
        .collect();
    assert_eq!(support, expected);
}

#[cfg(feature = "cli")]
#[test]
fn pbmc_annotation_recovers_the_star_gene_without_gx() {
    let scratch = tempfile::tempdir().unwrap();
    let input = scratch.path().join("untagged.sam");
    let sam = include_str!("fixtures/pbmc/reads.sam").replace("\tGX:Z:ENSG00000205581", "");
    assert!(!sam.contains("GX:"));
    std::fs::write(&input, sam).unwrap();
    let output = std::process::Command::new(env!("CARGO_BIN_EXE_kira-umi"))
        .args(["count", "--stdin"])
        .arg(input)
        .args([
            "--annotation",
            "tests/fixtures/pbmc/exon.gtf",
            "--annotation-policy",
            "transcript",
            "--strandedness",
            "forward",
            "--umi-tag",
            "UR",
            "--per-cell",
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{output:?}");
    let text = String::from_utf8(output.stdout).unwrap();
    assert_eq!(
        text.lines().skip(1).collect::<Vec<_>>(),
        ["*\t*\tAAAGAACGTCTGCAAT\tENSG00000205581\t2\t6\t6"]
    );
}

#[cfg(feature = "cli")]
#[test]
fn pbmc_molecular_bam_preserves_alleles_and_family_support() {
    use noodles_sam::alignment::record::data::field::Tag;
    use std::process::Command;

    let dir = tempfile::tempdir().unwrap();
    let grouped = dir.path().join("grouped.bam");
    let families = dir.path().join("families.bam");
    let umi = env!("CARGO_BIN_EXE_kira-umi");
    let group = Command::new(umi)
        .args([
            "group",
            "--stdin",
            "tests/fixtures/pbmc/molecular.sam",
            "--per-cell",
            "--umi-tag",
            "UR",
            "--method",
            "unique",
            "--stdout",
        ])
        .arg(&grouped)
        .output()
        .unwrap();
    assert!(group.status.success(), "{group:?}");
    let consensus = Command::new(umi)
        .args(["molecular-bam", "grouped", "--stdin"])
        .arg(grouped)
        .arg("--stdout")
        .arg(&families)
        .output()
        .unwrap();
    assert!(consensus.status.success(), "{consensus:?}");

    let mut reader = kira_bam::BamReader::open(families).unwrap();
    let mut record = kira_bam::io::Record::default();
    let mut support = std::collections::BTreeMap::new();
    while reader.read_record_buf(&mut record).unwrap() {
        assert_eq!(record.reference_sequence_id(), Some(0));
        // The fixture spans position 111 with a single ungapped 91M block.
        let offset = 111 - record.alignment_start().unwrap().get();
        let base = record.sequence().as_ref()[offset];
        let templates = record
            .data()
            .get(&Tag::from(*b"za"))
            .unwrap()
            .as_int()
            .unwrap();
        let (molecules, reads) = support.entry(base).or_insert((0, 0));
        *molecules += 1;
        *reads += templates;
    }
    assert_eq!(
        support,
        std::collections::BTreeMap::from([(b'C', (4, 8)), (b'T', (5, 11))])
    );
}
