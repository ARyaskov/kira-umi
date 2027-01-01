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
