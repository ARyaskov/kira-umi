#![cfg(feature = "cli")]

use flate2::read::GzDecoder;
use kira_matrix::market::{MarketMatrix, read_matrix_market};
use std::{
    fs,
    io::{BufReader, Read},
    process::Command,
};

#[test]
fn exact_labeled_mex_round_trips_through_kira_readers() {
    let tmp = tempfile::tempdir().unwrap();
    let map = tmp.path().join("features.tsv");
    let counts = tmp.path().join("counts.tsv");
    fs::write(
        &map,
        "g2\tMT-ND1\tGene Expression\ng1\tACTB\tGene Expression\ng3\tCD3\tAntibody Capture\n",
    )
    .unwrap();
    fs::write(
        &counts,
        concat!(
            "sample\tlibrary\tcell\tfeature\tmolecules\tobserved_reads\tretained_reads\n",
            "s:a\tl1\t001\tg1\t16777217\t16777217\t16777217\n",
            "s:a\tl1\t001\tg2\t2\t2\t2\n",
            "s:a\tl2\t001\tg3\t7\t7\t7\n"
        ),
    )
    .unwrap();
    for gzip in [false, true] {
        let out = tmp.path().join(if gzip { "compressed" } else { "plain" });
        let mut command = Command::new(env!("CARGO_BIN_EXE_kira-umi"));
        command
            .args(["matrix", "--feature-map"])
            .arg(&map)
            .arg("--stdin")
            .arg(&counts)
            .arg("--output-dir")
            .arg(&out);
        if gzip {
            command.arg("--gzip");
        }
        assert!(command.status().unwrap().success());
        let reader = kira_scio::Reader::new(&out);
        let data = reader.read_typed::<u64>().unwrap();
        assert_eq!(data.metadata.gene_ids, ["g2", "g1", "g3"]);
        assert_eq!(data.metadata.gene_symbols, ["MT-ND1", "ACTB", "CD3"]);
        assert_eq!(data.metadata.feature_types.unwrap()[2], "Antibody Capture");
        assert_eq!(data.metadata.barcodes, ["s%3Aa:l1:001", "s%3Aa:l2:001"]);
        assert_eq!(data.matrix.col_ptr(), [0, 2, 3]);
        assert_eq!(data.matrix.row_idx(), [0, 1, 2]);
        assert_eq!(reader.read_mtx_counts().unwrap().values(), [2, 16777217, 7]);
        let open = |file: &str| -> Box<dyn Read> {
            if gzip {
                Box::new(GzDecoder::new(
                    fs::File::open(out.join(format!("{file}.gz"))).unwrap(),
                ))
            } else {
                Box::new(fs::File::open(out.join(file)).unwrap())
            }
        };
        let mut cells = String::new();
        open("cell_metadata.tsv")
            .read_to_string(&mut cells)
            .unwrap();
        assert_eq!(
            cells,
            "barcode\tsample\tlibrary\tcell\ns%3Aa:l1:001\ts:a\tl1\t001\ns%3Aa:l2:001\ts:a\tl2\t001\n"
        );
        let MarketMatrix::Unsigned(matrix) =
            read_matrix_market(BufReader::new(open("matrix.mtx")), Default::default()).unwrap()
        else {
            panic!("expected integer counts")
        };
        for (row, pair) in [[2, 0], [16777217, 0], [0, 7]].into_iter().enumerate() {
            for (col, value) in pair.into_iter().enumerate() {
                assert_eq!(matrix.view().get(row as u64, col as u64).unwrap(), value);
            }
        }
    }
    for invalid in ["g1\tone\tRNA\ng1\ttwo\tRNA\n", "g1\tone\tRNA\n"] {
        let out = tmp.path().join("invalid");
        fs::write(&map, invalid).unwrap();
        let result = Command::new(env!("CARGO_BIN_EXE_kira-umi"))
            .args(["matrix", "--feature-map"])
            .arg(&map)
            .arg("--stdin")
            .arg(&counts)
            .arg("--output-dir")
            .arg(&out)
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(!out.exists());
    }
}
