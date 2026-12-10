#![no_main]

use kira_umi::{Hardware, PackedUmi, neighbors::NeighborIndex};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some((&control, encoded)) = data.split_first() else {
        return;
    };
    let hardware = Hardware::detect().unwrap();
    let length = usize::from(control >> 4) + 1;
    let radius = control & 15;
    let sequences: Vec<_> = encoded
        .chunks_exact(length)
        .take(200)
        .map(|sequence| {
            sequence
                .iter()
                .map(|&base| b"ACGT"[usize::from(base & 3)])
                .collect::<Vec<_>>()
        })
        .collect();
    let packed = sequences
        .iter()
        .map(|sequence| PackedUmi::encode(sequence).unwrap())
        .collect::<Vec<_>>();
    let index = NeighborIndex::new(hardware, &packed, radius).unwrap();
    let mut hits = Vec::new();
    for (bytes, &query) in sequences.iter().zip(&packed).take(8) {
        index.query(query, &mut hits).unwrap();
        hits.sort_unstable();
        let expected = sequences
            .iter()
            .enumerate()
            .filter_map(|(offset, sequence)| {
                let distance = bytes.iter().zip(sequence).filter(|(a, b)| a != b).count();
                (distance <= usize::from(radius)).then_some(offset)
            });
        assert!(hits.iter().copied().eq(expected));
    }
});
