use kira_umi::{Hardware, PackedUmi, neighbors::NeighborIndex};

#[test]
fn scalar_and_detected_kernels_match_a_byte_oracle_across_word_boundaries() {
    let source = [b'A'; 64];
    let keys: Vec<_> = (0..64)
        .map(|position| {
            let mut variant = source;
            variant[position] = b'T';
            if position % 3 == 0 {
                variant[(position + 31) % 64] = b'C';
            }
            variant
        })
        .collect();
    let packed: Vec<_> = keys
        .iter()
        .map(|key| PackedUmi::encode(key).unwrap())
        .collect();
    let mut output = Vec::new();
    let query = PackedUmi::encode(&source).unwrap();
    let expected: Vec<_> = keys
        .iter()
        .enumerate()
        .filter_map(|(offset, key)| {
            let distance = source.iter().zip(key).filter(|(a, b)| a != b).count();
            (distance <= 1).then_some(offset)
        })
        .collect();

    for hardware in [Hardware::scalar(), Hardware::detect().unwrap()] {
        let index = NeighborIndex::new(hardware, &packed, 1).unwrap();
        index.query(query, &mut output).unwrap();
        assert_eq!(output, expected, "{}", hardware.kernel_name());
    }
}
