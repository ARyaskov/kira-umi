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

#[test]
fn radius_four_uses_selective_blocks_and_keeps_repeat_offsets() {
    use kira_umi::neighbors::SearchStrategy;

    let inputs: Vec<_> = (0..514_u64)
        .map(|offset| {
            let mut bits = (offset % 512).wrapping_mul(0x9e3779b97f4a7c15);
            let mut key = [b'A'; 64];
            // All variability is concentrated in half of the sequence.
            for base in &mut key[..32] {
                *base = b"ACGT"[(bits & 3) as usize];
                bits >>= 2;
            }
            key
        })
        .collect();
    let packed: Vec<_> = inputs
        .iter()
        .map(|key| PackedUmi::encode(key).unwrap())
        .collect();
    let index = NeighborIndex::new(Hardware::scalar(), &packed, 4).unwrap();
    assert_eq!(index.strategy(), SearchStrategy::Pigeonhole);
    for i in [0, 1, 128, 257, 511] {
        let expected: Vec<_> = inputs
            .iter()
            .enumerate()
            .filter_map(|(offset, key)| {
                let distance = inputs[i].iter().zip(key).filter(|(a, b)| a != b).count();
                (distance <= 4).then_some(offset)
            })
            .collect();
        let mut output = Vec::new();
        let stats = index.query_with_stats(packed[i], &mut output).unwrap();
        output.sort_unstable();
        assert_eq!(output, expected);
        assert_eq!(stats.bucket_lookups, 5);
        assert!(stats.distance_checks < 100 && stats.distance_checks >= output.len());
    }
}

#[test]
fn saturated_radius_needs_no_distance_checks() {
    let value = PackedUmi::encode(b"AC").unwrap();
    let alternate = PackedUmi::encode(b"TA").unwrap();
    let index =
        NeighborIndex::new(Hardware::scalar(), &[value, alternate, value], u8::MAX).unwrap();
    let mut result = Vec::new();
    let stats = index.query_with_stats(value, &mut result).unwrap();
    assert_eq!(result, [0, 1, 2]);
    assert_eq!(stats.distance_checks, 0);
}

#[test]
fn pbmc_scalar_and_runtime_kernels_find_the_same_single_substitution() {
    let keys: Vec<_> = include_str!("fixtures/pbmc/umis.tsv")
        .lines()
        .skip(1)
        .map(|row| PackedUmi::encode(row.split('\t').nth(4).unwrap().as_bytes()).unwrap())
        .collect();
    let scalar = Hardware::scalar();
    assert_eq!(scalar.kernel_name(), "scalar");
    for hardware in [scalar, Hardware::detect().unwrap()] {
        let index = NeighborIndex::new(hardware, &keys, 1).unwrap();
        let mut found = Vec::new();
        for (query, expected) in keys.iter().zip([&[0][..], &[1, 2], &[1, 2]]) {
            index.query(*query, &mut found).unwrap();
            found.sort_unstable();
            assert_eq!(found, expected, "{}", hardware.kernel_name());
        }
    }
}
