use kira_umi::{
    Hardware, PackedUmi,
    grouping::{GroupingMethod, GroupingOptions, UmiCount, group},
    neighbors::{NeighborIndex, SearchStrategy},
};

fn umi(text: &str) -> PackedUmi {
    PackedUmi::encode(text.as_bytes()).unwrap()
}

#[test]
fn all_index_strategies_match_independent_byte_oracle() {
    // Include high-bit differences, repeated packed identifiers and missing queries.
    let dna: Vec<Vec<u8>> = (0..257)
        .map(|number| {
            (0..64)
                .map(|position| {
                    let code = if position % 11 < 5 {
                        (number >> (2 * (position % 11))) & 3
                    } else {
                        0
                    };
                    b"ACGT"[code]
                })
                .collect()
        })
        .collect();
    let sequences: Vec<_> = dna.iter().map(|s| PackedUmi::encode(s).unwrap()).collect();
    let hardware = Hardware::detect().unwrap();
    let mut hits = Vec::new();
    for (size, radius, strategy) in [
        (19, 0, SearchStrategy::Identity),
        (19, 1, SearchStrategy::Scan),
        (257, 2, SearchStrategy::Pigeonhole),
        (257, 3, SearchStrategy::Pigeonhole),
        (257, 4, SearchStrategy::Pigeonhole),
        (19, 64, SearchStrategy::Scan),
    ] {
        let index = NeighborIndex::new(hardware, &sequences[..size], radius).unwrap();
        assert_eq!(index.strategy(), strategy);
        for (query, packed) in dna.iter().zip(&sequences) {
            index.query(*packed, &mut hits).unwrap();
            hits.sort_unstable();
            let expected: Vec<_> = dna[..size]
                .iter()
                .enumerate()
                .filter(|(_, candidate)| {
                    candidate.iter().zip(query).filter(|(a, b)| a != b).count()
                        <= usize::from(radius)
                })
                .map(|(i, _)| i)
                .collect();
            assert_eq!(hits, expected);
        }
    }

    let short: Vec<_> = (0..96)
        .map(|i| {
            (0..4)
                .map(|p| b"ACGT"[(i >> (2 * p)) & 3])
                .collect::<Vec<_>>()
        })
        .collect();
    let packed: Vec<_> = short
        .iter()
        .map(|s| PackedUmi::encode(s).unwrap())
        .collect();
    let index = NeighborIndex::new(hardware, &packed, 1).unwrap();
    assert_eq!(index.strategy(), SearchStrategy::Substitutions);
    for (query, packed) in short.iter().zip(packed) {
        index.query(packed, &mut hits).unwrap();
        hits.sort_unstable();
        let expected: Vec<_> = short
            .iter()
            .enumerate()
            .filter(|(_, candidate)| {
                candidate.iter().zip(query).filter(|(a, b)| a != b).count() <= 1
            })
            .map(|(i, _)| i)
            .collect();
        assert_eq!(hits, expected);
    }
}

#[test]
fn clustering_adjacency_and_directional_differ_on_chain() {
    // The middle node is the second lead in adjacency even though it is
    // adjacent to the first lead. Directional can traverse the entire chain.
    let counts = [("AAA", 12), ("AAC", 6), ("ACC", 3)];
    assert_eq!(
        families(&counts, GroupingMethod::Unique),
        [["AAA"], ["AAC"], ["ACC"]]
    );
    assert_eq!(
        families(&counts, GroupingMethod::Cluster),
        [vec!["AAA", "AAC", "ACC"]]
    );
    assert_eq!(
        families(&counts, GroupingMethod::Adjacency),
        [vec!["AAA"], vec!["AAC", "ACC"]]
    );
    assert_eq!(
        families(&counts, GroupingMethod::Directional),
        [vec!["AAA", "AAC", "ACC"]]
    );
}

#[test]
fn directional_uses_one_owner_for_shared_descendants_and_stable_ties() {
    let counts = [
        ("ACC", u64::MAX),
        ("AAC", u64::MAX.div_ceil(2)),
        ("AAA", u64::MAX),
    ];
    let expected = [vec!["AAA", "AAC"], vec!["ACC"]];
    assert_eq!(families(&counts, GroupingMethod::Directional), expected);
    let mut reversed = counts;
    reversed.reverse();
    assert_eq!(families(&reversed, GroupingMethod::Directional), expected);
}

#[test]
fn percentile_uses_strict_one_percent_of_median() {
    assert_eq!(
        families(
            &[("AAA", 1), ("AAC", 100), ("ACA", 100), ("CCC", 250)],
            GroupingMethod::Percentile
        ),
        [["CCC"], ["AAC"], ["ACA"]]
    );
    assert_eq!(
        families(&[("AAA", 1), ("AAC", 199)], GroupingMethod::Percentile),
        [["AAC"]]
    );
    assert_eq!(
        families(&[("AAA", 1)], GroupingMethod::Percentile),
        [["AAA"]]
    );
}

#[test]
fn malformed_identifiers_and_groups_are_rejected() {
    assert!(PackedUmi::encode(b"AN").is_err());
    assert!(PackedUmi::encode(&[b'A'; 65]).is_err());
    assert_ne!(umi("A"), umi("AA"));
    assert!(umi("A").hamming(umi("AA")).is_err());
    assert_eq!(
        umi(&"A".repeat(64)).hamming(umi(&"T".repeat(64))).unwrap(),
        64
    );
    let hardware = Hardware::detect().unwrap();
    for counts in [
        vec![UmiCount {
            umi: umi("A"),
            count: 0,
        }],
        vec![
            UmiCount {
                umi: umi("A"),
                count: 1
            };
            2
        ],
        vec![
            UmiCount {
                umi: umi("A"),
                count: 1,
            },
            UmiCount {
                umi: umi("AA"),
                count: 1,
            },
        ],
    ] {
        assert!(group(hardware, &counts, GroupingOptions::default()).is_err());
    }
}

fn families(counts: &[(&str, u64)], method: GroupingMethod) -> Vec<Vec<String>> {
    let nodes = counts
        .iter()
        .map(|(s, count)| UmiCount {
            umi: umi(s),
            count: *count,
        })
        .collect::<Vec<_>>();
    group(
        Hardware::detect().unwrap(),
        &nodes,
        GroupingOptions { method, radius: 1 },
    )
    .unwrap()
    .iter()
    .map(|family| {
        family
            .members
            .iter()
            .map(|node| node.umi.to_string())
            .collect()
    })
    .collect()
}

#[test]
fn fgbio_adjacency_uses_floor_half_plus_one_and_edit_uses_lexical_lead() {
    let counts = [("AAA", 4), ("AAC", 3), ("ACC", 2)];
    assert_eq!(
        families(&counts, GroupingMethod::Directional),
        [vec!["AAA"], vec!["AAC", "ACC"]]
    );
    assert_eq!(
        families(&counts, GroupingMethod::FgbioAdjacency),
        [vec!["AAA", "AAC", "ACC"]]
    );
    let counts = [("AAA", 1), ("AAC", 3), ("ACC", 4)];
    assert_eq!(
        families(&counts, GroupingMethod::FgbioEdit),
        [vec!["AAA", "ACC", "AAC"]]
    );
    assert_eq!(
        families(&counts, GroupingMethod::Cluster),
        [vec!["ACC", "AAC", "AAA"]]
    );
}
