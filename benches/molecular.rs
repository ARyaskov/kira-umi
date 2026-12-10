use std::{hint::black_box, time::Instant};

use kira_umi::{
    Hardware, PackedUmi,
    grouping::{GroupingMethod, GroupingOptions, UmiCount, group},
    neighbors::NeighborIndex,
};

fn main() {
    let hardware = Hardware::detect().expect("benchmark requires supported hardware");
    println!(
        "length\tunique_umis\tqueries\tradius\tstrategy\tbuild_ms\tquery_ms\tverified_ms\tgroup_ms\tfamilies\thits"
    );
    for (size, query_count, radius) in [
        (32, 32, 1),
        (256, 256, 1),
        (8_192, 1_024, 1),
        (65_536, 1_024, 1),
        (65_536, 1_024, 2),
    ] {
        run(hardware, size, query_count, radius);
    }
}

fn run(hardware: Hardware, size: usize, query_count: usize, radius: u8) {
    const LENGTH: usize = 12;
    let sequences: Vec<_> = (0..size)
        .map(|i| {
            let scrambled = (i as u64).wrapping_mul(0x9e3779b97f4a7c15);
            std::array::from_fn::<_, LENGTH, _>(|position| {
                b"ACGT"[((scrambled >> (position * 2)) & 3) as usize]
            })
        })
        .collect();
    let keys = sequences
        .iter()
        .map(|s| PackedUmi::encode(s).unwrap())
        .collect::<Vec<_>>();
    let counts = keys
        .iter()
        .enumerate()
        .map(|(position, &umi)| UmiCount {
            umi,
            count: 1 + if position % 8 == 0 {
                20
            } else {
                position as u64 % 3
            },
        })
        .collect::<Vec<_>>();
    let start = Instant::now();
    let index = NeighborIndex::new(hardware, &keys, radius).unwrap();
    let build_ms = start.elapsed().as_secs_f64() * 1_000.0;
    let queries = query_count.min(size);
    let mut scratch = Vec::new();
    let start = Instant::now();
    let actual: Vec<_> = keys
        .iter()
        .take(queries)
        .map(|&query| {
            index.query(black_box(query), &mut scratch).unwrap();
            scratch.sort_unstable();
            scratch.clone()
        })
        .collect();
    let query_ms = start.elapsed().as_secs_f64() * 1_000.0;
    let start = Instant::now();
    for (index, expected) in actual.iter().enumerate() {
        let query = &sequences[index];
        let oracle = sequences.iter().enumerate().filter_map(|(i, candidate)| {
            let distance = query.iter().zip(candidate).filter(|(a, b)| a != b).count();
            (distance <= usize::from(radius)).then_some(i)
        });
        assert!(expected.iter().copied().eq(oracle));
    }
    let verified_ms = start.elapsed().as_secs_f64() * 1_000.0;
    let start = Instant::now();
    let families = group(
        hardware,
        &counts,
        GroupingOptions {
            method: GroupingMethod::Directional,
            radius,
        },
    )
    .unwrap();
    let group_ms = start.elapsed().as_secs_f64() * 1_000.0;
    assert_eq!(
        families
            .iter()
            .map(|family| family.members.len())
            .sum::<usize>(),
        size
    );
    let hits = actual.iter().map(Vec::len).sum::<usize>();
    println!(
        "{LENGTH}\t{size}\t{queries}\t{radius}\t{:?}\t{build_ms:.3}\t{query_ms:.3}\t{verified_ms:.3}\t{group_ms:.3}\t{}\t{hits}",
        index.strategy(),
        families.len()
    );
}
