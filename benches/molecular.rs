use std::{hint::black_box, time::Instant};

use kira_umi::{
    Hardware, PackedUmi,
    consensus::{ConsensusOptions, SimplexConsensus, duplex},
    grouping::{GroupingMethod, GroupingOptions, UmiCount, group},
    neighbors::{NeighborIndex, QueryStats},
};

fn main() {
    let hardware = Hardware::detect().unwrap();
    println!(
        "kernel\tlength\tunique_umis\tqueries\tradius\tstrategy\tbuild_ms\tquery_ms\tverified_ms\tgroup_ms\tfamilies\thits\tbucket_lookups\tbucket_entries\tdistance_checks"
    );
    if hardware.kernel_name() != "scalar" {
        run(Hardware::scalar(), 32, 32, 1);
    }
    for (size, query_count, radius) in [
        (32, 32, 1),
        (256, 256, 1),
        (8_192, 1_024, 1),
        (65_536, 1_024, 1),
        (65_536, 1_024, 2),
        (4_096, 256, 4),
    ] {
        run(hardware, size, query_count, radius);
    }
    println!(
        "mode\tfamilies\tdepth_per_strand\tread_length\tinput_reads\tseconds\tconsensus_reads_per_second\tconsensus_bases_per_second"
    );
    for (depth, families) in [(8, 1000), (64, 500), (1024, 40)] {
        consensus_benchmark(depth, families, false);
        consensus_benchmark(depth, families, true);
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
    let mut work = QueryStats::default();
    for &key in keys.iter().take(queries) {
        let stats = index.query_with_stats(key, &mut scratch).unwrap();
        work.bucket_lookups += stats.bucket_lookups;
        work.bucket_entries += stats.bucket_entries;
        work.distance_checks += stats.distance_checks;
    }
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
        "{}\t{LENGTH}\t{size}\t{queries}\t{radius}\t{:?}\t{build_ms:.3}\t{query_ms:.3}\t{verified_ms:.3}\t{group_ms:.3}\t{}\t{hits}\t{}\t{}\t{}",
        hardware.kernel_name(),
        index.strategy(),
        families.len(),
        work.bucket_lookups,
        work.bucket_entries,
        work.distance_checks
    );
}

fn consensus_benchmark(depth: usize, families: usize, use_duplex: bool) {
    const LENGTH: usize = 150;
    let bases = std::array::from_fn::<_, LENGTH, _>(|i| b"ACGT"[i % 4]);
    let qualities = [30; LENGTH];
    let mut first = SimplexConsensus::new(ConsensusOptions::default()).unwrap();
    let mut second = SimplexConsensus::new(ConsensusOptions::default()).unwrap();
    let start = Instant::now();
    for _ in 0..families {
        first.clear();
        second.clear();
        for _ in 0..depth {
            first
                .observe(black_box(&bases), black_box(&qualities))
                .unwrap();
            if use_duplex {
                second
                    .observe(black_box(&bases), black_box(&qualities))
                    .unwrap();
            }
        }
        let forward = first.call().unwrap();
        let result = if use_duplex {
            duplex(&forward, &second.call().unwrap()).unwrap()
        } else {
            forward
        };
        assert_eq!(result.bases, bases);
        assert_eq!(result.qualities, [60; LENGTH]);
        black_box(result);
    }
    let seconds = start.elapsed().as_secs_f64();
    let consensus_reads = families as f64 / seconds;
    let strands = if use_duplex { 2 } else { 1 };
    let mode = if use_duplex { "duplex" } else { "simplex" };
    println!(
        "{mode}\t{families}\t{depth}\t{LENGTH}\t{}\t{seconds:.6}\t{consensus_reads:.0}\t{:.0}",
        families * depth * strands,
        consensus_reads * LENGTH as f64
    );
}
