//! Exact fixed-length DNA neighborhood queries.

use crate::{Hardware, PackedUmi, SequenceError, sequence::hamming_bits};
use std::collections::HashMap;

/// Candidate generation strategy selected for a group.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SearchStrategy {
    Identity,
    Scan,
    Substitutions,
    Pigeonhole,
}

/// Work performed by one exact query. An offset can appear in several
/// block buckets but receives at most one full distance comparison.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct QueryStats {
    pub bucket_lookups: usize,
    pub bucket_entries: usize,
    pub distance_checks: usize,
}

/// Index over equal-length UMIs. Results are input offsets in arbitrary order.
/// Each matching offset is returned once, even when identifiers repeat.
pub struct NeighborIndex {
    hardware: Hardware,
    length: u8,
    radius: u8,
    keys: Vec<u128>,
    search: Search,
}

enum Search {
    Enumerate(HashMap<u128, Vec<usize>>),
    Scan,
    Blocks(Vec<Block>),
}

struct Block {
    mask: u128,
    buckets: HashMap<u128, Vec<usize>>,
}

impl Block {
    fn key(&self, bits: u128) -> u128 {
        bits & self.mask
    }
}

impl NeighborIndex {
    /// Build an index with an inclusive Hamming radius.
    pub fn new(
        hardware: Hardware,
        sequences: &[PackedUmi],
        radius: u8,
    ) -> Result<Self, SequenceError> {
        let length = sequences.first().map_or(0, |sequence| sequence.length());
        let mut keys = Vec::with_capacity(sequences.len());
        for sequence in sequences {
            if sequence.length() != length {
                return Err(SequenceError::UnequalLengths {
                    left: length,
                    right: sequence.length(),
                });
            }
            keys.push(sequence.bits());
        }
        let search = if radius == 0 || (radius == 1 && keys.len() > usize::from(length) * 6) {
            let mut index = HashMap::<_, Vec<_>>::new();
            for (offset, &bits) in keys.iter().enumerate() {
                index.entry(bits).or_default().push(offset);
            }
            Search::Enumerate(index)
        } else if radius >= 2 && radius < length && keys.len() >= 128 {
            make_blocks(&keys, length, radius).map_or(Search::Scan, Search::Blocks)
        } else {
            Search::Scan
        };
        Ok(Self {
            hardware,
            length,
            radius,
            keys,
            search,
        })
    }

    pub fn strategy(&self) -> SearchStrategy {
        match self.search {
            Search::Enumerate(_) if self.radius == 0 => SearchStrategy::Identity,
            Search::Enumerate(_) => SearchStrategy::Substitutions,
            Search::Scan => SearchStrategy::Scan,
            Search::Blocks(_) => SearchStrategy::Pigeonhole,
        }
    }

    /// Replace the output with exact matches. Retains the caller's allocation.
    pub fn query(&self, sequence: PackedUmi, output: &mut Vec<usize>) -> Result<(), SequenceError> {
        self.query_impl::<false>(sequence, output).map(|_| ())
    }

    /// Replace the output with exact matches and report work counters.
    pub fn query_with_stats(
        &self,
        sequence: PackedUmi,
        output: &mut Vec<usize>,
    ) -> Result<QueryStats, SequenceError> {
        self.query_impl::<true>(sequence, output)
    }

    fn query_impl<const STATS: bool>(
        &self,
        sequence: PackedUmi,
        output: &mut Vec<usize>,
    ) -> Result<QueryStats, SequenceError> {
        output.clear();
        let mut stats = QueryStats::default();
        if self.keys.is_empty() {
            return Ok(stats);
        }
        if sequence.length() != self.length {
            return Err(SequenceError::UnequalLengths {
                left: self.length,
                right: sequence.length(),
            });
        }
        let query = sequence.bits();
        match &self.search {
            Search::Scan => self.scan::<STATS>(query, output, &mut stats),
            Search::Enumerate(index) => {
                let mut lookup = |candidate| {
                    if STATS {
                        stats.bucket_lookups += 1;
                    }
                    if let Some(hits) = index.get(&candidate) {
                        if STATS {
                            stats.bucket_entries += hits.len();
                        }
                        output.extend(hits);
                    }
                };
                lookup(query);
                if self.radius == 1 {
                    for position in 0..self.length {
                        for substitution in 1..=3 {
                            lookup(query ^ (substitution << (2 * position)));
                        }
                    }
                }
            }
            Search::Blocks(blocks) => {
                // The build-time model estimates average work. Highly repetitive
                // individual queries can still hit an atypically dense bucket.
                let mut matches = [None; 64];
                let mut entries = 0usize;
                for (block, slot) in blocks.iter().zip(&mut matches) {
                    if STATS {
                        stats.bucket_lookups += 1;
                    }
                    *slot = block.buckets.get(&block.key(query));
                    entries = entries.saturating_add(slot.map_or(0, Vec::len));
                }
                if entries >= self.keys.len() {
                    self.scan::<STATS>(query, output, &mut stats);
                    return Ok(stats);
                }
                if STATS {
                    stats.bucket_entries = entries;
                }
                for (number, hits) in matches[..blocks.len()].iter().enumerate() {
                    if let Some(hits) = hits {
                        for &offset in *hits {
                            let candidate = self.keys[offset];
                            // The first matching block owns the candidate.
                            if blocks[..number]
                                .iter()
                                .any(|block| block.key(query) == block.key(candidate))
                            {
                                continue;
                            }
                            if STATS {
                                stats.distance_checks += 1;
                            }
                            if hamming_bits(query, candidate) <= self.radius {
                                output.push(offset);
                            }
                        }
                    }
                }
            }
        }
        Ok(stats)
    }

    fn scan<const STATS: bool>(
        &self,
        query: u128,
        output: &mut Vec<usize>,
        stats: &mut QueryStats,
    ) {
        if self.radius >= self.length {
            output.extend(0..self.keys.len());
            return;
        }
        if STATS {
            stats.distance_checks += self.keys.len();
        }
        let (pairs, remainder) = self.keys.as_chunks::<2>();
        for (index, pair) in pairs.iter().copied().enumerate() {
            let [a, b] = self.hardware.distances(query, pair);
            if a <= self.radius {
                output.push(2 * index);
            }
            if b <= self.radius {
                output.push(2 * index + 1);
            }
        }
        if let [last] = remainder
            && hamming_bits(query, *last) <= self.radius
        {
            output.push(self.keys.len() - 1);
        }
    }
}

fn make_blocks(keys: &[u128], length: u8, radius: u8) -> Option<Vec<Block>> {
    let count = usize::from(radius) + 1;
    // Place variable positions across all blocks. Constant positions do not
    // improve selectivity, so contiguous equal-width blocks can be misleading.
    let mut frequencies = [[0usize; 4]; 64];
    let sample_count = keys.len().min(256);
    let samples = |i| keys[i * (keys.len() / sample_count)];
    for i in 0..sample_count {
        let mut key = samples(i);
        for position in &mut frequencies[..usize::from(length)] {
            position[(key & 3) as usize] += 1;
            key >>= 2;
        }
    }
    let mut positions: Vec<_> = frequencies[..usize::from(length)]
        .iter()
        .enumerate()
        .map(|(position, frequency)| {
            let matching_pairs = frequency.iter().map(|n| n * n).sum::<usize>();
            (matching_pairs, position)
        })
        .collect();
    positions.sort_unstable();
    let mut masks = vec![(0u128, 0.0f64); count];
    let pairs = (sample_count * sample_count) as f64;
    for (i, (matching_pairs, position)) in positions.into_iter().enumerate() {
        let block = if i < count {
            i
        } else {
            (0..count)
                .max_by(|&a, &b| masks[a].1.total_cmp(&masks[b].1))
                .unwrap()
        };
        masks[block].0 |= 3u128 << (2 * position);
        masks[block].1 += (matching_pairs as f64 / pairs).ln();
    }

    // Measure joint collisions on the sample to account for correlation
    // between positions. Skip the index when expected entries rival a scan.
    let mut collision_pairs = 0usize;
    for &(mask, _) in &masks {
        let mut buckets = HashMap::<_, usize>::new();
        for i in 0..sample_count {
            let size = buckets.entry(samples(i) & mask).or_default();
            collision_pairs += 2 * *size + 1;
            *size += 1;
        }
        if collision_pairs * 2 >= sample_count * sample_count {
            return None;
        }
    }

    Some(
        masks
            .into_iter()
            .map(|(mask, _)| {
                let mut block = Block {
                    mask,
                    buckets: HashMap::new(),
                };
                for (offset, &bits) in keys.iter().enumerate() {
                    block
                        .buckets
                        .entry(block.key(bits))
                        .or_default()
                        .push(offset);
                }
                block
            })
            .collect(),
    )
}
