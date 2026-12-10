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
    shift: u8,
    mask: u128,
    buckets: HashMap<u128, Vec<usize>>,
}

impl Block {
    fn key(&self, bits: u128) -> u128 {
        (bits >> self.shift) & self.mask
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
        } else if (2..=3).contains(&radius) && radius < length && keys.len() >= 128 {
            let count = radius + 1;
            let blocks = (0..count)
                .map(|block| {
                    let start = u16::from(length) * u16::from(block) / u16::from(count);
                    let end = u16::from(length) * u16::from(block + 1) / u16::from(count);
                    let mut block = Block {
                        shift: (2 * start) as u8,
                        mask: (1u128 << (2 * (end - start))) - 1,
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
                .collect();
            Search::Blocks(blocks)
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
        output.clear();
        if self.keys.is_empty() {
            return Ok(());
        }
        if sequence.length() != self.length {
            return Err(SequenceError::UnequalLengths {
                left: self.length,
                right: sequence.length(),
            });
        }
        let query = sequence.bits();
        match &self.search {
            Search::Scan => {
                if self.radius >= self.length {
                    output.extend(0..self.keys.len());
                    return Ok(());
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
            Search::Enumerate(index) => {
                if let Some(exact) = index.get(&query) {
                    output.extend(exact);
                }
                if self.radius == 1 {
                    for position in 0..self.length {
                        for substitution in 1..=3 {
                            if let Some(hits) =
                                index.get(&(query ^ (substitution << (2 * position))))
                            {
                                output.extend(hits);
                            }
                        }
                    }
                }
            }
            Search::Blocks(blocks) => {
                for (number, block) in blocks.iter().enumerate() {
                    if let Some(hits) = block.buckets.get(&block.key(query)) {
                        output.extend(hits.iter().copied().filter(|&offset| {
                            let candidate = self.keys[offset];
                            // Only the first matching block owns a candidate.
                            !blocks[..number]
                                .iter()
                                .any(|block| block.key(query) == block.key(candidate))
                                && hamming_bits(query, candidate) <= self.radius
                        }));
                    }
                }
            }
        }
        Ok(())
    }
}
