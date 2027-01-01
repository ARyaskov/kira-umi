//! Native molecular consensus over observations in a shared coordinate frame.

use std::{error::Error, fmt};

const MAX_PHRED: u8 = 93;
const SCALE: f64 = 1_000_000.0;
const BASES: [u8; 4] = *b"ACGT";

#[derive(Clone, Copy, Debug)]
pub struct ConsensusOptions {
    pub min_base_quality: u8,
    pub min_reads: u64,
    pub min_depth: u64,
    pub max_quality: u8,
}

impl Default for ConsensusOptions {
    fn default() -> Self {
        Self {
            min_base_quality: 2,
            min_reads: 2,
            min_depth: 2,
            max_quality: 60,
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ConsensusRead {
    pub bases: Vec<u8>,
    /// Numeric Phred qualities.
    pub qualities: Vec<u8>,
    pub depth: Vec<u64>,
    pub disagreements: Vec<u64>,
    pub reads: u64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ConsensusError {
    InvalidOptions,
    InvalidObservation,
    DifferentLayouts,
    Overflow,
}

impl fmt::Display for ConsensusError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::InvalidOptions => "consensus requires minimum base quality 2 to 93, maximum 0 to 93, and positive read/depth thresholds",
            Self::InvalidObservation => "expected A/C/G/T/N bases and one Phred quality (0 to 93) per position",
            Self::DifferentLayouts => "consensus observations must have the same nonempty, ungapped coordinate layout",
            Self::Overflow => "consensus evidence exceeded its integer representation",
        })
    }
}

impl Error for ConsensusError {}

#[derive(Clone, Default)]
struct Column {
    weights: [u64; 4],
    support: [u64; 4],
    depth: u64,
}

/// Single-strand evidence accumulator for already oriented, ungapped reads.
/// Memory is proportional to read length; accumulation is independent of
/// observation order. Upstream callers establish coordinate homology.
pub struct SimplexConsensus {
    options: ConsensusOptions,
    log_odds: [u64; 94],
    columns: Vec<Column>,
    pre_umi_error: f64,
    reads: u64,
}

impl SimplexConsensus {
    pub fn new(options: ConsensusOptions) -> Result<Self, ConsensusError> {
        Self::with_error_rates(options, None, None)
    }

    /// Accept optional Phred-scaled error rates before tagging and during
    /// amplification. The pre-tagging error is shared across observations.
    pub fn with_error_rates(
        options: ConsensusOptions,
        pre_umi_phred: Option<u8>,
        post_umi_phred: Option<u8>,
    ) -> Result<Self, ConsensusError> {
        if !(2..=MAX_PHRED).contains(&options.min_base_quality)
            || options.min_reads == 0
            || options.min_depth == 0
            || options.max_quality > MAX_PHRED
            || [pre_umi_phred, post_umi_phred]
                .into_iter()
                .flatten()
                .any(|q| !(2..=MAX_PHRED).contains(&q))
        {
            return Err(ConsensusError::InvalidOptions);
        }
        let mut log_odds = [0; 94];
        let post_umi_error = post_umi_phred.map_or(0.0, error_probability);
        for quality in options.min_base_quality..=MAX_PHRED {
            let error = combine_error(error_probability(quality), post_umi_error);
            log_odds[usize::from(quality)] =
                ((3.0 * (1.0 - error) / error).ln() * SCALE).round() as u64;
        }
        Ok(Self {
            options,
            log_odds,
            columns: Vec::new(),
            pre_umi_error: pre_umi_phred.map_or(0.0, error_probability),
            reads: 0,
        })
    }

    /// Accumulate bases and numeric Phred values. An error leaves state unchanged.
    pub fn observe(&mut self, bases: &[u8], qualities: &[u8]) -> Result<(), ConsensusError> {
        if bases.is_empty() || (!self.columns.is_empty() && bases.len() != self.columns.len()) {
            return Err(ConsensusError::DifferentLayouts);
        }
        if bases.len() != qualities.len()
            || bases
                .iter()
                .any(|base| !matches!(base, b'A' | b'C' | b'G' | b'T' | b'N'))
            || qualities.iter().any(|&quality| quality > MAX_PHRED)
        {
            return Err(ConsensusError::InvalidObservation);
        }
        let new_read_count = self.reads.checked_add(1).ok_or(ConsensusError::Overflow)?;
        // Bound the sum without inspecting partially updated columns.
        if new_read_count > u64::MAX / self.log_odds[usize::from(MAX_PHRED)] {
            return Err(ConsensusError::Overflow);
        }
        if self.columns.is_empty() {
            self.columns.resize(bases.len(), Column::default());
        }
        for ((column, &base), &quality) in self.columns.iter_mut().zip(bases).zip(qualities) {
            if quality < self.options.min_base_quality {
                continue;
            }
            if let Some(index) = BASES.iter().position(|&known| known == base) {
                column.depth += 1;
                column.support[index] += 1;
                column.weights[index] += self.log_odds[usize::from(quality)];
            }
        }
        self.reads = new_read_count;
        Ok(())
    }

    /// Reset the accumulator for the next family while retaining its allocations.
    pub fn clear(&mut self) {
        self.columns.clear();
        self.reads = 0;
    }

    /// Call using a uniform prior, independent substitutions and symmetric
    /// errors among the other three bases. Ties and low depth yield N/Q0.
    pub fn call(&self) -> Option<ConsensusRead> {
        if self.reads < self.options.min_reads {
            return None;
        }
        let length = self.columns.len();
        let mut read = ConsensusRead {
            bases: Vec::with_capacity(length),
            qualities: Vec::with_capacity(length),
            depth: Vec::with_capacity(length),
            disagreements: Vec::with_capacity(length),
            reads: self.reads,
        };
        for column in &self.columns {
            let mut ranked = [0, 1, 2, 3];
            ranked.sort_unstable_by_key(|&index| std::cmp::Reverse(column.weights[index]));
            let winner = ranked[0];
            let maximum = column.weights[winner];
            read.depth.push(column.depth);
            if column.depth < self.options.min_depth || maximum == column.weights[ranked[1]] {
                read.bases.push(b'N');
                read.qualities.push(0);
                read.disagreements
                    .push(column.depth - *column.support.iter().max().unwrap_or(&0));
                continue;
            }
            let alternatives: f64 = ranked[1..]
                .iter()
                .map(|&index| (-((maximum - column.weights[index]) as f64) / SCALE).exp())
                .sum();
            let error = combine_error(alternatives / (1.0 + alternatives), self.pre_umi_error);
            let quality = (-10.0 * error.log10())
                .round()
                .min(f64::from(self.options.max_quality)) as u8;
            read.bases.push(BASES[winner]);
            read.qualities.push(quality);
            read.disagreements
                .push(column.depth - column.support[winner]);
        }
        Some(read)
    }
}

/// Merge already oriented original-strand consensuses. A call requires
/// agreement from both strands; quality is conservatively capped at the
/// weaker strand. The two mates of a template are not original strands.
pub fn duplex(
    first: &ConsensusRead,
    second: &ConsensusRead,
) -> Result<ConsensusRead, ConsensusError> {
    let length = first.bases.len();
    if length == 0
        || [first, second].iter().any(|read| {
            read.bases.len() != length
                || read.qualities.len() != length
                || read.depth.len() != length
                || read.disagreements.len() != length
        })
    {
        return Err(ConsensusError::DifferentLayouts);
    }
    let mut read = ConsensusRead {
        bases: Vec::with_capacity(length),
        qualities: Vec::with_capacity(length),
        depth: Vec::with_capacity(length),
        disagreements: Vec::with_capacity(length),
        reads: first
            .reads
            .checked_add(second.reads)
            .ok_or(ConsensusError::Overflow)?,
    };
    for position in 0..length {
        let a = first.bases[position];
        let b = second.bases[position];
        read.depth.push(
            first.depth[position]
                .checked_add(second.depth[position])
                .ok_or(ConsensusError::Overflow)?,
        );
        if a == b && BASES.contains(&a) {
            read.bases.push(a);
            read.qualities
                .push(first.qualities[position].min(second.qualities[position]));
            read.disagreements.push(
                first.disagreements[position]
                    .checked_add(second.disagreements[position])
                    .ok_or(ConsensusError::Overflow)?,
            );
        } else {
            read.bases.push(b'N');
            read.qualities.push(0);
            let first_errors = first.disagreements[position];
            let second_errors = second.disagreements[position];
            let errors = if BASES.contains(&a) && BASES.contains(&b) {
                first_errors
                    .checked_add(second.depth[position])
                    .zip(second_errors.checked_add(first.depth[position]))
                    .map(|(against_a, against_b)| against_a.min(against_b))
            } else {
                first_errors.checked_add(second_errors)
            };
            read.disagreements
                .push(errors.ok_or(ConsensusError::Overflow)?);
        }
    }
    Ok(read)
}

fn error_probability(phred: u8) -> f64 {
    10f64.powf(-f64::from(phred) / 10.0)
}

fn combine_error(first: f64, second: f64) -> f64 {
    first + second - (4.0 / 3.0) * first * second
}

pub fn cap_shared_error(quality: u8, pre_umi_phred: u8) -> u8 {
    let error = combine_error(error_probability(quality), error_probability(pre_umi_phred));
    (-10.0 * error.log10()).round().min(f64::from(quality)) as u8
}
