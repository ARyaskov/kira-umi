//! Exact molecular counting from already assigned feature observations.

use std::{collections::HashMap, error::Error, fmt};

use crate::{
    Hardware, PackedUmi,
    grouping::{GroupingError, GroupingOptions, UmiCount, group},
};

/// Namespace and feature identifier of one counting context.
#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct FeatureContext {
    pub sample: String,
    pub library: String,
    /// Empty for bulk observations.
    pub cell: String,
    pub feature: String,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct MolecularCounts {
    pub observed_reads: u64,
    pub retained_reads: u64,
    pub molecules: u64,
}

impl MolecularCounts {
    /// Fraction of retained reads that are additional observations of a molecule.
    pub fn saturation(self) -> Option<f64> {
        (self.retained_reads != 0).then(|| 1.0 - self.molecules as f64 / self.retained_reads as f64)
    }
}

/// Accumulator for one feature context, with an explicit cap on unique UMIs.
pub struct MoleculeCounter {
    support: HashMap<PackedUmi, u64>,
    observed_reads: u64,
    max_umis: usize,
}

#[derive(Debug)]
pub enum CountError {
    ZeroReads,
    TooManyUmis(usize),
    Overflow,
    Grouping(GroupingError),
}

impl fmt::Display for CountError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::ZeroReads => f.write_str("each observation must have positive read support"),
            Self::TooManyUmis(limit) => {
                write!(f, "feature group exceeded the {limit} distinct UMI cap")
            }
            Self::Overflow => f.write_str("molecular count or read support exceeded u64"),
            Self::Grouping(error) => error.fmt(f),
        }
    }
}

impl Error for CountError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Grouping(error) => Some(error),
            _ => None,
        }
    }
}

impl MoleculeCounter {
    pub fn new(max_umis: usize) -> Self {
        Self {
            support: HashMap::new(),
            observed_reads: 0,
            max_umis,
        }
    }

    /// Add pre-aggregated or individual read observations. An error leaves
    /// the accumulator unchanged.
    pub fn observe(&mut self, umi: PackedUmi, reads: u64) -> Result<(), CountError> {
        if reads == 0 {
            return Err(CountError::ZeroReads);
        }
        let total = self
            .observed_reads
            .checked_add(reads)
            .ok_or(CountError::Overflow)?;
        let at_capacity = self.support.len() == self.max_umis;
        match self.support.entry(umi) {
            std::collections::hash_map::Entry::Occupied(mut entry) => *entry.get_mut() += reads,
            std::collections::hash_map::Entry::Vacant(_) if at_capacity => {
                return Err(CountError::TooManyUmis(self.max_umis));
            }
            std::collections::hash_map::Entry::Vacant(entry) => {
                entry.insert(reads);
            }
        }
        self.observed_reads = total;
        Ok(())
    }

    pub fn count(
        &self,
        hardware: Hardware,
        options: GroupingOptions,
    ) -> Result<MolecularCounts, CountError> {
        let nodes = self
            .support
            .iter()
            .map(|(&umi, &count)| UmiCount { umi, count })
            .collect::<Vec<_>>();
        let families = group(hardware, &nodes, options).map_err(CountError::Grouping)?;
        // Families are disjoint, so support summed here cannot exceed observed_reads.
        let retained_reads = families
            .iter()
            .flat_map(|family| &family.members)
            .map(|node| node.count)
            .sum();
        Ok(MolecularCounts {
            observed_reads: self.observed_reads,
            retained_reads,
            molecules: u64::try_from(families.len()).map_err(|_| CountError::Overflow)?,
        })
    }

    pub fn contains(&self, umi: PackedUmi) -> bool {
        self.support.contains_key(&umi)
    }

    pub fn clear(&mut self) {
        self.support.clear();
        self.observed_reads = 0;
    }
}
