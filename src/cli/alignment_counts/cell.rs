use super::Result;
use kira_umi::{
    Hardware, PackedUmi,
    counting::{FeatureContext, MolecularCounts, MoleculeCounter},
    neighbors::NeighborIndex,
};
use std::collections::HashMap;

pub(super) type Cell = Vec<(FeatureContext, MoleculeCounter)>;

pub(super) fn same_cell(a: &FeatureContext, b: &FeatureContext) -> bool {
    a.sample == b.sample && a.library == b.library && a.cell == b.cell
}

/// Positions refer to the ordered contexts of the current cell only.
pub(super) struct Assignment {
    pub row: usize,
    pub raw: PackedUmi,
    pub corrected: Option<PackedUmi>,
    pub reads: u64,
}

// Only strictly stronger neighbors can absorb an observation. Process
// strongest first so that parent links always lead to a resolved root.
fn collapse(
    hardware: Hardware,
    support: HashMap<PackedUmi, u64>,
    mut record: impl FnMut(PackedUmi, PackedUmi, u64),
) -> Result<HashMap<PackedUmi, u64>> {
    if support.len() < 2 {
        for (&umi, &reads) in &support {
            record(umi, umi, reads);
        }
        return Ok(support);
    }
    let mut keys: Vec<_> = support.keys().copied().collect();
    keys.sort_unstable_by_key(|key| (std::cmp::Reverse(support[key]), *key));
    let index = NeighborIndex::new(hardware, &keys, 1)?;
    let mut hits = Vec::new();
    let mut roots = Vec::with_capacity(keys.len());
    let mut corrected = HashMap::new();
    for (i, &umi) in keys.iter().enumerate() {
        index.query(umi, &mut hits)?;
        let root = hits
            .iter()
            .copied()
            .filter(|&j| j < i && support[&keys[j]] > support[&umi])
            .min()
            .map_or(umi, |j| roots[j]);
        roots.push(root);
        record(umi, root, support[&umi]);
        *corrected.entry(root).or_default() += support[&umi];
    }
    Ok(corrected)
}

pub(super) fn resolve(
    hardware: Hardware,
    cell: Cell,
    raw: bool,
    mut qc: Option<&mut super::Families>,
    mut audit: Option<&mut Vec<Assignment>>,
) -> Result<Vec<(FeatureContext, MolecularCounts)>> {
    let mut rows = Vec::with_capacity(cell.len());
    let mut winners = HashMap::new();
    for (i, (key, counter)) in cell.into_iter().enumerate() {
        if let Some(f) = qc.as_mut() {
            f.before += counter.distinct_umis() as u128;
        }
        let mut support = counter.into_support();
        if raw {
            support = collapse(hardware, support, |raw, root, reads| {
                if let Some(entries) = audit.as_mut() {
                    entries.push(Assignment {
                        row: i,
                        raw,
                        corrected: Some(root),
                        reads,
                    });
                }
            })?;
        }
        let mut observed_reads = 0;
        for (umi, n) in support {
            observed_reads += n;
            let (best, owner) = winners.entry(umi).or_insert((0, None));
            if n > *best {
                *best = n;
                *owner = Some(i);
            } else if n == *best {
                *owner = None;
            }
        }
        if let Some(f) = qc.as_mut() {
            f.observed += observed_reads as u128;
        }
        rows.push((
            key,
            MolecularCounts {
                observed_reads,
                retained_reads: 0,
                molecules: 0,
            },
        ));
    }
    if let Some(entries) = audit {
        entries.sort_unstable_by_key(|a| (a.row, a.raw));
        for entry in entries {
            if entry
                .corrected
                .is_some_and(|umi| winners[&umi].1 != Some(entry.row))
            {
                entry.corrected = None;
            }
        }
    }
    for (n, owner) in winners.into_values() {
        if let Some(i) = owner {
            if let Some(f) = qc.as_mut() {
                f.add(n);
            }
            rows[i].1.molecules += 1;
            rows[i].1.retained_reads += n;
        }
    }
    Ok(rows)
}
