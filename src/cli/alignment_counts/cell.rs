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

// Only strictly stronger neighbors can absorb an observation. Process
// strongest first so that parent links always lead to a resolved root.
fn collapse(
    hardware: Hardware,
    support: HashMap<PackedUmi, u64>,
) -> Result<HashMap<PackedUmi, u64>> {
    if support.len() < 2 {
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
        *corrected.entry(root).or_default() += support[&umi];
    }
    Ok(corrected)
}

pub(super) fn resolve(
    hardware: Hardware,
    cell: Cell,
    raw: bool,
    mut qc: Option<&mut super::Families>,
) -> Result<Vec<(FeatureContext, MolecularCounts)>> {
    let mut rows = Vec::with_capacity(cell.len());
    let mut winners = HashMap::new();
    for (i, (key, counter)) in cell.into_iter().enumerate() {
        if let Some(f) = qc.as_mut() {
            f.before += counter.distinct_umis() as u128;
        }
        let mut support = counter.into_support();
        if raw {
            support = collapse(hardware, support)?;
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
