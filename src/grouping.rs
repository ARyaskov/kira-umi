//! Deterministic grouping within one caller-defined biological context.

use crate::{Hardware, PackedUmi, SequenceError, neighbors::NeighborIndex};
use std::{error::Error, fmt, str::FromStr};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum GroupingMethod {
    Unique,
    Percentile,
    Cluster,
    Adjacency,
    Directional,
    FgbioEdit,
    FgbioAdjacency,
}

impl FromStr for GroupingMethod {
    type Err = GroupingError;

    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value {
            "unique" | "fgbio-identity" => Ok(Self::Unique),
            "percentile" => Ok(Self::Percentile),
            "cluster" => Ok(Self::Cluster),
            "adjacency" => Ok(Self::Adjacency),
            "directional" => Ok(Self::Directional),
            "fgbio-edit" => Ok(Self::FgbioEdit),
            "fgbio-adjacency" => Ok(Self::FgbioAdjacency),
            _ => Err(GroupingError::UnknownMethod(value.into())),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct GroupingOptions {
    pub method: GroupingMethod,
    pub radius: u8,
}

impl Default for GroupingOptions {
    fn default() -> Self {
        Self {
            method: GroupingMethod::Directional,
            radius: 1,
        }
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct UmiCount {
    pub umi: PackedUmi,
    pub count: u64,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MolecularFamily {
    pub representative: PackedUmi,
    pub members: Vec<UmiCount>,
}

#[derive(Debug)]
pub enum GroupingError {
    Sequence(SequenceError),
    ZeroCount(PackedUmi),
    DuplicateUmi(PackedUmi),
    UnknownMethod(String),
}

impl fmt::Display for GroupingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Sequence(error) => error.fmt(f),
            Self::ZeroCount(umi) => write!(f, "zero support for UMI {umi}"),
            Self::DuplicateUmi(umi) => {
                write!(f, "duplicate input UMI {umi}; aggregate counts first")
            }
            Self::UnknownMethod(name) => write!(
                f,
                "unknown grouping method {name:?}; use unique, percentile, cluster, adjacency, directional, fgbio-identity, fgbio-edit, or fgbio-adjacency"
            ),
        }
    }
}

impl Error for GroupingError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Sequence(error) => Some(error),
            _ => None,
        }
    }
}

impl From<SequenceError> for GroupingError {
    fn from(error: SequenceError) -> Self {
        Self::Sequence(error)
    }
}

/// Group distinct pre-aggregated identifiers from one sample/library/cell/locus
/// or feature context. Ties are ordered by DNA sequence. Percentile filtering
/// may omit identifiers. All other methods assign each identifier exactly once.
pub fn group(
    hardware: Hardware,
    counts: &[UmiCount],
    options: GroupingOptions,
) -> Result<Vec<MolecularFamily>, GroupingError> {
    let mut nodes = counts.to_vec();
    nodes.sort_unstable_by_key(|node| node.umi);
    if let Some(pair) = nodes.windows(2).find(|pair| pair[0].umi == pair[1].umi) {
        return Err(GroupingError::DuplicateUmi(pair[0].umi));
    }
    if let Some(node) = nodes.iter().find(|node| node.count == 0) {
        return Err(GroupingError::ZeroCount(node.umi));
    }
    if let Some(first) = nodes.first()
        && let Some(node) = nodes
            .iter()
            .find(|node| node.umi.length() != first.umi.length())
    {
        return Err(SequenceError::UnequalLengths {
            left: first.umi.length(),
            right: node.umi.length(),
        }
        .into());
    }
    nodes.sort_unstable_by_key(|node| (std::cmp::Reverse(node.count), node.umi));

    if matches!(
        options.method,
        GroupingMethod::Unique | GroupingMethod::Percentile
    ) {
        let doubled_median = if options.method == GroupingMethod::Percentile && !nodes.is_empty() {
            u128::from(nodes[nodes.len() / 2].count)
                + u128::from(nodes[(nodes.len() - 1) / 2].count)
        } else {
            0
        };
        return Ok(nodes
            .into_iter()
            .filter(|node| u128::from(node.count) * 200 > doubled_median)
            .map(|node| MolecularFamily {
                representative: node.umi,
                members: vec![node],
            })
            .collect());
    }

    let keys: Vec<_> = nodes.iter().map(|node| node.umi).collect();
    let index = NeighborIndex::new(hardware, &keys, options.radius)?;
    let mut assigned = vec![false; nodes.len()];
    let mut families = Vec::new();
    let mut component = Vec::new();
    let mut hits = Vec::new();
    let mut covered = vec![
        false;
        if options.method == GroupingMethod::Adjacency {
            nodes.len()
        } else {
            0
        }
    ];
    for root in 0..nodes.len() {
        if assigned[root] {
            continue;
        }
        assigned[root] = true;
        component.clear();
        component.push(root);
        let mut cursor = 0;
        while cursor < component.len() {
            let parent = component[cursor];
            cursor += 1;
            index.query(nodes[parent].umi, &mut hits)?;
            for &child in &hits {
                if assigned[child] {
                    continue;
                }
                let max_child_count = match options.method {
                    // count(parent) >= 2 * count(child) - 1, without overflow.
                    GroupingMethod::Directional => nodes[parent].count.div_ceil(2),
                    GroupingMethod::FgbioAdjacency => nodes[parent].count / 2 + 1,
                    _ => u64::MAX,
                };
                if nodes[child].count > max_child_count {
                    continue;
                }
                assigned[child] = true;
                component.push(child);
            }
        }
        component.sort_unstable();
        if options.method == GroupingMethod::FgbioEdit {
            let representative = component
                .iter()
                .enumerate()
                .min_by_key(|&(_, &offset)| nodes[offset].umi)
                .expect("component always contains its root")
                .0;
            component[..=representative].rotate_right(1);
        }
        if options.method != GroupingMethod::Adjacency || component.len() == 1 {
            families.push(family(&nodes, &component));
            continue;
        }

        // Adjacency uses the shortest abundance-ordered prefix whose closed
        // neighborhoods cover the component. A covered node can still be a lead.
        let mut remaining = component.len();
        let mut leads = 0;
        for &lead in &component {
            index.query(nodes[lead].umi, &mut hits)?;
            for &neighbor in &hits {
                if !std::mem::replace(&mut covered[neighbor], true) {
                    remaining -= 1;
                }
            }
            leads += 1;
            if remaining == 0 {
                break;
            }
        }
        for &node in &component[leads..] {
            covered[node] = false;
        }
        for &lead in &component[..leads] {
            index.query(nodes[lead].umi, &mut hits)?;
            hits.retain(|&node| !std::mem::replace(&mut covered[node], true));
            hits.sort_unstable();
            let members = std::iter::once(nodes[lead])
                .chain(hits.iter().map(|&node| nodes[node]))
                .collect();
            families.push(MolecularFamily {
                representative: nodes[lead].umi,
                members,
            });
        }
        for &node in &component {
            covered[node] = false;
        }
    }
    Ok(families)
}

fn family(nodes: &[UmiCount], component: &[usize]) -> MolecularFamily {
    MolecularFamily {
        representative: nodes[component[0]].umi,
        members: component.iter().map(|&node| nodes[node]).collect(),
    }
}
