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
///
/// # Inspect a directional family
///
/// Two raw identifiers from the same PBMC cell and gene in the crate example
/// form one family. The more abundant identifier represents that family.
///
/// ```
/// use kira_umi::{Hardware, PackedUmi, grouping::{group, GroupingOptions, UmiCount}};
///
/// let major = PackedUmi::encode(b"TGAATCAGAGGC")?;
/// let minor = PackedUmi::encode(b"TGAATCATAGGC")?;
/// let input = [UmiCount { umi: minor, count: 1 }, UmiCount { umi: major, count: 2 }];
/// let families = group(Hardware::detect()?, &input, GroupingOptions::default())?;
/// assert_eq!(families.len(), 1);
/// assert_eq!(families[0].representative, major);
/// assert_eq!(families[0].members.len(), 2);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn group(
    hardware: Hardware,
    counts: &[UmiCount],
    options: GroupingOptions,
) -> Result<Vec<MolecularFamily>, GroupingError> {
    let mut families = Vec::new();
    let mut scratch = GroupingScratch::default();
    scratch.nodes.extend_from_slice(counts);
    scratch.visit(hardware, options, false, |nodes, members| {
        families.push(family(nodes, members));
    })?;
    Ok(families)
}

/// Counts from exact grouping. Support remains exact even when the sum
/// exceeds a single observation's integer range.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct GroupingSummary {
    pub families: usize,
    pub retained_reads: u128,
}

/// Count families and retained support without allocating family records.
pub fn count_only(
    hardware: Hardware,
    counts: &[UmiCount],
    options: GroupingOptions,
) -> Result<GroupingSummary, GroupingError> {
    let mut scratch = GroupingScratch::default();
    scratch.nodes.extend_from_slice(counts);
    scratch.summarize(hardware, options, false)
}

/// Reusable packed identifiers and graph traversal buffers.
#[derive(Default)]
pub struct GroupingScratch {
    nodes: Vec<UmiCount>,
    keys: Vec<PackedUmi>,
    assigned: Vec<bool>,
    covered: Vec<bool>,
    component: Vec<usize>,
    hits: Vec<usize>,
    members: Vec<usize>,
}

impl GroupingScratch {
    /// Group aggregated observations. The caller must supply each UMI once.
    pub fn visit_aggregated(
        &mut self,
        hardware: Hardware,
        counts: impl IntoIterator<Item = UmiCount>,
        options: GroupingOptions,
        visitor: impl FnMut(&[UmiCount], &[usize]),
    ) -> Result<(), GroupingError> {
        self.nodes.clear();
        self.nodes.extend(counts);
        self.visit(hardware, options, true, visitor)
    }

    pub(crate) fn count_aggregated(
        &mut self,
        hardware: Hardware,
        counts: impl IntoIterator<Item = UmiCount>,
        options: GroupingOptions,
    ) -> Result<GroupingSummary, GroupingError> {
        self.nodes.clear();
        self.nodes.extend(counts);
        self.summarize(hardware, options, true)
    }

    fn summarize(
        &mut self,
        hardware: Hardware,
        options: GroupingOptions,
        aggregated: bool,
    ) -> Result<GroupingSummary, GroupingError> {
        let mut summary = GroupingSummary::default();
        self.visit(hardware, options, aggregated, |nodes, members| {
            summary.families += 1;
            summary.retained_reads += members
                .iter()
                .map(|&i| u128::from(nodes[i].count))
                .sum::<u128>();
        })?;
        Ok(summary)
    }

    fn visit(
        &mut self,
        hardware: Hardware,
        options: GroupingOptions,
        aggregated: bool,
        mut family: impl FnMut(&[UmiCount], &[usize]),
    ) -> Result<(), GroupingError> {
        let Self {
            nodes,
            keys,
            assigned,
            covered,
            component,
            hits,
            members,
        } = self;
        if !aggregated {
            nodes.sort_unstable_by_key(|node| node.umi);
            if let Some(pair) = nodes.windows(2).find(|pair| pair[0].umi == pair[1].umi) {
                return Err(GroupingError::DuplicateUmi(pair[0].umi));
            }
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
            let doubled_median =
                if options.method == GroupingMethod::Percentile && !nodes.is_empty() {
                    u128::from(nodes[nodes.len() / 2].count)
                        + u128::from(nodes[(nodes.len() - 1) / 2].count)
                } else {
                    0
                };
            for (i, node) in nodes.iter().enumerate() {
                if u128::from(node.count) * 200 > doubled_median {
                    family(nodes, &[i]);
                }
            }
            return Ok(());
        }

        // Fast paths avoid a neighbor index and graph scratch for common small groups.
        match nodes.as_slice() {
            [] => return Ok(()),
            [_] => {
                family(nodes, &[0]);
                return Ok(());
            }
            [first, second] => {
                if first.umi.hamming(second.umi)? <= options.radius
                    && second.count <= allowed_child_count(options.method, first.count)
                {
                    let indexes =
                        if options.method == GroupingMethod::FgbioEdit && second.umi < first.umi {
                            [1, 0]
                        } else {
                            [0, 1]
                        };
                    family(nodes, &indexes);
                } else {
                    family(nodes, &[0]);
                    family(nodes, &[1]);
                }
                return Ok(());
            }
            _ => {}
        }

        if options.radius == 0 {
            for i in 0..nodes.len() {
                family(nodes, &[i]);
            }
            return Ok(());
        }
        if options.radius >= nodes[0].umi.length() {
            // Every pair is adjacent, so outgoing support thresholds can be
            // resolved directly in the existing descending abundance order.
            component.clear();
            component.extend(0..nodes.len());
            if options.method == GroupingMethod::FgbioEdit {
                let representative = nodes
                    .iter()
                    .enumerate()
                    .min_by_key(|(_, node)| node.umi)
                    .unwrap()
                    .0;
                component[..=representative].rotate_right(1);
                family(nodes, component);
            } else {
                let mut root = 0;
                while root < nodes.len() {
                    let max_child = allowed_child_count(options.method, nodes[root].count);
                    let child = root + 1;
                    let end = child
                        + nodes[child..component.len()]
                            .partition_point(|node| node.count > max_child);
                    // The gap contains potential later roots. Send the root
                    // and its low-support neighbors first and keep processing
                    // the gap within the next iteration.
                    let end_of_group = component.len();
                    if end < end_of_group {
                        members.clear();
                        members.push(root);
                        members.extend_from_slice(&component[end..]);
                        family(nodes, members);
                        component.truncate(end);
                    } else {
                        family(nodes, &[root]);
                    }
                    root += 1;
                    if root == component.len() {
                        break;
                    }
                }
            }
            return Ok(());
        }

        keys.clear();
        keys.extend(nodes.iter().map(|node| node.umi));
        let index = NeighborIndex::new(hardware, keys, options.radius)?;
        assigned.clear();
        assigned.resize(nodes.len(), false);
        covered.clear();
        if options.method == GroupingMethod::Adjacency {
            covered.resize(nodes.len(), false);
        }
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
                index.query(nodes[parent].umi, hits)?;
                for &child in hits.iter() {
                    if assigned[child] {
                        continue;
                    }
                    let max_child_count = allowed_child_count(options.method, nodes[parent].count);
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
                family(nodes, component);
                continue;
            }

            // Adjacency uses the shortest abundance-ordered prefix whose closed
            // neighborhoods cover the component. A covered node can still be a lead.
            let mut remaining = component.len();
            let mut leads = 0;
            for &lead in component.iter() {
                index.query(nodes[lead].umi, hits)?;
                for &neighbor in hits.iter() {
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
                index.query(nodes[lead].umi, hits)?;
                hits.retain(|&node| !std::mem::replace(&mut covered[node], true));
                hits.sort_unstable();
                members.clear();
                members.push(lead);
                members.extend_from_slice(hits);
                family(nodes, members);
            }
            for &node in component.iter() {
                covered[node] = false;
            }
        }
        Ok(())
    }
}

fn allowed_child_count(method: GroupingMethod, parent: u64) -> u64 {
    match method {
        // count(parent) >= 2 * count(child) - 1, without overflow.
        GroupingMethod::Directional => parent.div_ceil(2),
        GroupingMethod::FgbioAdjacency => parent / 2 + 1,
        _ => u64::MAX,
    }
}

fn family(nodes: &[UmiCount], component: &[usize]) -> MolecularFamily {
    MolecularFamily {
        representative: nodes[component[0]].umi,
        members: component.iter().map(|&node| nodes[node]).collect(),
    }
}
