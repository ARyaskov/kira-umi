mod cell;
use std::{
    collections::BTreeMap,
    io,
    path::{Path, PathBuf},
};

use clap::{Args, ValueEnum};
use kira_bam::{BamReader, io::Record};
use kira_umi::{
    Hardware, PackedUmi,
    alignment::{namespace_with_policy, required_tag, string_tag},
    counting::{FeatureContext, MoleculeCounter},
    grouping::{GroupingMethod, GroupingOptions},
};
use noodles_sam::alignment::record::data::field::Tag;

use super::{
    Result,
    align::parse_tag,
    io::Destination,
    mapping::{FilterStats, MappingArgs},
    tables::{COUNT_HEADER, emit, write_counts},
};

#[derive(Clone, Copy, ValueEnum)]
enum Ambiguous {
    Reject,
    Skip,
}

#[derive(Clone, Copy, ValueEnum, PartialEq)]
enum Profile {
    Native,
    Cellranger,
}

const UB: Tag = Tag::new(b'U', b'B');
const UR: Tag = Tag::new(b'U', b'R');
const RX: Tag = Tag::new(b'R', b'X');

#[derive(Args)]
pub struct Count {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[arg(long)]
    reference: Option<PathBuf>,
    /// Select native grouping or cell-level GEX conflict resolution.
    #[arg(long, value_enum, default_value = "native")]
    count_profile: Profile,
    /// Native grouping method (default directional, unique for UB).
    #[arg(long)]
    method: Option<GroupingMethod>,
    #[arg(long)]
    edit_distance_threshold: Option<u8>,
    /// Require the molecule representative bit on Cell Ranger UB records.
    #[arg(long)]
    xf_representatives: bool,
    #[command(flatten)]
    mapping: MappingArgs,
    #[arg(long)]
    per_cell: bool,
    /// Require RG, sample (SM) and library (LB) for each eligible template.
    #[arg(long)]
    strict_namespace: bool,
    #[arg(long, default_value = "CB", value_parser = parse_tag)]
    cell_tag: Tag,
    /// Native default RX. Cell Ranger defaults to corrected UB. Select UR for raw UMIs.
    #[arg(long, value_parser = parse_tag)]
    umi_tag: Option<Tag>,
    #[arg(long, default_value = "GX", value_parser = parse_tag)]
    gene_tag: Tag,
    /// Reject or skip missing or multiply assigned features.
    #[arg(long, value_enum, default_value = "reject")]
    ambiguous: Ambiguous,
    /// Distinct sample/library/cell/feature contexts held in memory.
    #[arg(long, default_value_t = 1_000_000)]
    max_contexts: usize,
    /// Total distinct context/UMI entries held in memory.
    #[arg(long, default_value_t = 4_000_000)]
    max_entries: usize,
    /// Distinct UMIs within one counting context.
    #[arg(long, default_value_t = 1_000_000)]
    max_group_umis: usize,
}

impl Count {
    pub fn run(self, hardware: Hardware) -> Result<()> {
        let gex = self.count_profile == Profile::Cellranger;
        let tag = self.umi_tag.unwrap_or(if gex { UB } else { RX });
        if self.xf_representatives && (!gex || tag != UB) {
            return Err("--xf-representatives requires Cell Ranger UB input".into());
        }
        if gex
            && (!matches!(tag, UB | UR | RX)
                || self.method.is_some()
                || self.edit_distance_threshold.is_some())
        {
            return Err("cellranger uses fixed grouping for UB, UR or RX".into());
        }
        if tag == UB
            && (self.method.is_some_and(|m| m != GroupingMethod::Unique)
                || self.edit_distance_threshold.is_some())
        {
            return Err("corrected UB requires exact counting".into());
        }
        let options = GroupingOptions {
            method: self.method.unwrap_or(if tag == UB {
                GroupingMethod::Unique
            } else {
                GroupingMethod::Directional
            }),
            radius: self.edit_distance_threshold.unwrap_or(1),
        };
        let reference = self.reference.as_deref();
        let mut reader = if self.stdin == Path::new("-") {
            BamReader::from_reader(io::stdin(), reference).map_err(io::Error::other)?
        } else {
            BamReader::open_with_reference(&self.stdin, reference).map_err(io::Error::other)?
        };
        let header = reader.header().clone();
        let mut contexts = BTreeMap::<FeatureContext, MoleculeCounter>::new();
        let mut entries = 0usize;
        let mut record = Record::default();
        let mut ordinal = 0u64;
        let mut stats = FilterStats::default();
        while reader
            .read_record_buf(&mut record)
            .map_err(io::Error::other)?
        {
            ordinal += 1;
            let flags = record.flags();
            if flags.is_secondary() || flags.is_supplementary() {
                stats.alternate += 1;
                continue;
            }
            if !self.mapping.accepts_primary(&record, &mut stats)? {
                continue;
            }
            if flags.is_segmented() {
                return Err(format!("record {ordinal}: use count-tab with pre-assigned template observations for paired input").into());
            }
            if gex && !eligible_xf(&record, self.xf_representatives)? {
                stats.ambiguous_feature += 1;
                continue;
            }
            let feature = match string_tag(&record, self.gene_tag)? {
                Some(value) if !value.iter().any(|byte| matches!(byte, b';' | b',')) => value,
                _ if matches!(self.ambiguous, Ambiguous::Skip) => {
                    stats.ambiguous_feature += 1;
                    continue;
                }
                _ => return Err(format!("record {ordinal}: missing or ambiguous feature tag; use --ambiguous skip to exclude it").into()),
            };
            let rg = string_tag(&record, Tag::READ_GROUP)?;
            let namespace = namespace_with_policy(&header, rg, self.strict_namespace)?;
            let sample = namespace_field(&namespace.sample, "sample")?;
            let library = namespace_field(&namespace.library, "library")?;
            let feature = field(feature, "feature")?;
            let cell = if self.per_cell || gex {
                field(required_tag(&record, self.cell_tag)?, "cell")?
            } else {
                String::new()
            };
            let context = FeatureContext {
                sample,
                library,
                cell,
                feature,
            };
            let umi = read_umi(&record, tag, gex)?;
            let at_context_cap = contexts.len() >= self.max_contexts;
            let counter = match contexts.entry(context) {
                std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                std::collections::btree_map::Entry::Vacant(_) if at_context_cap => {
                    return Err(
                        format!("count reached --max-contexts {}", self.max_contexts).into(),
                    );
                }
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(MoleculeCounter::new(self.max_group_umis))
                }
            };
            if !counter.contains(umi) {
                if entries >= self.max_entries {
                    return Err(format!("count reached --max-entries {}", self.max_entries).into());
                }
                entries += 1;
            }
            counter.observe(umi, 1)?;
        }

        Destination::with_text(self.stdout, |writer| {
            writeln!(writer, "{COUNT_HEADER}")?;
            let mut iter = contexts.into_iter().peekable();
            while let Some((context, counter)) = iter.next() {
                if !gex {
                    emit(writer, &context, &counter, hardware, options)?;
                    continue;
                }
                let mut batch = vec![(context, counter)];
                while let Some(entry) = iter.next_if(|(key, _)| cell::same_cell(key, &batch[0].0)) {
                    batch.push(entry);
                }
                for (context, counts) in cell::resolve(hardware, batch, tag != UB)? {
                    write_counts(writer, &context, counts)?;
                }
            }
            Ok(())
        })?;
        stats.report(self.mapping);
        Ok(())
    }
}

fn namespace_field(bytes: &[u8], label: &str) -> Result<String> {
    match bytes {
        b"" => Ok("*".into()),
        b"*" => Err(format!("{label} metadata cannot use the reserved marker *").into()),
        _ => field(bytes, label),
    }
}

fn field(bytes: &[u8], label: &str) -> Result<String> {
    let text = std::str::from_utf8(bytes)?;
    if text.is_empty() || text.chars().any(char::is_control) {
        return Err(format!("invalid {label} name in count input").into());
    }
    Ok(text.to_owned())
}

fn eligible_xf(record: &Record, representatives: bool) -> Result<bool> {
    let xf = super::mapping::integer(record, Tag::new(b'x', b'f'), 0..=u32::MAX)?;
    match xf {
        None if representatives => Err("missing xf for representative counting".into()),
        None => Ok(true),
        Some(bits) => {
            Ok(bits & 1 != 0 && bits & (2 | 4 | 32) == 0 && (!representatives || bits & 8 != 0))
        }
    }
}

fn read_umi(record: &Record, tag: Tag, gex: bool) -> Result<PackedUmi> {
    let bases = required_tag(record, tag)?;
    if gex && tag != UB {
        let q = if tag == UR {
            Tag::new(b'U', b'Y')
        } else {
            Tag::new(b'Q', b'X')
        };
        if let Some(quality) = string_tag(record, q)?
            && (quality.len() != bases.len() || !quality.iter().all(|b| (33..=126).contains(b)))
        {
            return Err("raw UMI quality must match the UMI and use Phred+33".into());
        }
    }
    Ok(PackedUmi::encode(bases)?)
}
