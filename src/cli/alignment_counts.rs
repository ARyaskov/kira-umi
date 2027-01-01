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
};
use noodles_sam::alignment::record::data::field::Tag;

use super::{
    Result,
    align::parse_tag,
    io::Destination,
    mapping::{FilterStats, MappingArgs},
    tables::{COUNT_HEADER, GroupingArgs, emit},
};

#[derive(Clone, Copy, ValueEnum)]
enum Ambiguous {
    Reject,
    Skip,
}

#[derive(Args)]
pub struct Count {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[arg(long)]
    reference: Option<PathBuf>,
    #[command(flatten)]
    grouping: GroupingArgs,
    #[command(flatten)]
    mapping: MappingArgs,
    #[arg(long)]
    per_cell: bool,
    /// Require RG, sample (SM) and library (LB) for each eligible template.
    #[arg(long)]
    strict_namespace: bool,
    #[arg(long, default_value = "CB", value_parser = parse_tag)]
    cell_tag: Tag,
    #[arg(long, default_value = "RX", value_parser = parse_tag)]
    umi_tag: Tag,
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
            let cell = if self.per_cell {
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
            let umi = PackedUmi::encode(required_tag(&record, self.umi_tag)?)?;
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
        let options = self.grouping.into();
        Destination::with_text(self.stdout, |writer| {
            writeln!(writer, "{COUNT_HEADER}")?;
            for (context, counter) in contexts {
                emit(writer, &context, &counter, hardware, options)?;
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
