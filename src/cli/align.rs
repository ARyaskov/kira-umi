use std::{
    cmp::Reverse,
    collections::{BTreeMap, HashMap},
    io,
    path::{Path, PathBuf},
};

use clap::Args;
use kira_bam::{BamReader, BamWriter, io::Record, types::OutputFormat};
use kira_umi::{
    Hardware, PackedUmi,
    alignment::{FivePrimeEnd, Namespace, five_prime, namespace, required_tag, string_tag},
    grouping::{GroupingMethod, GroupingOptions, UmiCount, group},
};
use noodles_sam::{
    Header,
    alignment::{
        record::{Flags, data::field::Tag},
        record_buf::data::field::Value,
    },
};

use super::{Result, io::Destination, tables::GroupingArgs};

mod external;

#[derive(Args)]
pub struct Align {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    /// Reference FASTA for CRAM.
    #[arg(long)]
    reference: Option<PathBuf>,
    #[command(flatten)]
    grouping: GroupingArgs,
    #[arg(long)]
    paired: bool,
    #[arg(long)]
    per_cell: bool,
    #[arg(long, default_value = "CB", value_parser = parse_tag)]
    cell_tag: Tag,
    #[arg(long, default_value = "RX", value_parser = parse_tag)]
    umi_tag: Tag,
    #[arg(long, default_value_t = 0, value_parser = clap::value_parser!(u8).range(0..=254))]
    mapping_quality: u8,
    /// Limit alignment records or molecular templates held in one partition.
    #[arg(long, default_value_t = 250_000)]
    max_records: usize,
    /// Spill reads and molecular contexts into this many disk partitions.
    #[arg(long, value_parser = clap::value_parser!(u32).range(2..=128))]
    partitions: Option<u32>,
    /// Parent directory for temporary files used by disk partitioning.
    #[arg(long, requires = "partitions")]
    temp_dir: Option<PathBuf>,
}

#[derive(Clone, Copy, PartialEq)]
pub enum Operation {
    Group,
    Mark,
    Dedup,
}

#[derive(Eq, Ord, PartialEq, PartialOrd)]
struct Context {
    namespace: Namespace,
    cell: Vec<u8>,
    ends: [FivePrimeEnd; 2],
}

struct Template {
    // R1 followed by R2, or the read repeated for unpaired input.
    records: [usize; 2],
    umi: PackedUmi,
    quality: u64,
}

#[derive(Clone, Copy)]
struct AlignmentPolicy {
    paired: bool,
    min_mapq: u8,
    cell_tag: Option<Tag>,
    umi_tag: Tag,
}

impl Align {
    pub fn run(self, hardware: Hardware, operation: Operation) -> Result<()> {
        let options = GroupingOptions::from(self.grouping);
        if operation == Operation::Mark && options.method == GroupingMethod::Percentile {
            return Err("markdup does not support percentile filtering; use dedup".into());
        }
        if self.umi_tag == Tag::UMI_ID || (self.per_cell && self.cell_tag == Tag::UMI_ID) {
            return Err(
                "MI is reserved for output family IDs; choose a different input tag".into(),
            );
        }
        if self.max_records == 0 {
            return Err("--max-records must be positive".into());
        }
        let policy = AlignmentPolicy {
            paired: self.paired,
            min_mapq: self.mapping_quality,
            cell_tag: self.per_cell.then_some(self.cell_tag),
            umi_tag: self.umi_tag,
        };
        let reference = self.reference.as_deref();
        let mut reader = if self.stdin == Path::new("-") {
            BamReader::from_reader(io::stdin(), reference).map_err(io::Error::other)?
        } else {
            BamReader::open_with_reference(&self.stdin, reference).map_err(io::Error::other)?
        };
        let mut header = reader.header().clone();
        add_program(&mut header, options, self.partitions)?;
        if let Some(partitions) = self.partitions {
            let workspace = match self.temp_dir {
                Some(parent) => tempfile::TempDir::with_prefix_in("kira-umi-", parent),
                None => tempfile::TempDir::with_prefix("kira-umi-"),
            }?;
            let mut processed = external::process(
                &mut reader,
                &workspace,
                external::Options {
                    partitions: partitions as usize,
                    max_records: self.max_records,
                    policy,
                    hardware,
                    grouping: options,
                },
            )?;
            write_output(self.stdout, header, reference, |writer| {
                processed.write_to(writer, operation)
            })?;
        } else {
            let mut records = Vec::new();
            let mut record = Record::default();
            while reader
                .read_record_buf(&mut record)
                .map_err(io::Error::other)?
            {
                if records.len() == self.max_records {
                    return Err(format!(
                        "alignment input exceeds --max-records {}; use --partitions or increase the limit",
                        self.max_records
                    ).into());
                }
                records.push(std::mem::take(&mut record));
            }
            let groups = collect_groups(&header, &records, policy)?;
            let mut decisions = vec![Decision::Unchanged; records.len()];
            let mut family_offset = 0;
            for (context, templates) in groups {
                for template in &templates {
                    for ordinal in template.ordinals() {
                        decisions[ordinal] = Decision::Filtered;
                    }
                }
                let families = assign_group(
                    hardware,
                    options,
                    &context,
                    templates,
                    |number, best, template| {
                        let id = family_offset + number;
                        for ordinal in template.ordinals() {
                            decisions[ordinal] = Decision::Family {
                                id,
                                winner: template.records == best,
                            };
                        }
                        Ok(())
                    },
                )?;
                family_offset += families;
            }
            propagate_alternates(&records, &mut decisions)?;
            write_output(self.stdout, header, reference, |writer| {
                for (record, decision) in records.iter_mut().zip(decisions) {
                    write_record(writer, record, decision, operation)?;
                }
                Ok(())
            })?;
        }
        Ok(())
    }
}

impl Template {
    fn ordinals(&self) -> impl Iterator<Item = usize> {
        let count = if self.records[0] == self.records[1] {
            1
        } else {
            2
        };
        self.records.into_iter().take(count)
    }
}

fn collect_groups(
    header: &Header,
    records: &[Record],
    policy: AlignmentPolicy,
) -> Result<BTreeMap<Context, Vec<Template>>> {
    let mut groups = BTreeMap::<Context, Vec<Template>>::new();
    let mut pairs = HashMap::new();
    for (ordinal, record) in records.iter().enumerate() {
        if is_alternate(record) {
            continue;
        }
        let flags = record.flags();
        if policy.paired != flags.is_segmented() {
            return Err(format!(
                "record {}: --paired must match the primary record's paired flag",
                ordinal + 1
            )
            .into());
        }
        let rg = string_tag(record, Tag::READ_GROUP)?;
        if policy.paired {
            let name = record
                .name()
                .ok_or("paired primary record is missing its query name")?;
            let pair = pairs.entry((rg, name)).or_insert([None, None]);
            let slot = match (flags.is_first_segment(), flags.is_last_segment()) {
                (true, false) => 0,
                (false, true) => 1,
                _ => {
                    return Err(
                        format!("paired record {name} must designate exactly one mate").into(),
                    );
                }
            };
            if pair[slot].replace(ordinal).is_some() {
                return Err(format!(
                    "multiple primary alignments for mate {} of {name}",
                    slot + 1
                )
                .into());
            }
        } else if usable(record, policy.min_mapq) {
            let (key, template) = make_template(
                header,
                records,
                [ordinal; 2],
                policy.umi_tag,
                policy.cell_tag,
            )?;
            groups.entry(key).or_default().push(template);
        }
    }

    for ((_, name), ids) in pairs {
        let [Some(first), Some(second)] = ids else {
            return Err(format!("missing primary mate for {name}").into());
        };
        let one = &records[first];
        let two = &records[second];
        if !usable(one, policy.min_mapq) || !usable(two, policy.min_mapq) {
            continue;
        }
        if !mate_matches(one, two) || !mate_matches(two, one) {
            return Err(format!("inconsistent mate metadata for {name}").into());
        }
        let (key, template) = make_template(
            header,
            records,
            [first, second],
            policy.umi_tag,
            policy.cell_tag,
        )?;
        groups.entry(key).or_default().push(template);
    }
    Ok(groups)
}

fn assign_group(
    hardware: Hardware,
    options: GroupingOptions,
    context: &Context,
    templates: Vec<Template>,
    mut visit: impl FnMut(u64, [usize; 2], &Template) -> Result<()>,
) -> Result<u64> {
    let mut by_umi = HashMap::<PackedUmi, Vec<Template>>::new();
    for template in templates {
        by_umi.entry(template.umi).or_default().push(template);
    }
    let counts = by_umi
        .iter()
        .map(|(&umi, entries)| UmiCount {
            umi,
            count: entries.len() as u64,
        })
        .collect::<Vec<_>>();
    let families = group(hardware, &counts, options).map_err(|error| {
        format!(
            "reference {} position {}: {error}",
            context.ends[0].reference, context.ends[0].position
        )
    })?;
    for (number, family) in families.iter().enumerate() {
        // Select from the representative UMI, then maximize summed base quality.
        let best = by_umi[&family.representative]
            .iter()
            .max_by_key(|template| {
                (
                    template.quality,
                    Reverse(template.records[0].min(template.records[1])),
                )
            })
            .expect("every family has a representative")
            .records;
        for template in family.members.iter().flat_map(|count| &by_umi[&count.umi]) {
            visit(number as u64 + 1, best, template)?;
        }
    }
    Ok(families.len() as u64)
}

fn add_program(
    header: &mut Header,
    options: GroupingOptions,
    partitions: Option<u32>,
) -> Result<()> {
    let mut program = noodles_sam::header::record::value::Map::<
        noodles_sam::header::record::value::map::Program,
    >::default();
    let fields = program.other_fields_mut();
    use noodles_sam::header::record::value::map::program::tag;
    fields.insert(tag::NAME, "kira-umi".into());
    fields.insert(tag::VERSION, env!("CARGO_PKG_VERSION").into());
    let method = format!("{:?}", options.method).to_ascii_lowercase();
    let mut description = format!("KIRA profile, {method}, Hamming radius {}", options.radius);
    if let Some(partitions) = partitions {
        description.push_str(&format!(
            ", {partitions} disk partitions, representative ordinal MI"
        ));
    }
    fields.insert(tag::DESCRIPTION, description.into());
    header.programs_mut().add("kira-umi", program)?;
    Ok(())
}

fn write_output(
    output: PathBuf,
    header: Header,
    reference: Option<&Path>,
    write: impl FnOnce(&mut BamWriter) -> Result<()>,
) -> Result<()> {
    let format = OutputFormat::from_path_ext(&output);
    let destination = Destination::new(output, false)?;
    let mut writer =
        BamWriter::from_writer_with_reference(destination.writer()?, header, format, reference)
            .map_err(io::Error::other)?;
    writer.write_header().map_err(io::Error::other)?;
    write(&mut writer)?;
    writer.finish().map_err(io::Error::other)?;
    destination.commit()?;
    Ok(())
}

fn write_record(
    writer: &mut BamWriter,
    record: &mut Record,
    decision: Decision,
    operation: Operation,
) -> Result<()> {
    if operation == Operation::Dedup
        && matches!(
            decision,
            Decision::Filtered | Decision::Family { winner: false, .. }
        )
    {
        return Ok(());
    }
    record.data_mut().remove(&Tag::UMI_ID);
    if let Decision::Family { id, winner } = decision {
        record
            .data_mut()
            .insert(Tag::UMI_ID, Value::String(id.to_string().into()));
        if operation != Operation::Group {
            record.flags_mut().set(Flags::DUPLICATE, !winner);
        }
    }
    writer.write_record_buf(record).map_err(io::Error::other)?;
    Ok(())
}

pub fn parse_tag(value: &str) -> std::result::Result<Tag, String> {
    match value.as_bytes() {
        [a, b] if a.is_ascii_alphabetic() && b.is_ascii_alphanumeric() => Ok(Tag::new(*a, *b)),
        _ => Err("expected a two-character SAM tag".into()),
    }
}

fn usable(record: &Record, min_mapq: u8) -> bool {
    let flags = record.flags();
    !flags.is_unmapped()
        && !flags.is_qc_fail()
        && (min_mapq == 0
            || record
                .mapping_quality()
                .is_some_and(|mapq| u8::from(mapq) >= min_mapq))
}

fn mate_matches(record: &Record, mate: &Record) -> bool {
    !record.flags().is_mate_unmapped()
        && record.flags().is_mate_reverse_complemented() == mate.flags().is_reverse_complemented()
        && record.mate_reference_sequence_id() == mate.reference_sequence_id()
        && record.mate_alignment_start() == mate.alignment_start()
}

fn make_template(
    header: &Header,
    records: &[Record],
    ids: [usize; 2],
    umi_tag: Tag,
    cell_tag: Option<Tag>,
) -> Result<(Context, Template)> {
    let [first, second] = ids;
    let one = &records[first];
    let rg = string_tag(one, Tag::READ_GROUP)?;
    let raw = required_tag(one, umi_tag)?;
    let cell = cell_tag
        .map(|tag| required_tag(one, tag))
        .transpose()?
        .unwrap_or_default();
    let mut ends = [five_prime(one)?; 2];
    let mut quality = quality_sum(one);
    if first != second {
        let two = &records[second];
        if required_tag(two, umi_tag)? != raw {
            return Err(format!(
                "mates have different UMI tags at primary record {}",
                first + 1
            )
            .into());
        }
        if let Some(tag) = cell_tag
            && required_tag(two, tag)? != cell
        {
            return Err(format!(
                "mates have different cell tags at primary record {}",
                first + 1
            )
            .into());
        }
        ends[1] = five_prime(two)?;
        quality += quality_sum(two);
    }
    Ok((
        Context {
            namespace: namespace(header, rg)?,
            cell: cell.to_vec(),
            ends,
        },
        Template {
            records: ids,
            umi: PackedUmi::encode(raw)?,
            quality,
        },
    ))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Decision {
    Unchanged,
    Filtered,
    Family { id: u64, winner: bool },
}

fn is_alternate(record: &Record) -> bool {
    record.flags().is_secondary() || record.flags().is_supplementary()
}

type ReadKey<'a> = (Option<&'a [u8]>, &'a [u8]);

fn read_key(record: &Record) -> Result<Option<ReadKey<'_>>> {
    let read_group = string_tag(record, Tag::READ_GROUP)?;
    Ok(record.name().map(|name| (read_group, name.as_ref())))
}

fn propagate_alternates(records: &[Record], decisions: &mut [Decision]) -> Result<()> {
    let mut outcomes = HashMap::new();
    for record in records.iter().filter(|record| is_alternate(record)) {
        if let Some(key) = read_key(record)? {
            outcomes.insert(key, None);
        }
    }
    if outcomes.is_empty() {
        return Ok(());
    }
    for (index, record) in records
        .iter()
        .enumerate()
        .filter(|(index, _)| decisions[*index] != Decision::Unchanged)
    {
        let Some(key) = read_key(record)? else {
            continue;
        };
        if let Some(slot) = outcomes.get_mut(&key) {
            let candidate = decisions[index];
            if let Some(existing) = slot
                && *existing != candidate
            {
                return Err(
                    "alternate alignment matches multiple primary molecular families".into(),
                );
            }
            *slot = Some(candidate);
        }
    }
    for (index, record) in records
        .iter()
        .enumerate()
        .filter(|(_, record)| is_alternate(record))
    {
        if let Some(key) = read_key(record)?
            && let Some(Some(outcome)) = outcomes.get(&key)
        {
            decisions[index] = *outcome;
        }
    }
    Ok(())
}

fn quality_sum(record: &Record) -> u64 {
    record
        .quality_scores()
        .as_ref()
        .iter()
        .filter(|&&q| q <= 93)
        .map(|&q| u64::from(q))
        .sum()
}
