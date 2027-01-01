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
    alignment::{
        FivePrimeEnd, Namespace, five_prime, namespace_with_policy, required_tag, string_tag,
    },
    grouping::{GroupingMethod, GroupingOptions, GroupingScratch, UmiCount},
};
use noodles_sam::{
    Header,
    alignment::{
        record::{Flags, data::field::Tag},
        record_buf::data::field::Value,
    },
};

use super::{
    Result,
    io::Destination,
    mapping::{FilterStats, MappingArgs},
    qc::Families,
    tables::GroupingArgs,
};

use rayon::{ThreadPool, ThreadPoolBuilder, prelude::*};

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
    /// Require RG, sample (SM) and library (LB) for each eligible template.
    #[arg(long)]
    strict_namespace: bool,
    #[arg(long, default_value = "CB", value_parser = parse_tag)]
    cell_tag: Tag,
    #[arg(long, default_value = "RX", value_parser = parse_tag)]
    umi_tag: Tag,
    #[command(flatten)]
    mapping: MappingArgs,
    /// Limit alignment records or molecular templates held in one partition.
    #[arg(long, default_value_t = 250_000)]
    max_records: usize,
    /// Spill reads and molecular contexts into this many disk partitions.
    #[arg(long, value_parser = clap::value_parser!(u32).range(2..=128))]
    partitions: Option<u32>,
    /// Parent directory for temporary files used by disk partitioning.
    #[arg(long)]
    temp_dir: Option<PathBuf>,
    /// Target bytes of decoded records and templates per partition.
    /// Enables adaptive spill and recursive repartitioning.
    #[arg(long, value_parser = clap::value_parser!(u64).range(1024..))]
    memory_budget: Option<u64>,
    /// Stream single-end primary records sorted by exact molecular context.
    #[arg(long, conflicts_with_all = ["paired", "partitions", "memory_budget", "temp_dir", "threads"])]
    stream_sorted: bool,
    /// Number of workers for independent molecular contexts.
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u16).range(1..=128))]
    threads: u16,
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
    mapping: MappingArgs,
    strict_namespace: bool,
    cell_tag: Option<Tag>,
    umi_tag: Tag,
}

impl Align {
    pub fn run(
        self,
        hardware: Hardware,
        operation: Operation,
        qc: &mut super::qc::Metrics,
    ) -> Result<()> {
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
        if self.temp_dir.is_some() && self.partitions.is_none() && self.memory_budget.is_none() {
            return Err("--temp-dir requires --partitions or --memory-budget".into());
        }
        let partitions = self.partitions.or_else(|| {
            self.memory_budget.map(|bytes| {
                if self.stdin == Path::new("-") {
                    return 8;
                }
                let input_bytes =
                    std::fs::metadata(&self.stdin).map_or(0, |metadata| metadata.len());
                input_bytes.saturating_mul(4).div_ceil(bytes).clamp(2, 64) as u32
            })
        });
        let policy = AlignmentPolicy {
            paired: self.paired,
            mapping: self.mapping,
            strict_namespace: self.strict_namespace,
            cell_tag: self.per_cell.then_some(self.cell_tag),
            umi_tag: self.umi_tag,
        };
        let reference = self.reference.as_deref();
        let mut reader = if self.stdin == Path::new("-") {
            BamReader::from_reader(io::stdin(), reference).map_err(io::Error::other)?
        } else {
            BamReader::open_with_reference(&self.stdin, reference).map_err(io::Error::other)?
        };
        let pool = if self.threads > 1 {
            Some(
                ThreadPoolBuilder::new()
                    .num_threads(usize::from(self.threads))
                    .build()?,
            )
        } else {
            None
        };
        let mut header = reader.header().clone();
        add_program(&mut header, options, partitions, self.mapping)?;
        let mut stats = FilterStats::default();
        if self.stream_sorted {
            write_output(self.stdout, header, reference, |writer| {
                stream_sorted(
                    &mut reader,
                    SortedStream {
                        writer,
                        grouping: options,
                        hardware,
                        operation,
                        scratch: GroupingScratch::default(),
                        family_offset: 0,
                        qc: qc.families.as_mut(),
                    },
                    policy,
                    self.max_records,
                    &mut stats,
                )
            })?;
        } else if let Some(partitions) = partitions {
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
                    memory_budget: self.memory_budget,
                    policy,
                    hardware,
                    grouping: options,
                },
                pool.as_ref(),
                &mut stats,
                &mut qc.families,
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
            let groups = collect_groups(&header, &records, policy, &mut stats)?;
            let mut decisions = vec![Decision::Unchanged; records.len()];
            let mut family_offset = 0;
            visit_groups(
                pool.as_ref(),
                hardware,
                options,
                groups,
                qc.families.is_some(),
                |batch| {
                    if let (Some(total), Some(f)) = (qc.families.as_mut(), batch.qc) {
                        total.merge(f);
                    }
                    for (ordinal, decision) in batch.records {
                        decisions[ordinal] = match decision {
                            Decision::Family { id, winner } => Decision::Family {
                                id: family_offset + id,
                                winner,
                            },
                            other => other,
                        };
                    }
                    family_offset += batch.families;
                    Ok(())
                },
                |number, _| number,
            )?;
            propagate_alternates(&records, &mut decisions)?;
            write_output(self.stdout, header, reference, |writer| {
                for (record, decision) in records.iter_mut().zip(decisions) {
                    write_record(writer, record, decision, operation)?;
                }
                Ok(())
            })?;
        }
        stats.report(self.mapping);
        qc.filters = stats;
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
    stats: &mut FilterStats,
) -> Result<BTreeMap<Context, Vec<Template>>> {
    let mut groups = BTreeMap::<Context, Vec<Template>>::new();
    let mut pairs = HashMap::new();
    for (ordinal, record) in records.iter().enumerate() {
        if is_alternate(record) {
            stats.alternate += 1;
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
        } else if policy.mapping.accepts_primary(record, stats)? {
            let (key, template) = make_template(header, records, [ordinal; 2], policy)?;
            groups.entry(key).or_default().push(template);
        }
    }

    for ((_, name), ids) in pairs {
        let [Some(first), Some(second)] = ids else {
            return Err(format!("missing primary mate for {name}").into());
        };
        let one = &records[first];
        let two = &records[second];
        let first_passes = policy.mapping.accepts_primary(one, stats)?;
        let second_passes = policy.mapping.accepts_primary(two, stats)?;
        if !first_passes || !second_passes {
            stats.mate_filtered += u64::from(first_passes != second_passes);
            continue;
        }
        if !mate_matches(one, two) || !mate_matches(two, one) {
            return Err(format!("inconsistent mate metadata for {name}").into());
        }
        let (key, template) = make_template(header, records, [first, second], policy)?;
        groups.entry(key).or_default().push(template);
    }
    Ok(groups)
}

struct GroupDecisions {
    qc: Option<Families>,
    families: u64,
    records: Vec<(usize, Decision)>,
}

fn visit_groups(
    pool: Option<&ThreadPool>,
    hardware: Hardware,
    options: GroupingOptions,
    groups: BTreeMap<Context, Vec<Template>>,
    measure: bool,
    mut write: impl FnMut(GroupDecisions) -> Result<()>,
    family_id: impl Fn(u64, [usize; 2]) -> u64 + Sync,
) -> Result<()> {
    let compute = |scratch: &mut GroupingScratch,
                   (context, members): (Context, Vec<Template>)|
     -> Result<GroupDecisions> {
        let mut decisions = Vec::new();
        if options.method == GroupingMethod::Percentile {
            decisions.extend(
                members
                    .iter()
                    .flat_map(Template::ordinals)
                    .map(|ordinal| (ordinal, Decision::Filtered)),
            );
        }
        let mut qc = measure.then(Families::default);
        let families = assign_group(
            hardware,
            options,
            &context,
            members,
            scratch,
            qc.as_mut(),
            |number, representative, template| {
                let decision = Decision::Family {
                    id: family_id(number, representative),
                    winner: representative == template.records,
                };
                decisions.extend(template.ordinals().map(|ordinal| (ordinal, decision)));
                Ok(())
            },
        )?;
        Ok(GroupDecisions {
            qc,
            families,
            records: decisions,
        })
    };
    let Some(pool) = pool else {
        let mut scratch = GroupingScratch::default();
        for group in groups {
            write(compute(&mut scratch, group)?)?;
        }
        return Ok(());
    };
    // Complete a bounded batch before starting more groups. Ordered application
    // makes output independent of worker scheduling and keeps error order stable.
    let mut pending = groups.into_iter();
    loop {
        let batch: Vec<_> = pending
            .by_ref()
            .take(pool.current_num_threads() * 4)
            .collect();
        if batch.is_empty() {
            break;
        }
        let ready: Vec<_> = pool.install(|| {
            batch
                .into_par_iter()
                .map_init(GroupingScratch::default, &compute)
                .collect()
        });
        for group in ready {
            write(group?)?;
        }
    }
    Ok(())
}

fn assign_group(
    hardware: Hardware,
    options: GroupingOptions,
    context: &Context,
    mut templates: Vec<Template>,
    scratch: &mut GroupingScratch,
    mut qc: Option<&mut Families>,
    mut visit: impl FnMut(u64, [usize; 2], &Template) -> Result<()>,
) -> Result<u64> {
    if let Some(f) = qc.as_mut() {
        f.observed += templates.len() as u128;
    }
    if let [template] = templates.as_slice() {
        if let Some(f) = qc.as_mut() {
            f.before += 1;
            f.add(1);
        }
        visit(1, template.records, template)?;
        return Ok(1);
    }
    // Store all templates in one allocation and index each contiguous UMI run.
    templates.sort_unstable_by_key(|template| template.umi);
    let mut by_umi = HashMap::new();
    let mut start = 0;
    for entries in templates.chunk_by(|a, b| a.umi == b.umi) {
        let end = start + entries.len();
        by_umi.insert(entries[0].umi, start..end);
        start = end;
    }
    if let Some(f) = qc.as_mut() {
        f.before += by_umi.len() as u128;
    }
    let counts = by_umi.iter().map(|(&umi, range)| UmiCount {
        umi,
        count: range.len() as u64,
    });
    let mut families = 0;
    let mut result = Ok(());
    scratch
        .visit_aggregated(hardware, counts, options, |counts, members| {
            if result.is_err() {
                return;
            }
            if let Some(f) = qc.as_mut() {
                f.visit(counts, members);
            }
            families += 1;
            let representative = counts[members[0]].umi;
            let best = templates[by_umi[&representative].clone()]
                .iter()
                .max_by_key(|template| {
                    (
                        template.quality,
                        Reverse(template.records[0].min(template.records[1])),
                    )
                })
                .expect("every family has a representative")
                .records;
            for &member in members {
                for template in &templates[by_umi[&counts[member].umi].clone()] {
                    if let Err(error) = visit(families, best, template) {
                        result = Err(error);
                        return;
                    }
                }
            }
        })
        .map_err(|error| {
            format!(
                "reference {} position {}: {error}",
                context.ends[0].reference, context.ends[0].position
            )
        })?;
    result?;
    Ok(families)
}

struct StreamContext {
    key: Context,
    records: Vec<Record>,
    templates: Vec<Template>,
}

struct SortedStream<'a> {
    qc: Option<&'a mut Families>,
    writer: &'a mut BamWriter,
    grouping: GroupingOptions,
    hardware: Hardware,
    operation: Operation,
    scratch: GroupingScratch,
    family_offset: u64,
}

impl SortedStream<'_> {
    fn flush(&mut self, batch: StreamContext) -> Result<()> {
        let initial = if self.grouping.method == GroupingMethod::Percentile {
            Decision::Filtered
        } else {
            Decision::Unchanged
        };
        let mut decisions = vec![Decision::Unchanged; batch.records.len()];
        for template in &batch.templates {
            decisions[template.records[0]] = initial;
        }
        self.family_offset += assign_group(
            self.hardware,
            self.grouping,
            &batch.key,
            batch.templates,
            &mut self.scratch,
            self.qc.as_deref_mut(),
            |number, winner, template| {
                decisions[template.records[0]] = Decision::Family {
                    id: self.family_offset + number,
                    winner: winner == template.records,
                };
                Ok(())
            },
        )?;
        for (mut record, decision) in batch.records.into_iter().zip(decisions) {
            write_record(self.writer, &mut record, decision, self.operation)?;
        }
        Ok(())
    }
}

fn stream_sorted(
    reader: &mut BamReader,
    mut stream: SortedStream<'_>,
    policy: AlignmentPolicy,
    max_records: usize,
    stats: &mut FilterStats,
) -> Result<()> {
    let header = reader.header().clone();
    let mut pending: Option<StreamContext> = None;
    let mut record = Record::default();
    while reader
        .read_record_buf(&mut record)
        .map_err(io::Error::other)?
    {
        if record.flags().is_segmented() || is_alternate(&record) {
            return Err("--stream-sorted requires single-end primary alignments".into());
        }
        if policy.mapping.accepts_primary(&record, stats)? {
            let (key, mut template) =
                make_template(&header, std::slice::from_ref(&record), [0; 2], policy)?;
            if let Some(batch) = &pending {
                if key < batch.key {
                    return Err("--stream-sorted input is not sorted by molecular context".into());
                }
                if key != batch.key {
                    stream.flush(pending.take().unwrap())?;
                }
            }
            let batch = pending.get_or_insert_with(|| StreamContext {
                key,
                records: Vec::new(),
                templates: Vec::new(),
            });
            template.records = [batch.records.len(); 2];
            batch.templates.push(template);
        }
        if let Some(batch) = &mut pending {
            if batch.records.len() >= max_records {
                return Err("streamed molecular context exceeds --max-records".into());
            }
            batch.records.push(std::mem::take(&mut record));
        } else {
            write_record(
                stream.writer,
                &mut record,
                Decision::Unchanged,
                stream.operation,
            )?;
        }
    }
    if let Some(batch) = pending {
        stream.flush(batch)?;
    }
    Ok(())
}

fn add_program(
    header: &mut Header,
    options: GroupingOptions,
    partitions: Option<u32>,
    mapping: MappingArgs,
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
    description.push_str(&format!(", {mapping}"));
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

pub(super) fn mate_matches(record: &Record, mate: &Record) -> bool {
    !record.flags().is_mate_unmapped()
        && record.flags().is_mate_reverse_complemented() == mate.flags().is_reverse_complemented()
        && record.mate_reference_sequence_id() == mate.reference_sequence_id()
        && record.mate_alignment_start() == mate.alignment_start()
}

fn make_template(
    header: &Header,
    records: &[Record],
    ids: [usize; 2],
    policy: AlignmentPolicy,
) -> Result<(Context, Template)> {
    let AlignmentPolicy {
        umi_tag,
        cell_tag,
        strict_namespace,
        ..
    } = policy;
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
            namespace: namespace_with_policy(header, rg, strict_namespace)?,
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
