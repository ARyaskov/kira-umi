//! Exact two-stage partitioning for arbitrary alignment order.
//!
//! Name partitions bring together primary mates and alternate alignments.
//! Context partitions bring together templates with the same molecular key.
//! A disk-backed table keyed by original ordinal records family decisions.
//! A final merge keeps the original input order.

use std::{
    cmp::Reverse,
    collections::{BTreeMap, BinaryHeap, HashMap},
    fs::{self, File},
    hash::{DefaultHasher, Hash, Hasher},
    io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
};

use kira_umi::grouping::UmiCount;

use super::{
    AlignmentPolicy, BamReader, BamWriter, Context, Decision, Families, FilterStats, FivePrimeEnd,
    GroupingMethod, GroupingOptions, GroupingScratch, Hardware, Namespace, Operation, OutputFormat,
    PackedUmi, Record, Result, Template, collect_groups, is_alternate, propagate_alternates,
    read_key, visit_groups, write_record,
};

pub(super) struct Options {
    pub partitions: usize,
    pub max_records: usize,
    pub memory_budget: Option<u64>,
    pub policy: AlignmentPolicy,
    pub hardware: Hardware,
    pub grouping: GroupingOptions,
}

pub(super) struct Processed {
    names: Vec<NamePartition>,
    decisions: File,
}

pub(super) fn process(
    reader: &mut BamReader,
    directory: &tempfile::TempDir,
    options: Options,
    pool: Option<&rayon::ThreadPool>,
    stats: &mut FilterStats,
    qc: &mut Option<Families>,
) -> Result<Processed> {
    let root = directory.path();
    let mut names = name_partitions(root, "reads", options.partitions);
    let mut name_sinks: Vec<Option<NameSink>> = (0..options.partitions).map(|_| None).collect();
    let mut count = 0usize;
    let mut record = Record::default();
    while reader
        .read_record_buf(&mut record)
        .map_err(io::Error::other)?
    {
        let partition = match read_key(&record)? {
            Some(key) => bucket(key, options.partitions, 0),
            None => count % options.partitions,
        };
        let path = &mut names[partition];
        if options.memory_budget.is_none() && path.count == options.max_records {
            return Err(partition_limit("read-name", partition, options.max_records));
        }
        path.push(
            &mut name_sinks[partition],
            reader.header(),
            &record,
            count,
            options.memory_budget.is_some(),
        )?;
        count = count
            .checked_add(1)
            .ok_or("input ordinal exceeds addressable range")?;
    }
    for sink in name_sinks.into_iter().flatten() {
        sink.finish()?;
    }

    let mut leaves = Vec::new();
    for name in names.iter().filter(|part| part.count > 0) {
        split_names(name, reader.header(), &options, 1, &mut leaves)?;
    }

    let mut contexts = context_partitions(root, "contexts", options.partitions);
    for name in &leaves {
        let (records, ordinals) = name.load()?;
        let groups = collect_groups(reader.header(), &records, options.policy, stats)?;
        for (context, members) in groups {
            let partition = context_bucket(&context, options.partitions, 0);
            let part = &mut contexts[partition];
            if options.memory_budget.is_none() && members.len() > options.max_records - part.count {
                return Err(partition_limit(
                    "molecular-context",
                    partition,
                    options.max_records,
                ));
            }
            for mut template in members {
                template.records = template.records.map(|local| ordinals[local]);
                part.push(&context, &template)?;
            }
        }
    }
    finish_contexts(&mut contexts)?;

    let mut decisions = File::options()
        .create_new(true)
        .read(true)
        .write(true)
        .open(root.join("decisions.bin"))?;
    decisions.set_len(decision_offset(count)?)?;
    {
        let mut batches = DecisionBatch::new(&mut decisions, options.memory_budget);
        for part in contexts.iter().filter(|part| part.count > 0) {
            process_context(part, &options, pool, &mut batches, 1, qc)?;
        }
        batches.flush()?;
    }

    for name in leaves.iter().filter(|part| part.has_alternates) {
        let (records, ordinals) = name.load()?;
        let mut local = ordinals
            .iter()
            .map(|&ordinal| {
                decisions.seek(SeekFrom::Start(decision_offset(ordinal)?))?;
                read_decision(&mut decisions)
            })
            .collect::<io::Result<Vec<_>>>()?;
        propagate_alternates(&records, &mut local)?;
        let mut batches = DecisionBatch::new(&mut decisions, options.memory_budget);
        for (record, (ordinal, decision)) in records.iter().zip(ordinals.into_iter().zip(local)) {
            if is_alternate(record) && decision != Decision::Unchanged {
                batches.push(ordinal, decision)?;
            }
        }
        batches.flush()?;
    }
    decisions.rewind()?;
    Ok(Processed { names, decisions })
}

impl Processed {
    pub(super) fn write_to(&mut self, writer: &mut BamWriter, operation: Operation) -> Result<()> {
        let mut sources = Vec::new();
        let mut next = BinaryHeap::new();
        for partition in self.names.iter().filter(|part| part.count > 0) {
            let mut source = partition.reader()?;
            let ordinal = source.advance()?.ok_or("empty read partition")?;
            next.push(Reverse((ordinal, sources.len())));
            sources.push(source);
        }
        let mut decisions = BufReader::new(&mut self.decisions);
        let mut expected = 0;
        while let Some(Reverse((ordinal, source_index))) = next.pop() {
            if ordinal != expected {
                return Err("invalid alignment ordinal in temporary partitions".into());
            }
            let source = &mut sources[source_index];
            write_record(
                writer,
                &mut source.record,
                read_decision(&mut decisions)?,
                operation,
            )?;
            if let Some(ordinal) = source.advance()? {
                next.push(Reverse((ordinal, source_index)));
            }
            expected += 1;
        }
        Ok(())
    }
}

#[derive(Clone)]
struct NamePartition {
    bam: PathBuf,
    ordinals: PathBuf,
    count: usize,
    has_alternates: bool,
    bytes: u64,
}

impl NamePartition {
    fn push(
        &mut self,
        sink: &mut Option<NameSink>,
        header: &noodles_sam::Header,
        record: &Record,
        ordinal: usize,
        estimate_bytes: bool,
    ) -> Result<()> {
        let sink = match sink {
            Some(sink) => sink,
            slot @ None => slot.insert(self.writer(header.clone())?),
        };
        sink.records
            .write_record_buf(record)
            .map_err(io::Error::other)?;
        write_integer(&mut sink.ordinals, ordinal as u64)?;
        self.count += 1;
        self.has_alternates |= is_alternate(record);
        if estimate_bytes {
            self.bytes = self.bytes.saturating_add(estimated_record_bytes(record));
        }
        Ok(())
    }

    fn writer(&self, header: noodles_sam::Header) -> Result<NameSink> {
        Ok(NameSink {
            records: BamWriter::from_writer(
                Box::new(File::create(&self.bam)?),
                header,
                OutputFormat::UncompressedBam,
            )
            .map_err(io::Error::other)?,
            ordinals: BufWriter::new(File::create(&self.ordinals)?),
        })
    }

    fn reader(&self) -> Result<NameSource> {
        Ok(NameSource {
            records: BamReader::open(&self.bam).map_err(io::Error::other)?,
            ordinals: BufReader::new(File::open(&self.ordinals)?),
            record: Record::default(),
            remaining: self.count,
        })
    }

    fn load(&self) -> Result<(Vec<Record>, Vec<usize>)> {
        let mut reader = self.reader()?;
        let mut records = Vec::with_capacity(self.count);
        let mut ordinals = Vec::with_capacity(self.count);
        while let Some(ordinal) = reader.advance()? {
            ordinals.push(ordinal);
            records.push(std::mem::take(&mut reader.record));
        }
        Ok((records, ordinals))
    }
}

struct NameSink {
    records: BamWriter,
    ordinals: BufWriter<File>,
}

impl NameSink {
    fn finish(mut self) -> Result<()> {
        self.records.finish().map_err(io::Error::other)?;
        self.ordinals.flush()?;
        Ok(())
    }
}

struct NameSource {
    records: BamReader,
    ordinals: BufReader<File>,
    record: Record,
    remaining: usize,
}

impl NameSource {
    fn advance(&mut self) -> Result<Option<usize>> {
        let exists = self
            .records
            .read_record_buf(&mut self.record)
            .map_err(io::Error::other)?;
        match (exists, self.remaining) {
            (false, 0) => Ok(None),
            (false, _) | (true, 0) => {
                Err("unexpected alignment count in temporary partition".into())
            }
            (true, _) => {
                self.remaining -= 1;
                Ok(Some(read_integer(&mut self.ordinals)? as usize))
            }
        }
    }
}

struct ContextPartition {
    path: PathBuf,
    count: usize,
    sink: Option<BufWriter<File>>,
    bytes: u64,
}

impl ContextPartition {
    fn push(&mut self, context: &Context, member: &Template) -> Result<()> {
        let sink = match &mut self.sink {
            Some(sink) => sink,
            slot @ None => slot.insert(BufWriter::new(File::create(&self.path)?)),
        };
        write_bytes(sink, &context.namespace.sample)?;
        write_bytes(sink, &context.namespace.library)?;
        write_bytes(sink, &context.cell)?;
        for end in context.ends {
            write_integer(sink, end.reference as u64)?;
            sink.write_all(&end.position.to_le_bytes())?;
            sink.write_all(&[u8::from(end.reverse)])?;
        }
        for ordinal in member.records {
            write_integer(sink, ordinal as u64)?;
        }
        write_integer(sink, member.quality)?;
        let umi = member.umi.to_string();
        sink.write_all(&[member.umi.length()])?;
        sink.write_all(umi.as_bytes())?;
        // Account for dynamic keys, vector capacity and decision scratch.
        let bytes = 256
            + context.namespace.sample.len()
            + context.namespace.library.len()
            + context.cell.len();
        self.bytes = self.bytes.saturating_add(bytes as u64);
        self.count += 1;
        Ok(())
    }

    fn load(&self) -> Result<BTreeMap<Context, Vec<Template>>> {
        let mut groups = BTreeMap::<Context, Vec<Template>>::new();
        let mut source = self.reader()?;
        while let Some((context, template)) = source.advance()? {
            groups.entry(context).or_default().push(template);
        }
        Ok(groups)
    }

    fn reader(&self) -> Result<ContextSource> {
        Ok(ContextSource {
            input: BufReader::new(File::open(&self.path)?),
            remaining: self.count,
        })
    }
}

struct ContextSource {
    input: BufReader<File>,
    remaining: usize,
}

impl ContextSource {
    fn advance(&mut self) -> Result<Option<(Context, Template)>> {
        if self.remaining == 0 {
            return Ok(None);
        }
        self.remaining -= 1;
        let input = &mut self.input;
        let namespace = Namespace {
            sample: read_bytes(input)?,
            library: read_bytes(input)?,
        };
        let cell = read_bytes(input)?;
        let ends = [read_end(input)?, read_end(input)?];
        let records = [read_integer(input)? as usize, read_integer(input)? as usize];
        let quality = read_integer(input)?;
        let mut length = [0];
        input.read_exact(&mut length)?;
        let length = usize::from(length[0]);
        let mut umi = [0; 64];
        let umi = umi
            .get_mut(..length)
            .ok_or("invalid UMI length in temporary partition")?;
        input.read_exact(umi)?;
        let context = Context {
            namespace,
            cell,
            ends,
        };
        Ok(Some((
            context,
            Template {
                records,
                quality,
                umi: PackedUmi::encode(umi)?,
            },
        )))
    }
}

fn read_end(input: &mut impl Read) -> io::Result<FivePrimeEnd> {
    let reference = read_integer(input)? as usize;
    let mut position = [0; 8];
    let mut reverse = [0];
    input.read_exact(&mut position)?;
    input.read_exact(&mut reverse)?;
    Ok(FivePrimeEnd {
        reference,
        position: i64::from_le_bytes(position),
        reverse: reverse[0] != 0,
    })
}

fn bucket(value: impl Hash, partitions: usize, depth: u8) -> usize {
    let mut hash = DefaultHasher::new();
    if depth > 0 {
        depth.hash(&mut hash);
    }
    value.hash(&mut hash);
    (hash.finish() % partitions as u64) as usize
}

fn context_bucket(context: &Context, partitions: usize, depth: u8) -> usize {
    bucket(
        (
            &context.namespace.sample,
            &context.namespace.library,
            &context.cell,
            context
                .ends
                .map(|end| (end.reference, end.position, end.reverse)),
        ),
        partitions,
        depth,
    )
}

fn partition_limit(
    kind: &str,
    partition: usize,
    limit: usize,
) -> Box<dyn std::error::Error + Send + Sync> {
    format!(
        "{kind} partition {partition} exceeds --max-records {limit}; increase the limit or use more partitions for distinct keys"
    ).into()
}

fn write_integer(destination: &mut impl Write, value: u64) -> io::Result<()> {
    destination.write_all(&value.to_le_bytes())
}

fn read_integer(input: &mut impl Read) -> io::Result<u64> {
    let mut bytes = [0; 8];
    input.read_exact(&mut bytes)?;
    Ok(u64::from_le_bytes(bytes))
}

fn write_bytes(destination: &mut impl Write, bytes: &[u8]) -> io::Result<()> {
    write_integer(destination, bytes.len() as u64)?;
    destination.write_all(bytes)
}

fn read_bytes(input: &mut impl Read) -> io::Result<Vec<u8>> {
    let length = read_integer(input)?;
    let mut remaining = input.take(length);
    let mut bytes = Vec::new();
    remaining.read_to_end(&mut bytes)?;
    if remaining.limit() != 0 {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }
    Ok(bytes)
}

const DECISION_LEN: u64 = 9;

fn decision_offset(ordinal: usize) -> io::Result<u64> {
    (ordinal as u64)
        .checked_mul(DECISION_LEN)
        .ok_or_else(|| io::Error::other("alignment decision storage exceeds file size limits"))
}

fn encode_decision(decision: Decision) -> [u8; DECISION_LEN as usize] {
    let (status, id) = match decision {
        Decision::Unchanged => (0, 0),
        Decision::Filtered => (1, 0),
        Decision::Family { id, winner: false } => (2, id),
        Decision::Family { id, winner: true } => (3, id),
    };
    let mut bytes = [status; DECISION_LEN as usize];
    bytes[1..].copy_from_slice(&id.to_le_bytes());
    bytes
}

fn read_decision(input: &mut impl Read) -> io::Result<Decision> {
    let mut bytes = [0; DECISION_LEN as usize];
    input.read_exact(&mut bytes)?;
    let (status, id) = bytes
        .split_first()
        .expect("a decision has a status byte and a family ID");
    let id = u64::from_le_bytes(id.try_into().expect("family ID has eight bytes"));
    match (status, id) {
        (0, 0) => Ok(Decision::Unchanged),
        (1, 0) => Ok(Decision::Filtered),
        (2 | 3, id) if id > 0 => Ok(Decision::Family {
            id,
            winner: *status == 3,
        }),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid partition decision",
        )),
    }
}

const SPLIT_FANOUT: usize = 4;
const MAX_SPLIT_DEPTH: u8 = 24;

fn name_partitions(root: &Path, prefix: &str, count: usize) -> Vec<NamePartition> {
    (0..count)
        .map(|i| NamePartition {
            bam: root.join(format!("{prefix}-{i}.bam")),
            ordinals: root.join(format!("{prefix}-{i}.bin")),
            count: 0,
            has_alternates: false,
            bytes: 0,
        })
        .collect()
}

fn context_partitions(root: &Path, prefix: &str, count: usize) -> Vec<ContextPartition> {
    (0..count)
        .map(|i| ContextPartition {
            path: root.join(format!("{prefix}-{i}.bin")),
            count: 0,
            sink: None,
            bytes: 0,
        })
        .collect()
}

fn finish_contexts(contexts: &mut [ContextPartition]) -> io::Result<()> {
    for context in contexts {
        if let Some(mut sink) = context.sink.take() {
            sink.flush()?;
        }
    }
    Ok(())
}

impl Options {
    fn fits(&self, bytes: u64, count: usize) -> bool {
        self.memory_budget.is_none_or(|limit| bytes <= limit) && count <= self.max_records
    }
}

fn split_names(
    name: &NamePartition,
    header: &noodles_sam::Header,
    options: &Options,
    depth: u8,
    leaves: &mut Vec<NamePartition>,
) -> Result<()> {
    if options.fits(name.bytes, name.count) {
        leaves.push(name.clone());
        return Ok(());
    }
    if depth > MAX_SPLIT_DEPTH || name.count == 1 {
        return Err("one read-name group exceeds the memory budget or record limit".into());
    }
    let home = name.bam.parent().unwrap();
    let prefix = name.bam.file_stem().unwrap().to_string_lossy();
    let mut children = name_partitions(home, &prefix, SPLIT_FANOUT);
    let mut sinks: [Option<NameSink>; SPLIT_FANOUT] = std::array::from_fn(|_| None);
    let mut source = name.reader()?;
    let mut first = None;
    let mut distinct = false;
    while let Some(ordinal) = source.advance()? {
        let partition = match read_key(&source.record)? {
            Some((rg, name)) => {
                let owned = first.get_or_insert_with(|| (rg.map(<[u8]>::to_vec), name.to_vec()));
                distinct |= (owned.0.as_deref(), owned.1.as_slice()) != (rg, name);
                bucket((rg, name), SPLIT_FANOUT, depth)
            }
            None => {
                // Nameless unpaired records are independent.
                distinct = true;
                bucket(ordinal, SPLIT_FANOUT, depth)
            }
        };
        children[partition].push(&mut sinks[partition], header, &source.record, ordinal, true)?;
    }
    if !distinct {
        return Err("one read-name group exceeds the memory budget or record limit".into());
    }
    for sink in sinks.into_iter().flatten() {
        sink.finish()?;
    }
    drop(source);
    // Keep top-level partitions for the fixed-fanout output merge.
    if depth > 1 {
        fs::remove_file(&name.bam)?;
        fs::remove_file(&name.ordinals)?;
    }
    for child in children.iter().filter(|p| p.count > 0) {
        split_names(child, header, options, depth + 1, leaves)?;
    }
    Ok(())
}

fn process_context(
    partition: &ContextPartition,
    options: &Options,
    pool: Option<&rayon::ThreadPool>,
    decisions: &mut DecisionBatch<'_>,
    depth: u8,
    qc: &mut Option<Families>,
) -> Result<()> {
    if options.fits(partition.bytes, partition.count) {
        return visit_groups(
            pool,
            options.hardware,
            options.grouping,
            partition.load()?,
            qc.is_some(),
            |batch| {
                if let (Some(total), Some(f)) = (qc.as_mut(), batch.qc) {
                    total.merge(f);
                }
                for (ordinal, decision) in batch.records {
                    decisions.push(ordinal, decision)?;
                }
                Ok(())
            },
            |_, representative| representative[0].min(representative[1]) as u64 + 1,
        );
    }
    if depth > MAX_SPLIT_DEPTH {
        return Err("molecular contexts could not be separated within the memory budget".into());
    }
    let mut reader = partition.reader()?;
    let (first, _) = reader.advance()?.expect("nonempty oversized partition");
    let mut mixed = false;
    while let Some((context, _)) = reader.advance()? {
        if context != first {
            mixed = true;
            break;
        }
    }
    drop(reader);
    if !mixed {
        return process_heavy_context(partition, options, decisions, qc);
    }

    let home = partition.path.parent().unwrap();
    let prefix = partition.path.file_stem().unwrap().to_string_lossy();
    let mut children = context_partitions(home, &prefix, SPLIT_FANOUT);
    let mut reader = partition.reader()?;
    while let Some((context, template)) = reader.advance()? {
        let partition = context_bucket(&context, SPLIT_FANOUT, depth);
        children[partition].push(&context, &template)?;
    }
    drop(reader);
    fs::remove_file(&partition.path)?;
    finish_contexts(&mut children)?;
    for child in children.iter().filter(|p| p.count > 0) {
        process_context(child, options, pool, decisions, depth + 1, qc)?;
    }
    Ok(())
}

struct Aggregate {
    reads: u64,
    best: Template,
    family: Option<[usize; 2]>,
}

fn process_heavy_context(
    partition: &ContextPartition,
    options: &Options,
    decisions: &mut DecisionBatch<'_>,
    qc: &mut Option<Families>,
) -> Result<()> {
    let mut grouped = HashMap::<PackedUmi, Aggregate>::new();
    let mut reader = partition.reader()?;
    let distinct_limit = options
        .memory_budget
        .map_or(0, |bytes| (bytes / 512) as usize)
        .min(options.max_records);
    while let Some((_, template)) = reader.advance()? {
        let at_limit = grouped.len() == distinct_limit;
        match grouped.entry(template.umi) {
            std::collections::hash_map::Entry::Occupied(mut slot) => {
                let agg = slot.get_mut();
                agg.reads += 1;
                let rank =
                    |item: &Template| (item.quality, Reverse(item.records[0].min(item.records[1])));
                if rank(&template) > rank(&agg.best) {
                    agg.best = template;
                }
            }
            std::collections::hash_map::Entry::Vacant(slot) => {
                if at_limit {
                    return Err(
                        "one molecular context has too many distinct UMIs for the memory budget"
                            .into(),
                    );
                }
                slot.insert(Aggregate {
                    reads: 1,
                    best: template,
                    family: None,
                });
            }
        }
    }
    // The table contains one support count and one representative candidate
    // per UMI, regardless of the number of reads in the context.
    let counts: Vec<_> = grouped
        .iter()
        .map(|(&umi, agg)| UmiCount {
            umi,
            count: agg.reads,
        })
        .collect();
    if let Some(f) = qc.as_mut() {
        f.before += counts.len() as u128;
        f.observed += partition.count as u128;
    }
    GroupingScratch::default().visit_aggregated(
        options.hardware,
        counts,
        options.grouping,
        |nodes, members| {
            if let Some(f) = qc.as_mut() {
                f.visit(nodes, members);
            }
            let representative = grouped[&nodes[members[0]].umi].best.records;
            for &member in members {
                grouped.get_mut(&nodes[member].umi).unwrap().family = Some(representative);
            }
        },
    )?;
    let mut input = partition.reader()?;
    while let Some((_, template)) = input.advance()? {
        let decision = match grouped[&template.umi].family {
            Some(records) => Decision::Family {
                id: records[0].min(records[1]) as u64 + 1,
                winner: template.records == records,
            },
            None if options.grouping.method == GroupingMethod::Percentile => Decision::Filtered,
            None => return Err("missing molecular family after spill".into()),
        };
        for ordinal in template.ordinals() {
            decisions.push(ordinal, decision)?;
        }
    }
    Ok(())
}

struct DecisionBatch<'a> {
    file: BufWriter<&'a mut File>,
    entries: Vec<(usize, Decision)>,
    limit: usize,
}

impl<'a> DecisionBatch<'a> {
    fn new(file: &'a mut File, budget: Option<u64>) -> Self {
        let limit = budget.map_or(65_536, |bytes| (bytes / 128).clamp(1, 65_536) as usize);
        Self {
            file: BufWriter::new(file),
            entries: Vec::new(),
            limit,
        }
    }

    fn push(&mut self, ordinal: usize, decision: Decision) -> io::Result<()> {
        self.entries.push((ordinal, decision));
        if self.entries.len() == self.limit {
            self.flush()?;
        }
        Ok(())
    }

    fn flush(&mut self) -> io::Result<()> {
        // Sort by ordinal and preserve write order for a duplicate ordinal.
        // Percentile filtering can first mark an ordinal as filtered.
        self.entries.sort_by_key(|&(ordinal, _)| ordinal);
        let mut next = None;
        for (ordinal, decision) in self.entries.drain(..) {
            if next != Some(ordinal) {
                self.file.seek(SeekFrom::Start(decision_offset(ordinal)?))?;
            }
            self.file.write_all(&encode_decision(decision))?;
            next = ordinal.checked_add(1);
        }
        self.file.flush()
    }
}

fn estimated_record_bytes(record: &Record) -> u64 {
    use noodles_sam::alignment::record_buf::data::field::{Value, value::Array};
    let dynamic = record.sequence().as_ref().len()
        + record.quality_scores().as_ref().len()
        + record.name().map_or(0, |name| name.len())
        + std::mem::size_of_val(record.cigar().as_ref());
    let tags = record
        .data()
        .iter()
        .map(|(_, value)| {
            64 + match value {
                Value::String(s) | Value::Hex(s) => s.len(),
                Value::Array(Array::Int8(a)) => a.len(),
                Value::Array(Array::UInt8(a)) => a.len(),
                Value::Array(Array::Int16(a)) => a.len() * 2,
                Value::Array(Array::UInt16(a)) => a.len() * 2,
                Value::Array(Array::Int32(a)) => a.len() * 4,
                Value::Array(Array::UInt32(a)) => a.len() * 4,
                Value::Array(Array::Float(a)) => a.len() * 4,
                _ => 0,
            }
        })
        .sum::<usize>();
    (512 + 2 * (dynamic + tags)) as u64
}
