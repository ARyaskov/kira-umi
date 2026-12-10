//! Exact two-stage partitioning for arbitrary alignment order.
//!
//! Name partitions bring together primary mates and alternate alignments.
//! Context partitions bring together templates with the same molecular key.
//! A disk-backed table keyed by original ordinal records family decisions.
//! A final merge keeps the original input order.

use std::{
    cmp::Reverse,
    collections::{BTreeMap, BinaryHeap},
    fs::File,
    hash::{DefaultHasher, Hash, Hasher},
    io::{self, BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::PathBuf,
};

use super::{
    AlignmentPolicy, BamReader, BamWriter, Context, Decision, FivePrimeEnd, GroupingOptions,
    Hardware, Namespace, Operation, OutputFormat, PackedUmi, Record, Result, Template,
    assign_group, collect_groups, is_alternate, propagate_alternates, read_key, write_record,
};

pub(super) struct Options {
    pub partitions: usize,
    pub max_records: usize,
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
) -> Result<Processed> {
    let root = directory.path();
    let mut names = (0..options.partitions)
        .map(|partition| NamePartition {
            bam: root.join(format!("reads-{partition}.bam")),
            ordinals: root.join(format!("ordinals-{partition}.bin")),
            count: 0,
            has_alternates: false,
        })
        .collect::<Vec<_>>();
    let mut name_sinks: Vec<Option<NameSink>> = (0..options.partitions).map(|_| None).collect();
    let mut count = 0usize;
    let mut record = Record::default();
    while reader
        .read_record_buf(&mut record)
        .map_err(io::Error::other)?
    {
        let partition = match read_key(&record)? {
            Some(key) => bucket(key, options.partitions),
            None => count % options.partitions,
        };
        let path = &mut names[partition];
        if path.count == options.max_records {
            return Err(partition_limit("read-name", partition, options.max_records));
        }
        let sink = match &mut name_sinks[partition] {
            Some(sink) => sink,
            slot @ None => slot.insert(path.writer(reader.header().clone())?),
        };
        sink.records
            .write_record_buf(&record)
            .map_err(io::Error::other)?;
        write_integer(&mut sink.ordinals, count as u64)?;
        path.count += 1;
        path.has_alternates |= is_alternate(&record);
        count = count
            .checked_add(1)
            .ok_or("input ordinal exceeds addressable range")?;
    }
    for sink in name_sinks.into_iter().flatten() {
        sink.finish()?;
    }

    let mut contexts = (0..options.partitions)
        .map(|partition| ContextPartition {
            path: root.join(format!("contexts-{partition}.bin")),
            count: 0,
            sink: None,
        })
        .collect::<Vec<_>>();
    for name in names.iter().filter(|part| part.count > 0) {
        let (records, ordinals) = name.load()?;
        let groups = collect_groups(reader.header(), &records, options.policy)?;
        for (context, members) in groups {
            let partition = context_bucket(&context, options.partitions);
            let part = &mut contexts[partition];
            if members.len() > options.max_records - part.count {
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
    for part in &mut contexts {
        if let Some(mut sink) = part.sink.take() {
            sink.flush()?;
        }
    }

    let mut decisions = File::options()
        .create_new(true)
        .read(true)
        .write(true)
        .open(root.join("decisions.bin"))?;
    decisions.set_len(decision_offset(count)?)?;
    for part in contexts.iter().filter(|part| part.count > 0) {
        for (context, members) in part.load()? {
            if options.grouping.method == kira_umi::grouping::GroupingMethod::Percentile {
                for ordinal in members.iter().flat_map(Template::ordinals) {
                    store_decision(&mut decisions, ordinal, Decision::Filtered)?;
                }
            }
            assign_group(
                options.hardware,
                options.grouping,
                &context,
                members,
                |_, best, template| {
                    // Output labels are independent of how the input is partitioned.
                    let id = best[0].min(best[1]) as u64 + 1;
                    let decision = Decision::Family {
                        id,
                        winner: best == template.records,
                    };
                    for ordinal in template.ordinals() {
                        store_decision(&mut decisions, ordinal, decision)?;
                    }
                    Ok(())
                },
            )?;
        }
    }

    for name in names.iter().filter(|part| part.has_alternates) {
        let (records, ordinals) = name.load()?;
        let mut local = ordinals
            .iter()
            .map(|&ordinal| {
                decisions.seek(SeekFrom::Start(decision_offset(ordinal)?))?;
                read_decision(&mut decisions)
            })
            .collect::<io::Result<Vec<_>>>()?;
        propagate_alternates(&records, &mut local)?;
        for (record, (ordinal, decision)) in records.iter().zip(ordinals.into_iter().zip(local)) {
            if is_alternate(record) && decision != Decision::Unchanged {
                store_decision(&mut decisions, ordinal, decision)?;
            }
        }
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

struct NamePartition {
    bam: PathBuf,
    ordinals: PathBuf,
    count: usize,
    has_alternates: bool,
}

impl NamePartition {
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
        self.count += 1;
        Ok(())
    }

    fn load(&self) -> Result<BTreeMap<Context, Vec<Template>>> {
        let mut input = BufReader::new(File::open(&self.path)?);
        let mut groups = BTreeMap::<Context, Vec<Template>>::new();
        for _ in 0..self.count {
            let namespace = Namespace {
                sample: read_bytes(&mut input)?,
                library: read_bytes(&mut input)?,
            };
            let cell = read_bytes(&mut input)?;
            let ends = [read_end(&mut input)?, read_end(&mut input)?];
            let records = [
                read_integer(&mut input)? as usize,
                read_integer(&mut input)? as usize,
            ];
            let quality = read_integer(&mut input)?;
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
            groups.entry(context).or_default().push(Template {
                records,
                quality,
                umi: PackedUmi::encode(umi)?,
            });
        }
        Ok(groups)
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

fn bucket(value: impl Hash, partitions: usize) -> usize {
    let mut hash = DefaultHasher::new();
    value.hash(&mut hash);
    (hash.finish() % partitions as u64) as usize
}

fn context_bucket(context: &Context, partitions: usize) -> usize {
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

fn store_decision(file: &mut File, ordinal: usize, decision: Decision) -> io::Result<()> {
    let (status, id) = match decision {
        Decision::Unchanged => (0, 0),
        Decision::Filtered => (1, 0),
        Decision::Family { id, winner: false } => (2, id),
        Decision::Family { id, winner: true } => (3, id),
    };
    let mut bytes = [status; DECISION_LEN as usize];
    bytes[1..].copy_from_slice(&id.to_le_bytes());
    file.seek(SeekFrom::Start(decision_offset(ordinal)?))?;
    file.write_all(&bytes)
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
