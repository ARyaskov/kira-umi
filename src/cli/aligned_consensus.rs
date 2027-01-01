use std::{
    collections::{BTreeMap, BTreeSet},
    io,
    path::PathBuf,
};

use clap::Args;
use kira_bam::{
    BamReader, BamWriter,
    io::{PgInfo, Record, append_pg},
    types::OutputFormat,
};
use kira_umi::{
    alignment::{namespace, string_tag},
    consensus::{ConsensusOptions, SimplexConsensus, cap_shared_error},
};
use noodles_sam::alignment::{
    record::{
        cigar::{Op, op::Kind},
        data::field::Tag,
    },
    record_buf::data::field::{Value, value::Array},
};

use super::{Result, io::Destination};

#[derive(Args)]
pub struct AlignedConsensus {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[arg(long)]
    reference: Option<PathBuf>,
    /// Require separate /A and /B input evidence for each family.
    #[arg(long)]
    duplex: bool,
    #[arg(long, default_value_t = 2)]
    min_reads: u64,
    #[arg(long, default_value_t = 2)]
    min_depth: u64,
    #[arg(long, default_value_t = 2)]
    min_base_quality: u8,
    #[arg(long, default_value_t = 60)]
    max_quality: u8,
    /// Shared errors introduced before the molecular tag was attached.
    #[arg(long, default_value_t = 45, value_parser = clap::value_parser!(u8).range(2..=93))]
    pre_umi_phred: u8,
    /// Independent errors introduced after the molecular tag was attached.
    #[arg(long, default_value_t = 40, value_parser = clap::value_parser!(u8).range(2..=93))]
    post_umi_phred: u8,
    #[arg(long, default_value_t = 250_000)]
    max_records: usize,
    /// Maximum number of covered bases, including deleted positions, in one input record.
    #[arg(long, default_value_t = 100_000)]
    max_record_bases: usize,
    /// Limit the total number of projected input bases.
    #[arg(long, default_value_t = 5_000_000)]
    max_projected_bases: usize,
}

type Evidence = BTreeMap<usize, Observation>;
type Insertions = BTreeMap<usize, Option<Vec<Observation>>>;
type TemplateKey = (Option<Vec<u8>>, Vec<u8>);
type PositionEvidence = BTreeMap<usize, [Vec<Observation>; 2]>;
type InsertionEvidence<'a> = BTreeMap<usize, [Vec<&'a [Observation]>; 2]>;
const RG: Tag = Tag::READ_GROUP;
const CB: Tag = Tag::CELL_BARCODE_ID;
const MI: Tag = Tag::UMI_ID;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Symbol {
    Base(u8),
    Deletion { start: usize, length: usize },
}

#[derive(Clone, Copy, Debug)]
struct Observation {
    symbol: Symbol,
    quality: u8,
}

impl Observation {
    fn missing() -> Self {
        Self {
            symbol: Symbol::Base(b'N'),
            quality: 0,
        }
    }
}

#[derive(Default)]
struct Template {
    bases: Evidence,
    insertions: Insertions,
    segments: u8,
}

#[derive(Default)]
struct Family {
    strands: [BTreeMap<TemplateKey, Template>; 2],
    reference: Option<usize>,
    min_mapq: Option<u8>,
    initialized: bool,
    read_groups: BTreeSet<Vec<u8>>,
    namespace: Option<kira_umi::alignment::Namespace>,
    cell: Option<Vec<u8>>,
}

struct Caller {
    settings: ConsensusOptions,
    simplex: SimplexConsensus,
    pre_umi_phred: u8,
}

#[derive(Clone, Copy)]
struct Call {
    symbol: Symbol,
    quality: u8,
    depth: u32,
    disagreements: u32,
}

impl Caller {
    fn strand_call(&mut self, observations: &[Observation]) -> Result<Call> {
        let depth = u32::try_from(observations.len())?;
        let mut call = Call {
            symbol: Observation::missing().symbol,
            quality: 0,
            depth,
            disagreements: 0,
        };
        if u64::from(depth) < self.settings.min_depth {
            return Ok(call);
        }
        if let Some(observation) = observations.first()
            && matches!(observation.symbol, Symbol::Deletion { .. })
            && observations
                .iter()
                .all(|other| other.symbol == observation.symbol)
        {
            call.symbol = observation.symbol;
            return Ok(call);
        }
        self.simplex.clear();
        let mut counts = [0u32; 4];
        for observation in observations {
            if let Symbol::Base(base) = observation.symbol {
                self.simplex.observe(&[base], &[observation.quality])?;
                if let Some(index) = b"ACGT".iter().position(|&b| b == base) {
                    counts[index] += 1;
                }
            }
        }
        if let Some(consensus) = self.simplex.call() {
            call.symbol = Symbol::Base(consensus.bases[0]);
            call.quality = consensus.qualities[0];
            call.disagreements = depth
                - match b"ACGT"
                    .iter()
                    .position(|&base| call.symbol == Symbol::Base(base))
                {
                    Some(index) => counts[index],
                    None => counts.into_iter().max().unwrap_or(0),
                };
        }
        Ok(call)
    }

    fn merge(&self, a: Call, b: Option<Call>) -> (Call, bool) {
        let (mut result, conflict) = match b {
            None => (a, false),
            Some(b) => {
                let conflict = a.symbol != b.symbol
                    && a.symbol != Observation::missing().symbol
                    && b.symbol != Observation::missing().symbol;
                let mut merged = Call {
                    symbol: Observation::missing().symbol,
                    quality: 0,
                    depth: a.depth.saturating_add(b.depth),
                    disagreements: a.disagreements.saturating_add(b.disagreements),
                };
                if a.symbol == b.symbol {
                    merged.symbol = a.symbol;
                    merged.quality = a.quality.min(b.quality);
                } else if conflict {
                    merged.disagreements = a
                        .disagreements
                        .saturating_add(b.depth)
                        .min(b.disagreements.saturating_add(a.depth));
                }
                (merged, conflict)
            }
        };
        if result.quality > 0 {
            result.quality = cap_shared_error(result.quality, self.pre_umi_phred);
        }
        (result, conflict)
    }
}

impl AlignedConsensus {
    pub fn run(self) -> Result<()> {
        self.call_and_write(false)
    }

    pub(super) fn run_sorted(self) -> Result<()> {
        self.call_and_write(true)
    }

    fn call_and_write(self, sort: bool) -> Result<()> {
        let settings = ConsensusOptions {
            min_reads: 1,
            min_depth: self.min_depth,
            min_base_quality: self.min_base_quality,
            max_quality: self.max_quality,
        };
        if self.min_reads == 0 {
            return Err("--min-reads must be positive".into());
        }
        let mut caller = Caller {
            settings,
            simplex: SimplexConsensus::with_error_rates(settings, None, Some(self.post_umi_phred))?,
            pre_umi_phred: self.pre_umi_phred,
        };
        let reference = self.reference.as_deref();
        let mut reader = if self.stdin.as_os_str() == "-" {
            BamReader::from_reader(io::stdin(), reference).map_err(io::Error::other)?
        } else {
            BamReader::open_with_reference(&self.stdin, reference).map_err(io::Error::other)?
        };
        let mut families = BTreeMap::<Vec<u8>, Family>::new();
        let mut record = Record::default();
        let mut records = 0;
        let mut remaining_bases = self.max_projected_bases;
        let mut assignments = BTreeMap::<TemplateKey, (Vec<u8>, usize)>::new();
        while reader
            .read_record_buf(&mut record)
            .map_err(io::Error::other)?
        {
            let flags = record.flags();
            if flags.is_secondary()
                || flags.is_supplementary()
                || flags.is_unmapped()
                || flags.is_qc_fail()
            {
                continue;
            }
            let Some(mi) = string_tag(&record, MI)? else {
                continue;
            };
            let (id, strand) = if self.duplex {
                match (mi.strip_suffix(b"/A"), mi.strip_suffix(b"/B")) {
                    (Some(id), None) if !id.is_empty() => (id, 0),
                    (None, Some(id)) if !id.is_empty() => (id, 1),
                    _ => return Err("duplex consensus requires MI ending in /A or /B".into()),
                }
            } else {
                (mi, 0)
            };
            records += 1;
            if records > self.max_records {
                return Err("aligned-consensus exceeds --max-records".into());
            }
            let name = record.name().ok_or("consensus input record has no QNAME")?;
            let rg = string_tag(&record, RG)?;
            let cell = string_tag(&record, CB)?;
            let current_namespace = namespace(reader.header(), rg)?;
            let family = families.entry(id.to_vec()).or_default();
            let mapq = record.mapping_quality().map(u8::from);
            let contig = record
                .reference_sequence_id()
                .ok_or("missing reference ID")?;
            if family.initialized {
                if family.reference != Some(contig)
                    || family.namespace.as_ref() != Some(&current_namespace)
                    || family.cell.as_deref() != cell
                {
                    return Err(format!(
                        "inconsistent reference, namespace or cell in MI {:?}",
                        String::from_utf8_lossy(id)
                    )
                    .into());
                }
                family.min_mapq = family.min_mapq.zip(mapq).map(|(a, b)| a.min(b));
            } else {
                family.initialized = true;
                family.reference = Some(contig);
                family.namespace = Some(current_namespace);
                family.cell = cell.map(<[u8]>::to_vec);
                family.min_mapq = mapq;
            }
            if let Some(rg) = rg {
                family.read_groups.insert(rg.to_vec());
            }
            let key = (rg.map(<[u8]>::to_vec), name.to_vec());
            let (owner, owner_strand) = assignments
                .entry(key.clone())
                .or_insert_with(|| (id.to_vec(), strand));
            if *owner != id || *owner_strand != strand {
                return Err(
                    format!("template {name:?} spans multiple molecular IDs or strands").into(),
                );
            }
            let template = family.strands[strand].entry(key).or_default();
            let segment = match (
                flags.is_segmented(),
                flags.is_first_segment(),
                flags.is_last_segment(),
            ) {
                (false, false, false) => 1,
                (true, true, false) => 2,
                (true, false, true) => 4,
                _ => return Err(format!("invalid mate flags for {name:?}").into()),
            };
            if template.segments & segment != 0
                || (template.segments != 0 && (template.segments | segment) & 1 != 0)
            {
                return Err(
                    format!("multiple primary observations for one segment of {name:?}").into(),
                );
            }
            template.segments |= segment;
            let limit = self.max_record_bases.min(remaining_bases);
            remaining_bases -= project_record(&record, template, limit, self.min_base_quality)?;
        }
        let format = OutputFormat::from_path_ext(&self.stdout);
        let destination = Destination::new(self.stdout, false)?;
        let mut header = reader.header().clone();
        if let Some(metadata) = header.header_mut() {
            use noodles_sam::header::record::value::map::header::tag;
            metadata.other_fields_mut().shift_remove(&tag::SORT_ORDER);
            metadata
                .other_fields_mut()
                .shift_remove(&tag::SUBSORT_ORDER);
            metadata.other_fields_mut().shift_remove(&tag::GROUP_ORDER);
        }
        let mut pg = PgInfo::new("aligned-consensus", true);
        pg.id_prefix = "kira-umi.aligned-consensus".into();
        pg.name = "kira-umi".into();
        pg.version = env!("CARGO_PKG_VERSION").into();
        append_pg(&mut header, &pg).map_err(io::Error::other)?;
        let mut called_records = Vec::new();
        let mut merged_groups = BTreeMap::new();
        for (index, (id, family)) in families.into_iter().enumerate() {
            if (family.strands[0].len() as u64) < self.min_reads
                || (self.duplex && (family.strands[1].len() as u64) < self.min_reads)
            {
                continue;
            }
            let rg = consensus_read_group(&family, &mut header, &mut merged_groups)?;
            if let Some(mut record) = call_family(&mut caller, family, id, index, self.duplex)? {
                if let Some(rg) = rg {
                    record.data_mut().insert(RG, Value::String(rg.into()));
                }
                called_records.push(record);
            }
        }
        if sort {
            super::molecular_bam::coordinate_sort(&mut header, &mut called_records);
        }
        let mut writer =
            BamWriter::from_writer_with_reference(destination.writer()?, header, format, reference)
                .map_err(io::Error::other)?;
        writer.write_header().map_err(io::Error::other)?;
        for record in called_records {
            writer.write_record_buf(&record).map_err(io::Error::other)?;
        }
        writer.finish().map_err(io::Error::other)?;
        destination.commit()?;
        Ok(())
    }
}

fn merge_base(current: &mut Observation, next: Observation) {
    if current.quality == next.quality && current.symbol != next.symbol {
        *current = Observation {
            symbol: Symbol::Base(b'N'),
            quality: current.quality,
        };
    } else if next.quality > current.quality {
        *current = next;
    }
}

fn project_record(
    record: &Record,
    template: &mut Template,
    max: usize,
    min_base_quality: u8,
) -> Result<usize> {
    let mut position: usize = record
        .alignment_start()
        .ok_or("missing alignment start")?
        .into();
    let mut offset = 0usize;
    let mut covered = 0usize;
    let seq = record.sequence().as_ref();
    let scores = record.quality_scores().as_ref();
    if scores.len() != seq.len() {
        return Err("aligned consensus requires one quality per base".into());
    }
    let mut observed_insertions = BTreeMap::new();
    let mut observed_bases = BTreeMap::new();
    for op in record.cigar().as_ref() {
        let len = op.len();
        if len == 0 {
            return Err("zero-length CIGAR operation".into());
        }
        let kind = op.kind();
        let next_offset = offset
            .checked_add(if kind.consumes_read() { len } else { 0 })
            .ok_or("query overflow")?;
        let next_position = position
            .checked_add(if kind.consumes_reference() { len } else { 0 })
            .ok_or("coordinate overflow")?;
        if next_offset > seq.len() {
            return Err("CIGAR exceeds query sequence length".into());
        }
        if matches!(
            kind,
            Kind::Match
                | Kind::SequenceMatch
                | Kind::SequenceMismatch
                | Kind::Insertion
                | Kind::Deletion
        ) {
            covered = covered.checked_add(len).ok_or("coverage overflow")?;
            if covered > max {
                return Err(
                    "aligned consensus exceeds --max-record-bases or --max-projected-bases".into(),
                );
            }
        }
        let base_at = |i: usize| {
            let base = seq[i].to_ascii_uppercase();
            if !b"ACGT".contains(&base) || !(min_base_quality..=93).contains(&scores[i]) {
                Observation::missing()
            } else {
                Observation {
                    symbol: Symbol::Base(base),
                    quality: scores[i],
                }
            }
        };
        match kind {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                for (p, i) in (position..next_position).zip(offset..next_offset) {
                    observed_bases.insert(p, base_at(i));
                }
            }
            Kind::Insertion => {
                let inserted: Vec<_> = (offset..next_offset).map(base_at).collect();
                if observed_insertions.insert(position, inserted).is_some() {
                    return Err("multiple adjacent insertion operations at one position".into());
                }
            }
            Kind::Deletion => {
                for p in position..next_position {
                    observed_bases.insert(
                        p,
                        Observation {
                            symbol: Symbol::Deletion {
                                start: position,
                                length: len,
                            },
                            quality: 0,
                        },
                    );
                }
            }
            _ => {}
        }
        offset = next_offset;
        position = next_position;
    }
    if offset != seq.len() {
        return Err("CIGAR does not consume query sequence".into());
    }
    for (&position, &base) in &observed_bases {
        if matches!(base.symbol, Symbol::Base(b'A' | b'C' | b'G' | b'T'))
            && position
                .checked_sub(1)
                .and_then(|left| observed_bases.get(&left))
                .is_some_and(|base| matches!(base.symbol, Symbol::Base(b'A' | b'C' | b'G' | b'T')))
        {
            // A read spanning both flanks can support either an insertion or the
            // empty allele. A mate conflict abstains from calling that insertion.
            let allele = observed_insertions.remove(&position).unwrap_or_default();
            template
                .insertions
                .entry(position)
                .and_modify(|current| {
                    if let Some(prior) = current {
                        if prior.len() == allele.len()
                            && prior.iter().zip(&allele).all(|(x, y)| x.symbol == y.symbol)
                        {
                            for (prior, next) in prior.iter_mut().zip(&allele) {
                                prior.quality = prior.quality.max(next.quality);
                            }
                        } else {
                            *current = None;
                        }
                    }
                })
                .or_insert(Some(allele));
        }
    }
    for (position, base) in observed_bases {
        template
            .bases
            .entry(position)
            .and_modify(|prior| {
                if matches!(prior.symbol, Symbol::Deletion { .. })
                    || matches!(base.symbol, Symbol::Deletion { .. })
                {
                    if prior.symbol != base.symbol {
                        *prior = Observation::missing();
                    }
                } else {
                    merge_base(prior, base);
                }
            })
            .or_insert(base);
    }
    Ok(covered)
}

#[derive(Default)]
struct CallSequence {
    bases: Vec<u8>,
    qualities: Vec<u8>,
    cigar: Vec<Op>,
    depth: [Vec<u32>; 2],
    disagreements: [Vec<u32>; 2],
    conflicts: u32,
}

impl CallSequence {
    fn op(&mut self, kind: Kind, length: usize) {
        if let Some(last) = self.cigar.last_mut()
            && last.kind() == kind
        {
            *last = Op::new(kind, last.len() + length);
        } else {
            self.cigar.push(Op::new(kind, length));
        }
    }

    fn push(&mut self, caller: &Caller, kind: Kind, a: Call, b: Option<Call>) {
        let (final_call, conflict) = caller.merge(a, b);
        self.conflicts += u32::from(conflict);
        if let Symbol::Base(base) = final_call.symbol {
            self.op(kind, 1);
            self.bases.push(base);
            self.qualities.push(final_call.quality);
            self.depth[0].push(a.depth);
            self.disagreements[0].push(a.disagreements);
            if let Some(b) = b {
                self.depth[1].push(b.depth);
                self.disagreements[1].push(b.disagreements);
            }
        }
    }
}

fn aggregate(family: &Family, min_quality: u8) -> (PositionEvidence, InsertionEvidence<'_>) {
    let mut positions: BTreeMap<_, [Vec<_>; 2]> = BTreeMap::new();
    let mut indels: BTreeMap<_, [Vec<_>; 2]> = BTreeMap::new();
    for (strand, templates) in family.strands.iter().enumerate() {
        for template in templates.values() {
            for (&pos, &observation) in &template.bases {
                let observations = &mut positions.entry(pos).or_default()[strand];
                if matches!(observation.symbol, Symbol::Deletion { .. })
                    || (observation.symbol != Observation::missing().symbol
                        && observation.quality >= min_quality)
                {
                    observations.push(observation);
                }
            }
            for (&pos, insertion) in &template.insertions {
                if let Some(insertion) = insertion {
                    indels.entry(pos).or_default()[strand].push(insertion.as_slice());
                }
            }
        }
    }
    (positions, indels)
}

fn call_family(
    caller: &mut Caller,
    family: Family,
    id: Vec<u8>,
    index: usize,
    duplex: bool,
) -> Result<Option<Record>> {
    let (positions, insertions) = aggregate(&family, caller.settings.min_base_quality);
    let mut calls = BTreeMap::new();
    for (pos, [a, b]) in positions {
        let a = caller.strand_call(&a)?;
        let b = if duplex {
            Some(caller.strand_call(&b)?)
        } else {
            None
        };
        calls.insert(pos, (a, b));
    }
    let mut sequence = CallSequence::default();
    let is_base = |&(a, b)| matches!(caller.merge(a, b).0.symbol, Symbol::Base(_));
    let Some((&start, _)) = calls.iter().find(|(_, call)| is_base(*call)) else {
        return Ok(None);
    };
    let Some((&stop, _)) = calls.iter().rev().find(|(_, call)| is_base(*call)) else {
        return Ok(None);
    };
    let mut next_position = start;
    for (&position, &(mut a, b)) in calls.range(start..=stop) {
        if position < next_position {
            continue;
        }
        let gap = position - next_position;
        if gap != 0 {
            sequence.op(Kind::Skip, gap);
        }
        if gap == 0
            && position > start
            && let Some(alleles) = insertions.get(&position)
        {
            add_insertion(caller, &mut sequence, alleles, duplex)?;
        }
        if let Symbol::Deletion {
            start: deletion_start,
            length,
        } = caller.merge(a, b).0.symbol
        {
            let end = deletion_start
                .checked_add(length)
                .ok_or("deletion endpoint overflow")?;
            if deletion_start == position
                && end <= stop
                && (position..end).all(|pos| {
                    calls.get(&pos).is_some_and(|&(a, b)| {
                        caller.merge(a, b).0.symbol
                            == Symbol::Deletion {
                                start: deletion_start,
                                length,
                            }
                    })
                })
            {
                sequence.op(Kind::Deletion, length);
                next_position = end;
                continue;
            }
            a.symbol = Observation::missing().symbol;
        }
        sequence.push(caller, Kind::Match, a, b);
        next_position = position + 1;
    }
    if sequence.bases.is_empty() {
        return Ok(None);
    }
    let mut record = Record::default();
    *record.name_mut() = Some(format!("molecule-{}", index + 1).into());
    *record.flags_mut() = Default::default();
    *record.reference_sequence_id_mut() = family.reference;
    *record.alignment_start_mut() = start.try_into().ok();
    *record.mapping_quality_mut() = family.min_mapq.and_then(|q| q.try_into().ok());
    *record.sequence_mut() = sequence.bases.into();
    *record.quality_scores_mut() = sequence.qualities.into();
    *record.cigar_mut() = sequence.cigar.into();
    let tags = record.data_mut();
    tags.insert(MI, Value::String(id.into()));
    if let Some(cell) = family.cell {
        tags.insert(CB, Value::String(cell.into()));
    }
    for (strand, (depth, disagreements)) in sequence
        .depth
        .into_iter()
        .zip(sequence.disagreements)
        .enumerate()
    {
        if strand == 1 && !duplex {
            break;
        }
        let suffix = b'a' + strand as u8;
        tags.insert(
            Tag::new(b'z', suffix),
            Value::from(u32::try_from(family.strands[strand].len())?),
        );
        tags.insert(Tag::new(b'y', suffix), Value::Array(Array::UInt32(depth)));
        tags.insert(
            Tag::new(b'x', suffix),
            Value::Array(Array::UInt32(disagreements)),
        );
    }
    tags.insert(Tag::new(b'z', b'd'), Value::from(sequence.conflicts));
    Ok(Some(record))
}

fn add_insertion(
    caller: &mut Caller,
    sequence: &mut CallSequence,
    alleles: &[Vec<&[Observation]>; 2],
    duplex: bool,
) -> Result<()> {
    let selected = &alleles[..if duplex { 2 } else { 1 }];
    let Some(example) = selected[0].first() else {
        return Ok(());
    };
    if example.is_empty()
        || selected.iter().any(|observations| {
            (observations.len() as u64) < caller.settings.min_depth
                || observations.iter().any(|candidate| {
                    candidate.len() != example.len()
                        || candidate.iter().zip(*example).any(|(a, b)| {
                            a.symbol != b.symbol || a.symbol == Observation::missing().symbol
                        })
                })
        })
    {
        return Ok(());
    }
    for offset in 0..example.len() {
        let first: Vec<_> = selected[0].iter().map(|obs| obs[offset]).collect();
        let a = caller.strand_call(&first)?;
        let b = if duplex {
            let second: Vec<_> = selected[1].iter().map(|obs| obs[offset]).collect();
            Some(caller.strand_call(&second)?)
        } else {
            None
        };
        sequence.push(caller, Kind::Insertion, a, b);
    }
    Ok(())
}

fn consensus_read_group(
    family: &Family,
    header: &mut noodles_sam::Header,
    cache: &mut BTreeMap<kira_umi::alignment::Namespace, Vec<u8>>,
) -> Result<Option<Vec<u8>>> {
    use noodles_sam::header::record::value::map::read_group::tag;
    let Some(first) = family.read_groups.first() else {
        return Ok(None);
    };
    if family.read_groups.len() == 1 {
        return Ok(Some(first.clone()));
    }
    let namespace = family
        .namespace
        .as_ref()
        .ok_or("consensus family missing namespace")?;
    if let Some(id) = cache.get(namespace) {
        return Ok(Some(id.clone()));
    }
    let source = header
        .read_groups()
        .get(first.as_slice())
        .ok_or("unknown consensus read group")?;
    let metadata = source.other_fields();
    let mut merged = noodles_sam::header::record::value::Map::default();
    for key in [tag::SAMPLE, tag::LIBRARY] {
        if let Some(value) = metadata.get(&key) {
            merged.other_fields_mut().insert(key, value.clone());
        }
    }
    let offset = cache.len() + 1;
    let id = (offset..)
        .map(|i| format!("kira-umi.consensus.{i}").into_bytes())
        .find(|candidate| !header.read_groups().contains_key(candidate.as_slice()))
        .ok_or("consensus read group ID exhausted")?;
    header.read_groups_mut().insert(id.clone().into(), merged);
    cache.insert(namespace.clone(), id.clone());
    Ok(Some(id))
}
