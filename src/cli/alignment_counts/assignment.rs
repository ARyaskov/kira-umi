//! Adapter from decoded alignment records to the feature assignment API.

use std::{collections::HashMap, path::PathBuf};

use clap::{Args, ValueEnum};
use kira_bam::io::Record;
use kira_count::{
    alignment::{AlignmentRecord, Header},
    annotation::{self, AnnotationFormat},
    cigar::{Cigar, CigarOp},
    counting::{
        self, AssignmentStatus, CountingConfig, CountingUnit, FeatureAssignmentPolicy, Filters,
        Fragment, MultimappingPolicy, Stats, Strandedness,
    },
    index::FeatureIndex,
};
use noodles_sam::{
    alignment::record::{cigar::op::Kind, data::field::Tag},
    header::record::value::map::reference_sequence::tag::MOLECULE_TOPOLOGY,
};

use super::{
    Result, string_tag,
    transcript::{GeneHit, Transcripts},
};

#[derive(Clone, Copy, ValueEnum)]
enum Strand {
    Unstranded,
    Forward,
    Reverse,
}

#[derive(Clone, Copy, ValueEnum)]
enum Format {
    Gtf,
    Gff3,
    Bed3,
    Bed6,
    Bed12,
    Saf,
}

#[derive(Clone, Copy, ValueEnum)]
enum Policy {
    /// Check transcripts for single-end per-cell GTF gene counts with transcript IDs.
    Auto,
    /// Require a single transcript to explain the alignment and its splice junctions.
    Transcript,
    /// Use the union of features overlapping covered bases.
    Overlap,
}

#[derive(Args)]
pub(super) struct AnnotationArgs {
    /// Assign features directly from genomic annotation.
    #[arg(long)]
    annotation: Option<PathBuf>,
    /// Decide how alignments must match the annotation.
    #[arg(long, requires = "annotation", value_enum, default_value = "auto")]
    annotation_policy: Policy,
    /// Override the annotation format inferred from its extension.
    #[arg(long, requires = "annotation", value_enum)]
    annotation_format: Option<Format>,
    /// Feature type selected from GTF or GFF3.
    #[arg(long, requires = "annotation", default_value = "exon")]
    annotation_feature_type: String,
    /// GTF or GFF3 attribute identifying the enclosing feature.
    #[arg(long, requires = "annotation", default_value = "gene_id")]
    annotation_group_by: String,
    /// Library strand protocol for annotation assignment.
    #[arg(
        long,
        requires = "annotation",
        value_enum,
        default_value = "unstranded"
    )]
    strandedness: Strand,
}

impl AnnotationArgs {
    pub fn path(&self) -> Option<&std::path::Path> {
        self.annotation.as_deref()
    }

    pub fn load(
        &self,
        source_header: &noodles_sam::Header,
        paired: bool,
        per_cell: bool,
    ) -> Result<Option<Assigner>> {
        let Some(path) = &self.annotation else {
            return Ok(None);
        };
        let format = match self.annotation_format {
            Some(Format::Gtf) => AnnotationFormat::Gtf,
            Some(Format::Gff3) => AnnotationFormat::Gff3,
            Some(Format::Bed3) => AnnotationFormat::Bed3,
            Some(Format::Bed6) => AnnotationFormat::Bed6,
            Some(Format::Bed12) => AnnotationFormat::Bed12,
            Some(Format::Saf) => AnnotationFormat::Saf,
            None => AnnotationFormat::detect(path)?,
        };
        let mut records = annotation::parse(
            path,
            format,
            &self.annotation_feature_type,
            &self.annotation_group_by,
            None,
        )?;
        if records.is_empty() {
            return Err(
                "annotation has no features matching the selected type and grouping attribute"
                    .into(),
            );
        }
        let eligible = !paired
            && format == AnnotationFormat::Gtf
            && self.annotation_feature_type == "exon"
            && self.annotation_group_by == "gene_id";
        let transcript = match self.annotation_policy {
            Policy::Auto => {
                eligible
                    && per_cell
                    && records
                        .iter()
                        .any(|r| r.attrs.contains_key("transcript_id"))
            }
            Policy::Transcript if !eligible => return Err(
                "--annotation-policy transcript requires single-end GTF exons grouped by gene_id"
                    .into(),
            ),
            Policy::Transcript => true,
            Policy::Overlap => false,
        };
        let (index, transcripts) = if transcript {
            let (index, transcripts) = Transcripts::build(&mut records)?;
            (index, Some(transcripts))
        } else {
            (FeatureIndex::build(&records)?, None)
        };
        let mut header = Header::default();
        for (id, (name, sequence)) in source_header.reference_sequences().iter().enumerate() {
            header.ref_names.push(std::str::from_utf8(name)?.to_owned());
            if sequence
                .other_fields()
                .get(&MOLECULE_TOPOLOGY)
                .is_some_and(|value| value.as_slice() == b"circular")
            {
                header
                    .circular_lengths
                    .insert(u32::try_from(id)?, sequence.length().get() as u64);
            }
        }
        let config = CountingConfig {
            unit: if paired {
                CountingUnit::Fragment
            } else {
                CountingUnit::Read
            },
            strandedness: match self.strandedness {
                Strand::Unstranded => Strandedness::Unstranded,
                Strand::Forward => Strandedness::Forward,
                Strand::Reverse => Strandedness::Reverse,
            },
            filters: Filters {
                // The UMI mapping policy already chose the primary evidence.
                multimapping_policy: Some(MultimappingPolicy::All),
                assignment_policy: Some(FeatureAssignmentPolicy::None),
                ..Filters::default()
            },
            ..CountingConfig::default()
        };
        Ok(Some(Assigner {
            index,
            transcripts,
            header,
            config,
            stats: Stats::default(),
        }))
    }
}

pub(super) struct Assigner {
    index: FeatureIndex,
    transcripts: Option<Transcripts>,
    header: Header,
    config: CountingConfig,
    stats: Stats,
}

impl Assigner {
    pub fn has_transcripts(&self) -> bool {
        self.transcripts.is_some()
    }

    pub fn gene_hit(&mut self, record: &Record) -> Result<GeneHit<'_>> {
        self.transcripts
            .as_mut()
            .ok_or("gene hits require transcript assignment")?
            .assign(
                &self.index,
                &self.header,
                self.config.strandedness,
                &normalize_record(record)?,
            )
    }

    /// Resolve a single whole-unit assignment. No fractional contribution
    /// or alternative feature can become an integer molecule observation.
    pub fn feature(&mut self, first: &Record, mate: Option<&Record>) -> Result<Option<&str>> {
        if self.has_transcripts() {
            return Ok(match self.gene_hit(first)? {
                GeneHit::Unique(gene) => Some(gene),
                GeneHit::Missing | GeneHit::Ambiguous => None,
            });
        }
        let fragment = Fragment {
            qname: first.name().map_or_else(String::new, |name| {
                String::from_utf8_lossy(name).into_owned()
            }),
            records: std::iter::once(first)
                .chain(mate)
                .map(normalize_record)
                .collect::<Result<Vec<_>>>()?,
        };
        let assignment = counting::assign(
            &fragment,
            &self.index,
            &self.header,
            &self.config,
            &mut self.stats,
        );
        Ok(
            match (assignment.status, assignment.contributions.as_slice()) {
                (AssignmentStatus::Assigned, &[(id, counting::SCALE)]) => Some(
                    self.index
                        .feature_ids
                        .get(id as usize)
                        .ok_or("invalid assigned feature ID")?,
                ),
                _ => None,
            },
        )
    }
}

fn normalize_record(record: &Record) -> Result<AlignmentRecord> {
    let cigar = Cigar(
        record
            .cigar()
            .as_ref()
            .iter()
            .map(|op| {
                let kind = match op.kind() {
                    Kind::Match => CigarOp::M,
                    Kind::Insertion => CigarOp::I,
                    Kind::Deletion => CigarOp::D,
                    Kind::Skip => CigarOp::N,
                    Kind::SoftClip => CigarOp::S,
                    Kind::HardClip => CigarOp::H,
                    Kind::Pad => CigarOp::P,
                    Kind::SequenceMatch => CigarOp::Eq,
                    Kind::SequenceMismatch => CigarOp::X,
                };
                Ok((kind, u32::try_from(op.len())?))
            })
            .collect::<Result<Vec<_>>>()?,
    );
    cigar.validate()?;
    let sequence = record.sequence().as_ref();
    if !sequence.is_empty() && cigar.query_span()? != sequence.len() as u64 {
        return Err("CIGAR query span differs from SEQ length".into());
    }
    Ok(AlignmentRecord {
        flag: u16::from(record.flags()),
        ref_id: record
            .reference_sequence_id()
            .map(u32::try_from)
            .transpose()?,
        pos: record.alignment_start().map(|pos| (pos.get() - 1) as u64),
        mapq: record.mapping_quality().map(u8::from),
        cigar: Some(cigar),
        mate_ref_id: record
            .mate_reference_sequence_id()
            .map(u32::try_from)
            .transpose()?,
        mate_pos: record
            .mate_alignment_start()
            .map(|pos| (pos.get() - 1) as u64),
        tlen: record.template_length(),
        ..AlignmentRecord::default()
    })
}

type MateKey = (Option<Vec<u8>>, Vec<u8>);

#[derive(Default)]
pub(super) struct PendingPairs(HashMap<MateKey, Record>);

impl PendingPairs {
    pub fn add(&mut self, record: &mut Record, cap: usize) -> Result<Option<[Record; 2]>> {
        let name = record
            .name()
            .ok_or("paired primary record is missing its query name")?;
        let flags = record.flags();
        let first = match (flags.is_first_segment(), flags.is_last_segment()) {
            (true, false) => true,
            (false, true) => false,
            _ => {
                return Err(format!("paired record {name} must designate exactly one mate").into());
            }
        };
        let key = (
            string_tag(record, Tag::READ_GROUP)?.map(<[u8]>::to_vec),
            name.to_vec(),
        );
        if let Some(prior) = self.0.remove(&key) {
            if first == prior.flags().is_first_segment() {
                return Err(
                    format!("multiple primary alignments for the same end of {name}").into(),
                );
            }
            let current = std::mem::take(record);
            return Ok(Some(if first {
                [current, prior]
            } else {
                [prior, current]
            }));
        }
        if self.0.len() >= cap {
            return Err(format!("count reached --max-pending-pairs {cap}").into());
        }
        self.0.insert(key, std::mem::take(record));
        Ok(None)
    }

    pub fn finish(self) -> Result<()> {
        if let Some((_, name)) = self.0.keys().min() {
            return Err(
                format!("missing primary mate for {}", String::from_utf8_lossy(name)).into(),
            );
        }
        Ok(())
    }
}
