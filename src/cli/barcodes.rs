use std::{
    io::{self, Write},
    path::{Path, PathBuf},
};

use clap::{Args, ValueEnum};
use kira_bam::{
    BamWriter,
    io::{PgInfo, Record, append_pg},
    types::OutputFormat,
};
use kira_fastq::{
    FastqReader, FastqRecord, FastqWriter, InterleavedFastqReader, PairedFastqReader,
    writer::PathWriter,
};
use kira_umi::{
    Hardware, PackedUmi,
    barcode::{
        BarcodeDiscovery, BarcodeError, BarcodeWhitelist, Correction, ExtractedRead, ReadStructure,
    },
};

use noodles_sam::{
    Header,
    alignment::{
        record::{Flags, data::field::Tag},
        record_buf::data::field::Value,
    },
    header::record::value::{
        Map,
        map::{ReadGroup, read_group::tag as rg_tag},
    },
};

use super::{
    Result,
    io::{Destination, distinct_outputs, input, read_line},
};

#[derive(Args)]
struct Structure {
    #[arg(long, conflicts_with = "read_structure")]
    bc_pattern: Option<String>,
    #[arg(long)]
    read_structure: Option<ReadStructure>,
    #[arg(long)]
    three_prime: bool,
    /// Interpret barcode patterns as N/C/X strings or regular expressions.
    #[arg(long, value_enum, default_value = "string")]
    extract_method: ExtractMethod,
}

#[derive(Clone, Copy, ValueEnum)]
enum ExtractMethod {
    String,
    Regex,
}

impl ExtractMethod {
    fn parse(self, pattern: &str, three_prime: bool) -> Result<ReadStructure> {
        Ok(match (self, three_prime) {
            (Self::String, _) => ReadStructure::pattern(pattern, three_prime)?,
            (Self::Regex, false) => ReadStructure::regex(pattern)?,
            (Self::Regex, true) => return Err("--three-prime is supported only with string patterns; use a regex suffix match such as .* followed by captures anchored with $".into()),
        })
    }
}

impl Structure {
    fn parse(self) -> Result<Option<ReadStructure>> {
        if let Some(pattern) = self.bc_pattern {
            Ok(Some(self.extract_method.parse(&pattern, self.three_prime)?))
        } else {
            Ok(self.read_structure)
        }
    }
}

#[derive(Clone, Copy, Eq, PartialEq, ValueEnum)]
enum ExtractFormat {
    Fastq,
    Ubam,
}

#[derive(Clone, Copy, Default, Eq, PartialEq, ValueEnum)]
enum BarcodeOutput {
    #[default]
    NameSuffix,
    SamComment,
}

#[derive(Clone, Copy, Eq, PartialEq, ValueEnum)]
enum BarcodeOnly {
    R1,
    R2,
}

#[derive(Args)]
pub struct Extract {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[command(flatten)]
    structure: Structure,
    #[arg(long, value_enum, default_value = "fastq")]
    format: ExtractFormat,
    /// Store FASTQ barcodes in the read name or in SAM tags after the name.
    #[arg(long, value_enum, default_value = "name-suffix")]
    barcode_output: BarcodeOutput,
    /// Join two source-read UMI segments with a hyphen in RX.
    #[arg(long)]
    duplex_umi: bool,
    /// Correct cell barcodes against this whitelist before writing CB.
    #[arg(long)]
    whitelist: Option<PathBuf>,
    #[arg(long, value_enum, default_value = "distance", requires = "whitelist")]
    correction_method: CorrectionMethod,
    #[arg(long, default_value_t = 1, requires = "whitelist")]
    barcode_edit_distance_threshold: u8,
    #[arg(long, requires = "whitelist")]
    min_posterior: Option<f64>,
    /// SAM read-group ID for uBAM output.
    #[arg(long)]
    read_group: Option<String>,
    #[arg(long, requires = "read_group")]
    sample_name: Option<String>,
    #[arg(long, requires = "read_group")]
    library_name: Option<String>,
    #[arg(long, conflicts_with = "interleaved")]
    read2_in: Option<PathBuf>,
    #[arg(long, requires = "read2_in")]
    read2_out: Option<PathBuf>,
    #[arg(long)]
    interleaved: bool,
    #[arg(long, conflicts_with = "read_structure2")]
    bc_pattern2: Option<String>,
    #[arg(long)]
    read_structure2: Option<ReadStructure>,
    /// Extract barcodes from this mate and emit the other mate as single-end.
    #[arg(long, value_enum)]
    barcode_only: Option<BarcodeOnly>,
    /// Synchronized index FASTQ for I1.
    #[arg(long, requires = "index1_structure")]
    index1_in: Option<PathBuf>,
    #[arg(long, requires = "index1_in")]
    index1_structure: Option<ReadStructure>,
    /// Synchronized index FASTQ for I2.
    #[arg(long, requires = "index2_structure")]
    index2_in: Option<PathBuf>,
    #[arg(long, requires = "index2_in")]
    index2_structure: Option<ReadStructure>,
    #[arg(long, default_value_t = 0, value_parser = clap::value_parser!(u8).range(0..=93))]
    min_umi_quality: u8,
    #[arg(long, default_value_t = 0, value_parser = clap::value_parser!(u8).range(0..=93))]
    min_cell_quality: u8,
}

impl Extract {
    pub fn run(self, qc: &mut super::qc::Metrics) -> Result<()> {
        let paired = self.read2_in.is_some() || self.interleaved;
        if self.format == ExtractFormat::Ubam && self.barcode_output == BarcodeOutput::SamComment {
            return Err("--barcode-output sam-comment requires FASTQ output".into());
        }
        let structured =
            self.format == ExtractFormat::Ubam || self.barcode_output == BarcodeOutput::SamComment;
        if !structured && (self.whitelist.is_some() || self.duplex_umi) {
            return Err("cell correction and duplex UMI extraction require uBAM or --barcode-output sam-comment".into());
        }
        let correction = self
            .whitelist
            .as_deref()
            .map(|path| -> Result<_> {
                let radius = self.barcode_edit_distance_threshold;
                let min_posterior = self
                    .correction_method
                    .validate(radius, self.min_posterior)?;
                let whitelist =
                    self.correction_method
                        .load_whitelist(path, Hardware::detect()?, radius)?;
                Ok((whitelist, min_posterior))
            })
            .transpose()?;
        if self.barcode_only.is_some() && !paired {
            return Err("--barcode-only requires paired or interleaved input".into());
        }
        if self.barcode_only.is_some() && self.read2_out.is_some() {
            return Err("--barcode-only writes single-end output to --stdout".into());
        }
        let bam_header = match self.format {
            ExtractFormat::Fastq
                if self.read2_in.is_some()
                    && self.read2_out.is_none()
                    && self.barcode_only.is_none() =>
            {
                return Err("--read2-in requires --read2-out for FASTQ output".into());
            }
            ExtractFormat::Fastq if self.read_group.is_some() => {
                return Err("--read-group requires --format ubam".into());
            }
            ExtractFormat::Fastq => None,
            ExtractFormat::Ubam if self.read2_out.is_some() => {
                return Err("--format ubam writes both mates to --stdout; omit --read2-out".into());
            }
            ExtractFormat::Ubam => Some(bam_header(
                self.read_group.as_deref(),
                self.sample_name.as_deref(),
                self.library_name.as_deref(),
            )?),
        };
        let prime = self.structure.three_prime;
        if prime && self.structure.bc_pattern.is_none() && self.bc_pattern2.is_none() {
            return Err("--three-prime requires --bc-pattern or --bc-pattern2".into());
        }
        let method = self.structure.extract_method;
        let first = self.structure.parse()?;
        let second = match self.bc_pattern2 {
            Some(pattern) => Some(method.parse(&pattern, prime)?),
            None => self.read_structure2,
        };
        let structures = [
            first.as_ref(),
            second.as_ref(),
            self.index1_structure.as_ref(),
            self.index2_structure.as_ref(),
        ];
        if structures.iter().all(Option::is_none) {
            return Err(
                "specify a barcode pattern or read structure for at least one input".into(),
            );
        }
        if matches!(self.barcode_only, Some(BarcodeOnly::R1)) && first.is_none()
            || matches!(self.barcode_only, Some(BarcodeOnly::R2)) && second.is_none()
        {
            return Err("--barcode-only requires a structure for the designated mate".into());
        }
        let emit = [
            self.barcode_only != Some(BarcodeOnly::R1),
            paired && self.barcode_only != Some(BarcodeOnly::R2),
        ];
        if second.is_some() && self.read2_in.is_none() && !self.interleaved {
            return Err("a read-two pattern requires paired or interleaved input".into());
        }
        if let Some(path) = &self.read2_out {
            distinct_outputs(&self.stdout, path)?;
        }
        if [
            Some(self.stdin.as_path()),
            self.read2_in.as_deref(),
            self.index1_in.as_deref(),
            self.index2_in.as_deref(),
        ]
        .into_iter()
        .flatten()
        .filter(|path| *path == Path::new("-"))
        .count()
            > 1
        {
            return Err(
                "only one input may use stdin. Use --interleaved for a paired input stream".into(),
            );
        }
        let mut source = match self.read2_in {
            Some(ref path) => Reads::Split(Box::new(
                PairedFastqReader::new(reader(&self.stdin)?, reader(path)?).with_id_check(true),
            )),
            None if self.interleaved => Reads::Interleaved(
                InterleavedFastqReader::new(reader(&self.stdin)?).with_id_check(true),
            ),
            None => Reads::Single(reader(&self.stdin)?),
        };
        let mut index1 = self.index1_in.as_deref().map(reader).transpose()?;
        let mut index2 = self.index2_in.as_deref().map(reader).transpose()?;
        let mut output1 = Output::open(self.stdout, bam_header, self.read_group)?;
        let mut output2 = self
            .read2_out
            .map(|path| Output::open(path, None, None))
            .transpose()?;
        let mut extraction = Extraction {
            barcode_output: self.barcode_output,
            duplex_umi: self.duplex_umi,
            ..Extraction::default()
        };
        let mut correction_scratch = Vec::new();
        let mut low_quality = 0u64;
        let mut unmatched = 0u64;
        loop {
            let (one, two) = source
                .next()?
                .map_or((None, None), |(one, two)| (Some(one), two));
            let i1 = index_record(index1.as_mut(), one, "I1")?;
            let i2 = index_record(index2.as_mut(), one, "I2")?;
            let Some(one) = one else { break };
            qc.fragments += 1;
            qc.reads += 1 + u64::from(two.is_some());
            match extraction.prepare(
                [Some(one), two, i1, i2],
                structures,
                emit,
                self.min_umi_quality,
                self.min_cell_quality,
            )? {
                Selection::Keep => {
                    qc.barcodes.extracted += 1;
                }
                Selection::LowQuality => {
                    low_quality += 1;
                    continue;
                }
                Selection::Unmatched => {
                    unmatched += 1;
                    continue;
                }
            }
            if let Some((whitelist, min_posterior)) = &correction {
                let status = extraction.correct_cell(
                    whitelist,
                    self.correction_method,
                    *min_posterior,
                    &mut correction_scratch,
                )?;
                qc.barcodes.correction(status);
            }
            if emit[0] {
                output1.write(
                    &mut extraction,
                    one,
                    first.as_ref().map(|_| 0),
                    emit[1].then_some(false),
                )?;
            }
            if emit[1]
                && let Some(two) = two
            {
                output2.as_mut().unwrap_or(&mut output1).write(
                    &mut extraction,
                    two,
                    second.as_ref().map(|_| 1),
                    emit[0].then_some(true),
                )?;
            }
        }
        let first_dest = output1.finish()?;
        let second_dest = output2.map(Output::finish).transpose()?;
        first_dest.commit()?;
        if let Some(destination) = second_dest {
            destination.commit()?;
        }
        if low_quality > 0 {
            eprintln!(
                "kira-umi: discarded {low_quality} reads or read pairs below barcode quality thresholds"
            );
        }
        qc.barcodes.pattern_miss = unmatched;
        qc.barcodes.low_quality = low_quality;
        report_unmatched(unmatched);
        Ok(())
    }
}

pub(super) fn reader(path: &Path) -> Result<FastqReader> {
    Ok(if path == Path::new("-") {
        FastqReader::from_reader_auto(io::BufReader::new(io::stdin()))?
    } else {
        FastqReader::from_path_auto(path)?
    })
}

fn index_record<'a>(
    reader: Option<&'a mut FastqReader>,
    template: Option<FastqRecord<'_>>,
    label: &str,
) -> Result<Option<FastqRecord<'a>>> {
    let Some(reader) = reader else {
        return Ok(None);
    };
    match (template, reader.next()?) {
        (Some(template), Some(index))
            if kira_fastq::canonical_read_id(template.id())
                == kira_fastq::canonical_read_id(index.id()) =>
        {
            Ok(Some(index))
        }
        (Some(template), Some(index)) => Err(format!(
            "{label} read ID {:?} does not match template {:?}",
            String::from_utf8_lossy(index.id()),
            String::from_utf8_lossy(template.id())
        )
        .into()),
        (Some(_), None) => Err(format!("{label} ended before the template input").into()),
        (None, Some(_)) => Err(format!("{label} contains records after the template input").into()),
        (None, None) => Ok(None),
    }
}

enum Reads {
    Single(FastqReader),
    Split(Box<PairedFastqReader>),
    Interleaved(InterleavedFastqReader),
}

impl Reads {
    fn next(&mut self) -> Result<Option<(FastqRecord<'_>, Option<FastqRecord<'_>>)>> {
        Ok(match self {
            Self::Single(reader) => reader.next()?.map(|record| (record, None)),
            Self::Split(reader) => reader.next()?.map(|(one, two)| (one, Some(two))),
            Self::Interleaved(reader) => reader.next()?.map(|(one, two)| (one, Some(two))),
        })
    }
}

enum ExtractOutput {
    File(Box<PathWriter>),
    Stream(FastqWriter<Box<dyn Write + Send>>),
    Ubam(Box<UnmappedWriter>),
}

struct Output {
    writer: ExtractOutput,
    destination: Destination,
}

impl Output {
    fn open(path: PathBuf, header: Option<Header>, read_group: Option<String>) -> Result<Self> {
        let destination = Destination::new(path, header.is_none())?;
        let writer = if let Some(header) = header {
            let mut writer =
                BamWriter::from_writer(destination.writer()?, header, OutputFormat::Bam)
                    .map_err(io::Error::other)?;
            writer.write_header().map_err(io::Error::other)?;
            ExtractOutput::Ubam(Box::new(UnmappedWriter {
                writer,
                read_group,
                record: Record::default(),
            }))
        } else if let Some(path) = destination.temporary() {
            ExtractOutput::File(Box::new(FastqWriter::from_path(path)?))
        } else {
            ExtractOutput::Stream(FastqWriter::from_writer(destination.writer()?))
        };
        Ok(Self {
            writer,
            destination,
        })
    }

    fn write(
        &mut self,
        extraction: &mut Extraction,
        original: FastqRecord<'_>,
        trimmed: Option<usize>,
        second_mate: Option<bool>,
    ) -> Result<()> {
        match &mut self.writer {
            ExtractOutput::File(output) => {
                output.write_record(&extraction.record(original, trimmed)?)?
            }
            ExtractOutput::Stream(output) => {
                output.write_record(&extraction.record(original, trimmed)?)?
            }
            ExtractOutput::Ubam(output) => {
                output.write(extraction, original, trimmed, second_mate)?
            }
        }
        Ok(())
    }

    fn finish(self) -> Result<Destination> {
        match self.writer {
            ExtractOutput::File(output) => output.finish()?,
            ExtractOutput::Stream(mut output) => output.flush()?,
            ExtractOutput::Ubam(output) => output.writer.finish().map_err(io::Error::other)?,
        }
        Ok(self.destination)
    }
}

struct UnmappedWriter {
    writer: BamWriter,
    record: Record,
    read_group: Option<String>,
}

impl UnmappedWriter {
    fn write(
        &mut self,
        extraction: &Extraction,
        original: FastqRecord<'_>,
        trimmed: Option<usize>,
        second_mate: Option<bool>,
    ) -> Result<()> {
        let id = match second_mate {
            Some(_) => kira_fastq::canonical_read_id(original.id()),
            None => original.id(),
        };
        validate_sam_name(id)?;
        *self.record.name_mut() = Some(id.into());

        let mut flags = Flags::UNMAPPED;
        if let Some(second) = second_mate {
            flags |= Flags::SEGMENTED | Flags::MATE_UNMAPPED;
            flags |= if second {
                Flags::LAST_SEGMENT
            } else {
                Flags::FIRST_SEGMENT
            };
        }
        *self.record.flags_mut() = flags;
        let (bases, qualities) = extraction.template(original, trimmed);
        if bases.is_empty()
            || !bases
                .iter()
                .all(|base| b"ACMGRSVTWYHKDBN".contains(&base.to_ascii_uppercase()))
        {
            return Err("uBAM output requires a nonempty IUPAC DNA template".into());
        }
        if bases.len() != qualities.len() || !qualities.iter().all(|byte| (33..=126).contains(byte))
        {
            return Err(BarcodeError::InvalidQuality.into());
        }
        self.record.sequence_mut().as_mut().clear();
        self.record
            .sequence_mut()
            .extend(bases.iter().map(u8::to_ascii_uppercase));
        self.record.quality_scores_mut().as_mut().clear();
        self.record
            .quality_scores_mut()
            .extend(qualities.iter().map(|byte| byte - 33));

        let data = self.record.data_mut();
        data.clear();
        if let Some(group) = &self.read_group {
            data.insert(Tag::READ_GROUP, Value::String(group.as_bytes().into()));
        }
        for (base_tag, quality_tag, bases, qualities) in extraction.raw_tags() {
            if !bases.is_empty() {
                data.insert(base_tag, Value::String(bases.into()));
                data.insert(quality_tag, Value::String(qualities.into()));
            }
        }
        if !extraction.corrected_cell.is_empty() {
            data.insert(
                Tag::CELL_BARCODE_ID,
                Value::String(extraction.corrected_cell.as_slice().into()),
            );
        }
        self.writer
            .write_record_buf(&self.record)
            .map_err(io::Error::other)?;
        Ok(())
    }
}

fn validate_sam_name(id: &[u8]) -> Result<()> {
    if id.is_empty()
        || id.len() > 254
        || id == b"*"
        || !id
            .iter()
            .all(|&byte| matches!(byte, b'!'..=b'?' | b'A'..=b'~'))
    {
        return Err("FASTQ read name cannot be represented as a SAM QNAME".into());
    }
    Ok(())
}

fn bam_header(
    read_group: Option<&str>,
    sample: Option<&str>,
    library: Option<&str>,
) -> Result<Header> {
    let mut header = Header::builder().set_header(Default::default());
    if let Some(id) = read_group {
        if id.is_empty() || !id.bytes().all(|byte| byte.is_ascii_graphic()) {
            return Err(
                "--read-group requires a nonempty printable ASCII ID without whitespace".into(),
            );
        }
        let mut read_group = Map::<ReadGroup>::default();
        for (tag, field) in [(rg_tag::SAMPLE, sample), (rg_tag::LIBRARY, library)] {
            if let Some(value) = field {
                if value.is_empty() || !value.bytes().all(|byte| (32..=126).contains(&byte)) {
                    return Err(
                        "read-group sample and library names require nonempty printable ASCII"
                            .into(),
                    );
                }
                read_group
                    .other_fields_mut()
                    .insert(tag, value.as_bytes().into());
            }
        }
        header = header.add_read_group(id.as_bytes(), read_group);
    }
    let mut header = header.build();
    let mut program = PgInfo::new("extract", true);
    program.id_prefix = "kira-umi.extract".into();
    program.name = "kira-umi".into();
    program.version = env!("CARGO_PKG_VERSION").into();
    append_pg(&mut header, &program).map_err(io::Error::other)?;
    Ok(header)
}

enum Selection {
    Keep,
    LowQuality,
    Unmatched,
}

fn report_unmatched(unmatched: u64) {
    if unmatched > 0 {
        eprintln!(
            "kira-umi: discarded {unmatched} reads or read pairs with no barcode regex match"
        );
    }
}

#[derive(Default)]
struct Extraction {
    parts: [ExtractedRead; 4],
    umi: Vec<u8>,
    umi_quality: Vec<u8>,
    cell: Vec<u8>,
    cell_quality: Vec<u8>,
    sample: Vec<u8>,
    sample_quality: Vec<u8>,
    corrected_cell: Vec<u8>,
    barcode_output: BarcodeOutput,
    duplex_umi: bool,
    header: Vec<u8>,
}

impl Extraction {
    fn prepare(
        &mut self,
        reads: [Option<FastqRecord<'_>>; 4],
        structures: [Option<&ReadStructure>; 4],
        emit: [bool; 2],
        min_umi: u8,
        min_cell: u8,
    ) -> Result<Selection> {
        for buffer in [
            &mut self.umi,
            &mut self.umi_quality,
            &mut self.cell,
            &mut self.cell_quality,
            &mut self.sample,
            &mut self.sample_quality,
            &mut self.corrected_cell,
        ] {
            buffer.clear();
        }
        for ((read, structure), part) in reads.into_iter().zip(structures).zip(&mut self.parts) {
            let (Some(read), Some(structure)) = (read, structure) else {
                continue;
            };
            match structure.extract_into(read.seq(), read.qual(), part) {
                Ok(()) => {}
                Err(BarcodeError::RegexNoMatch) => return Ok(Selection::Unmatched),
                Err(error) => return Err(error.into()),
            }
        }
        let mut umi_parts = 0;
        for (index, (structure, part)) in structures.into_iter().zip(&self.parts).enumerate() {
            if structure.is_none() {
                continue;
            }
            if emit.get(index).copied().unwrap_or(false) {
                if part.template.is_empty() {
                    return Err("read structure leaves an empty FASTQ template".into());
                }
            } else if !part.template.is_empty() {
                return Err("barcode-only and index structures must consume every base without retaining template sequence".into());
            }
            if part.umi_quality.iter().any(|q| *q < min_umi + 33)
                || part.cell_quality.iter().any(|q| *q < min_cell + 33)
            {
                return Ok(Selection::LowQuality);
            }
            if self.duplex_umi && !part.umi.is_empty() {
                PackedUmi::encode(&part.umi)?;
                if umi_parts > 0 {
                    self.umi.push(b'-');
                    self.umi_quality.push(b' ');
                }
                umi_parts += 1;
            }
            self.umi.extend_from_slice(&part.umi);
            self.umi_quality.extend_from_slice(&part.umi_quality);
            self.cell.extend_from_slice(&part.cell);
            self.cell_quality.extend_from_slice(&part.cell_quality);
            self.sample.extend_from_slice(&part.sample);
            self.sample_quality.extend_from_slice(&part.sample_quality);
        }
        if self.duplex_umi {
            if umi_parts != 2 {
                return Err("--duplex-umi requires exactly two UMI-bearing source reads".into());
            }
        } else {
            PackedUmi::encode(&self.umi)?;
        }
        for barcode in [&self.cell, &self.sample] {
            if !barcode.is_empty() {
                PackedUmi::encode(barcode)?;
            }
        }
        Ok(Selection::Keep)
    }

    fn raw_tags(&self) -> [(Tag, Tag, &[u8], &[u8]); 3] {
        [
            (
                Tag::UMI_SEQUENCE,
                Tag::UMI_QUALITY_SCORES,
                &self.umi,
                &self.umi_quality,
            ),
            (
                Tag::CELL_BARCODE_SEQUENCE,
                Tag::CELL_BARCODE_QUALITY_SCORES,
                &self.cell,
                &self.cell_quality,
            ),
            (
                Tag::SAMPLE_BARCODE_SEQUENCE,
                Tag::SAMPLE_BARCODE_QUALITY_SCORES,
                &self.sample,
                &self.sample_quality,
            ),
        ]
    }

    fn correct_cell(
        &mut self,
        whitelist: &BarcodeWhitelist,
        method: CorrectionMethod,
        min_posterior: f64,
        scratch: &mut Vec<usize>,
    ) -> Result<Correction> {
        if self.cell.is_empty() {
            return Err("--whitelist requires a cell barcode read structure".into());
        }
        let raw = PackedUmi::encode(&self.cell)?;
        let correction = if method.probabilistic() {
            whitelist
                .correct_bayesian(raw, &self.cell_quality, min_posterior, scratch)?
                .correction
        } else {
            whitelist.correct(raw, Some(&self.cell_quality), scratch)?
        };
        if let Correction::Exact(barcode) | Correction::Corrected { barcode, .. } = correction {
            write!(self.corrected_cell, "{barcode}")?;
        }
        Ok(correction)
    }

    fn record<'a>(
        &'a mut self,
        original: FastqRecord<'a>,
        trimmed: Option<usize>,
    ) -> Result<FastqRecord<'a>> {
        let id = original.id();
        self.header.clear();
        if self.barcode_output == BarcodeOutput::SamComment {
            validate_sam_name(id)?;
            self.header.extend_from_slice(id);
            self.header.push(b' ');
            append_tag(&mut self.header, Tag::UMI_SEQUENCE, &self.umi);
            append_tag(&mut self.header, Tag::UMI_QUALITY_SCORES, &self.umi_quality);
            if !self.cell.is_empty() {
                append_tag(&mut self.header, Tag::CELL_BARCODE_SEQUENCE, &self.cell);
                append_tag(
                    &mut self.header,
                    Tag::CELL_BARCODE_QUALITY_SCORES,
                    &self.cell_quality,
                );
            }
            if !self.sample.is_empty() {
                append_tag(&mut self.header, Tag::SAMPLE_BARCODE_SEQUENCE, &self.sample);
                append_tag(
                    &mut self.header,
                    Tag::SAMPLE_BARCODE_QUALITY_SCORES,
                    &self.sample_quality,
                );
            }
            if !self.corrected_cell.is_empty() {
                append_tag(&mut self.header, Tag::CELL_BARCODE_ID, &self.corrected_cell);
            }
            self.header.pop();
        } else {
            let canonical = kira_fastq::canonical_read_id(id);
            self.header.extend_from_slice(canonical);
            for barcode in [&self.sample, &self.cell, &self.umi] {
                if !barcode.is_empty() {
                    self.header.push(b'_');
                    self.header.extend_from_slice(barcode);
                }
            }
            let mate_suffix = &id[canonical.len()..];
            if mate_suffix.starts_with(b"/") {
                self.header.extend_from_slice(mate_suffix);
            }
            self.header
                .extend_from_slice(&original.header()[id.len()..]);
        }
        let (bases, qualities) = self.template(original, trimmed);
        Ok(FastqRecord::new(&self.header, bases, qualities))
    }

    fn template<'a>(
        &'a self,
        original: FastqRecord<'a>,
        trimmed: Option<usize>,
    ) -> (&'a [u8], &'a [u8]) {
        match trimmed {
            Some(index) => (
                &self.parts[index].template,
                &self.parts[index].template_quality,
            ),
            None => (original.seq(), original.qual()),
        }
    }
}

fn append_tag(header: &mut Vec<u8>, tag: Tag, value: &[u8]) {
    header.extend_from_slice(tag.as_ref());
    header.extend_from_slice(b":Z:");
    header.extend_from_slice(value);
    header.push(b'\t');
}

#[derive(Clone, Copy, ValueEnum)]
enum DiscoveryMethod {
    TopReads,
    TopUmis,
    Knee,
}

#[derive(Args)]
pub struct Whitelist {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[command(flatten)]
    structure: Structure,
    #[arg(long, default_value_t = 1)]
    min_reads: u64,
    #[arg(long)]
    expected_cells: Option<usize>,
    /// Rank by reads, distinct UMIs, or log-rank knee.
    #[arg(long, value_enum, default_value = "top-reads")]
    discovery: DiscoveryMethod,
}

impl Whitelist {
    pub fn run(self) -> Result<()> {
        if self.structure.three_prime && self.structure.bc_pattern.is_none() {
            return Err("--three-prime requires --bc-pattern".into());
        }
        let structure = self
            .structure
            .parse()?
            .ok_or("specify --bc-pattern or --read-structure")?;
        let expected_cells = match self.expected_cells {
            Some(0) => return Err("--expected-cells must be positive".into()),
            Some(n) => n,
            None if matches!(self.discovery, DiscoveryMethod::Knee) => usize::MAX,
            None => return Err("--expected-cells is required for top-reads and top-umis".into()),
        };
        let mut reader = reader(&self.stdin)?;
        let mut extracted = ExtractedRead::default();
        let mut discovery = BarcodeDiscovery::default();
        let mut unmatched = 0u64;
        while let Some(record) = reader.next()? {
            match structure.extract_into(record.seq(), record.qual(), &mut extracted) {
                Ok(()) => {
                    let cell = PackedUmi::encode(&extracted.cell)?;
                    if matches!(self.discovery, DiscoveryMethod::TopUmis) {
                        discovery.observe_umi(cell, PackedUmi::encode(&extracted.umi)?)?;
                    } else {
                        discovery.observe(cell)?;
                    }
                }
                Err(BarcodeError::RegexNoMatch) => unmatched += 1,
                Err(error) => return Err(error.into()),
            }
        }
        report_unmatched(unmatched);
        Destination::with_text(self.stdout, |writer| {
            let ranked = match self.discovery {
                DiscoveryMethod::TopReads => discovery.ranked(self.min_reads, expected_cells),
                DiscoveryMethod::TopUmis => discovery.ranked_umis(self.min_reads, expected_cells),
                DiscoveryMethod::Knee => discovery.knee(self.min_reads, expected_cells),
            };
            for (barcode, reads) in ranked {
                writeln!(writer, "{barcode}\t{reads}")?;
            }
            Ok(())
        })
    }
}

#[derive(Clone, Copy, Default, ValueEnum)]
enum CorrectionMethod {
    #[default]
    Distance,
    Bayesian,
    Cellranger,
}

impl CorrectionMethod {
    fn probabilistic(self) -> bool {
        !matches!(self, Self::Distance)
    }

    fn validate(self, radius: u8, min_posterior: Option<f64>) -> Result<f64> {
        if matches!(self, Self::Cellranger) && radius != 1 {
            return Err("cellranger correction requires a Hamming radius of one".into());
        }
        if !self.probabilistic() && min_posterior.is_some() {
            return Err("--min-posterior requires bayesian or cellranger correction".into());
        }
        let min_posterior = min_posterior.unwrap_or(0.975);
        if !(0.0..=1.0).contains(&min_posterior) {
            return Err(BarcodeError::InvalidPosterior.into());
        }
        Ok(min_posterior)
    }

    fn load_whitelist(
        self,
        path: &Path,
        hardware: Hardware,
        radius: u8,
    ) -> Result<BarcodeWhitelist> {
        if path == Path::new("-") {
            return Err("--whitelist requires a file path".into());
        }
        let mut whitelist = input(path)?;
        let mut line = String::new();
        let mut counts = Vec::new();
        while read_line(&mut whitelist, &mut line, 65536)? {
            let mut fields = line.trim_end_matches(['\r', '\n']).split('\t');
            let barcode = PackedUmi::encode(fields.next().unwrap_or("").as_bytes())?;
            let count = if self.probabilistic() {
                let count = fields.next().map(str::parse).transpose()?;
                if fields.next().is_some() {
                    return Err(
                        "expected a whitelist barcode and optional observed frequency".into(),
                    );
                }
                count.unwrap_or(0)
            } else {
                0
            };
            counts.push((barcode, count));
        }
        Ok(if self.probabilistic() {
            BarcodeWhitelist::with_priors(hardware, counts, radius)?
        } else {
            BarcodeWhitelist::new(
                hardware,
                counts.into_iter().map(|(barcode, _)| barcode).collect(),
                radius,
            )?
        })
    }
}

#[derive(Args)]
pub struct Correct {
    /// First field of each line is an uppercase whitelist barcode.
    #[arg(long)]
    whitelist: PathBuf,
    /// Lines contain a raw barcode and optionally its Phred+33 qualities.
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[arg(long, default_value_t = 1)]
    edit_distance_threshold: u8,
    /// Select nearest-neighbor correction or posterior scoring.
    #[arg(long, value_enum, default_value = "distance")]
    method: CorrectionMethod,
    #[arg(long)]
    min_posterior: Option<f64>,
}

impl Correct {
    pub fn run(self, hardware: Hardware, qc: &mut super::qc::Metrics) -> Result<()> {
        let min_posterior = self
            .method
            .validate(self.edit_distance_threshold, self.min_posterior)?;
        let whitelist =
            self.method
                .load_whitelist(&self.whitelist, hardware, self.edit_distance_threshold)?;
        let mut reads = input(&self.stdin)?;
        let mut line = String::new();
        let mut scratch = Vec::new();
        Destination::with_text(self.stdout, |output| {
            write!(output, "raw\tcorrected\tstatus\tdistance")?;
            if self.method.probabilistic() {
                write!(output, "\tposterior")?;
            }
            writeln!(output)?;
            while read_line(&mut reads, &mut line, 1024)? {
                let mut columns = line.trim_end_matches(['\r', '\n']).split('\t');
                let raw = PackedUmi::encode(columns.next().unwrap_or("").as_bytes())?;
                let quality = columns.next().map(str::as_bytes);
                if columns.next().is_some() {
                    return Err("expected a raw barcode and optional quality column".into());
                }
                let (correction, posterior) = if self.method.probabilistic() {
                    let result = whitelist.correct_bayesian(
                        raw,
                        quality.ok_or("posterior correction requires Phred+33 qualities")?,
                        min_posterior,
                        &mut scratch,
                    )?;
                    (result.correction, result.posterior)
                } else {
                    (whitelist.correct(raw, quality, &mut scratch)?, None)
                };
                qc.barcodes.extracted += 1;
                qc.barcodes.correction(correction);
                match correction {
                    Correction::Exact(barcode) => write!(output, "{raw}\t{barcode}\texact\t0")?,
                    Correction::Corrected {
                        barcode, distance, ..
                    } => write!(output, "{raw}\t{barcode}\tcorrected\t{distance}")?,
                    Correction::Ambiguous(_) => write!(output, "{raw}\t\tambiguous\t")?,
                    Correction::Unmatched(_) => write!(output, "{raw}\t\tunmatched\t")?,
                }
                if self.method.probabilistic() {
                    write!(output, "\t")?;
                    if let Some(posterior) = posterior {
                        write!(output, "{posterior:.12}")?;
                    }
                }
                writeln!(output)?;
            }
            Ok(())
        })
    }
}
