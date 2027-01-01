//! Genomic grouping primitives over the record type used by `kira-bam`.

use kira_bam::io::Record;
use noodles_sam::{
    Header,
    alignment::{
        record::{cigar::op::Kind, data::field::Tag},
        record_buf::data::field::Value,
    },
    header::record::value::map::read_group::tag,
};
use std::{error::Error, fmt};

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct FivePrimeEnd {
    pub reference: usize,
    /// One-based genomic coordinates; unclipping can produce zero or negatives.
    pub position: i64,
    pub reverse: bool,
}

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub struct Namespace {
    pub sample: Vec<u8>,
    /// Encoded library key. See [`namespace`] for the escaping rules.
    pub library: Vec<u8>,
}

#[derive(Debug)]
pub enum AlignmentError {
    MissingCoordinate,
    InvalidCigar,
    CoordinateOverflow,
    MissingTag(Tag),
    InvalidTag(Tag),
    UnknownReadGroup(Vec<u8>),
    MissingMetadata(&'static str),
}

impl fmt::Display for AlignmentError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::MissingCoordinate => {
                f.write_str("mapped read requires a reference and positive alignment position")
            }
            Self::InvalidCigar => f.write_str(
                "mapped read requires a reference-consuming CIGAR with terminal clipping only",
            ),
            Self::CoordinateOverflow => f.write_str("alignment coordinate exceeds i64"),
            Self::MissingTag(tag) => write!(f, "missing SAM tag {tag:?}"),
            Self::InvalidTag(tag) => write!(f, "expected a nonempty SAM string tag {tag:?}"),
            Self::MissingMetadata(field) => write!(f, "strict namespace requires {field}"),
            Self::UnknownReadGroup(rg) => {
                write!(f, "unknown read-group ID {:?}", String::from_utf8_lossy(rg))
            }
        }
    }
}

impl Error for AlignmentError {}

/// Return the one-based unclipped five-prime position on the reference.
///
/// This reverse-strand PBMC alignment spans 91 reference bases and has no
/// clipping. Its five-prime position is the rightmost aligned coordinate.
///
/// ```
/// use kira_umi::alignment::{five_prime, required_tag};
/// use noodles_sam::alignment::record::data::field::Tag;
///
/// let sam = b"@SQ\tSN:21\tLN:46709983\nread1\t16\t21\t39342367\t255\t91M\t*\t0\t0\t*\t*\tUR:Z:TGAATCAGAGGC\n";
/// let mut reader = noodles_sam::io::Reader::new(&sam[..]);
/// let header = reader.read_header()?;
/// let read = reader.record_bufs(&header).next().unwrap()?;
/// let end = five_prime(&read)?;
/// assert!(end.reverse);
/// assert_eq!(end.position, 39_342_457);
/// assert_eq!(required_tag(&read, Tag::from(*b"UR"))?, b"TGAATCAGAGGC");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn five_prime(record: &Record) -> Result<FivePrimeEnd, AlignmentError> {
    let reference = record
        .reference_sequence_id()
        .ok_or(AlignmentError::MissingCoordinate)?;
    let start = record
        .alignment_start()
        .ok_or(AlignmentError::MissingCoordinate)?;
    let start =
        i64::try_from(usize::from(start)).map_err(|_| AlignmentError::CoordinateOverflow)?;
    let cigar = record.cigar().as_ref();
    let is_clip = |kind| matches!(kind, Kind::SoftClip | Kind::HardClip);
    let leading = cigar.iter().take_while(|op| is_clip(op.kind())).count();
    let trailing = cigar
        .iter()
        .rev()
        .take_while(|op| is_clip(op.kind()))
        .count();
    if leading + trailing >= cigar.len() || cigar.iter().any(|op| op.is_empty()) {
        return Err(AlignmentError::InvalidCigar);
    }
    let middle = &cigar[leading..cigar.len() - trailing];
    if middle.iter().any(|op| is_clip(op.kind())) {
        return Err(AlignmentError::InvalidCigar);
    }
    let sum = |operations: &[noodles_sam::alignment::record::cigar::Op],
               filter: fn(Kind) -> bool| {
        operations
            .iter()
            .filter(|op| filter(op.kind()))
            .try_fold(0i64, |sum, op| {
                let length =
                    i64::try_from(op.len()).map_err(|_| AlignmentError::CoordinateOverflow)?;
                sum.checked_add(length)
                    .ok_or(AlignmentError::CoordinateOverflow)
            })
    };
    let span = sum(middle, |kind| kind.consumes_reference())?;
    if span == 0 {
        return Err(AlignmentError::InvalidCigar);
    }
    let reverse = record.flags().is_reverse_complemented();
    let position = if reverse {
        let clip = sum(&cigar[cigar.len() - trailing..], |_| true)?;
        start
            .checked_add(span - 1)
            .and_then(|end| end.checked_add(clip))
    } else {
        let clip = sum(&cigar[..leading], |_| true)?;
        start.checked_sub(clip)
    }
    .ok_or(AlignmentError::CoordinateOverflow)?;
    Ok(FivePrimeEnd {
        reference,
        position,
        reverse,
    })
}

pub fn string_tag(record: &Record, tag: Tag) -> Result<Option<&[u8]>, AlignmentError> {
    match record.data().get(&tag) {
        Some(Value::String(value)) if !value.is_empty() => Ok(Some(value)),
        Some(_) => Err(AlignmentError::InvalidTag(tag)),
        None => Ok(None),
    }
}

pub fn required_tag(record: &Record, tag: Tag) -> Result<&[u8], AlignmentError> {
    string_tag(record, tag)?.ok_or(AlignmentError::MissingTag(tag))
}

enum LibrarySource<'a> {
    Explicit(&'a [u8]),
    ReadGroup(&'a [u8]),
}

impl LibrarySource<'_> {
    // Use one injective representation for the public key, disk partitions and TSV.
    fn encode(self) -> Vec<u8> {
        match self {
            Self::Explicit(name) if name.starts_with(b"@") => [b"@".as_slice(), name].concat(),
            Self::Explicit(name) => name.to_vec(),
            Self::ReadGroup(id) => [b"@RG:".as_slice(), id].concat(),
        }
    }
}

/// Resolve SM and LB. A missing LB uses `@RG:<id>`. An explicit LB starting
/// with `@` escapes that character by doubling it. Missing RG yields empty keys.
pub fn namespace(header: &Header, read_group: Option<&[u8]>) -> Result<Namespace, AlignmentError> {
    namespace_with_policy(header, read_group, false)
}

/// In strict mode, require RG on the record and both SM and LB in its header entry.
pub fn namespace_with_policy(
    header: &Header,
    read_group: Option<&[u8]>,
    strict: bool,
) -> Result<Namespace, AlignmentError> {
    let Some(id) = read_group else {
        if strict {
            return Err(AlignmentError::MissingMetadata("RG"));
        }
        return Ok(Namespace {
            sample: Vec::new(),
            library: Vec::new(),
        });
    };
    let group = header
        .read_groups()
        .get(id)
        .ok_or_else(|| AlignmentError::UnknownReadGroup(id.to_vec()))?;
    let fields = group.other_fields();
    let sample = fields
        .get(&tag::SAMPLE)
        .map_or(&[][..], |value| value.as_slice());
    if strict && sample.is_empty() {
        return Err(AlignmentError::MissingMetadata("SM"));
    }
    let library = match fields.get(&tag::LIBRARY).filter(|name| !name.is_empty()) {
        Some(name) => LibrarySource::Explicit(name),
        None if strict => return Err(AlignmentError::MissingMetadata("LB")),
        None => LibrarySource::ReadGroup(id),
    };
    Ok(Namespace {
        sample: sample.to_vec(),
        library: library.encode(),
    })
}
