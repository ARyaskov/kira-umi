//! Read-structure extraction and fixed-whitelist correction.

use crate::{Hardware, PackedUmi, SequenceError, neighbors::NeighborIndex};
use regex::bytes::{Regex, RegexBuilder};
use std::{collections::BTreeMap, error::Error, fmt, ops::Range, str::FromStr};

#[derive(Clone, Copy, Debug)]
enum SegmentKind {
    Template,
    Molecular,
    Cell,
    Sample,
    Skip,
}

#[derive(Clone, Copy, Debug)]
struct Segment {
    size: Option<usize>,
    kind: SegmentKind,
}

/// A fixed or variable read structure, anchored to the requested read end.
#[derive(Clone, Debug)]
pub struct ReadStructure(Structure);

#[derive(Clone, Debug)]
enum Structure {
    Segments {
        segments: Vec<Segment>,
        fixed_length: usize,
    },
    Regex {
        regex: Regex,
        groups: Vec<NamedGroup>,
    },
}

#[derive(Clone, Debug)]
struct NamedGroup {
    index: usize,
    kind: SegmentKind,
    name: String,
}

/// Reusable destinations for distinct sequence and quality segments.
#[derive(Default, Debug)]
pub struct ExtractedRead {
    pub template: Vec<u8>,
    pub template_quality: Vec<u8>,
    pub umi: Vec<u8>,
    pub umi_quality: Vec<u8>,
    pub cell: Vec<u8>,
    pub cell_quality: Vec<u8>,
    pub sample: Vec<u8>,
    pub sample_quality: Vec<u8>,
    excluded: Vec<Range<usize>>,
}

#[derive(Debug)]
pub enum BarcodeError {
    InvalidStructure,
    InvalidRegex(regex::Error),
    MissingRegexGroups,
    RegexNoMatch,
    MissingRegexCapture(String),
    OverlappingRegexCaptures,
    ReadTooShort { length: usize, required: usize },
    InvalidQuality,
    UncoveredBases(usize),
    Sequence(SequenceError),
    EmptyWhitelist,
    CountOverflow,
}

impl fmt::Display for BarcodeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidStructure => f.write_str(
                "invalid read structure; use N/C/X patterns or segments such as 8C12M+T",
            ),
            Self::InvalidRegex(error) => write!(
                f,
                "unsupported or invalid barcode regex; use regular named captures without Python regex extensions: {error}"
            ),
            Self::MissingRegexGroups => f.write_str(
                "barcode regex must contain at least one named umi_*, cell_*, or discard_* capture",
            ),
            Self::RegexNoMatch => f.write_str("barcode regex did not match the start of the read"),
            Self::MissingRegexCapture(name) => write!(
                f,
                "barcode regex capture {name:?} did not produce a barcode"
            ),
            Self::OverlappingRegexCaptures => {
                f.write_str("named umi_*, cell_*, and discard_* captures must not overlap")
            }
            Self::ReadTooShort { length, required } => write!(
                f,
                "read has {length} bases but structure requires {required}"
            ),
            Self::UncoveredBases(count) => write!(
                f,
                "read structure leaves {count} bases uncovered; use +T to keep them"
            ),
            Self::InvalidQuality => {
                f.write_str("quality must have one Phred+33 byte (33 to 126) per base")
            }
            Self::Sequence(error) => error.fmt(f),
            Self::EmptyWhitelist => f.write_str("whitelist must contain at least one barcode"),
            Self::CountOverflow => f.write_str("barcode observation count exceeds u64"),
        }
    }
}

impl Error for BarcodeError {
    fn source(&self) -> Option<&(dyn Error + 'static)> {
        match self {
            Self::Sequence(error) => Some(error),
            Self::InvalidRegex(error) => Some(error),
            _ => None,
        }
    }
}

impl From<SequenceError> for BarcodeError {
    fn from(error: SequenceError) -> Self {
        Self::Sequence(error)
    }
}

impl ReadStructure {
    /// Parse a fixed-width N/C/X pattern. X and bases outside the pattern are retained.
    pub fn pattern(pattern: &str, from_end: bool) -> Result<Self, BarcodeError> {
        if pattern.is_empty() {
            return Err(BarcodeError::InvalidStructure);
        }
        let mut segments = Vec::new();
        if from_end {
            segments.push(Segment {
                size: None,
                kind: SegmentKind::Template,
            });
        }
        for byte in pattern.bytes() {
            let kind = match byte {
                b'N' => SegmentKind::Molecular,
                b'C' => SegmentKind::Cell,
                b'X' => SegmentKind::Template,
                _ => return Err(BarcodeError::InvalidStructure),
            };
            segments.push(Segment {
                size: Some(1),
                kind,
            });
        }
        if !from_end {
            segments.push(Segment {
                size: None,
                kind: SegmentKind::Template,
            });
        }
        Ok(Self(Structure::Segments {
            segments,
            fixed_length: pattern.len(),
        }))
    }

    /// Compile a byte regex matched from the five-prime end of the read.
    ///
    /// Named `umi_*` and `cell_*` captures are appended in lexical order
    /// within each barcode; captures and `discard_*` regions are trimmed from
    /// the template. Every other base is retained in sequencing order.
    pub fn regex(pattern: &str) -> Result<Self, BarcodeError> {
        let regex = RegexBuilder::new(pattern)
            .unicode(false)
            .size_limit(1 << 20)
            .nest_limit(64)
            .build()
            .map_err(BarcodeError::InvalidRegex)?;
        let mut groups: Vec<_> = regex
            .capture_names()
            .enumerate()
            .filter_map(|(index, name)| {
                let name = name?;
                let kind = if name.starts_with("umi_") {
                    SegmentKind::Molecular
                } else if name.starts_with("cell_") {
                    SegmentKind::Cell
                } else if name.starts_with("discard_") {
                    SegmentKind::Skip
                } else {
                    return None;
                };
                Some(NamedGroup {
                    index,
                    kind,
                    name: name.into(),
                })
            })
            .collect();
        if groups.is_empty() {
            return Err(BarcodeError::MissingRegexGroups);
        }
        groups.sort_unstable_by(|a, b| a.name.cmp(&b.name));
        Ok(Self(Structure::Regex { regex, groups }))
    }

    /// Extract from borrowed FASTQ fields, reusing output allocations between reads.
    pub fn extract_into(
        &self,
        sequence: &[u8],
        quality: &[u8],
        output: &mut ExtractedRead,
    ) -> Result<(), BarcodeError> {
        if sequence.len() != quality.len() || !quality.iter().all(|byte| (33..=126).contains(byte))
        {
            return Err(BarcodeError::InvalidQuality);
        }
        output.clear();
        match &self.0 {
            Structure::Segments {
                segments,
                fixed_length,
            } => {
                let remainder = sequence.len().checked_sub(*fixed_length).ok_or(
                    BarcodeError::ReadTooShort {
                        length: sequence.len(),
                        required: *fixed_length,
                    },
                )?;
                if remainder > 0 && segments.iter().all(|segment| segment.size.is_some()) {
                    return Err(BarcodeError::UncoveredBases(remainder));
                }
                let mut offset = 0;
                for segment in segments {
                    let end = offset + segment.size.unwrap_or(remainder);
                    output.append(segment.kind, &sequence[offset..end], &quality[offset..end]);
                    offset = end;
                }
            }
            Structure::Regex { regex, groups } => {
                let captures = regex
                    .captures(sequence)
                    .filter(|captures| captures.get_match().start() == 0)
                    .ok_or(BarcodeError::RegexNoMatch)?;
                for group in groups {
                    let region = captures
                        .get(group.index)
                        .filter(|region| !region.is_empty());
                    match region {
                        Some(region) => {
                            let range = region.range();
                            output.append(
                                group.kind,
                                &sequence[range.clone()],
                                &quality[range.clone()],
                            );
                            output.excluded.push(range);
                        }
                        None if matches!(group.kind, SegmentKind::Skip) => {}
                        None => return Err(BarcodeError::MissingRegexCapture(group.name.clone())),
                    }
                }
                output.excluded.sort_unstable_by_key(|range| range.start);
                let mut offset = 0;
                for region in &output.excluded {
                    if region.start < offset {
                        return Err(BarcodeError::OverlappingRegexCaptures);
                    }
                    output
                        .template
                        .extend_from_slice(&sequence[offset..region.start]);
                    output
                        .template_quality
                        .extend_from_slice(&quality[offset..region.start]);
                    offset = region.end;
                }
                output.template.extend_from_slice(&sequence[offset..]);
                output
                    .template_quality
                    .extend_from_slice(&quality[offset..]);
            }
        }
        Ok(())
    }
}

impl ExtractedRead {
    fn clear(&mut self) {
        for destination in [
            &mut self.template,
            &mut self.template_quality,
            &mut self.umi,
            &mut self.umi_quality,
            &mut self.cell,
            &mut self.cell_quality,
            &mut self.sample,
            &mut self.sample_quality,
        ] {
            destination.clear();
        }
        self.excluded.clear();
    }

    fn append(&mut self, kind: SegmentKind, sequence: &[u8], quality: &[u8]) {
        let (bases, quals) = match kind {
            SegmentKind::Template => (&mut self.template, &mut self.template_quality),
            SegmentKind::Molecular => (&mut self.umi, &mut self.umi_quality),
            SegmentKind::Cell => (&mut self.cell, &mut self.cell_quality),
            SegmentKind::Sample => (&mut self.sample, &mut self.sample_quality),
            SegmentKind::Skip => return,
        };
        bases.extend_from_slice(sequence);
        quals.extend_from_slice(quality);
    }
}

impl FromStr for ReadStructure {
    type Err = BarcodeError;

    /// Parse T (template), M (molecular), C (cell), B (sample), and S (skip).
    /// A final +T consumes the remainder. A fixed structure must cover the read.
    fn from_str(mut structure: &str) -> Result<Self, Self::Err> {
        if structure.is_empty() {
            return Err(BarcodeError::InvalidStructure);
        }
        let mut segments = Vec::new();
        let mut fixed_length = 0usize;
        while !structure.is_empty() {
            if structure == "+T" {
                segments.push(Segment {
                    size: None,
                    kind: SegmentKind::Template,
                });
                break;
            }
            let digits = structure.bytes().take_while(u8::is_ascii_digit).count();
            let size: usize = structure[..digits]
                .parse()
                .map_err(|_| BarcodeError::InvalidStructure)?;
            let kind = match structure.as_bytes().get(digits) {
                Some(b'T') => SegmentKind::Template,
                Some(b'M') => SegmentKind::Molecular,
                Some(b'C') => SegmentKind::Cell,
                Some(b'B') => SegmentKind::Sample,
                Some(b'S') => SegmentKind::Skip,
                _ => return Err(BarcodeError::InvalidStructure),
            };
            if size == 0 {
                return Err(BarcodeError::InvalidStructure);
            }
            fixed_length = fixed_length
                .checked_add(size)
                .ok_or(BarcodeError::InvalidStructure)?;
            segments.push(Segment {
                size: Some(size),
                kind,
            });
            structure = &structure[digits + 1..];
        }
        Ok(Self(Structure::Segments {
            segments,
            fixed_length,
        }))
    }
}

pub struct BarcodeWhitelist {
    barcodes: Vec<PackedUmi>,
    index: NeighborIndex,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Correction {
    Exact(PackedUmi),
    Corrected {
        raw: PackedUmi,
        barcode: PackedUmi,
        distance: u8,
    },
    Ambiguous(PackedUmi),
    Unmatched(PackedUmi),
}

impl BarcodeWhitelist {
    pub fn new(
        hardware: Hardware,
        mut barcodes: Vec<PackedUmi>,
        radius: u8,
    ) -> Result<Self, BarcodeError> {
        if barcodes.is_empty() {
            return Err(BarcodeError::EmptyWhitelist);
        }
        barcodes.sort_unstable();
        barcodes.dedup();
        let index = NeighborIndex::new(hardware, &barcodes, radius)?;
        Ok(Self { barcodes, index })
    }

    /// Choose the nearest whitelist entry. An optional Phred+33 quality string
    /// breaks distance ties by the smallest sum of qualities at mismatching
    /// positions. Equal scores remain ambiguous.
    pub fn correct(
        &self,
        raw: PackedUmi,
        quality: Option<&[u8]>,
        scratch: &mut Vec<usize>,
    ) -> Result<Correction, BarcodeError> {
        if let Some(quality) = quality
            && (quality.len() != usize::from(raw.length())
                || !quality.iter().all(|b| (33..=126).contains(b)))
        {
            return Err(BarcodeError::InvalidQuality);
        }
        if self.barcodes.binary_search(&raw).is_ok() {
            return Ok(Correction::Exact(raw));
        }
        self.index.query(raw, scratch)?;
        let mut best = None;
        let mut tied = false;
        for &hit in scratch.iter() {
            let barcode = self.barcodes[hit];
            let distance = raw.hamming(barcode)?;
            let mut penalty = 0u16;
            if let Some(quality) = quality {
                let diff = raw.bits() ^ barcode.bits();
                for (position, byte) in quality.iter().rev().enumerate() {
                    if (diff >> (2 * position)) & 3 != 0 {
                        penalty += u16::from(*byte - 33);
                    }
                }
            }
            let score = (distance, penalty);
            match best {
                Some((prior, _)) if prior < score => {}
                Some((prior, _)) if prior == score => tied = true,
                _ => {
                    best = Some((score, barcode));
                    tied = false;
                }
            }
        }
        Ok(match best {
            _ if tied => Correction::Ambiguous(raw),
            Some(((distance, _), barcode)) => Correction::Corrected {
                raw,
                barcode,
                distance,
            },
            None => Correction::Unmatched(raw),
        })
    }
}

/// Observed read support by barcode within a single sample/library namespace.
#[derive(Default)]
pub struct BarcodeDiscovery {
    counts: BTreeMap<PackedUmi, u64>,
}

impl BarcodeDiscovery {
    pub fn observe(&mut self, barcode: PackedUmi) -> Result<(), BarcodeError> {
        let count = self.counts.entry(barcode).or_default();
        *count = count.checked_add(1).ok_or(BarcodeError::CountOverflow)?;
        Ok(())
    }

    pub fn ranked(self, min_reads: u64, max_barcodes: usize) -> Vec<(PackedUmi, u64)> {
        let mut rows: Vec<_> = self
            .counts
            .into_iter()
            .filter(|(_, reads)| *reads >= min_reads)
            .collect();
        rows.sort_unstable_by_key(|&(barcode, reads)| (std::cmp::Reverse(reads), barcode));
        rows.truncate(max_barcodes);
        rows
    }
}
