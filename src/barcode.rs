//! Read-structure extraction and fixed-whitelist correction.

use crate::{Hardware, PackedUmi, SequenceError, neighbors::NeighborIndex};
use regex::bytes::{Regex, RegexBuilder};
use std::{
    collections::{BTreeMap, HashSet},
    error::Error,
    fmt,
    ops::Range,
    str::FromStr,
};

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
    InvalidPrior,
    InvalidPosterior,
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
            Self::InvalidPrior => {
                f.write_str("expected unique whitelist barcodes with prior counts")
            }
            Self::InvalidPosterior => f.write_str("minimum posterior must be between 0 and 1"),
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
    log_priors: Option<Vec<f64>>,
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

/// A correction and the best candidate probability, conditional on the
/// candidates within the radius. Exact matches and absent candidates have
/// no computed posterior.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PosteriorCorrection {
    pub correction: Correction,
    pub posterior: Option<f64>,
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
        Ok(Self {
            barcodes,
            log_priors: None,
            index,
        })
    }

    /// Build a whitelist with frequency priors. One pseudocount per
    /// barcode keeps an observed frequency of zero usable.
    pub fn with_priors(
        hardware: Hardware,
        mut counts: Vec<(PackedUmi, u64)>,
        radius: u8,
    ) -> Result<Self, BarcodeError> {
        counts.sort_unstable_by_key(|&(barcode, _)| barcode);
        if counts.windows(2).any(|pair| pair[0].0 == pair[1].0) {
            return Err(BarcodeError::InvalidPrior);
        }
        let mut whitelist = Self::new(
            hardware,
            counts.iter().map(|&(barcode, _)| barcode).collect(),
            radius,
        )?;
        whitelist.log_priors = Some(counts.iter().map(|&(_, n)| (n as f64 + 1.0).ln()).collect());
        Ok(whitelist)
    }

    /// Score substitutions from Phred+33 using a symmetric substitution
    /// model and the optional priors. Require a unique best candidate
    /// with a posterior strictly greater than the supplied threshold.
    pub fn correct_bayesian(
        &self,
        raw: PackedUmi,
        quality: &[u8],
        min_posterior: f64,
        scratch: &mut Vec<usize>,
    ) -> Result<PosteriorCorrection, BarcodeError> {
        if !(0.0..=1.0).contains(&min_posterior) {
            return Err(BarcodeError::InvalidPosterior);
        }
        if quality.len() != usize::from(raw.length())
            || !quality.iter().all(|b| (33..=126).contains(b))
        {
            return Err(BarcodeError::InvalidQuality);
        }
        if self.barcodes.binary_search(&raw).is_ok() {
            return Ok(PosteriorCorrection {
                correction: Correction::Exact(raw),
                posterior: None,
            });
        }
        self.index.query(raw, scratch)?;
        if scratch.is_empty() {
            return Ok(PosteriorCorrection {
                correction: Correction::Unmatched(raw),
                posterior: None,
            });
        }

        let mut likelihood = [(0.0, 0.0); 64];
        for (&q, slot) in quality.iter().rev().zip(&mut likelihood) {
            let log_error = -f64::from(q - 33) * std::f64::consts::LN_10 / 10.0;
            *slot = ((-log_error.exp()).ln_1p(), log_error - 3.0_f64.ln());
        }
        let mut best = None;
        let mut best_score = f64::NEG_INFINITY;
        let mut relative_sum = 0.0;
        let mut tied = false;
        for &hit in scratch.iter() {
            let barcode = self.barcodes[hit];
            let diff = raw.bits() ^ barcode.bits();
            let mut score = self.log_priors.as_ref().map_or(0.0, |priors| priors[hit]);
            for (position, &(equal, unequal)) in likelihood[..quality.len()].iter().enumerate() {
                score += if (diff >> (2 * position)) & 3 == 0 {
                    equal
                } else {
                    unequal
                };
            }
            if !score.is_finite() {
                continue;
            }
            if score > best_score {
                relative_sum = relative_sum * (best_score - score).exp() + 1.0;
                best = Some(barcode);
                tied = (score - best_score).abs() <= 1e-12;
                best_score = score;
            } else {
                relative_sum += (score - best_score).exp();
                tied |= (score - best_score).abs() <= 1e-12;
            }
        }
        let Some(barcode) = best else {
            return Ok(PosteriorCorrection {
                correction: Correction::Unmatched(raw),
                posterior: None,
            });
        };
        let posterior = relative_sum.recip();
        let correction = if tied || posterior <= min_posterior {
            Correction::Ambiguous(raw)
        } else {
            Correction::Corrected {
                raw,
                barcode,
                distance: raw.hamming(barcode)?,
            }
        };
        Ok(PosteriorCorrection {
            correction,
            posterior: Some(posterior),
        })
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
    counts: BTreeMap<PackedUmi, BarcodeSupport>,
    seen_umis: HashSet<(PackedUmi, PackedUmi)>,
}

#[derive(Default)]
struct BarcodeSupport {
    reads: u64,
    umis: u64,
}

impl BarcodeDiscovery {
    pub fn observe(&mut self, barcode: PackedUmi) -> Result<(), BarcodeError> {
        let support = self.counts.entry(barcode).or_default();
        support.reads = support
            .reads
            .checked_add(1)
            .ok_or(BarcodeError::CountOverflow)?;
        Ok(())
    }

    pub fn observe_umi(&mut self, barcode: PackedUmi, umi: PackedUmi) -> Result<(), BarcodeError> {
        let support = self.counts.entry(barcode).or_default();
        support.reads = support
            .reads
            .checked_add(1)
            .ok_or(BarcodeError::CountOverflow)?;
        if self.seen_umis.insert((barcode, umi)) {
            support.umis += 1;
        }
        Ok(())
    }

    pub fn ranked(self, min_reads: u64, max_barcodes: usize) -> Vec<(PackedUmi, u64)> {
        self.rank(min_reads, max_barcodes, false)
    }

    /// Rank by exact distinct UMI support, with read support and barcode
    /// order as tie-breakers. Return read counts for use as correction priors.
    pub fn ranked_umis(self, min_reads: u64, max_barcodes: usize) -> Vec<(PackedUmi, u64)> {
        self.rank(min_reads, max_barcodes, true)
    }

    fn rank(self, min_reads: u64, max_barcodes: usize, by_umi: bool) -> Vec<(PackedUmi, u64)> {
        let mut rows: Vec<_> = self
            .counts
            .into_iter()
            .filter(|(_, support)| support.reads >= min_reads)
            .map(|(barcode, support)| {
                (
                    barcode,
                    support.reads,
                    if by_umi { support.umis } else { 0 },
                )
            })
            .collect();
        use std::cmp::Reverse;
        rows.sort_unstable_by_key(|&(barcode, reads, umis)| {
            (Reverse(umis), Reverse(reads), barcode)
        });
        rows.truncate(max_barcodes);
        rows.into_iter()
            .map(|(barcode, reads, _)| (barcode, reads))
            .collect()
    }

    /// Select the shoulder farthest above the start-to-end chord on
    /// a log-rank vs. log-read-support curve.
    pub fn knee(self, min_reads: u64, max_barcodes: usize) -> Vec<(PackedUmi, u64)> {
        let mut rows = self.ranked(min_reads, usize::MAX);
        if rows.len() >= 3 {
            let start = (rows[0].1 as f64).ln();
            let end = (rows[rows.len() - 1].1 as f64).ln();
            let slope = (end - start) / (rows.len() as f64).ln();
            let mut best = 1e-12;
            let mut cutoff = None;
            for (index, &(_, support)) in rows.iter().enumerate() {
                let chord = start + slope * ((index + 1) as f64).ln();
                let offset = (support as f64).ln() - chord;
                if offset > best {
                    best = offset;
                    cutoff = Some(support);
                }
            }
            if let Some(support) = cutoff {
                rows.truncate(rows.partition_point(|&(_, reads)| reads >= support));
            }
        }
        rows.truncate(max_barcodes);
        rows
    }
}
