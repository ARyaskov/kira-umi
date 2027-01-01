//! Shared eligibility rules for primary alignments. Secondary records can
//! inherit a template decision but never provide independent UMI evidence.

use clap::{Args, ValueEnum};
use kira_bam::io::Record;
use noodles_sam::alignment::record::data::field::Tag;

use super::Result;

#[derive(Clone, Copy, Debug, ValueEnum)]
enum Profile {
    /// Treat MAPQ 255 as unavailable.
    Sam,
    /// Accept STAR's unique mapping sentinel unless NH contradicts it.
    Star,
    /// Accept GEX MAPQ 255, including reads rescued to one gene.
    Cellranger,
}

#[derive(Clone, Copy, Debug, ValueEnum)]
enum Action {
    Include,
    Exclude,
    Error,
}

#[derive(Args, Clone, Copy, Debug)]
pub(super) struct MappingArgs {
    /// Minimum mapping quality. Zero disables the quality filter.
    #[arg(long, default_value_t = 0, value_parser = clap::value_parser!(u8).range(0..=254))]
    mapping_quality: u8,
    /// Interpret MAPQ 255 using the selected producer's conventions.
    #[arg(long, value_enum, default_value = "sam")]
    mapping_profile: Profile,
    /// Handle genomic multimappers (NH > 1, or mm=1 for Cell Ranger).
    #[arg(long, value_enum, default_value = "include")]
    multimappers: Action,
    /// Handle missing NH independently of the multimapper policy.
    #[arg(long, value_enum, default_value = "include")]
    missing_nh: Action,
    /// Require this exact HI value on primary records, including zero if requested.
    #[arg(long)]
    hit_index: Option<u32>,
    /// Print record exclusion counts to stderr.
    #[arg(long)]
    filter_stats: bool,
}

#[derive(Default)]
pub(super) struct FilterStats {
    pub primary: u64,
    pub alternate: u64,
    unmapped: u64,
    qc_fail: u64,
    low_mapq: u64,
    unknown_mapq: u64,
    multimapper: u64,
    missing_nh: u64,
    hit_index: u64,
    pub mate_filtered: u64,
    pub ambiguous_feature: u64,
}

impl FilterStats {
    pub fn exclusions(&self) -> serde_json::Value {
        serde_json::json!({
            "alternate": self.alternate,
            "unmapped": self.unmapped,
            "qc_fail": self.qc_fail,
            "low_mapq": self.low_mapq,
            "unknown_mapq": self.unknown_mapq,
            "multimapper": self.multimapper,
            "missing_nh": self.missing_nh,
            "hit_index": self.hit_index,
            "mate_filtered": self.mate_filtered,
            "ambiguous_feature": self.ambiguous_feature,
        })
    }
    pub fn report(&self, args: MappingArgs) {
        if args.filter_stats {
            eprintln!(
                "kira-umi: excluded records: alternate={} unmapped={} qc_fail={} low_mapq={} unknown_mapq={} multimapper={} missing_nh={} hit_index={} mate_filtered={} ambiguous_feature={}",
                self.alternate,
                self.unmapped,
                self.qc_fail,
                self.low_mapq,
                self.unknown_mapq,
                self.multimapper,
                self.missing_nh,
                self.hit_index,
                self.mate_filtered,
                self.ambiguous_feature
            );
        }
    }
}

pub(super) fn integer(
    record: &Record,
    tag: Tag,
    range: std::ops::RangeInclusive<u32>,
) -> Result<Option<u32>> {
    let Some(value) = record.data().get(&tag) else {
        return Ok(None);
    };
    let Some(value) = value
        .as_int()
        .and_then(|n| u32::try_from(n).ok())
        .filter(|n| range.contains(n))
    else {
        return Err(format!(
            "expected integer {tag:?} in {range:?} for {:?}",
            record.name()
        )
        .into());
    };
    Ok(Some(value))
}

fn exclude(counter: &mut u64) -> Result<bool> {
    *counter += 1;
    Ok(false)
}

impl std::fmt::Display for MappingArgs {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "MAPQ >= {} ({:?}), multimappers {:?}, missing NH {:?}",
            self.mapping_quality, self.mapping_profile, self.multimappers, self.missing_nh
        )?;
        if let Some(index) = self.hit_index {
            write!(f, ", HI = {index}")?;
        }
        Ok(())
    }
}

impl MappingArgs {
    pub fn accepts_primary(&self, record: &Record, stats: &mut FilterStats) -> Result<bool> {
        stats.primary += 1;
        if record.flags().is_unmapped() {
            return exclude(&mut stats.unmapped);
        }
        if record.flags().is_qc_fail() {
            return exclude(&mut stats.qc_fail);
        }
        let star_sentinel = self.mapping_quality > 0
            && matches!(self.mapping_profile, Profile::Star)
            && record.mapping_quality().is_none();
        if star_sentinel
            || !matches!(self.multimappers, Action::Include)
            || !matches!(self.missing_nh, Action::Include)
        {
            let nh = integer(record, Tag::ALIGNMENT_HIT_COUNT, 1..=u32::MAX)?;
            if nh.is_none() {
                match self.missing_nh {
                    Action::Exclude => return exclude(&mut stats.missing_nh),
                    Action::Error => {
                        return Err(format!("missing NH for {:?}", record.name()).into());
                    }
                    Action::Include => {}
                }
            }
            let multiple = nh.is_some_and(|n| n > 1)
                || (matches!(self.mapping_profile, Profile::Cellranger)
                    && !matches!(self.multimappers, Action::Include)
                    && integer(record, Tag::new(b'm', b'm'), 0..=1)? == Some(1));
            if multiple {
                match self.multimappers {
                    Action::Exclude => return exclude(&mut stats.multimapper),
                    Action::Error => {
                        return Err(format!("multimapping record {:?}", record.name()).into());
                    }
                    Action::Include if star_sentinel => return exclude(&mut stats.unknown_mapq),
                    Action::Include => {}
                }
            }
        }
        if self.mapping_quality > 0 {
            match record.mapping_quality() {
                Some(q) if u8::from(q) < self.mapping_quality => {
                    return exclude(&mut stats.low_mapq);
                }
                None if matches!(self.mapping_profile, Profile::Sam) => {
                    return exclude(&mut stats.unknown_mapq);
                }
                _ => {}
            }
        }
        if let Some(index) = self.hit_index
            && integer(record, Tag::HIT_INDEX, 0..=u32::MAX)? != Some(index)
        {
            return exclude(&mut stats.hit_index);
        }
        Ok(true)
    }
}
