//! Collate only genomic multimappers. Coordinate sorting can interleave
//! their hits arbitrarily, so validate complete groups before emitting them.
use super::{
    Ambiguous, Count, FilterStats, Profile, Result, eligible_xf, field, namespace_field, read_umi,
    spill::Store, transcript::GeneHit,
};
use crate::cli::mapping::integer;
use kira_bam::io::Record;
use kira_umi::{
    PackedUmi,
    alignment::{namespace_with_policy, required_tag, string_tag},
    counting::FeatureContext,
};
use noodles_sam::{Header, alignment::record::data::field::Tag};
use std::collections::{HashMap, HashSet, hash_map::Entry};

type ReadKey = (Option<Vec<u8>>, Vec<u8>);

struct Read {
    nh: u32,
    indices: Vec<u32>,
    primary_accepted: Option<bool>,
    cell: String,
    umi: PackedUmi,
    gene: Option<String>,
    ambiguous: bool,
}

pub(super) struct Groups {
    reads: HashMap<ReadKey, Read>,
    // Prevent two complete groups (including a stray NH=1 primary)
    // from contributing twice, even if their records are far apart.
    primaries: HashMap<Option<Vec<u8>>, HashSet<Box<[u8]>>>,
    pub xf_excluded: u64,
    remaining: usize,
}

impl Groups {
    pub fn new(limit: usize) -> Result<Self> {
        if limit == 0 {
            return Err("--max-gene-hit-records must be positive".into());
        }
        Ok(Self {
            reads: HashMap::new(),
            primaries: HashMap::new(),
            xf_excluded: 0,
            remaining: limit,
        })
    }
    /// Return true when this record belongs to a deferred group.
    pub fn defer(
        &mut self,
        args: &Count,
        record: &Record,
        tag: Tag,
        assigner: &mut super::assignment::Assigner,
        stats: &mut FilterStats,
    ) -> Result<bool> {
        self.remaining = self
            .remaining
            .checked_sub(1)
            .ok_or("count reached --max-gene-hit-records")?;
        let flags = record.flags();
        if flags.is_segmented() {
            return Err("gene resolution requires single-end records".into());
        }
        let name = record
            .name()
            .ok_or("missing query name for gene resolution")?;
        let rg = string_tag(record, Tag::READ_GROUP)?.map(<[u8]>::to_vec);
        let nh = integer(record, Tag::ALIGNMENT_HIT_COUNT, 1..=u32::MAX)?
            .ok_or("missing NH for --resolve-gene-hits")?;
        if !flags.is_secondary()
            && !self
                .primaries
                .entry(rg.clone())
                .or_default()
                .insert(name.to_vec().into_boxed_slice())
        {
            return Err(format!("multiple primary alignments for {name}").into());
        }
        if nh == 1 && flags.is_secondary() {
            return Err("secondary alignment cannot have NH=1 in gene resolution".into());
        }
        if nh == 1 {
            return Ok(false);
        }
        let hi =
            integer(record, Tag::HIT_INDEX, 1..=nh)?.ok_or("missing HI for genomic multimapper")?;
        let cell = required_tag(record, args.cell_tag)?;
        let gex = args.count_profile == Profile::Cellranger;
        let umi = read_umi(record, tag, gex)?;
        let read = match self.reads.entry((rg, name.to_vec())) {
            Entry::Vacant(e) => e.insert(Read {
                nh,
                indices: Vec::new(),
                primary_accepted: None,
                cell: field(cell, "cell")?,
                umi,
                gene: None,
                ambiguous: false,
            }),
            Entry::Occupied(e) => e.into_mut(),
        };
        if read.nh != nh || read.cell.as_bytes() != cell || read.umi != umi {
            return Err(format!("inconsistent NH, cell or UMI across hits for {name}").into());
        }
        read.indices.push(hi);
        if flags.is_secondary() {
            stats.alternate += 1;
        } else {
            let mut accepted = args.mapping.accepts_primary(record, stats)?;
            if accepted && gex && !eligible_xf(record, false)? {
                stats.ambiguous_feature += 1;
                self.xf_excluded += 1;
                accepted = false;
            }
            read.primary_accepted = Some(accepted);
        }
        match assigner.gene_hit(record)? {
            GeneHit::Missing => {}
            GeneHit::Ambiguous => read.ambiguous = true,
            GeneHit::Unique(gene) => match &read.gene {
                None => read.gene = Some(field(gene.as_bytes(), "feature")?),
                Some(prior) => read.ambiguous |= prior != gene,
            },
        }
        Ok(true)
    }
    pub fn finish(
        self,
        args: &Count,
        header: &Header,
        store: &mut Store,
        stats: &mut FilterStats,
    ) -> Result<()> {
        drop(self.primaries);
        for ((rg, name), mut read) in self.reads {
            read.indices.sort_unstable();
            if read.indices.len() != read.nh as usize
                || read.indices.windows(2).any(|w| w[0] == w[1])
                || read.primary_accepted.is_none()
            {
                return Err(format!(
                    "incomplete or duplicate NH/HI set for {}",
                    String::from_utf8_lossy(&name)
                )
                .into());
            }
            if read.primary_accepted != Some(true) {
                continue;
            }
            let Some(feature) = read.gene.filter(|_| !read.ambiguous) else {
                if matches!(args.ambiguous, Ambiguous::Skip) {
                    stats.ambiguous_feature += 1;
                    continue;
                }
                return Err(format!(
                    "missing or ambiguous feature assignment for {}",
                    String::from_utf8_lossy(&name)
                )
                .into());
            };
            let namespace = namespace_with_policy(header, rg.as_deref(), args.strict_namespace)?;
            store.observe(
                FeatureContext {
                    sample: namespace_field(&namespace.sample, "sample")?,
                    library: namespace_field(&namespace.library, "library")?,
                    cell: read.cell,
                    feature,
                },
                read.umi,
            )?;
        }
        Ok(())
    }
}
