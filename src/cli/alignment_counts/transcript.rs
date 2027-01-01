//! Match one single-end alignment to complete exon chains before collapsing
//! transcript hits to genes. Coordinates are zero-based and half-open.

use super::Result;
use kira_count::{
    alignment::{AlignmentRecord, Header},
    annotation::FeatureRecord,
    cigar::{Cigar, CigarOp},
    counting::Strandedness,
    index::FeatureIndex,
    interval::{Interval, Strand},
};
use std::collections::HashMap;

// A genomic hit without a matching transcript contributes no candidates.
// A hit with multiple genes makes the whole read ambiguous.
pub(super) enum GeneHit<'a> {
    Missing,
    Unique(&'a str),
    Ambiguous,
}

struct Model {
    gene: String,
    chromosome: String,
    exons: Vec<Interval>,
}

pub(super) struct Transcripts {
    // Indexed by the transcript IDs interned by FeatureIndex.
    models: Vec<Model>,
    blocks: Vec<Interval>,
    hits: Vec<u32>,
}

impl Transcripts {
    pub fn build(records: &mut [FeatureRecord]) -> Result<(FeatureIndex, Self)> {
        let mut parents = HashMap::new();
        for record in records.iter_mut() {
            let id = record
                .attrs
                .remove("transcript_id")
                .filter(|id| !id.is_empty() && id != ".")
                .ok_or("each GTF exon needs a transcript_id for transcript assignment")?;
            let gene = std::mem::replace(&mut record.group_id, id);
            let model = parents
                .entry(record.group_id.clone())
                .or_insert_with(|| Model {
                    gene: gene.clone(),
                    chromosome: record.chr.clone(),
                    exons: Vec::new(),
                });
            if model.gene != gene || model.chromosome != record.chr {
                return Err(format!(
                    "inconsistent gene or chromosome for transcript {}",
                    record.group_id
                )
                .into());
            }
            model.exons.push(Interval::new(record.start, record.end)?);
        }
        // FeatureIndex coalesces adjacent segments. Use it for candidates
        // only, retaining the annotated exon boundaries for junction checks.
        for (id, model) in &mut parents {
            model.exons.sort_unstable();
            model.exons.dedup();
            if model.exons.windows(2).any(|w| w[0].end > w[1].start) {
                return Err(format!("overlapping exons in transcript {id}").into());
            }
        }
        let index = FeatureIndex::build(records)?;
        let models = index
            .feature_ids
            .iter()
            .map(|id| parents.remove(id).ok_or("missing transcript parent"))
            .collect::<std::result::Result<Vec<_>, _>>()?;
        Ok((
            index,
            Self {
                models,
                blocks: Vec::new(),
                hits: Vec::new(),
            },
        ))
    }

    pub fn assign(
        &mut self,
        index: &FeatureIndex,
        header: &Header,
        strand: Strandedness,
        record: &AlignmentRecord,
    ) -> Result<GeneHit<'_>> {
        let id = record.ref_id.ok_or("missing alignment reference")?;
        let name = header
            .ref_names
            .get(id as usize)
            .ok_or("unknown alignment reference")?;
        let Some(chr) = index.chr_id(name) else {
            return Ok(GeneHit::Missing);
        };
        let start = record.pos.ok_or("missing alignment position")?;
        let cigar = record.cigar.as_ref().ok_or("missing alignment CIGAR")?;
        splice_blocks(start, cigar, &mut self.blocks)?;
        if let (Some(length), Some(last)) = (header.circular_length(id), self.blocks.last())
            && last.end > length
        {
            return Err(
                "use --annotation-policy overlap for alignments crossing a circular origin".into(),
            );
        }
        let Some(first) = self.blocks.first() else {
            return Ok(GeneHit::Missing);
        };
        index.query_blocks_into(chr, std::slice::from_ref(first), &mut self.hits);
        let reverse = record.flag & 0x10 != 0;
        let required = match strand {
            Strandedness::Unstranded => None,
            Strandedness::Forward if reverse => Some(Strand::Reverse),
            Strandedness::Reverse if !reverse => Some(Strand::Reverse),
            _ => Some(Strand::Forward),
        };
        let mut gene = None;
        for &hit in &self.hits {
            let i = hit as usize;
            if required.is_some_and(|s| s != index.feature_strands[i]) {
                continue;
            }
            let model = &self.models[i];
            if !concordant(&self.blocks, &model.exons) {
                continue;
            }
            let parent = model.gene.as_str();
            if gene.is_some_and(|g| g != parent) {
                return Ok(GeneHit::Ambiguous);
            }
            gene = Some(parent);
        }
        Ok(gene.map_or(GeneHit::Missing, GeneHit::Unique))
    }
}

// Only N crosses an intron. A deletion cannot substitute for a splice
// junction, and insertions or clips do not consume reference sequence.
fn splice_blocks(mut pos: u64, cigar: &Cigar, out: &mut Vec<Interval>) -> Result<()> {
    out.clear();
    let mut start = pos;
    let mut covered = false;
    for &(op, len) in &cigar.0 {
        if !op.consumes_reference() {
            continue;
        }
        let next = pos
            .checked_add(u64::from(len))
            .ok_or("alignment position overflow")?;
        if op == CigarOp::N {
            if !covered {
                return Err("empty alignment block before a splice junction".into());
            }
            out.push(Interval::new(start, pos)?);
            start = next;
            covered = false;
        } else if op != CigarOp::D {
            covered = true;
        }
        pos = next;
    }
    if covered {
        out.push(Interval::new(start, pos)?);
    } else if !out.is_empty() {
        return Err("empty alignment block after a splice junction".into());
    }
    Ok(())
}

fn concordant(blocks: &[Interval], exons: &[Interval]) -> bool {
    let first = exons.partition_point(|e| e.end <= blocks[0].start);
    let Some(chain) = exons[first..].get(..blocks.len()) else {
        return false;
    };
    blocks
        .iter()
        .zip(chain)
        .enumerate()
        .all(|(i, (block, exon))| {
            block.start >= exon.start
                && block.end <= exon.end
                && (i == 0 || block.start == exon.start)
                && (i + 1 == blocks.len() || block.end == exon.end)
        })
}
