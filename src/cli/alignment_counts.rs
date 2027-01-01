mod assignment;
mod cell;
mod gene_hits;
mod spill;
mod transcript;
use std::{
    io::{self, Write},
    path::{Path, PathBuf},
};

use clap::{Args, ValueEnum};
use kira_bam::{BamReader, io::Record};
use kira_umi::{
    Hardware, PackedUmi,
    alignment::{namespace_with_policy, required_tag, string_tag},
    counting::{FeatureContext, MolecularCounts},
    grouping::{GroupingMethod, GroupingOptions, GroupingScratch},
};
use noodles_sam::alignment::record::data::field::Tag;

use super::{
    Result,
    align::{mate_matches, parse_tag},
    io::{Destination, distinct_outputs},
    mapping::{FilterStats, MappingArgs},
    matrix::{MexOptions, MexWriter},
    qc::Families,
    tables::{COUNT_HEADER, write_counts},
};

#[derive(Clone, Copy, ValueEnum)]
enum Ambiguous {
    Reject,
    Skip,
}

#[derive(Clone, Copy, ValueEnum, PartialEq)]
enum Profile {
    Native,
    Cellranger,
}

const UB: Tag = Tag::new(b'U', b'B');
const UR: Tag = Tag::new(b'U', b'R');
const RX: Tag = Tag::new(b'R', b'X');

#[derive(Args)]
pub struct Count {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[arg(long)]
    reference: Option<PathBuf>,
    /// Select native grouping or Cell Ranger input rules and raw UMI resolution.
    #[arg(long, value_enum, default_value = "native")]
    count_profile: Profile,
    /// Native grouping method (default directional, unique for UB).
    #[arg(long)]
    method: Option<GroupingMethod>,
    #[arg(long)]
    edit_distance_threshold: Option<u8>,
    /// Record raw-to-corrected assignments and rejected conflicts for validation.
    #[arg(long)]
    umi_audit: Option<PathBuf>,
    /// Require the molecule representative bit on Cell Ranger UB records.
    #[arg(long)]
    xf_representatives: bool,
    #[command(flatten)]
    mapping: MappingArgs,
    #[arg(long)]
    per_cell: bool,
    /// Require RG, sample (SM) and library (LB) for each eligible template.
    #[arg(long)]
    strict_namespace: bool,
    #[arg(long, default_value = "CB", value_parser = parse_tag)]
    cell_tag: Tag,
    /// Native default RX. Cell Ranger defaults to corrected UB. Select UR for raw UMIs.
    #[arg(long, value_parser = parse_tag)]
    umi_tag: Option<Tag>,
    #[arg(long, default_value = "GX", value_parser = parse_tag, conflicts_with="annotation")]
    gene_tag: Tag,
    #[command(flatten)]
    annotation: assignment::AnnotationArgs,
    /// Count one gene per complete set of genomic hits in single-cell transcript mode.
    #[arg(long,requires="annotation",conflicts_with_all=["paired","multimappers","missing_nh","hit_index"])]
    resolve_gene_hits: bool,
    /// Maximum mapped, non-supplementary records checked for gene resolution.
    #[arg(long, requires = "resolve_gene_hits", default_value_t = 4_000_000)]
    max_gene_hit_records: usize,
    /// Count one observation per primary pair.
    #[arg(long)]
    paired: bool,
    /// Maximum number of unresolved primary mates.
    #[arg(long, requires = "paired", default_value_t = 100_000)]
    max_pending_pairs: usize,
    /// Reject or skip missing or multiply assigned features.
    #[arg(long, value_enum, default_value = "reject")]
    ambiguous: Ambiguous,
    /// Target bytes per sorted batch. Enable disk spill at this or either entry limit.
    #[arg(long)]
    memory_budget: Option<usize>,
    #[arg(long, requires = "memory_budget")]
    temp_dir: Option<PathBuf>,
    /// Parallel independent counting jobs. Output remains sorted.
    #[arg(long, default_value_t = 1)]
    threads: usize,
    /// Write feature-by-cell MEX instead of a TSV.
    #[arg(long, conflicts_with = "stdout")]
    matrix_dir: Option<PathBuf>,
    #[command(flatten)]
    mex: MexOptions,
    /// Distinct sample/library/cell/feature contexts held in memory.
    #[arg(long, default_value_t = 1_000_000)]
    max_contexts: usize,
    /// Total distinct context/UMI entries held in memory.
    #[arg(long, default_value_t = 4_000_000)]
    max_entries: usize,
    /// Distinct UMIs within one counting context.
    #[arg(long, default_value_t = 1_000_000)]
    max_group_umis: usize,
}

impl Count {
    pub fn run(self, hardware: Hardware, qc: &mut super::qc::Metrics) -> Result<()> {
        let gex = self.count_profile == Profile::Cellranger;
        if gex && self.paired {
            return Err("paired assignment requires the native count profile".into());
        }
        if self.paired && self.max_pending_pairs == 0 {
            return Err("--max-pending-pairs must be positive".into());
        }
        let tag = self.umi_tag.unwrap_or(if gex { UB } else { RX });
        if tag == UB && (self.resolve_gene_hits || (gex && self.annotation.path().is_some())) {
            return Err("use raw UMIs for gene reassignment, for example --umi-tag UR".into());
        }
        if self.xf_representatives && (!gex || tag != UB) {
            return Err("--xf-representatives requires Cell Ranger UB input".into());
        }
        if gex
            && (!matches!(tag, UB | UR | RX)
                || self.method.is_some()
                || self.edit_distance_threshold.is_some())
        {
            return Err("cellranger uses fixed grouping for UB, UR or RX".into());
        }
        if tag == UB
            && (self.method.is_some_and(|m| m != GroupingMethod::Unique)
                || self.edit_distance_threshold.is_some())
        {
            return Err("corrected UB requires exact counting".into());
        }
        let options = GroupingOptions {
            method: self.method.unwrap_or(if tag == UB {
                GroupingMethod::Unique
            } else {
                GroupingMethod::Directional
            }),
            radius: self.edit_distance_threshold.unwrap_or(1),
        };
        let mut audit = if let Some(path) = self.umi_audit.clone() {
            if !gex || tag == UB || path == Path::new("-") || path.is_dir() {
                return Err(
                    "--umi-audit requires a file and raw Cell Ranger profile input (UR or RX)"
                        .into(),
                );
            }
            for other in [
                Some(&self.stdin),
                Some(&self.stdout),
                self.reference.as_ref(),
                self.matrix_dir.as_ref(),
                self.mex.feature_map.as_ref(),
            ]
            .into_iter()
            .flatten()
            {
                distinct_outputs(&path, other)?;
            }
            if let Some(reference) = &self.reference {
                for suffix in [".fai", ".gzi"] {
                    let mut index = reference.as_os_str().to_owned();
                    index.push(suffix);
                    distinct_outputs(&path, Path::new(&index))?;
                }
            }
            if let Some(annotation) = self.annotation.path() {
                distinct_outputs(&path, annotation)?;
            }
            let dest = Destination::new(path, false)?;
            let mut writer = dest.writer()?;
            writeln!(
                writer,
                "sample\tlibrary\tcell\tfeature\traw\tcorrected\treads"
            )?;
            Some((dest, writer))
        } else {
            None
        };
        let reference = self.reference.as_deref();
        let mut reader = if self.stdin == Path::new("-") {
            BamReader::from_reader(io::stdin(), reference).map_err(io::Error::other)?
        } else {
            BamReader::open_with_reference(&self.stdin, reference).map_err(io::Error::other)?
        };
        let header = reader.header().clone();
        let mut assigner = self
            .annotation
            .load(&header, self.paired, self.per_cell || gex)?;
        let mut gene_hits = if self.resolve_gene_hits {
            if !(self.per_cell || gex)
                || !assigner
                    .as_ref()
                    .is_some_and(assignment::Assigner::has_transcripts)
            {
                return Err("--resolve-gene-hits requires per-cell transcript assignment".into());
            }
            Some(gene_hits::Groups::new(self.max_gene_hit_records)?)
        } else {
            None
        };
        let mut pairs = assignment::PendingPairs::default();
        let mut store = spill::Store::new(&self)?;
        if self.matrix_dir.is_some() && !gex && !self.per_cell {
            return Err("--matrix-dir requires per-cell counting".into());
        }
        if self.matrix_dir.is_none() && self.mex.customized() {
            return Err("MEX options require --matrix-dir".into());
        }
        let mut record = Record::default();
        let mut ordinal = 0u64;
        let mut stats = FilterStats::default();
        while reader
            .read_record_buf(&mut record)
            .map_err(io::Error::other)?
        {
            ordinal += 1;
            let flags = record.flags();
            if let (Some(groups), Some(annotation)) = (&mut gene_hits, &mut assigner)
                && !flags.is_supplementary()
                && !flags.is_unmapped()
                && groups.defer(&self, &record, tag, annotation, &mut stats)?
            {
                continue;
            }
            if flags.is_secondary() || flags.is_supplementary() {
                stats.alternate += 1;
                continue;
            }
            let pair;
            let (record, mate) = if self.paired {
                if !flags.is_segmented() {
                    return Err(format!(
                        "record {ordinal}: --paired requires paired primary records"
                    )
                    .into());
                }
                let Some(records) = pairs.add(&mut record, self.max_pending_pairs)? else {
                    continue;
                };
                pair = records;
                let [first, second] = &pair;
                let first_passes = self.mapping.accepts_primary(first, &mut stats)?;
                let second_passes = self.mapping.accepts_primary(second, &mut stats)?;
                if !first_passes || !second_passes {
                    stats.mate_filtered += u64::from(first_passes != second_passes);
                    continue;
                }
                if !mate_matches(first, second) || !mate_matches(second, first) {
                    return Err(format!("inconsistent mate metadata for {:?}", first.name()).into());
                }
                (first, Some(second))
            } else {
                if !self.mapping.accepts_primary(&record, &mut stats)? {
                    continue;
                }
                if flags.is_segmented() {
                    return Err(format!(
                        "record {ordinal}: use --paired or count-tab for paired input"
                    )
                    .into());
                }
                (&record, None)
            };
            if gex && !eligible_xf(record, self.xf_representatives)? {
                stats.ambiguous_feature += 1;
                qc.xf_excluded += 1;
                continue;
            }
            let feature = match &mut assigner {
                Some(assigner) => assigner.feature(record, mate)?.map(str::as_bytes),
                None => tagged_feature(record, mate, self.gene_tag)?,
            };
            let Some(feature) = feature else {
                if matches!(self.ambiguous, Ambiguous::Skip) {
                    stats.ambiguous_feature += 1 + u64::from(mate.is_some());
                    continue;
                }
                return Err(format!("record {ordinal}: missing or ambiguous feature assignment; use --ambiguous skip to exclude it").into());
            };
            let rg = string_tag(record, Tag::READ_GROUP)?;
            let namespace = namespace_with_policy(&header, rg, self.strict_namespace)?;
            let sample = namespace_field(&namespace.sample, "sample")?;
            let library = namespace_field(&namespace.library, "library")?;
            let feature = field(feature, "feature")?;
            let cell = if self.per_cell || gex {
                let barcode = required_tag(record, self.cell_tag)?;
                if let Some(mate) = mate
                    && required_tag(mate, self.cell_tag)? != barcode
                {
                    return Err(format!("different cell tags for {:?}", record.name()).into());
                }
                field(barcode, "cell")?
            } else {
                String::new()
            };
            let context = FeatureContext {
                sample,
                library,
                cell,
                feature,
            };
            let umi = read_umi(record, tag, gex)?;
            if let Some(mate) = mate
                && read_umi(mate, tag, gex)? != umi
            {
                return Err(format!("different UMI tags for {:?}", record.name()).into());
            }
            store.observe(context, umi)?;
        }
        pairs.finish()?;
        if let Some(groups) = gene_hits {
            qc.xf_excluded += groups.xf_excluded;
            groups.finish(&self, &header, &mut store, &mut stats)?;
        }
        let plan = Plan {
            hardware,
            options,
            // A corrected UB is already assigned to its gene by the producer.
            resolve_raw: gex && tag != UB,
            limit: self.memory_budget.unwrap_or(usize::MAX),
            threads: self.threads,
        };
        let audit_writer = audit.as_mut().map(|(_, w)| w.as_mut() as &mut dyn Write);
        if let Some(dir) = self.matrix_dir {
            let mut mex = MexWriter::new(dir, self.mex)?;
            plan.execute(store, &mut qc.families, audit_writer, |key, counts| {
                mex.push(
                    [&key.sample, &key.library, &key.cell, &key.feature],
                    counts.molecules,
                )
            })?;
            mex.finish()?;
        } else {
            Destination::with_text(self.stdout, |writer| {
                writeln!(writer, "{COUNT_HEADER}")?;
                plan.execute(store, &mut qc.families, audit_writer, |key, counts| {
                    write_counts(writer, key, counts)
                })
            })?;
        }
        if let Some((dest, mut writer)) = audit {
            writer.flush()?;
            drop(writer);
            dest.commit()?;
        }
        stats.report(self.mapping);
        qc.filters = stats;
        Ok(())
    }
}

fn tagged_feature<'a>(
    record: &'a Record,
    mate: Option<&'a Record>,
    tag: Tag,
) -> Result<Option<&'a [u8]>> {
    let feature = string_tag(record, tag)?;
    let consistent = match mate {
        Some(mate) => string_tag(mate, tag)? == feature,
        None => true,
    };
    Ok(feature.filter(|value| consistent && !value.iter().any(|byte| matches!(byte, b';' | b','))))
}

fn namespace_field(bytes: &[u8], label: &str) -> Result<String> {
    match bytes {
        b"" => Ok("*".into()),
        b"*" => Err(format!("{label} metadata cannot use the reserved marker *").into()),
        _ => field(bytes, label),
    }
}

fn field(bytes: &[u8], label: &str) -> Result<String> {
    let text = std::str::from_utf8(bytes)?;
    if text.is_empty() || text.chars().any(char::is_control) {
        return Err(format!("invalid {label} name in count input").into());
    }
    Ok(text.to_owned())
}

fn eligible_xf(record: &Record, representatives: bool) -> Result<bool> {
    let xf = super::mapping::integer(record, Tag::new(b'x', b'f'), 0..=u32::MAX)?;
    match xf {
        None if representatives => Err("missing xf for representative counting".into()),
        None => Ok(true),
        Some(bits) => {
            Ok(bits & 1 != 0 && bits & (2 | 4 | 32) == 0 && (!representatives || bits & 8 != 0))
        }
    }
}

fn read_umi(record: &Record, tag: Tag, gex: bool) -> Result<PackedUmi> {
    let bases = required_tag(record, tag)?;
    if gex && tag != UB {
        let q = if tag == UR {
            Tag::new(b'U', b'Y')
        } else {
            Tag::new(b'Q', b'X')
        };
        if let Some(quality) = string_tag(record, q)?
            && (quality.len() != bases.len() || !quality.iter().all(|b| (33..=126).contains(b)))
        {
            return Err("raw UMI quality must match the UMI and use Phred+33".into());
        }
    }
    Ok(PackedUmi::encode(bases)?)
}

struct Plan {
    hardware: Hardware,
    options: GroupingOptions,
    resolve_raw: bool,
    limit: usize,
    threads: usize,
}
impl Plan {
    fn execute(
        self,
        store: spill::Store,
        qc: &mut Option<Families>,
        mut audit: Option<&mut dyn Write>,
        mut emit: impl FnMut(&FeatureContext, MolecularCounts) -> Result<()>,
    ) -> Result<()> {
        use rayon::prelude::*;
        let pool = if self.threads > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(self.threads)
                    .build()?,
            )
        } else {
            None
        };
        let mut scratch = GroupingScratch::default();
        let enabled = qc.is_some();
        let trace = audit.is_some();
        let solve = |scratch: &mut GroupingScratch, job: cell::Cell| -> Result<_> {
            let mut local = enabled.then(Families::default);
            let mut assignments = Vec::new();
            let rows = if self.resolve_raw {
                cell::resolve(
                    self.hardware,
                    job,
                    local.as_mut(),
                    trace.then_some(&mut assignments),
                )?
            } else {
                job.into_iter()
                    .map(|(key, counter)| {
                        let counts = match local.as_mut() {
                            Some(f) => f.count(&counter, self.hardware, self.options, scratch)?,
                            None => {
                                counter.count_with_scratch(self.hardware, self.options, scratch)?
                            }
                        };
                        Ok((key, counts))
                    })
                    .collect::<Result<Vec<_>>>()?
            };
            Ok((rows, local, assignments))
        };
        let mut flush = |jobs: &mut Vec<cell::Cell>| -> Result<()> {
            if jobs.is_empty() {
                return Ok(());
            }
            let batch = std::mem::take(jobs);
            let results: Vec<_> = if let Some(pool) = &pool {
                pool.install(|| {
                    batch
                        .into_par_iter()
                        .map_init(GroupingScratch::default, solve)
                        .collect()
                })
            } else {
                batch
                    .into_iter()
                    .map(|job| solve(&mut scratch, job))
                    .collect()
            };
            for result in results {
                let (rows, local, assignments) = result?;
                if let Some(w) = audit.as_mut() {
                    for a in assignments {
                        let k = &rows[a.row].0;
                        write!(
                            w,
                            "{}\t{}\t{}\t{}\t{}\t",
                            k.sample, k.library, k.cell, k.feature, a.raw
                        )?;
                        if let Some(root) = a.corrected {
                            write!(w, "{root}")?;
                        }
                        writeln!(w, "\t{}", a.reads)?;
                    }
                }
                if let (Some(q), Some(f)) = (qc.as_mut(), local) {
                    q.merge(f);
                }
                for (key, counts) in rows {
                    emit(&key, counts)?;
                }
            }
            Ok(())
        };
        let mut jobs = Vec::<cell::Cell>::new();
        let (mut bytes, mut active) = (0usize, 0usize);
        store.drain(|key, counter, size| {
            let cost = 256
                + key.sample.len()
                + key.library.len()
                + key.cell.len()
                + key.feature.len()
                + 96 * size;
            let continued = self.resolve_raw
                && jobs
                    .last()
                    .is_some_and(|job| cell::same_cell(&job[0].0, &key));
            if !continued {
                if jobs.len() >= 256 || bytes.saturating_add(cost) > self.limit.min(16 << 20) {
                    flush(&mut jobs)?;
                    bytes = 0;
                }
                active = 0;
                jobs.push(vec![]);
            }
            active = active.saturating_add(cost);
            if active > self.limit {
                return Err("one counting unit exceeds --memory-budget".into());
            }
            bytes = bytes.saturating_add(cost);
            jobs.last_mut().unwrap().push((key, counter));
            Ok(())
        })?;
        flush(&mut jobs)
    }
}
