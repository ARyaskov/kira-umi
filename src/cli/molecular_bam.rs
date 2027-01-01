use std::{collections::BTreeMap, io, path::PathBuf};

use clap::{Args, Subcommand};
use kira_bam::{
    BamReader, BamWriter,
    io::{PgInfo, Record, append_pg},
    types::OutputFormat,
};
use kira_umi::alignment::string_tag;
use noodles_sam::{Header, alignment::record::data::field::Tag};

use super::{Result, aligned_consensus::AlignedConsensus, io::Destination};

#[derive(Args)]
pub struct MolecularBam {
    #[command(subcommand)]
    mode: Mode,
}

#[derive(Subcommand)]
enum Mode {
    /// Filter a deduplicated BAM to representative templates with MI.
    Dedup(Validate),
    /// Collapse a grouped BAM to one aligned consensus per family.
    Grouped(AlignedConsensus),
    /// Validate and sort a BAM of unpaired consensus records with MI.
    Consensus(Validate),
}

#[derive(Args)]
struct Validate {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[arg(long)]
    reference: Option<PathBuf>,
    /// Limit retained alignments during coordinate sort.
    #[arg(long, default_value_t = 250_000)]
    max_records: usize,
}

impl MolecularBam {
    pub fn run(self) -> Result<()> {
        match self.mode {
            Mode::Dedup(args) => args.run(false),
            Mode::Grouped(args) => args.run_sorted(),
            Mode::Consensus(args) => args.run(true),
        }
    }
}

struct Representative {
    first: usize,
    second: Option<usize>,
}

impl Validate {
    fn run(self, consensus: bool) -> Result<()> {
        let reference = self.reference.as_deref();
        let mut reader = if self.stdin.as_os_str() == "-" {
            BamReader::from_reader(io::stdin(), reference).map_err(io::Error::other)?
        } else {
            BamReader::open_with_reference(&self.stdin, reference).map_err(io::Error::other)?
        };
        let mut families = BTreeMap::<Vec<u8>, Representative>::new();
        let mut names = BTreeMap::<Vec<u8>, Vec<u8>>::new();
        let mut records: Vec<Record> = Vec::new();
        let mut record = Record::default();
        while reader
            .read_record_buf(&mut record)
            .map_err(io::Error::other)?
        {
            let flags = record.flags();
            if flags.is_unmapped()
                || flags.is_secondary()
                || flags.is_supplementary()
                || flags.is_qc_fail()
                || flags.is_duplicate()
            {
                continue;
            }
            let Some(mi) = string_tag(&record, Tag::UMI_ID)? else {
                if consensus {
                    return Err("consensus mode requires MI on each usable alignment".into());
                }
                continue;
            };
            if record.reference_sequence_id().is_none() || record.alignment_start().is_none() {
                return Err("missing coordinates on usable alignment".into());
            }
            let name = record.name().ok_or("usable alignment is missing QNAME")?;
            let owner = names.entry(name.to_vec()).or_insert_with(|| mi.to_vec());
            if *owner != mi {
                return Err(format!("read name {name:?} belongs to multiple molecular IDs").into());
            }
            if consensus && flags.is_segmented() {
                return Err("consensus mode requires unpaired molecular alignments".into());
            }
            if mi.ends_with(b"/A") || mi.ends_with(b"/B") {
                return Err("collapse strand-specific MI with the grouped --duplex mode".into());
            }
            match families.entry(mi.to_vec()) {
                std::collections::btree_map::Entry::Vacant(slot) => {
                    slot.insert(Representative {
                        first: records.len(),
                        second: None,
                    });
                }
                std::collections::btree_map::Entry::Occupied(mut slot) => {
                    let representative = slot.get_mut();
                    if consensus
                        || representative.second.is_some()
                        || !mates(&records[representative.first], &record)?
                    {
                        return Err(format!(
                            "multiple representative templates for MI {:?}",
                            String::from_utf8_lossy(mi)
                        )
                        .into());
                    }
                    representative.second = Some(records.len());
                }
            }
            if records.len() >= self.max_records {
                return Err("molecular-bam exceeds --max-records".into());
            }
            records.push(std::mem::take(&mut record));
        }
        if families
            .values()
            .any(|family| family.second.is_none() && records[family.first].flags().is_segmented())
        {
            return Err(
                "molecular-bam requires both primary mates of each retained paired template".into(),
            );
        }
        let mut header = reader.header().clone();
        let mut pg = PgInfo::new(
            if consensus {
                "molecular-bam consensus"
            } else {
                "molecular-bam dedup"
            },
            true,
        );
        pg.id_prefix = "kira-umi.molecular-bam".into();
        pg.name = "kira-umi".into();
        pg.version = env!("CARGO_PKG_VERSION").into();
        append_pg(&mut header, &pg).map_err(io::Error::other)?;
        coordinate_sort(&mut header, &mut records);
        let format = OutputFormat::from_path_ext(&self.stdout);
        let destination = Destination::new(self.stdout, false)?;
        let mut writer =
            BamWriter::from_writer_with_reference(destination.writer()?, header, format, reference)
                .map_err(io::Error::other)?;
        writer.write_header().map_err(io::Error::other)?;
        for record in records {
            writer.write_record_buf(&record).map_err(io::Error::other)?;
        }
        writer.finish().map_err(io::Error::other)?;
        destination.commit()?;
        Ok(())
    }
}

pub(super) fn coordinate_sort(header: &mut Header, records: &mut [Record]) {
    use noodles_sam::header::record::value::map::header::tag;
    if header.header().is_none() {
        *header.header_mut() = Some(Default::default());
    }
    if let Some(metadata) = header.header_mut() {
        metadata
            .other_fields_mut()
            .insert(tag::SORT_ORDER, "coordinate".into());
        metadata
            .other_fields_mut()
            .shift_remove(&tag::SUBSORT_ORDER);
        metadata.other_fields_mut().shift_remove(&tag::GROUP_ORDER);
    }
    records.sort_by_key(|record| (record.reference_sequence_id(), record.alignment_start()));
}

fn mates(first: &Record, second: &Record) -> Result<bool> {
    let complementary_roles = match (
        first.flags().is_first_segment(),
        first.flags().is_last_segment(),
    ) {
        (true, false) => second.flags().is_last_segment() && !second.flags().is_first_segment(),
        (false, true) => second.flags().is_first_segment() && !second.flags().is_last_segment(),
        _ => false,
    };
    Ok(first.flags().is_segmented()
        && second.flags().is_segmented()
        && complementary_roles
        && first.name() == second.name()
        && string_tag(first, Tag::READ_GROUP)? == string_tag(second, Tag::READ_GROUP)?
        && [(first, second), (second, first)]
            .iter()
            .all(|(read, mate)| {
                !read.flags().is_mate_unmapped()
                    && read.mate_alignment_start() == mate.alignment_start()
                    && read.mate_reference_sequence_id() == mate.reference_sequence_id()
                    && read.flags().is_mate_reverse_complemented()
                        == mate.flags().is_reverse_complemented()
            }))
}
