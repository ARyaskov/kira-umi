use std::{collections::BTreeMap, io, path::PathBuf};

use clap::Args;
use kira_bam::{
    BamReader, BamWriter,
    io::{PgInfo, Record, append_pg},
    types::OutputFormat,
};
use kira_umi::{
    Hardware, PackedUmi,
    alignment::{
        FivePrimeEnd, Namespace, five_prime, namespace_with_policy, required_tag, string_tag,
    },
    grouping::{GroupingMethod, GroupingOptions, UmiCount, group},
};
use noodles_sam::alignment::{record::data::field::Tag, record_buf::data::field::Value};

use super::{
    Result,
    align::parse_tag,
    io::Destination,
    mapping::{FilterStats, MappingArgs},
};

#[derive(Args)]
pub struct DuplexGroup {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[arg(long)]
    reference: Option<PathBuf>,
    #[arg(long, default_value = "RX", value_parser = parse_tag)]
    umi_tag: Tag,
    /// Separate cell barcodes using this tag.
    #[arg(long, value_parser = parse_tag)]
    cell_tag: Option<Tag>,
    #[arg(long)]
    strict_namespace: bool,
    #[arg(long, default_value_t = 1)]
    edit_distance_threshold: u8,
    #[arg(long, default_value_t = 250_000)]
    max_records: usize,
    #[command(flatten)]
    mapping: MappingArgs,
}

type Context = (Namespace, Vec<u8>, FivePrimeEnd, FivePrimeEnd, u8, u8);

#[derive(Clone, Copy)]
struct Template {
    indexes: [usize; 2],
    strand: char,
}

impl DuplexGroup {
    pub fn run(self, hardware: Hardware, qc: &mut super::qc::Metrics) -> Result<()> {
        if self.umi_tag == Tag::UMI_ID || self.cell_tag == Some(Tag::UMI_ID) {
            return Err("MI is reserved for duplex family output".into());
        }
        let reference = self.reference.as_deref();
        let mut reader = if self.stdin.as_os_str() == "-" {
            BamReader::from_reader(io::stdin(), reference).map_err(io::Error::other)?
        } else {
            BamReader::open_with_reference(&self.stdin, reference).map_err(io::Error::other)?
        };
        let mut records = Vec::new();
        let mut record = Record::default();
        while reader
            .read_record_buf(&mut record)
            .map_err(io::Error::other)?
        {
            if records.len() >= self.max_records {
                return Err("duplex-group input exceeds --max-records".into());
            }
            record.data_mut().remove(&Tag::UMI_ID);
            records.push(std::mem::take(&mut record));
        }
        let mut stats = FilterStats::default();
        let mut pairs = BTreeMap::<_, [Option<usize>; 2]>::new();
        for (index, record) in records.iter().enumerate() {
            let flags = record.flags();
            if flags.is_secondary() || flags.is_supplementary() {
                stats.alternate += 1;
                continue;
            }
            if !flags.is_segmented() {
                return Err(format!(
                    "duplex-group expects paired records, got {:?}",
                    record.name()
                )
                .into());
            }
            let key = (
                string_tag(record, Tag::READ_GROUP)?,
                record.name().ok_or("duplex-group requires read names")?,
            );
            let mate = match (flags.is_first_segment(), flags.is_last_segment()) {
                (true, false) => 0,
                (false, true) => 1,
                _ => return Err(format!("invalid mate flags for {:?}", record.name()).into()),
            };
            if pairs.entry(key).or_default()[mate].replace(index).is_some() {
                return Err(
                    format!("multiple primary records for mate of {:?}", record.name()).into(),
                );
            }
        }
        let mut contexts = BTreeMap::<Context, BTreeMap<PackedUmi, Vec<Template>>>::new();
        for ((rg, name), indexes) in pairs {
            let [Some(i), Some(j)] = indexes else {
                return Err(format!("missing primary mate for {name:?}").into());
            };
            let (first, second) = (&records[i], &records[j]);
            let first_passes = self.mapping.accepts_primary(first, &mut stats)?;
            let second_passes = self.mapping.accepts_primary(second, &mut stats)?;
            if !first_passes || !second_passes {
                stats.mate_filtered += u64::from(first_passes != second_passes);
                continue;
            }
            let (first_end, second_end) = (five_prime(first)?, five_prime(second)?);
            if ![(first, second), (second, first)]
                .iter()
                .all(|(read, mate)| {
                    !read.flags().is_mate_unmapped()
                        && read.flags().is_mate_reverse_complemented()
                            == mate.flags().is_reverse_complemented()
                        && read.mate_reference_sequence_id() == mate.reference_sequence_id()
                        && read.mate_alignment_start() == mate.alignment_start()
                })
            {
                return Err(format!("inconsistent mate metadata for {name:?}").into());
            }
            let raw = required_tag(first, self.umi_tag)?;
            if raw != required_tag(second, self.umi_tag)? {
                return Err(format!("mates have different duplex UMI tags for {name:?}").into());
            }
            let Some(offset) = raw.iter().position(|&b| b == b'-') else {
                return Err(
                    format!("expected two hyphen-separated UMI segments for {name:?}").into(),
                );
            };
            let (a, b) = (&raw[..offset], &raw[offset + 1..]);
            // Validate each half before concatenation so absent halves cannot alias a full pair.
            let (a_length, b_length) = (
                PackedUmi::encode(a)?.length(),
                PackedUmi::encode(b)?.length(),
            );
            let (forward, reverse, halves, lengths, strand) =
                match (first_end.reverse, second_end.reverse) {
                    (false, true) => (first_end, second_end, [a, b], (a_length, b_length), 'A'),
                    (true, false) => (second_end, first_end, [b, a], (b_length, a_length), 'B'),
                    _ => {
                        return Err(format!(
                            "duplex-group requires opposite mate orientations for {name:?}"
                        )
                        .into());
                    }
                };
            if forward.reference != reverse.reference || forward.position > reverse.position {
                return Err(format!(
                    "duplex-group requires inward-facing ends on one reference for {name:?}"
                )
                .into());
            }
            let cell = match self.cell_tag {
                Some(tag) => {
                    let cell = required_tag(first, tag)?;
                    if cell != required_tag(second, tag)? {
                        return Err(
                            format!("mates have different cell barcodes for {name:?}").into()
                        );
                    }
                    cell.to_vec()
                }
                None => Vec::new(),
            };
            let context = (
                namespace_with_policy(reader.header(), rg, self.strict_namespace)?,
                cell,
                forward,
                reverse,
                lengths.0,
                lengths.1,
            );
            let canonical = PackedUmi::encode(&halves.concat())?;
            contexts
                .entry(context)
                .or_default()
                .entry(canonical)
                .or_default()
                .push(Template {
                    indexes: [i, j],
                    strand,
                });
        }
        let mut next_id = 0u64;
        for templates in contexts.into_values() {
            let counts = templates
                .iter()
                .map(|(&umi, members)| UmiCount {
                    umi,
                    count: members.len() as u64,
                })
                .collect::<Vec<_>>();
            let options = GroupingOptions {
                method: GroupingMethod::FgbioAdjacency,
                radius: self.edit_distance_threshold,
            };
            if let Some(f) = qc.families.as_mut() {
                f.before += counts.len() as u128;
                f.observed += counts.iter().map(|n| n.count as u128).sum::<u128>();
            }
            for family in group(hardware, &counts, options)? {
                if let Some(f) = qc.families.as_mut() {
                    let mut sizes = [0u64; 2];
                    for n in &family.members {
                        for template in &templates[&n.umi] {
                            sizes[usize::from(template.strand == 'B')] += 1;
                        }
                    }
                    f.strand_family(sizes.iter().sum(), sizes[0] > 0 && sizes[1] > 0);
                }
                next_id += 1;
                for member in family.members {
                    for template in &templates[&member.umi] {
                        let label = Value::String(format!("{next_id}/{}", template.strand).into());
                        for index in template.indexes {
                            records[index].data_mut().insert(Tag::UMI_ID, label.clone());
                        }
                    }
                }
            }
        }

        let mut header = reader.header().clone();
        let mut pg = PgInfo::new("duplex-group", true);
        pg.id_prefix = "kira-umi.duplex-group".into();
        pg.name = "kira-umi".into();
        pg.version = env!("CARGO_PKG_VERSION").into();
        append_pg(&mut header, &pg).map_err(io::Error::other)?;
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
        stats.report(self.mapping);
        qc.filters = stats;
        Ok(())
    }
}
