use std::{
    io,
    path::{Path, PathBuf},
};

use clap::Args;
use kira_bam::{BamReader, BamWriter, io::Record, types::OutputFormat};
use kira_umi::{PackedUmi, alignment::string_tag};
use noodles_sam::alignment::{record::data::field::Tag, record_buf::data::field::Value};

use super::{Result, align::parse_tag, io::Destination};

#[derive(Args)]
pub struct CopyUmi {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[arg(long)]
    reference: Option<PathBuf>,
    #[arg(long, default_value = "_")]
    umi_separator: String,
    #[arg(long, default_value = "RX", value_parser = parse_tag)]
    umi_tag: Tag,
    /// Replace an existing conflicting UMI tag.
    #[arg(long)]
    overwrite: bool,
}

impl CopyUmi {
    pub fn run(self) -> Result<()> {
        let separator = self.umi_separator.as_bytes();
        if separator.len() != 1 || !separator[0].is_ascii_graphic() {
            return Err("--umi-separator must be one visible ASCII character".into());
        }
        if self.umi_tag != Tag::UMI_SEQUENCE && self.umi_tag != Tag::new(b'O', b'X') {
            return Err("choose RX or OX as the destination UMI sequence tag".into());
        }
        let reference = self.reference.as_deref();
        let mut reader = if self.stdin == Path::new("-") {
            BamReader::from_reader(io::stdin(), reference).map_err(io::Error::other)?
        } else {
            BamReader::open_with_reference(&self.stdin, reference).map_err(io::Error::other)?
        };
        let format = OutputFormat::from_path_ext(&self.stdout);
        let destination = Destination::new(self.stdout, false)?;
        let mut writer = BamWriter::from_writer_with_reference(
            destination.writer()?,
            reader.header().clone(),
            format,
            reference,
        )
        .map_err(io::Error::other)?;
        writer.write_header().map_err(io::Error::other)?;
        let mut record = Record::default();
        while reader
            .read_record_buf(&mut record)
            .map_err(io::Error::other)?
        {
            let original = record.name().ok_or("copy-umi requires a query name")?;
            let canonical = kira_fastq::canonical_read_id(original);
            let tail = canonical
                .iter()
                .rposition(|byte| *byte == separator[0])
                .map(|offset| &canonical[offset + 1..])
                .ok_or_else(|| format!("read {original} has no UMI separator"))?;
            PackedUmi::encode(tail).map_err(|error| format!("read {original}: {error}"))?;
            let value = tail.to_vec();
            if let Some(existing) = string_tag(&record, self.umi_tag)?
                && existing != value
                && !self.overwrite
            {
                return Err(format!("read {original} already has a conflicting UMI tag; use --overwrite to replace it").into());
            }
            record
                .data_mut()
                .insert(self.umi_tag, Value::String(value.into()));
            writer.write_record_buf(&record).map_err(io::Error::other)?;
        }
        writer.finish().map_err(io::Error::other)?;
        destination.commit()?;
        Ok(())
    }
}
