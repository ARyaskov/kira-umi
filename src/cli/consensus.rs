use std::{io::Write, path::PathBuf};

use clap::Args;
use kira_fastq::{FastqRecord, FastqWriter};
use kira_umi::consensus::{ConsensusOptions, ConsensusRead, SimplexConsensus, duplex};

use super::{
    Result,
    barcodes::reader,
    io::{Destination, input, read_line},
};

#[derive(Args)]
pub struct Consensus {
    /// Sorted, grouped and pre-oriented TSV: family, strand, sequence, quality.
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    /// Unaligned, plain FASTQ destination.
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[arg(long, default_value_t = 2)]
    min_reads: u64,
    #[arg(long, default_value_t = 2)]
    min_depth: u64,
    #[arg(long, default_value_t = 2)]
    min_base_quality: u8,
    #[arg(long, default_value_t = 60)]
    max_quality: u8,
    /// Drop calls with fewer than this percentage of called bases.
    #[arg(long, default_value_t = 0, value_parser = clap::value_parser!(u8).range(0..=100))]
    min_called_percent: u8,
}

impl Consensus {
    pub fn run(self, is_duplex: bool) -> Result<()> {
        let mut source = input(&self.stdin)?;
        let options = ConsensusOptions {
            min_base_quality: self.min_base_quality,
            min_reads: self.min_reads,
            min_depth: self.min_depth,
            max_quality: self.max_quality,
        };
        Destination::with_text(self.stdout, |destination| {
            let mut output = FastqWriter::from_writer(destination);
            let mut family = String::new();
            let mut forward = SimplexConsensus::new(options)?;
            let mut reverse = SimplexConsensus::new(options)?;
            let mut text = String::new();
            let mut quality = Vec::new();
            if !read_line(&mut source, &mut text, 65536)?
                || text.trim_end_matches(['\r', '\n']) != "family\tstrand\tsequence\tquality"
            {
                return Err("expected TSV header: family, strand, sequence, quality".into());
            }
            let mut row = 1u64;
            let mut layout_len = 0;
            while read_line(&mut source, &mut text, 65536)? {
                row += 1;
                let mut fields = text.trim_end_matches(['\r', '\n']).split('\t');
                let id = fields.next().unwrap_or("");
                let strand = fields.next().unwrap_or("");
                let seq = fields.next().unwrap_or("").as_bytes();
                let quals = fields.next().unwrap_or("").as_bytes();
                if fields.next().is_some()
                    || id.is_empty()
                    || !id.bytes().all(|byte| byte.is_ascii_graphic())
                {
                    return Err(format!(
                        "line {row}: expected an ASCII family ID without whitespace"
                    )
                    .into());
                }
                if id < family.as_str() {
                    return Err(format!("line {row}: family IDs must be sorted").into());
                }
                if id != family {
                    if !family.is_empty() {
                        emit(
                            &mut output,
                            &family,
                            &forward,
                            &reverse,
                            is_duplex,
                            self.min_called_percent,
                        )?;
                        forward.clear();
                        reverse.clear();
                    }
                    family.clear();
                    family.push_str(id);
                    layout_len = seq.len();
                }
                if layout_len != seq.len() {
                    return Err(format!(
                        "line {row}: family observations must share a coordinate layout"
                    )
                    .into());
                }
                let destination = match (is_duplex, strand) {
                    (_, "A") => &mut forward,
                    (true, "B") => &mut reverse,
                    _ => {
                        return Err(format!(
                            "line {row}: expected strand A for simplex or A/B for duplex"
                        )
                        .into());
                    }
                };
                if !quals.iter().all(|byte| (33..=126).contains(byte)) {
                    return Err(format!("line {row}: invalid Phred+33 quality").into());
                }
                quality.clear();
                quality.extend(quals.iter().map(|byte| byte - 33));
                destination
                    .observe(seq, &quality)
                    .map_err(|error| format!("line {row}: {error}"))?;
            }
            if !family.is_empty() {
                emit(
                    &mut output,
                    &family,
                    &forward,
                    &reverse,
                    is_duplex,
                    self.min_called_percent,
                )?;
            }
            output.flush()?;
            Ok(())
        })
    }
}

fn emit(
    output: &mut FastqWriter<&mut dyn Write>,
    family: &str,
    forward: &SimplexConsensus,
    reverse: &SimplexConsensus,
    is_duplex: bool,
    min_called_percent: u8,
) -> Result<()> {
    let Some(mut read) = forward.call() else {
        return Ok(());
    };
    if is_duplex {
        let Some(reverse_read) = reverse.call() else {
            return Ok(());
        };
        read = duplex(&read, &reverse_read)?;
    }
    let ConsensusRead {
        bases,
        mut qualities,
        ..
    } = read;
    let called = bases.iter().filter(|&&base| base != b'N').count();
    if called * 100 < bases.len() * usize::from(min_called_percent) {
        return Ok(());
    }
    for quality in &mut qualities {
        *quality += 33;
    }
    output.write_record(&FastqRecord::new(family.as_bytes(), &bases, &qualities))?;
    Ok(())
}

/// Filter unaligned consensus FASTQ by called bases and mean Phred score.
#[derive(Args)]
pub struct Filter {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[arg(long, default_value_t = 0, value_parser = clap::value_parser!(u8).range(0..=100))]
    min_called_percent: u8,
    #[arg(long, default_value_t = 0, value_parser = clap::value_parser!(u8).range(0..=93))]
    min_mean_quality: u8,
}

impl Filter {
    pub fn run(self) -> Result<()> {
        let mut input = reader(&self.stdin)?;
        Destination::with_text(self.stdout, |destination| {
            let mut output = FastqWriter::from_writer(destination);
            while let Some(record) = input.next()? {
                let length = record.len() as u64;
                if length == 0 || !record.qual().iter().all(|q| (33..=126).contains(q)) {
                    return Err(
                        "consensus FASTQ requires nonempty reads and Phred+33 qualities".into(),
                    );
                }
                let mut called = 0u64;
                for base in record.seq() {
                    match base {
                        b'A' | b'C' | b'G' | b'T' => called += 1,
                        b'N' => {}
                        _ => return Err("consensus FASTQ requires uppercase A/C/G/T/N".into()),
                    }
                }
                let total_quality: u64 = record.qual().iter().map(|&q| u64::from(q - 33)).sum();
                if called * 100 >= length * u64::from(self.min_called_percent)
                    && total_quality >= length * u64::from(self.min_mean_quality)
                {
                    output.write_record(&record)?;
                }
            }
            output.flush()?;
            Ok(())
        })
    }
}
