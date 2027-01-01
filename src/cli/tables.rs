use std::{cmp::Ordering, io::Write, path::PathBuf};

use clap::Args;
use kira_umi::{
    Hardware, PackedUmi,
    counting::{FeatureContext, MolecularCounts, MoleculeCounter},
    grouping::{GroupingMethod, GroupingOptions},
};

use super::{
    Result,
    io::{Destination, input, read_line},
};

pub const COUNT_HEADER: &str =
    "sample\tlibrary\tcell\tfeature\tmolecules\tobserved_reads\tretained_reads";

#[derive(Args)]
pub struct CountTab {
    /// Sorted TSV with sample, library, cell, feature, UMI, and read support.
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
    #[command(flatten)]
    grouping: GroupingArgs,
    /// Maximum distinct UMIs in any one feature context.
    #[arg(long, default_value_t = 1_000_000)]
    max_group_umis: usize,
}

#[derive(Args)]
pub struct GroupingArgs {
    #[arg(long, default_value = "directional")]
    method: GroupingMethod,
    #[arg(long, default_value_t = 1)]
    edit_distance_threshold: u8,
}

impl From<GroupingArgs> for GroupingOptions {
    fn from(args: GroupingArgs) -> Self {
        Self {
            method: args.method,
            radius: args.edit_distance_threshold,
        }
    }
}

impl CountTab {
    pub fn run(self, hardware: Hardware, qc: &mut super::qc::Metrics) -> Result<()> {
        let options = self.grouping.into();
        let mut reader = input(&self.stdin)?;
        Destination::with_text(self.stdout, |writer| {
            let mut line = String::new();
            if !read_line(&mut reader, &mut line, 65536)?
                || line.trim_end_matches(['\r', '\n'])
                    != "sample\tlibrary\tcell\tfeature\tumi\treads"
            {
                return Err(
                    "expected TSV header: sample, library, cell, feature, umi, reads".into(),
                );
            }
            writeln!(writer, "{COUNT_HEADER}")?;
            let mut current: Option<FeatureContext> = None;
            let mut counter = MoleculeCounter::new(self.max_group_umis);
            let mut row = 1u64;
            while read_line(&mut reader, &mut line, 65536)? {
                row += 1;
                let key = parse_row(&line).map_err(|error| format!("line {row}: {error}"))?;
                let [sample, library, cell, feature, umi, reads] = key;
                let new = (sample, library, cell, feature);
                if let Some(context) = &current {
                    let old = (
                        context.sample.as_str(),
                        context.library.as_str(),
                        context.cell.as_str(),
                        context.feature.as_str(),
                    );
                    match new.cmp(&old) {
                        Ordering::Less => return Err(format!("line {row}: contexts must be sorted by sample, library, cell, and feature").into()),
                        Ordering::Equal => {}
                        Ordering::Greater => {
                            emit(writer, context, &counter, hardware, options,qc)?;
                            counter.clear();
                        }
                    }
                    if new != old {
                        current = None;
                    }
                }
                current.get_or_insert_with(|| FeatureContext {
                    sample: sample.into(),
                    library: library.into(),
                    cell: cell.into(),
                    feature: feature.into(),
                });
                let umi = PackedUmi::encode(umi.as_bytes())
                    .map_err(|error| format!("line {row}: {error}"))?;
                let count = reads
                    .parse()
                    .map_err(|error| format!("line {row}: invalid read support: {error}"))?;
                counter
                    .observe(umi, count)
                    .map_err(|error| format!("line {row}: {error}"))?;
            }
            if let Some(context) = current {
                emit(writer, &context, &counter, hardware, options, qc)?;
            }
            Ok(())
        })
    }
}

fn parse_row(line: &str) -> Result<[&str; 6]> {
    let mut columns = line.trim_end_matches(['\r', '\n']).split('\t');
    let fields = std::array::from_fn(|_| columns.next().unwrap_or(""));
    let [sample, library, _, feature, umi, reads] = fields;
    if [sample, library, feature, umi, reads]
        .iter()
        .any(|field| field.is_empty())
        || columns.next().is_some()
    {
        return Err(
            "expected sample, library, cell (empty for bulk), feature, umi, and reads".into(),
        );
    }
    Ok(fields)
}

fn emit(
    writer: &mut dyn Write,
    key: &FeatureContext,
    counter: &MoleculeCounter,
    hardware: Hardware,
    options: GroupingOptions,
    qc: &mut super::qc::Metrics,
) -> Result<()> {
    let counts = match &mut qc.families {
        Some(f) => f.count(counter, hardware, options, &mut Default::default())?,
        None => counter.count(hardware, options)?,
    };
    write_counts(writer, key, counts)
}
pub(super) fn write_counts(
    writer: &mut dyn Write,
    key: &FeatureContext,
    counts: MolecularCounts,
) -> Result<()> {
    writeln!(
        writer,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}",
        key.sample,
        key.library,
        key.cell,
        key.feature,
        counts.molecules,
        counts.observed_reads,
        counts.retained_reads
    )?;
    Ok(())
}
