use std::{
    collections::HashMap,
    fs::{self, File},
    io::{self, BufWriter, Seek, Write},
    path::{Path, PathBuf},
};

use clap::Args;

use super::tables::COUNT_HEADER;

use super::{
    Result,
    io::{input, read_line},
};

#[derive(Args)]
pub struct Matrix {
    /// Sorted count-tab TSV with one row per sample/library/cell/feature.
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    /// Create this directory with plain 10x MEX files.
    #[arg(long)]
    output_dir: PathBuf,
    /// Feature modality label written to the third column of features.tsv.
    #[arg(long)]
    feature_type: String,
    /// Maximum number of distinct features held in the feature dictionary.
    #[arg(long, default_value_t = 1_000_000)]
    max_features: usize,
}

impl Matrix {
    pub fn run(self) -> Result<()> {
        if self.feature_type.trim().is_empty() || self.feature_type.chars().any(char::is_control) {
            return Err("--feature-type must contain a nonempty TSV-safe label".into());
        }
        if self.output_dir.exists() {
            return Err("matrix output directory must not already exist".into());
        }
        let parent = self
            .output_dir
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let staging = tempfile::tempdir_in(parent)?;
        let mut source = input(&self.stdin)?;
        let mut text = String::new();
        if !read_line(&mut source, &mut text, 65536)?
            || text.trim_end_matches(['\r', '\n']) != COUNT_HEADER
        {
            return Err("matrix expects the count-tab output header".into());
        }
        let mut feature_file = create(staging.path(), "features.tsv")?;
        let mut cell_file = create(staging.path(), "barcodes.tsv")?;
        let mut spool = BufWriter::new(tempfile::tempfile_in(staging.path())?);
        let mut feature_ids = HashMap::new();
        let mut cells = 0u64;
        let mut nonzeros = 0u64;
        let mut prior = [String::new(), String::new(), String::new(), String::new()];
        let mut row = 1u64;
        while read_line(&mut source, &mut text, 65536)? {
            row += 1;
            let mut parts = text.trim_end_matches(['\r', '\n']).split('\t');
            let [
                sample,
                library,
                cell,
                feature,
                molecules,
                observed,
                retained,
            ] = std::array::from_fn(|_| parts.next().unwrap_or(""));
            let key = [sample, library, cell, feature];
            if key
                .iter()
                .any(|v| v.is_empty() || v.chars().any(char::is_control))
                || parts.next().is_some()
            {
                return Err(format!("line {row}: expected a nonempty sample, library, cell, feature, and three count fields").into());
            }
            if key <= prior.each_ref().map(String::as_str) {
                return Err(
                    format!("line {row}: matrix contexts must be sorted and unique").into(),
                );
            }
            let parse = |text: &str| -> Result<u64> {
                text.parse()
                    .map_err(|error| format!("line {row}: invalid integer count: {error}").into())
            };
            let molecules = parse(molecules)?;
            if molecules > parse(retained)? || parse(retained)? > parse(observed)? {
                return Err(format!(
                    "line {row}: expected molecules <= retained reads <= observed reads"
                )
                .into());
            }
            if key[..3] != prior[..3] {
                cells = cells.checked_add(1).ok_or("matrix cell count overflow")?;
                writeln!(
                    cell_file,
                    "{}:{}:{}",
                    escape(sample),
                    escape(library),
                    escape(cell)
                )?;
            }
            for (field, value) in prior.iter_mut().zip(key) {
                field.clear();
                field.push_str(value);
            }
            let next_id = feature_ids.len() + 1;
            let feature_id = if let Some(&id) = feature_ids.get(feature) {
                id
            } else {
                if next_id > self.max_features {
                    return Err(
                        format!("matrix exceeded --max-features {}", self.max_features).into(),
                    );
                }
                feature_ids.insert(feature.to_owned(), next_id);
                writeln!(feature_file, "{feature}\t{feature}\t{}", self.feature_type)?;
                next_id
            };
            if molecules != 0 {
                nonzeros = nonzeros
                    .checked_add(1)
                    .ok_or("matrix entry count overflow")?;
                writeln!(spool, "{feature_id} {cells} {molecules}")?;
            }
        }
        feature_file.flush()?;
        cell_file.flush()?;
        drop(feature_file);
        drop(cell_file);
        let mut matrix = create(staging.path(), "matrix.mtx")?;
        writeln!(matrix, "%%MatrixMarket matrix coordinate integer general")?;
        writeln!(matrix, "{} {cells} {nonzeros}", feature_ids.len())?;
        let mut body = spool.into_inner()?;
        body.rewind()?;
        io::copy(&mut body, &mut matrix)?;
        matrix.flush()?;
        drop(matrix);
        drop(body);
        fs::rename(staging.path(), self.output_dir)?;
        Ok(())
    }
}

fn create(root: &Path, name: &str) -> io::Result<BufWriter<File>> {
    Ok(BufWriter::new(File::create(root.join(name))?))
}

// Escape the separator and non-identifier bytes, producing reversible ASCII IDs.
fn escape(value: &str) -> String {
    use std::fmt::Write;
    let mut text = String::with_capacity(value.len());
    for byte in value.bytes() {
        if byte.is_ascii_alphanumeric() || matches!(byte, b'-' | b'_' | b'.') {
            text.push(char::from(byte));
        } else {
            write!(&mut text, "%{byte:02X}").expect("writing to String cannot fail");
        }
    }
    text
}
