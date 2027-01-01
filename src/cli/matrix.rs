use std::{
    collections::HashMap,
    fs::{self, File},
    io::{self, BufWriter, Seek, Write},
    path::{Path, PathBuf},
};

use clap::Args;
use flate2::{Compression, write::GzEncoder};
use tempfile::TempDir;

use super::{
    Result,
    io::{input, read_line},
    tables::COUNT_HEADER,
};

#[derive(Args)]
pub struct Matrix {
    #[arg(long, default_value = "-")]
    stdin: PathBuf,
    /// Create a new feature-by-cell MEX directory.
    #[arg(long)]
    output_dir: PathBuf,
    #[command(flatten)]
    options: MexOptions,
}

#[derive(Args)]
pub(super) struct MexOptions {
    /// Use this modality and use feature IDs as names without a dictionary.
    #[arg(long, conflicts_with = "feature_map")]
    feature_type: Option<String>,
    /// Headerless ID, name and feature type TSV in desired row order.
    #[arg(long)]
    pub(super) feature_map: Option<PathBuf>,
    /// Compress MEX and cell metadata with gzip.
    #[arg(long)]
    gzip: bool,
    #[arg(long, default_value_t = 1_000_000)]
    max_features: usize,
}

impl Matrix {
    pub fn run(self) -> Result<()> {
        let mut source = input(&self.stdin)?;
        let mut text = String::new();
        if !read_line(&mut source, &mut text, 65536)?
            || text.trim_end_matches(['\r', '\n']) != COUNT_HEADER
        {
            return Err("matrix expects the count-tab output header".into());
        }
        let mut writer = MexWriter::new(self.output_dir, self.options)?;
        let mut row = 1u64;
        while read_line(&mut source, &mut text, 65536)? {
            row += 1;
            let mut parts = text.trim_end_matches(['\r', '\n']).split('\t');
            let key = std::array::from_fn(|_| parts.next().unwrap_or(""));
            let mut count = || -> Result<u64> {
                Ok(parts
                    .next()
                    .ok_or_else(|| format!("line {row}: missing count"))?
                    .parse()
                    .map_err(|e| format!("line {row}: invalid integer count: {e}"))?)
            };
            let (molecules, observed, retained) = (count()?, count()?, count()?);
            if parts.next().is_some() || molecules > retained || retained > observed {
                return Err(format!("line {row}: expected molecules <= retained reads <= observed reads and seven fields").into());
            }
            writer
                .push(key, molecules)
                .map_err(|e| format!("line {row}: {e}"))?;
        }
        writer.finish()
    }
}

impl MexOptions {
    pub(super) fn customized(&self) -> bool {
        self.gzip
            || self.feature_map.is_some()
            || self.feature_type.is_some()
            || self.max_features != 1_000_000
    }
}

enum Output {
    Plain(BufWriter<File>),
    Gzip(Box<GzEncoder<BufWriter<File>>>),
}

impl Output {
    fn create(root: &Path, name: &str, gzip: bool) -> io::Result<Self> {
        let path = root.join(if gzip {
            format!("{name}.gz")
        } else {
            name.to_owned()
        });
        let file = BufWriter::new(File::create(path)?);
        Ok(if gzip {
            Self::Gzip(Box::new(GzEncoder::new(file, Compression::fast())))
        } else {
            Self::Plain(file)
        })
    }
    fn writer(&mut self) -> &mut dyn Write {
        match self {
            Self::Plain(w) => w,
            Self::Gzip(w) => w,
        }
    }
    fn finish(self) -> io::Result<()> {
        match self {
            Self::Plain(mut w) => w.flush(),
            Self::Gzip(w) => w.finish()?.flush(),
        }
    }
}

pub(super) struct MexWriter {
    destination: PathBuf,
    options: MexOptions,
    feature_ids: HashMap<String, usize>,
    prior: [String; 4],
    cells: u64,
    nonzeros: u64,
    features: Output,
    barcodes: Output,
    metadata: Output,
    spool: BufWriter<File>,
    staging: TempDir,
}

fn valid(value: &str) -> bool {
    !value.is_empty() && value.trim() == value && !value.chars().any(char::is_control)
}

impl MexWriter {
    pub fn new(destination: PathBuf, options: MexOptions) -> Result<Self> {
        if destination.exists() {
            return Err("matrix output directory must not already exist".into());
        }
        if options.feature_map.is_none() && !options.feature_type.as_deref().is_some_and(valid) {
            return Err("provide --feature-map or a nonempty TSV-safe --feature-type".into());
        }
        let parent = destination
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let staging = tempfile::tempdir_in(parent)?;
        let create = |name| Output::create(staging.path(), name, options.gzip);
        let mut metadata = create("cell_metadata.tsv")?;
        writeln!(metadata.writer(), "barcode\tsample\tlibrary\tcell")?;
        let mut writer = Self {
            destination,
            feature_ids: HashMap::new(),
            prior: Default::default(),
            cells: 0,
            nonzeros: 0,
            features: create("features.tsv")?,
            barcodes: create("barcodes.tsv")?,
            metadata,
            spool: BufWriter::new(tempfile::tempfile_in(staging.path())?),
            options,
            staging,
        };
        if let Some(path) = &writer.options.feature_map {
            if path == Path::new("-") {
                return Err("--feature-map requires a file".into());
            }
            let mut source = input(path)?;
            let mut line = String::new();
            while read_line(&mut source, &mut line, 65536)? {
                let mut fields = line.trim_end_matches(['\r', '\n']).split('\t');
                let [id, name, kind] = std::array::from_fn(|_| fields.next().unwrap_or(""));
                if fields.next().is_some() || ![id, name, kind].into_iter().all(valid) {
                    return Err("expected three nonempty columns per feature map row".into());
                }
                writer.add_feature(id, name, kind)?;
            }
            if writer.feature_ids.is_empty() {
                return Err("empty feature map".into());
            }
        }
        Ok(writer)
    }
    fn add_feature(&mut self, id: &str, name: &str, kind: &str) -> Result<usize> {
        let number = self.feature_ids.len() + 1;
        if number > self.options.max_features {
            return Err(format!(
                "matrix exceeded --max-features {}",
                self.options.max_features
            )
            .into());
        }
        if self.feature_ids.insert(id.into(), number).is_some() {
            return Err(format!("duplicate feature ID {id}").into());
        }
        writeln!(self.features.writer(), "{id}\t{name}\t{kind}")?;
        Ok(number)
    }
    pub fn push(&mut self, key: [&str; 4], molecules: u64) -> Result<()> {
        if !key.into_iter().all(valid) {
            return Err("expected nonempty TSV-safe sample, library, cell and feature".into());
        }
        if key <= self.prior.each_ref().map(String::as_str) {
            return Err("matrix contexts must be sorted and unique".into());
        }
        let [sample, library, cell, feature] = key;
        let id = match self.feature_ids.get(feature) {
            Some(&id) => id,
            None => {
                let kind = self
                    .options
                    .feature_type
                    .clone()
                    .ok_or_else(|| format!("feature {feature} missing from map"))?;
                self.add_feature(feature, feature, &kind)?
            }
        };
        if key[..3] != self.prior[..3] {
            self.cells = self
                .cells
                .checked_add(1)
                .ok_or("matrix cell count overflow")?;
            let barcode = format!("{}:{}:{}", escape(sample), escape(library), escape(cell));
            writeln!(self.barcodes.writer(), "{barcode}")?;
            writeln!(
                self.metadata.writer(),
                "{barcode}\t{sample}\t{library}\t{cell}"
            )?;
        }
        for (field, value) in self.prior.iter_mut().zip(key) {
            field.clear();
            field.push_str(value);
        }
        if molecules != 0 {
            self.nonzeros = self
                .nonzeros
                .checked_add(1)
                .ok_or("matrix entry count overflow")?;
            writeln!(self.spool, "{id} {} {molecules}", self.cells)?;
        }
        Ok(())
    }
    pub fn finish(self) -> Result<()> {
        self.features.finish()?;
        self.barcodes.finish()?;
        self.metadata.finish()?;
        let mut matrix = Output::create(self.staging.path(), "matrix.mtx", self.options.gzip)?;
        writeln!(
            matrix.writer(),
            "%%MatrixMarket matrix coordinate integer general"
        )?;
        writeln!(
            matrix.writer(),
            "{} {} {}",
            self.feature_ids.len(),
            self.cells,
            self.nonzeros
        )?;
        let mut body = self.spool.into_inner()?;
        body.rewind()?;
        io::copy(&mut body, matrix.writer())?;
        matrix.finish()?;
        drop(body);
        fs::rename(self.staging.path(), self.destination)?;
        Ok(())
    }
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
