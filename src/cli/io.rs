use std::{
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    path::{Path, PathBuf},
};

use tempfile::TempPath;

pub fn input(path: &Path) -> io::Result<Box<dyn BufRead + Send>> {
    match path.to_str() {
        Some("-") => Ok(Box::new(BufReader::new(io::stdin()))),
        _ => Ok(Box::new(BufReader::new(File::open(path)?))),
    }
}

pub struct Destination {
    path: PathBuf,
    temporary: Option<TempPath>,
}

impl Destination {
    pub fn new(path: PathBuf, preserve_extension: bool) -> io::Result<Self> {
        let temporary = if path == Path::new("-") {
            None
        } else {
            let parent = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            let mut builder = tempfile::Builder::new();
            builder.prefix(".kira-umi-");
            let suffix = if preserve_extension {
                path.extension()
                    .map_or(String::new(), |ext| format!(".{}", ext.to_string_lossy()))
            } else {
                String::new()
            };
            Some(
                builder
                    .suffix(&suffix)
                    .tempfile_in(parent)?
                    .into_temp_path(),
            )
        };
        Ok(Self { path, temporary })
    }

    pub fn temporary(&self) -> Option<&Path> {
        self.temporary.as_deref()
    }

    pub fn writer(&self) -> io::Result<Box<dyn Write + Send>> {
        Ok(match &self.temporary {
            Some(path) => Box::new(BufWriter::new(File::create(path)?)),
            None => Box::new(BufWriter::new(io::stdout())),
        })
    }

    pub fn commit(self) -> io::Result<()> {
        if let Some(path) = self.temporary {
            path.persist(self.path).map_err(|error| error.error)?;
        }
        Ok(())
    }

    pub fn with_text(
        path: PathBuf,
        callback: impl FnOnce(&mut dyn Write) -> super::Result<()>,
    ) -> super::Result<()> {
        let destination = Self::new(path, false)?;
        let mut writer = destination.writer()?;
        callback(&mut writer)?;
        writer.flush()?;
        drop(writer);
        destination.commit()?;
        Ok(())
    }
}

pub fn distinct_outputs(first: &Path, second: &Path) -> io::Result<()> {
    fn destination_key(path: &Path) -> io::Result<PathBuf> {
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        let name = path
            .file_name()
            .ok_or_else(|| io::Error::other("expected a file path"))?;
        Ok(parent.canonicalize()?.join(name))
    }
    fn aliases(a: &Path, b: &Path) -> io::Result<bool> {
        let a = destination_key(a)?;
        let b = destination_key(b)?;
        if a == b {
            return Ok(true);
        }
        match (a.try_exists()?, b.try_exists()?) {
            (true, true) => Ok(a.canonicalize()? == b.canonicalize()?),
            (false, false) if a.parent() == b.parent() => {
                // Ask the destination filesystem how it treats case and Unicode
                // spelling, even when neither output has been created yet.
                let probe = tempfile::tempdir_in(a.parent().unwrap())?;
                File::create_new(probe.path().join(a.file_name().unwrap()))?;
                probe.path().join(b.file_name().unwrap()).try_exists()
            }
            _ => Ok(false),
        }
    }
    if first == second
        || (first != Path::new("-") && second != Path::new("-") && aliases(first, second)?)
    {
        return Err(io::Error::other(
            "paired outputs must have distinct destinations",
        ));
    }
    Ok(())
}

/// Prevent arbitrarily long text records from allocating before validation.
pub fn read_line(input: &mut dyn BufRead, line: &mut String, limit: u64) -> io::Result<bool> {
    use std::io::Read;
    line.clear();
    let count = input.take(limit + 1).read_line(line)?;
    if count as u64 > limit {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("text row exceeds {limit} bytes"),
        ));
    }
    Ok(count != 0)
}
