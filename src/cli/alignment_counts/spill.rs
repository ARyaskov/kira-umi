//! Sorted temporary runs. A row carries total support in one input batch.
//! Never correct a UMI until all runs for its biological context meet.
use super::{Count, Result};
use kira_umi::{
    PackedUmi,
    counting::{FeatureContext, MoleculeCounter},
};
use std::{
    cmp::Reverse,
    collections::{BTreeMap, BinaryHeap, HashSet},
    fs::File,
    io::{BufRead, BufReader, BufWriter, Write},
    path::PathBuf,
    sync::Arc,
};
use tempfile::TempPath;

const FAN_IN: usize = 16;
type Key = [Arc<str>; 4];
type Row = (FeatureContext, PackedUmi, u64);
pub(super) struct Store {
    symbols: HashSet<Arc<str>>,
    contexts: BTreeMap<Key, MoleculeCounter>,
    entries: usize,
    bytes: usize,
    limit: Option<usize>,
    dir: Option<PathBuf>,
    levels: Vec<Vec<TempPath>>,
    cap: usize,
    max_contexts: usize,
    max_entries: usize,
}
fn expand(key: Key) -> FeatureContext {
    let [sample, library, cell, feature] = key.map(|s| s.to_string());
    FeatureContext {
        sample,
        library,
        cell,
        feature,
    }
}
impl Store {
    pub fn new(args: &Count) -> Result<Self> {
        if args.max_contexts == 0
            || args.max_entries == 0
            || args.memory_budget == Some(0)
            || args.threads == 0
        {
            return Err("count limits and thread count must be positive".into());
        }
        Ok(Self {
            symbols: HashSet::new(),
            contexts: BTreeMap::new(),
            entries: 0,
            bytes: 0,
            limit: args.memory_budget,
            dir: args.temp_dir.clone(),
            levels: vec![],
            cap: args.max_group_umis,
            max_contexts: args.max_contexts,
            max_entries: args.max_entries,
        })
    }
    fn key(&mut self, ctx: &FeatureContext) -> Key {
        [&ctx.sample, &ctx.library, &ctx.cell, &ctx.feature].map(|s| {
            if let Some(symbol) = self.symbols.get(s.as_str()) {
                return symbol.clone();
            }
            let symbol = Arc::<str>::from(s.as_str());
            self.symbols.insert(symbol.clone());
            symbol
        })
    }
    pub fn observe(&mut self, ctx: FeatureContext, umi: PackedUmi) -> Result<()> {
        let mut key = self.key(&ctx);
        let new = match self.contexts.get_mut(&key) {
            Some(counter) if counter.contains(umi) => return Ok(counter.observe(umi, 1)?),
            Some(_) => false,
            None => true,
        };
        let overhead = 256 + key.iter().map(|s| s.len()).sum::<usize>();
        let mut cost = 96 + if new { overhead } else { 0 };
        let capped = new && self.contexts.len() >= self.max_contexts;
        if let Some(limit) = self.limit {
            if capped || self.entries >= self.max_entries || cost + self.bytes > limit {
                self.flush()?;
                key = self.key(&ctx);
                cost = 96 + overhead;
                if cost > limit {
                    return Err("one count entry exceeds --memory-budget".into());
                }
            }
        } else if capped {
            return Err(format!("count reached --max-contexts {}", self.max_contexts).into());
        } else if self.entries >= self.max_entries {
            return Err(format!("count reached --max-entries {}", self.max_entries).into());
        }
        self.bytes += cost;
        self.entries += 1;
        self.contexts
            .entry(key)
            .or_insert_with(|| MoleculeCounter::new(self.cap))
            .observe(umi, 1)?;
        Ok(())
    }
    fn file(&self) -> Result<(BufWriter<File>, TempPath)> {
        let file = match &self.dir {
            Some(dir) => tempfile::NamedTempFile::new_in(dir)?,
            None => tempfile::NamedTempFile::new()?,
        };
        let (file, path) = file.into_parts();
        Ok((BufWriter::new(file), path))
    }
    fn compact(&self, runs: Vec<TempPath>) -> Result<TempPath> {
        let (mut out, path) = self.file()?;
        merge(runs, |(key, umi, n)| write_row(&mut out, &key, umi, n))?;
        out.flush()?;
        Ok(path)
    }
    fn flush(&mut self) -> Result<()> {
        if self.contexts.is_empty() {
            return Ok(());
        }
        let (mut out, mut path) = self.file()?;
        for (key, counter) in std::mem::take(&mut self.contexts) {
            let ctx = expand(key);
            for (umi, n) in counter.into_support() {
                write_row(&mut out, &ctx, umi, n)?;
            }
        }
        out.flush()?;
        drop(out);
        self.entries = 0;
        self.bytes = 0;
        self.symbols.clear();
        // Compact equal levels only, so each row is copied logarithmically.
        for level in 0.. {
            if self.levels.len() == level {
                self.levels.push(vec![]);
            }
            self.levels[level].push(path);
            if self.levels[level].len() < FAN_IN {
                break;
            }
            let runs = std::mem::take(&mut self.levels[level]);
            path = self.compact(runs)?;
        }
        Ok(())
    }
    pub fn drain(
        mut self,
        mut emit: impl FnMut(FeatureContext, MoleculeCounter, usize) -> Result<()>,
    ) -> Result<()> {
        if self.levels.is_empty() {
            for (key, counter) in self.contexts {
                let size = counter.distinct_umis();
                emit(expand(key), counter, size)?;
            }
            return Ok(());
        }
        self.flush()?;
        let mut runs = std::mem::take(&mut self.levels)
            .into_iter()
            .flatten()
            .collect::<Vec<_>>();
        while runs.len() > FAN_IN {
            let group = runs.split_off(runs.len() - FAN_IN);
            runs.insert(0, self.compact(group)?);
        }
        let mut pending: Option<(FeatureContext, MoleculeCounter)> = None;
        merge(runs, |(key, umi, n)| {
            if pending.as_ref().is_some_and(|(ctx, _)| *ctx != key) {
                let (ctx, counter) = pending.take().unwrap();
                let size = counter.distinct_umis();
                emit(ctx, counter, size)?;
            }
            let (_, counter) = pending.get_or_insert_with(|| (key, MoleculeCounter::new(self.cap)));
            counter.observe(umi, n)?;
            if self.limit.is_some_and(|b| counter.distinct_umis() > b / 96) {
                return Err("one count group exceeds --memory-budget".into());
            }
            Ok(())
        })?;
        if let Some((ctx, counter)) = pending {
            let size = counter.distinct_umis();
            emit(ctx, counter, size)?;
        }
        Ok(())
    }
}
fn write_row(out: &mut impl Write, key: &FeatureContext, umi: PackedUmi, n: u64) -> Result<()> {
    writeln!(
        out,
        "{}\t{}\t{}\t{}\t{umi}\t{n}",
        key.sample, key.library, key.cell, key.feature
    )?;
    Ok(())
}
fn next(reader: &mut BufReader<File>, line: &mut String) -> Result<Option<Row>> {
    line.clear();
    if reader.read_line(line)? == 0 {
        return Ok(None);
    }
    let mut fields = line
        .strip_suffix('\n')
        .ok_or("truncated count run")?
        .split('\t');
    let mut field = || fields.next().ok_or("invalid count run");
    let ctx = FeatureContext {
        sample: field()?.into(),
        library: field()?.into(),
        cell: field()?.into(),
        feature: field()?.into(),
    };
    let umi = PackedUmi::encode(field()?.as_bytes())?;
    let count = field()?.parse()?;
    if fields.next().is_some() {
        return Err("unexpected field in count run".into());
    }
    Ok(Some((ctx, umi, count)))
}
fn merge(runs: Vec<TempPath>, mut emit: impl FnMut(Row) -> Result<()>) -> Result<()> {
    let mut readers = Vec::new();
    let mut heap = BinaryHeap::new();
    let mut line = String::new();
    for (i, path) in runs.iter().enumerate() {
        let mut reader = BufReader::new(File::open(path)?);
        if let Some((ctx, umi, n)) = next(&mut reader, &mut line)? {
            heap.push(Reverse((ctx, i, umi, n)));
        }
        readers.push(reader);
    }
    while let Some(Reverse((ctx, i, umi, n))) = heap.pop() {
        emit((ctx, umi, n))?;
        if let Some((ctx, umi, n)) = next(&mut readers[i], &mut line)? {
            heap.push(Reverse((ctx, i, umi, n)));
        }
    }
    Ok(())
}
