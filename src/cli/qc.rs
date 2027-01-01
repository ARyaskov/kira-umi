//! Opt-in stage reports. Never pool the same observations across pipeline stages.
use super::{
    Result,
    io::{Destination, distinct_outputs},
    mapping::FilterStats,
};
use clap::{ArgMatches, Args};
use kira_umi::{barcode::Correction, grouping::UmiCount};
use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    fs::File,
    io::{BufReader, Write},
    path::{Path, PathBuf},
};

const SCHEMA: &str = "1.0";
const VERSION: &str = env!("CARGO_PKG_VERSION");
const STAGES: &[&str] = &[
    "extract",
    "correct",
    "count",
    "count-tab",
    "group",
    "markdup",
    "dedup",
    "duplex-group",
];

fn fraction(n: u128, d: u128) -> Option<f64> {
    (d != 0).then(|| n as f64 / d as f64)
}

#[derive(Default)]
pub(super) struct Families {
    pub before: u128,
    pub observed: u128,
    retained: u128,
    histogram: BTreeMap<u64, u128>,
    duplex: u128,
}
impl Families {
    pub fn count(
        &mut self,
        counter: &kira_umi::counting::MoleculeCounter,
        hardware: kira_umi::Hardware,
        options: kira_umi::grouping::GroupingOptions,
        scratch: &mut kira_umi::grouping::GroupingScratch,
    ) -> Result<kira_umi::counting::MolecularCounts> {
        let result = counter.count_with_sizes(hardware, options, scratch, |size| self.add(size))?;
        self.observed += result.observed_reads as u128;
        self.before += counter.distinct_umis() as u128;
        Ok(result)
    }
    pub fn add(&mut self, size: u64) {
        self.retained += u128::from(size);
        *self.histogram.entry(size).or_default() += 1;
    }
    pub fn strand_family(&mut self, size: u64, both: bool) {
        self.add(size);
        self.duplex += u128::from(both);
    }
    pub fn visit(&mut self, nodes: &[UmiCount], members: &[usize]) {
        self.add(members.iter().map(|&i| nodes[i].count).sum());
    }
    pub fn merge(&mut self, other: Self) {
        self.before += other.before;
        self.observed += other.observed;
        self.retained += other.retained;
        self.duplex += other.duplex;
        for (size, n) in other.histogram {
            *self.histogram.entry(size).or_default() += n;
        }
    }
    fn render(&self, strands: bool) -> Value {
        // Totals may exceed u64 across valid, independently aggregated TSV rows.

        let total = self.histogram.values().sum::<u128>();
        let singletons = self.histogram.get(&1).copied().unwrap_or(0);
        json!({
            "unique_umis_before":self.before,"unique_umis_after":total,
            "observed_support":self.observed,"retained_support":self.retained,
            "size_histogram":self.histogram,"singletons":singletons,
            "singleton_fraction":fraction(singletons,total),
            "saturation":fraction(self.retained-total,self.retained),
            "strands":strands.then(||json!({
                "simplex":total-self.duplex,"duplex":self.duplex,
                "simplex_fraction":fraction(total-self.duplex,total),
                "duplex_fraction":fraction(self.duplex,total)
            }))
        })
    }
}

#[derive(Default)]
pub(super) struct Barcodes {
    pub extracted: u64,
    pub low_quality: u64,
    pub pattern_miss: u64,
    exact: u64,
    corrected: u64,
    ambiguous: u64,
    unmatched: u64,
}
impl Barcodes {
    pub fn correction(&mut self, status: Correction) {
        match status {
            Correction::Exact(_) => self.exact += 1,
            Correction::Corrected { .. } => self.corrected += 1,
            Correction::Ambiguous(_) => self.ambiguous += 1,
            Correction::Unmatched(_) => self.unmatched += 1,
        }
    }
    fn render(&self, extract: bool, correct: bool) -> Value {
        let total = self.extracted + self.pattern_miss + self.low_quality;
        let rejected = self.low_quality + self.pattern_miss + self.unmatched;
        let ratio = |v| fraction(u128::from(v), u128::from(total));
        json!({"observations":total,"extracted":extract.then_some(self.extracted),
            "extracted_fraction":extract.then(||ratio(self.extracted)),
            "exact":correct.then_some(self.exact),"corrected":correct.then_some(self.corrected),
            "corrected_fraction":correct.then(||ratio(self.corrected)),
            "ambiguous":correct.then_some(self.ambiguous),"ambiguous_fraction":correct.then(||ratio(self.ambiguous)),
            "rejected":rejected,"rejected_fraction":ratio(rejected)})
    }
}

#[derive(Default)]
pub(super) struct Metrics {
    pub barcodes: Barcodes,
    pub families: Option<Families>,
    pub filters: FilterStats,
    pub reads: u64,
    pub fragments: u64,
    pub xf_excluded: u64,
}
pub(super) struct Report {
    output: Destination,
    stage: String,
    sample: Option<String>,
    parameters: Value,
}
impl Report {
    pub fn prepare(
        matches: &ArgMatches,
        path: Option<PathBuf>,
        sample: Option<String>,
    ) -> Result<Option<Self>> {
        let Some(path) = path else {
            return Ok(None);
        };
        let (stage, args) = matches.subcommand().ok_or("missing QC command")?;
        if !STAGES.contains(&stage) {
            return Err(format!("--qc-json is unsupported for {stage}").into());
        }
        if path == Path::new("-") || path.is_dir() {
            return Err("--qc-json requires a file path".into());
        }
        if sample.as_deref().is_some_and(|s| s.trim().is_empty()) {
            return Err("empty QC sample name".into());
        }
        let mut params = BTreeMap::new();
        for id in args.ids() {
            let name = id.as_str();
            if name == "qc_json" || name == "qc_sample" || name.starts_with(char::is_uppercase) {
                continue;
            }
            let Some(raw) = args.get_raw(name).and_then(|mut v| v.next()) else {
                continue;
            };
            if matches!(
                name,
                "stdin"
                    | "stdout"
                    | "reference"
                    | "read2_in"
                    | "read2_out"
                    | "index1_in"
                    | "index2_in"
                    | "matrix_dir"
                    | "umi_audit"
                    | "annotation"
                    | "feature_map"
                    | "whitelist"
            ) {
                distinct_outputs(&path, Path::new(raw))
                    .map_err(|_| format!("QC output must be distinct from {name}"))?;
            }
            if name == "reference" {
                for suffix in [".fai", ".gzi"] {
                    let mut index = raw.to_owned();
                    index.push(suffix);
                    distinct_outputs(&path, Path::new(&index))
                        .map_err(|_| "QC output conflicts with a reference index")?;
                }
            }
            params.insert(name, raw.to_string_lossy());
        }
        if stage == "count" {
            let gex = params
                .get("count_profile")
                .is_some_and(|v| v == "cellranger");
            let corrected =
                params
                    .entry("umi_tag")
                    .or_insert(if gex { "UB".into() } else { "RX".into() })
                    == "UB";
            let default_method = match (gex, corrected) {
                (_, true) => "unique",
                (true, false) => "one-step-abundance",
                _ => "directional",
            };
            params.entry("method").or_insert(default_method.into());
            params
                .entry("edit_distance_threshold")
                .or_insert(if corrected { "0".into() } else { "1".into() });
        }
        if stage == "duplex-group" {
            params.insert("method", "fgbio-adjacency".into());
        }
        if ["method", "correction_method"].iter().any(|key| {
            params
                .get(key)
                .is_some_and(|v| matches!(v.as_ref(), "bayesian" | "cellranger"))
        }) {
            params.entry("min_posterior").or_insert("0.975".into());
        }
        Ok(Some(Self {
            output: Destination::new(path, false)?,
            stage: stage.into(),
            sample,
            parameters: serde_json::to_value(params)?,
        }))
    }
    pub fn finish(self, metrics: Metrics) -> Result<()> {
        let stage = self.stage.as_str();
        let paired = stage == "duplex-group" || self.parameters["paired"] == "true";
        let barcodes = matches!(stage, "extract" | "correct");
        let mut excluded = metrics.filters.exclusions();
        let (reads, fragments, unit) = match stage {
            "correct" | "extract" => {
                excluded = json!({"low_quality":metrics.barcodes.low_quality,"pattern_miss":metrics.barcodes.pattern_miss,"not_in_whitelist":metrics.barcodes.unmatched});
                if stage == "extract" {
                    (Some(metrics.reads), Some(metrics.fragments), "fragments")
                } else {
                    (None, None, "barcodes")
                }
            }
            "count-tab" => (None, None, "input_support"),
            _ => {
                let reads = metrics.filters.primary;
                (
                    Some(reads),
                    Some(if paired { reads / 2 } else { reads }),
                    "fragments",
                )
            }
        };
        let families = metrics
            .families
            .as_ref()
            .map(|f| f.render(stage == "duplex-group"));
        if let Some(f) = &metrics.families {
            excluded["family_filter_support"] = json!(f.observed - f.retained);
            excluded["xf"] = json!(metrics.xf_excluded);
            excluded["ambiguous_feature"] =
                json!(metrics.filters.ambiguous_feature - metrics.xf_excluded);
        }
        let report = json!({
            "tool":"kira-umi","version":VERSION,"schema_version":SCHEMA,
            "sample_name":self.sample,"stage":stage,
            "provenance":{"input":self.parameters["stdin"],"parameters":self.parameters},
            "input_reads":reads,"input_fragments":fragments,"support_unit":unit,
            "barcodes":barcodes.then(||metrics.barcodes.render(stage=="extract",self.parameters.get("whitelist").is_some())),
            "families":families,"exclusions":excluded
        });
        let mut writer = self.output.writer()?;
        write_json(&mut writer, &report)?;
        writer.flush()?;
        drop(writer);
        self.output.commit()?;
        Ok(())
    }
}

fn write_json(w: &mut dyn Write, value: &Value) -> Result<()> {
    serde_json::to_writer_pretty(&mut *w, value)?;
    writeln!(w)?;
    Ok(())
}

#[derive(Args)]
pub struct Bundle {
    /// One report per molecular stage, all from the same sample.
    #[arg(required = true)]
    reports: Vec<PathBuf>,
    /// Companion kira-qc JSON. Repeat for paired inputs.
    #[arg(long)]
    fastq_qc: Vec<PathBuf>,
    #[arg(long, default_value = "-")]
    stdout: PathBuf,
}
fn load(path: &Path, output: &Path, tool: &str) -> Result<Value> {
    distinct_outputs(path, output)?;
    let data: Value = serde_json::from_reader(BufReader::new(File::open(path)?))?;
    if data["tool"] != tool || data["schema_version"] != SCHEMA || !data["version"].is_string() {
        return Err(format!("expected {tool} schema {SCHEMA} at {}", path.display()).into());
    }
    Ok(data)
}
impl Bundle {
    pub fn run(self) -> Result<()> {
        let mut stages = BTreeMap::new();
        let mut sample = None;
        for path in &self.reports {
            let data = load(path, &self.stdout, "kira-umi")?;
            let label = data["sample_name"]
                .as_str()
                .filter(|s| !s.is_empty())
                .ok_or("bundle requires --qc-sample on each report")?;
            if sample.as_deref().is_some_and(|s| s != label) {
                return Err("QC sample mismatch".into());
            }
            sample = Some(label.to_owned());
            let stage = data["stage"]
                .as_str()
                .filter(|s| STAGES.contains(s))
                .ok_or("unknown QC stage")?
                .to_owned();
            let field = if matches!(stage.as_str(), "extract" | "correct") {
                "barcodes"
            } else {
                "families"
            };
            if !data[field].is_object() || !data["provenance"]["parameters"].is_object() {
                return Err("incomplete QC report".into());
            }
            if stages.insert(stage, data).is_some() {
                return Err("duplicate QC stage".into());
            }
        }
        let mut fastq = Vec::new();
        for path in &self.fastq_qc {
            let data = load(path, &self.stdout, "kira-qc")?;
            let label = data["sample_name"]
                .as_str()
                .ok_or("missing kira-qc sample")?;
            let sample = sample.as_deref().unwrap();
            if label != sample
                && label
                    .strip_prefix(sample)
                    .is_none_or(|suffix| !matches!(suffix, "_R1" | "_R2"))
            {
                return Err("kira-qc sample mismatch".into());
            }
            if !data["basic_statistics"]["total_sequences"].is_u64() {
                return Err("missing kira-qc sequence count".into());
            }
            if fastq
                .iter()
                .any(|item: &Value| item["sample_name"] == label)
            {
                return Err("duplicate kira-qc sample or mate".into());
            }
            fastq.push(data);
        }
        if fastq.len() > 1
            && fastq
                .iter()
                .any(|item| item["sample_name"].as_str() == sample.as_deref())
        {
            return Err("cannot mix single and paired kira-qc inputs".into());
        }
        let data = json!({
            "tool":"kira-umi", "version":VERSION, "schema_version":SCHEMA,
            "sample_name":sample, "stages":stages, "fastq_qc":fastq
        });
        Destination::with_text(self.stdout, |writer| write_json(writer, &data))
    }
}
