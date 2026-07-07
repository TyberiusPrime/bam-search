use anyhow::{Result, bail};
use bam_search::output::Format;
use bam_search::query::Query;
use bam_search::search::{SearchOptions, run};
use clap::Parser;
use std::io::BufWriter;
use std::path::PathBuf;

/// Fast parallel searcher over an indexed BAM file.
///
/// QUERY is `field:search` where field is `name`, `seq`, or a two-letter BAM
/// tag (e.g. `RG`, `BC`, `nM`). The search is a substring by default, an exact
/// match if it starts with `=`, or a regular expression if it starts with `/`.
///
/// Examples:
///   bam-search reads.bam name:HWI-ST           # QNAME contains "HWI-ST"
///   bam-search reads.bam seq:=ACGTACGT         # SEQ exactly equals ACGTACGT
///   bam-search reads.bam 'RG:/sample_[0-9]+'   # RG tag matches regex
#[derive(Parser, Debug)]
#[command(version, about, long_about = None)]
struct Cli {
    /// Indexed BAM file (a matching .bai/.csi must exist alongside it).
    bam: PathBuf,

    /// Query, e.g. `name:foo`, `seq:=ACGT`, `BC:/bar.*`.
    query: String,

    /// Output format: a preset (sam, tsv, name, json) or a `{...}` template,
    /// e.g. '{qname}\t{rname}:{pos}\t{seq}'.
    #[arg(short, long, default_value = "sam")]
    format: String,

    /// Worker threads (default: number of logical CPUs).
    #[arg(short, long)]
    threads: Option<usize>,

    /// Genomic window size per work unit, in bp. Accepts k/M/G suffixes.
    #[arg(long, default_value = "10M", value_parser = parse_size)]
    chunk_size: u32,

    /// Do not search the unmapped-reads pile at the end of the file.
    #[arg(long)]
    no_unmapped: bool,

    /// Print only the number of matches, not the records.
    #[arg(short, long)]
    count: bool,
}

fn parse_size(s: &str) -> Result<u32, String> {
    let s = s.trim();
    let (num, mult) = match s.chars().last() {
        Some('k') | Some('K') => (&s[..s.len() - 1], 1_000u64),
        Some('m') | Some('M') => (&s[..s.len() - 1], 1_000_000),
        Some('g') | Some('G') => (&s[..s.len() - 1], 1_000_000_000),
        _ => (s, 1),
    };
    let base: u64 = num.trim().parse().map_err(|_| format!("invalid size {s:?}"))?;
    let bp = base * mult;
    if bp == 0 || bp >= i32::MAX as u64 {
        return Err(format!("chunk size {s:?} out of range (1..{})", i32::MAX));
    }
    Ok(bp as u32)
}

fn main() -> Result<()> {
    let cli = Cli::parse();

    let query = Query::parse(&cli.query)?;
    let format = Format::parse(&cli.format)?;

    if !cli.bam.exists() {
        bail!("BAM file {} does not exist", cli.bam.display());
    }

    let threads = match cli.threads {
        Some(0) => bail!("--threads must be >= 1"),
        Some(t) => t,
        None => std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
    };

    let opts = SearchOptions {
        threads,
        chunk_size: cli.chunk_size,
        include_unmapped: !cli.no_unmapped,
        count_only: cli.count,
    };

    let sink = BufWriter::with_capacity(1 << 20, std::io::stdout());
    let matches = run(&cli.bam, &query, &format, &opts, sink)?;

    if cli.count {
        println!("{matches}");
    } else {
        eprintln!("{matches} matches");
    }
    Ok(())
}
