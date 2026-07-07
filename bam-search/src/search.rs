//! Parallel search driver: split the genome into index-aligned chunks and
//! distribute them across worker threads, each with its own BAM reader.

use crate::chunked_genome::{ChunkedGenome, Chunk};
use crate::output::{Format, RefNames};
use crate::query::Query;
use anyhow::{Context, Result};
use rust_htslib::bam::{self, FetchDefinition, Read};
use std::io::Write;
use std::path::Path;
use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};

pub struct SearchOptions {
    pub threads: usize,
    pub chunk_size: u32,
    pub include_unmapped: bool,
    /// Count matches without emitting them.
    pub count_only: bool,
}

/// Run the search, writing matches to `out`. Returns the number of matches.
pub fn run(
    path: &Path,
    query: &Query,
    format: &Format,
    opts: &SearchOptions,
    out: impl Write + Send,
) -> Result<u64> {
    // Build the chunk list from a throwaway reader.
    let bam = bam::IndexedReader::from_path(path)
        .with_context(|| format!("opening BAM {}", path.display()))?;
    let refs = RefNames::from_header(bam.header());
    let cg = ChunkedGenome::new_without_tree(bam, opts.chunk_size)?;
    let chunks: Vec<Chunk> = cg.iter().collect();

    let mut out = out;
    let ctx = Ctx {
        path,
        query,
        format,
        refs: &refs,
        opts,
        chunks: &chunks,
        cursor: AtomicUsize::new(0),
        unmapped_taken: AtomicUsize::new(0),
        total: AtomicU64::new(0),
        sink: Mutex::new(&mut out),
    };

    let n_threads = opts.threads.max(1).min(chunks.len().max(1) + 1);

    std::thread::scope(|scope| -> Result<()> {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            handles.push(scope.spawn(|| worker(&ctx)));
        }
        for h in handles {
            h.join().map_err(|_| anyhow::anyhow!("worker thread panicked"))??;
        }
        Ok(())
    })?;

    let total = ctx.total.load(Ordering::Relaxed);
    out.flush()?;
    Ok(total)
}

/// Shared, read-mostly state handed to every worker thread.
struct Ctx<'a, W: Write> {
    path: &'a Path,
    query: &'a Query,
    format: &'a Format,
    refs: &'a RefNames,
    opts: &'a SearchOptions,
    chunks: &'a [Chunk],
    cursor: AtomicUsize,
    unmapped_taken: AtomicUsize,
    total: AtomicU64,
    sink: Mutex<W>,
}

fn worker<W: Write>(ctx: &Ctx<W>) -> Result<()> {
    let mut reader = bam::IndexedReader::from_path(ctx.path)
        .with_context(|| format!("opening BAM {}", ctx.path.display()))?;
    let mut record = bam::Record::new();
    let mut scratch: Vec<u8> = Vec::new();
    let mut outbuf: Vec<u8> = Vec::new();

    loop {
        let i = ctx.cursor.fetch_add(1, Ordering::Relaxed);
        if i >= ctx.chunks.len() {
            break;
        }
        let chunk = &ctx.chunks[i];
        let start = chunk.start as i64;
        reader
            .fetch((chunk.tid, chunk.start, chunk.stop))
            .with_context(|| format!("fetch {}", chunk.str_id()))?;

        outbuf.clear();
        let mut count = 0u64;
        while let Some(res) = reader.read(&mut record) {
            res.context("reading record")?;
            // Deduplicate window overlaps: a read is owned by the window its
            // start falls into. `fetch` also returns reads that merely overlap
            // from the left, which belong to an earlier window.
            if record.pos() < start {
                continue;
            }
            if ctx.query.matches(&record, &mut scratch) {
                if !ctx.opts.count_only {
                    ctx.format.render(&record, ctx.refs, &mut outbuf);
                }
                count += 1;
            }
        }
        flush(ctx, &outbuf, count)?;
    }

    // Exactly one worker searches the unmapped pile at the end of the file.
    if ctx.opts.include_unmapped && ctx.unmapped_taken.fetch_add(1, Ordering::Relaxed) == 0
        && reader.fetch(FetchDefinition::Unmapped).is_ok()
    {
        outbuf.clear();
        let mut count = 0u64;
        while let Some(res) = reader.read(&mut record) {
            res.context("reading unmapped record")?;
            if ctx.query.matches(&record, &mut scratch) {
                if !ctx.opts.count_only {
                    ctx.format.render(&record, ctx.refs, &mut outbuf);
                }
                count += 1;
            }
        }
        flush(ctx, &outbuf, count)?;
    }

    Ok(())
}

/// Write a completed chunk buffer under the shared lock and record its count.
fn flush<W: Write>(ctx: &Ctx<W>, buf: &[u8], count: u64) -> Result<()> {
    if !buf.is_empty() {
        ctx.sink.lock().unwrap().write_all(buf)?;
    }
    ctx.total.fetch_add(count, Ordering::Relaxed);
    Ok(())
}
