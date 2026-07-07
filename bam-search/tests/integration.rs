//! End-to-end tests: build a small indexed BAM in a temp dir, then drive the
//! public `run` API and assert on the emitted output.

use bam_search::output::Format;
use bam_search::query::Query;
use bam_search::search::{run, SearchOptions};
use rust_htslib::bam::{self, Header, Record};
use rust_htslib::bam::header::HeaderRecord;
use rust_htslib::bam::record::{Aux, Cigar, CigarString};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

/// A unique temp directory for one test's BAM (kept simple; no external deps).
fn temp_dir() -> PathBuf {
    static COUNTER: AtomicU64 = AtomicU64::new(0);
    let n = COUNTER.fetch_add(1, Ordering::Relaxed);
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!("bamsearch-test-{}-{}-{}", std::process::id(), n, now));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

struct Rec {
    qname: &'static str,
    flags: u16,
    tid: i32,
    pos: i64,
    seq: &'static [u8],
    tags: Vec<(&'static [u8; 2], Aux<'static>)>,
}

/// Write the shared fixture BAM and its index; returns the BAM path.
fn build_fixture(dir: &Path) -> PathBuf {
    let mut header = Header::new();
    for (name, len) in [("chr1", 30_000_000u32), ("chr2", 1000)] {
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", name)
                .push_tag(b"LN", len),
        );
    }

    let recs = vec![
        Rec { qname: "readA", flags: 0, tid: 0, pos: 99, seq: b"ACGTACGT",
              tags: vec![(b"RG", Aux::String("sample_1")), (b"NM", Aux::I32(0)), (b"BC", Aux::String("AAACCC"))] },
        // readB straddles the 10 Mbp chunk boundary (pos 9_999_997, 8M).
        Rec { qname: "readB", flags: 0, tid: 0, pos: 9_999_997, seq: b"TTTTGGGG",
              tags: vec![(b"RG", Aux::String("sample_2")), (b"NM", Aux::I32(3))] },
        Rec { qname: "readC", flags: 16, tid: 1, pos: 199, seq: b"GGGGG",
              tags: vec![(b"RG", Aux::String("sample_10")), (b"BC", Aux::String("AAATTT"))] },
        Rec { qname: "HWI-ST_readD", flags: 0, tid: 1, pos: 299, seq: b"ACGT",
              tags: vec![(b"RG", Aux::String("control"))] },
        Rec { qname: "readE_unmapped", flags: 4, tid: -1, pos: -1, seq: b"ACGTACGTAC",
              tags: vec![(b"BC", Aux::String("AAACCC"))] },
    ];

    let bam_path = dir.join("test.bam");
    {
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for r in recs {
            let mut record = Record::new();
            let cigar = if r.tid < 0 {
                None
            } else {
                Some(CigarString(vec![Cigar::Match(r.seq.len() as u32)]))
            };
            let qual = vec![40u8; r.seq.len()];
            record.set(r.qname.as_bytes(), cigar.as_ref(), r.seq, &qual);
            record.set_tid(r.tid);
            record.set_pos(r.pos);
            record.set_flags(r.flags);
            record.set_mapq(60);
            for (tag, aux) in r.tags {
                record.push_aux(tag, aux).unwrap();
            }
            writer.write(&record).unwrap();
        }
    }
    bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();
    bam_path
}

/// Run a query against the fixture and return the sorted set of matched qnames.
fn search_names(bam: &Path, query: &str, include_unmapped: bool) -> Vec<String> {
    let q = Query::parse(query).unwrap();
    let fmt = Format::parse("name").unwrap();
    let opts = SearchOptions { threads: 4, chunk_size: 10_000_000, include_unmapped, count_only: false };
    let mut out: Vec<u8> = Vec::new();
    let n = run(bam, &q, &fmt, &opts, &mut out).unwrap();
    let mut names: Vec<String> = String::from_utf8(out)
        .unwrap()
        .lines()
        .map(|s| s.to_string())
        .collect();
    names.sort();
    assert_eq!(n as usize, names.len(), "match count must equal emitted lines");
    names
}

#[test]
fn name_substring() {
    let dir = temp_dir();
    let bam = build_fixture(&dir);
    assert_eq!(search_names(&bam, "name:HWI-ST", true), vec!["HWI-ST_readD"]);
}

#[test]
fn name_empty_matches_all() {
    let dir = temp_dir();
    let bam = build_fixture(&dir);
    // Empty substring matches every read, including the unmapped one.
    assert_eq!(search_names(&bam, "name:", true).len(), 5);
}

#[test]
fn seq_exact() {
    let dir = temp_dir();
    let bam = build_fixture(&dir);
    assert_eq!(search_names(&bam, "seq:=ACGTACGT", true), vec!["readA"]);
}

#[test]
fn seq_substring() {
    let dir = temp_dir();
    let bam = build_fixture(&dir);
    assert_eq!(search_names(&bam, "seq:GGGG", true), vec!["readB", "readC"]);
}

#[test]
fn tag_regex() {
    let dir = temp_dir();
    let bam = build_fixture(&dir);
    assert_eq!(
        search_names(&bam, "RG:/sample_[0-9]+", true),
        vec!["readA", "readB", "readC"]
    );
}

#[test]
fn tag_exact_integer() {
    let dir = temp_dir();
    let bam = build_fixture(&dir);
    assert_eq!(search_names(&bam, "NM:=3", true), vec!["readB"]);
}

#[test]
fn tag_matches_unmapped_read() {
    let dir = temp_dir();
    let bam = build_fixture(&dir);
    // BC:AAACCC is on mapped readA and unmapped readE.
    assert_eq!(search_names(&bam, "BC:AAACCC", true), vec!["readA", "readE_unmapped"]);
}

#[test]
fn no_unmapped_flag_excludes_unmapped() {
    let dir = temp_dir();
    let bam = build_fixture(&dir);
    assert_eq!(search_names(&bam, "BC:AAACCC", false), vec!["readA"]);
}

#[test]
fn boundary_read_emitted_once() {
    let dir = temp_dir();
    let bam = build_fixture(&dir);
    // readB straddles a chunk boundary; it must appear exactly once.
    let hits: Vec<_> = search_names(&bam, "name:readB", true);
    assert_eq!(hits, vec!["readB"]);
}

#[test]
fn count_only_matches_line_count() {
    let dir = temp_dir();
    let bam = build_fixture(&dir);
    let q = Query::parse("seq:ACGT").unwrap();
    let fmt = Format::parse("sam").unwrap();
    let opts = SearchOptions { threads: 2, chunk_size: 10_000_000, include_unmapped: true, count_only: true };
    let mut out: Vec<u8> = Vec::new();
    let n = run(&bam, &q, &fmt, &opts, &mut out).unwrap();
    assert!(out.is_empty(), "count_only must not emit records");
    assert_eq!(n, 3); // readA, HWI-ST_readD, readE_unmapped
}

#[test]
fn sam_format_has_all_columns_and_tags() {
    let dir = temp_dir();
    let bam = build_fixture(&dir);
    let q = Query::parse("name:readA").unwrap();
    let fmt = Format::parse("sam").unwrap();
    let opts = SearchOptions { threads: 1, chunk_size: 10_000_000, include_unmapped: false, count_only: false };
    let mut out: Vec<u8> = Vec::new();
    run(&bam, &q, &fmt, &opts, &mut out).unwrap();
    let line = String::from_utf8(out).unwrap();
    let line = line.trim_end();
    let cols: Vec<&str> = line.split('\t').collect();
    assert_eq!(cols[0], "readA");
    assert_eq!(cols[1], "0"); // flag
    assert_eq!(cols[2], "chr1"); // rname
    assert_eq!(cols[3], "100"); // 1-based pos
    assert_eq!(cols[5], "8M"); // cigar
    assert_eq!(cols[9], "ACGTACGT"); // seq
    assert!(line.contains("RG:Z:sample_1"));
    assert!(line.contains("NM:i:0"));
    assert!(line.contains("BC:Z:AAACCC"));
}

#[test]
fn bad_query_is_error() {
    assert!(Query::parse("foo:bar").is_err());
    assert!(Query::parse("no-colon").is_err());
    assert!(Query::parse("RG:/[").is_err()); // invalid regex
}
