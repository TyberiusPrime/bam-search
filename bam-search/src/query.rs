//! Query parsing and matching.
//!
//! A query is `<field>:<search>` where field is `name`, `seq`, or any
//! two-character BAM tag (e.g. `RG`, `BC`, `nM`). The search is:
//!   * a substring by default,
//!   * an exact match if it starts with `=`,
//!   * a regular expression if it starts with `/`.

use anyhow::{Result, anyhow, bail};
use memchr::memmem;
use rust_htslib::bam::record::{Aux, Record};

/// Which part of a record the query looks at.
#[derive(Debug, Clone)]
pub enum Field {
    Name,
    Seq,
    Tag([u8; 2]),
}

/// How the search string is compared against the extracted field bytes.
#[derive(Debug)]
enum Matcher {
    /// Substring search (owns its needle).
    Substring(Box<memmem::Finder<'static>>),
    Exact(Vec<u8>),
    Regex(Box<regex::bytes::Regex>),
}

impl Matcher {
    #[inline]
    fn is_match(&self, hay: &[u8]) -> bool {
        match self {
            Matcher::Substring(f) => f.find(hay).is_some(),
            Matcher::Exact(needle) => hay == needle.as_slice(),
            Matcher::Regex(re) => re.is_match(hay),
        }
    }
}

#[derive(Debug)]
pub struct Query {
    pub field: Field,
    matcher: Matcher,
}

impl Query {
    /// Parse a `field:search` query string.
    pub fn parse(s: &str) -> Result<Query> {
        let (field_str, search) = s
            .split_once(':')
            .ok_or_else(|| anyhow!("query must be `field:search`, got {s:?}"))?;

        let field = match field_str {
            "name" => Field::Name,
            "seq" => Field::Seq,
            other => {
                let b = other.as_bytes();
                if b.len() == 2 && b[0].is_ascii_alphabetic() && b[1].is_ascii_alphanumeric() {
                    Field::Tag([b[0], b[1]])
                } else {
                    bail!(
                        "unknown query field {other:?}; expected `name`, `seq`, or a two-letter tag"
                    );
                }
            }
        };

        let matcher = if let Some(rest) = search.strip_prefix('=') {
            Matcher::Exact(rest.as_bytes().to_vec())
        } else if let Some(rest) = search.strip_prefix('/') {
            Matcher::Regex(Box::new(
                regex::bytes::Regex::new(rest)
                    .map_err(|e| anyhow!("invalid regex {rest:?}: {e}"))?,
            ))
        } else {
            Matcher::Substring(Box::new(memmem::Finder::new(search).into_owned()))
        };

        Ok(Query { field, matcher })
    }

    /// Test whether `rec` matches. `scratch` is reused across calls to avoid
    /// per-record allocation when decoding the sequence or rendering a tag.
    #[inline]
    pub fn matches(&self, rec: &Record, scratch: &mut Vec<u8>) -> bool {
        match &self.field {
            Field::Name => self.matcher.is_match(rec.qname()),
            Field::Seq => {
                seq_into(rec, scratch);
                self.matcher.is_match(scratch)
            }
            Field::Tag(tag) => match rec.aux(tag) {
                Ok(aux) => {
                    scratch.clear();
                    render_aux(&aux, scratch);
                    self.matcher.is_match(scratch)
                }
                Err(_) => false, // tag absent on this record
            },
        }
    }
}

/// 4-bit BAM base encoding -> ASCII.
pub const SEQ_NT16_STR: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// Decode `rec`'s sequence into `buf` (reused, cleared first).
pub fn seq_into(rec: &Record, buf: &mut Vec<u8>) {
    let seq = rec.seq();
    let len = seq.len();
    buf.clear();
    buf.reserve(len);
    for i in 0..len {
        buf.push(SEQ_NT16_STR[seq.encoded_base(i) as usize]);
    }
}

/// Render an aux value into `buf` the way it would appear as a search target.
/// Strings are used verbatim; numbers are rendered as decimal text; arrays are
/// comma-separated.
pub fn render_aux(aux: &Aux, buf: &mut Vec<u8>) {
    use std::io::Write;
    match aux {
        Aux::Char(c) => buf.push(*c),
        Aux::String(s) | Aux::HexByteArray(s) => buf.extend_from_slice(s.as_bytes()),
        Aux::I8(v) => write_int(buf, *v as i64),
        Aux::U8(v) => write_int(buf, *v as i64),
        Aux::I16(v) => write_int(buf, *v as i64),
        Aux::U16(v) => write_int(buf, *v as i64),
        Aux::I32(v) => write_int(buf, *v as i64),
        Aux::U32(v) => write_int(buf, *v as i64),
        Aux::Float(v) => {
            let _ = write!(buf, "{v}");
        }
        Aux::Double(v) => {
            let _ = write!(buf, "{v}");
        }
        Aux::ArrayI8(a) => write_array(buf, a.iter()),
        Aux::ArrayU8(a) => write_array(buf, a.iter()),
        Aux::ArrayI16(a) => write_array(buf, a.iter()),
        Aux::ArrayU16(a) => write_array(buf, a.iter()),
        Aux::ArrayI32(a) => write_array(buf, a.iter()),
        Aux::ArrayU32(a) => write_array(buf, a.iter()),
        Aux::ArrayFloat(a) => write_array(buf, a.iter()),
    }
}

fn write_int(buf: &mut Vec<u8>, v: i64) {
    use std::io::Write;
    let _ = write!(buf, "{v}");
}

fn write_array<T: std::fmt::Display>(buf: &mut Vec<u8>, iter: impl Iterator<Item = T>) {
    use std::io::Write;
    for (i, v) in iter.enumerate() {
        if i > 0 {
            buf.push(b',');
        }
        let _ = write!(buf, "{v}");
    }
}
