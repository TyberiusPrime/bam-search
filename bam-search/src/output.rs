//! Output formatting for matched records.
//!
//! `--format` accepts either a preset name (`sam`, `tsv`, `name`, `json`) or a
//! template string using `{...}` placeholders, e.g. `{qname}\t{pos}\t{seq}`.

use crate::query::{SEQ_NT16_STR, render_aux};
use anyhow::{Result, bail};
use rust_htslib::bam::record::{Aux, Record};
use std::io::Write;

/// Names indexed by tid, so a record's `tid()` maps to its reference name.
pub struct RefNames(Vec<Vec<u8>>);

impl RefNames {
    pub fn from_header(header: &rust_htslib::bam::HeaderView) -> RefNames {
        RefNames(header.target_names().iter().map(|n| n.to_vec()).collect())
    }
    #[inline]
    fn name(&self, tid: i32) -> &[u8] {
        if tid < 0 {
            b"*"
        } else {
            self.0.get(tid as usize).map(|v| v.as_slice()).unwrap_or(b"*")
        }
    }
}

/// A single placeholder in a template. Public only because it appears inside
/// the public `Format` enum; not intended for direct use.
#[doc(hidden)]
#[derive(Debug, Clone)]
pub enum Tok {
    Lit(Vec<u8>),
    Qname,
    Flag,
    Rname,
    Pos,  // 1-based, 0 if unmapped
    Pos0, // 0-based, raw
    Mapq,
    Cigar,
    Rnext,
    Pnext,
    Tlen,
    Seq,
    Qual,
    Strand,
    Tid,
    Tag([u8; 2]),
}

#[derive(Debug, Clone)]
pub enum Format {
    Sam,
    Tsv,
    Name,
    Json,
    Template(Vec<Tok>),
}

impl Format {
    pub fn parse(spec: &str) -> Result<Format> {
        match spec {
            "sam" => Ok(Format::Sam),
            "tsv" => Ok(Format::Tsv),
            "name" => Ok(Format::Name),
            "json" => Ok(Format::Json),
            _ if spec.contains('{') => Ok(Format::Template(parse_template(spec)?)),
            _ => bail!(
                "unknown --format {spec:?}; expected a preset (sam, tsv, name, json) \
                 or a template containing `{{...}}` placeholders"
            ),
        }
    }

    /// Append the formatted record (including trailing newline) to `out`.
    pub fn render(&self, rec: &Record, refs: &RefNames, out: &mut Vec<u8>) {
        match self {
            Format::Sam => render_sam(rec, refs, out),
            Format::Tsv => render_tsv(rec, refs, out),
            Format::Name => {
                out.extend_from_slice(rec.qname());
                out.push(b'\n');
            }
            Format::Json => render_json(rec, refs, out),
            Format::Template(toks) => {
                for t in toks {
                    render_tok(t, rec, refs, out);
                }
                out.push(b'\n');
            }
        }
    }
}

fn parse_template(spec: &str) -> Result<Vec<Tok>> {
    let mut toks = Vec::new();
    let mut lit: Vec<u8> = Vec::new();
    let bytes = spec.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        match bytes[i] {
            b'{' if bytes.get(i + 1) == Some(&b'{') => {
                lit.push(b'{');
                i += 2;
            }
            b'}' if bytes.get(i + 1) == Some(&b'}') => {
                lit.push(b'}');
                i += 2;
            }
            b'\\' if bytes.get(i + 1) == Some(&b't') => {
                lit.push(b'\t');
                i += 2;
            }
            b'\\' if bytes.get(i + 1) == Some(&b'n') => {
                lit.push(b'\n');
                i += 2;
            }
            b'{' => {
                let end = spec[i..]
                    .find('}')
                    .map(|e| i + e)
                    .ok_or_else(|| anyhow::anyhow!("unterminated `{{` in template"))?;
                if !lit.is_empty() {
                    toks.push(Tok::Lit(std::mem::take(&mut lit)));
                }
                toks.push(parse_placeholder(&spec[i + 1..end])?);
                i = end + 1;
            }
            c => {
                lit.push(c);
                i += 1;
            }
        }
    }
    if !lit.is_empty() {
        toks.push(Tok::Lit(lit));
    }
    Ok(toks)
}

fn parse_placeholder(name: &str) -> Result<Tok> {
    Ok(match name {
        "qname" | "name" => Tok::Qname,
        "flag" => Tok::Flag,
        "rname" | "chr" => Tok::Rname,
        "pos" => Tok::Pos,
        "pos0" => Tok::Pos0,
        "mapq" => Tok::Mapq,
        "cigar" => Tok::Cigar,
        "rnext" => Tok::Rnext,
        "pnext" => Tok::Pnext,
        "tlen" => Tok::Tlen,
        "seq" => Tok::Seq,
        "qual" => Tok::Qual,
        "strand" => Tok::Strand,
        "tid" => Tok::Tid,
        _ => {
            if let Some(tag) = name.strip_prefix("tag:") {
                let b = tag.as_bytes();
                if b.len() == 2 {
                    Tok::Tag([b[0], b[1]])
                } else {
                    bail!("tag placeholder must be `{{tag:XX}}`, got {name:?}");
                }
            } else {
                bail!("unknown placeholder `{{{name}}}`");
            }
        }
    })
}

fn render_tok(t: &Tok, rec: &Record, refs: &RefNames, out: &mut Vec<u8>) {
    match t {
        Tok::Lit(b) => out.extend_from_slice(b),
        Tok::Qname => out.extend_from_slice(rec.qname()),
        Tok::Flag => {
            let _ = write!(out, "{}", rec.flags());
        }
        Tok::Rname => out.extend_from_slice(refs.name(rec.tid())),
        Tok::Pos => {
            let _ = write!(out, "{}", pos1(rec.pos()));
        }
        Tok::Pos0 => {
            let _ = write!(out, "{}", rec.pos());
        }
        Tok::Mapq => {
            let _ = write!(out, "{}", rec.mapq());
        }
        Tok::Cigar => write_cigar(rec, out),
        Tok::Rnext => out.extend_from_slice(&rnext(rec, refs)),
        Tok::Pnext => {
            let _ = write!(out, "{}", pos1(rec.mpos()));
        }
        Tok::Tlen => {
            let _ = write!(out, "{}", rec.insert_size());
        }
        Tok::Seq => write_seq(rec, out),
        Tok::Qual => write_qual(rec, out),
        Tok::Strand => out.push(if rec.flags() & 0x10 != 0 { b'-' } else { b'+' }),
        Tok::Tid => {
            let _ = write!(out, "{}", rec.tid());
        }
        Tok::Tag(tag) => {
            if let Ok(aux) = rec.aux(tag) {
                render_aux(&aux, out);
            }
        }
    }
}

#[inline]
fn pos1(pos: i64) -> i64 {
    if pos < 0 { 0 } else { pos + 1 }
}

fn rnext(rec: &Record, refs: &RefNames) -> Vec<u8> {
    let mtid = rec.mtid();
    if mtid < 0 {
        b"*".to_vec()
    } else if mtid == rec.tid() {
        b"=".to_vec()
    } else {
        refs.name(mtid).to_vec()
    }
}

fn write_cigar(rec: &Record, out: &mut Vec<u8>) {
    if rec.raw_cigar().is_empty() {
        out.push(b'*');
    } else {
        let _ = write!(out, "{}", rec.cigar());
    }
}

fn write_seq(rec: &Record, out: &mut Vec<u8>) {
    let seq = rec.seq();
    let len = seq.len();
    if len == 0 {
        out.push(b'*');
        return;
    }
    out.reserve(len);
    for i in 0..len {
        out.push(SEQ_NT16_STR[seq.encoded_base(i) as usize]);
    }
}

fn write_qual(rec: &Record, out: &mut Vec<u8>) {
    let qual = rec.qual();
    if qual.is_empty() || qual[0] == 0xff {
        out.push(b'*');
        return;
    }
    out.reserve(qual.len());
    for &q in qual {
        out.push(q.saturating_add(33));
    }
}

fn render_tsv(rec: &Record, refs: &RefNames, out: &mut Vec<u8>) {
    out.extend_from_slice(rec.qname());
    out.push(b'\t');
    out.extend_from_slice(refs.name(rec.tid()));
    let _ = write!(out, "\t{}\t", pos1(rec.pos()));
    out.push(if rec.flags() & 0x10 != 0 { b'-' } else { b'+' });
    let _ = write!(out, "\t{}\t", rec.mapq());
    write_cigar(rec, out);
    out.push(b'\t');
    write_seq(rec, out);
    out.push(b'\n');
}

fn render_sam(rec: &Record, refs: &RefNames, out: &mut Vec<u8>) {
    out.extend_from_slice(rec.qname());
    let _ = write!(out, "\t{}\t", rec.flags());
    out.extend_from_slice(refs.name(rec.tid()));
    let _ = write!(out, "\t{}\t{}\t", pos1(rec.pos()), rec.mapq());
    write_cigar(rec, out);
    out.push(b'\t');
    out.extend_from_slice(&rnext(rec, refs));
    let _ = write!(out, "\t{}\t{}\t", pos1(rec.mpos()), rec.insert_size());
    write_seq(rec, out);
    out.push(b'\t');
    write_qual(rec, out);
    for (tag, aux) in rec.aux_iter().flatten() {
        out.push(b'\t');
        out.extend_from_slice(tag);
        render_aux_sam(&aux, out);
    }
    out.push(b'\n');
}

/// Append `:T:value` for one aux field in SAM text form.
fn render_aux_sam(aux: &Aux, out: &mut Vec<u8>) {
    match aux {
        Aux::Char(c) => {
            out.extend_from_slice(b":A:");
            out.push(*c);
        }
        Aux::String(s) => {
            out.extend_from_slice(b":Z:");
            out.extend_from_slice(s.as_bytes());
        }
        Aux::HexByteArray(s) => {
            out.extend_from_slice(b":H:");
            out.extend_from_slice(s.as_bytes());
        }
        Aux::Float(v) => {
            let _ = write!(out, ":f:{v}");
        }
        Aux::Double(v) => {
            let _ = write!(out, ":d:{v}");
        }
        Aux::I8(v) => int_sam(out, *v as i64),
        Aux::U8(v) => int_sam(out, *v as i64),
        Aux::I16(v) => int_sam(out, *v as i64),
        Aux::U16(v) => int_sam(out, *v as i64),
        Aux::I32(v) => int_sam(out, *v as i64),
        Aux::U32(v) => int_sam(out, *v as i64),
        Aux::ArrayI8(a) => array_sam(out, b'c', a.iter()),
        Aux::ArrayU8(a) => array_sam(out, b'C', a.iter()),
        Aux::ArrayI16(a) => array_sam(out, b's', a.iter()),
        Aux::ArrayU16(a) => array_sam(out, b'S', a.iter()),
        Aux::ArrayI32(a) => array_sam(out, b'i', a.iter()),
        Aux::ArrayU32(a) => array_sam(out, b'I', a.iter()),
        Aux::ArrayFloat(a) => array_sam(out, b'f', a.iter()),
    }
}

fn int_sam(out: &mut Vec<u8>, v: i64) {
    let _ = write!(out, ":i:{v}");
}

fn array_sam<T: std::fmt::Display>(out: &mut Vec<u8>, sub: u8, iter: impl Iterator<Item = T>) {
    out.extend_from_slice(b":B:");
    out.push(sub);
    for v in iter {
        let _ = write!(out, ",{v}");
    }
}

fn render_json(rec: &Record, refs: &RefNames, out: &mut Vec<u8>) {
    out.extend_from_slice(b"{\"qname\":\"");
    json_escape(rec.qname(), out);
    let _ = write!(out, "\",\"flag\":{},\"rname\":\"", rec.flags());
    json_escape(refs.name(rec.tid()), out);
    let _ = write!(
        out,
        "\",\"pos\":{},\"mapq\":{},\"cigar\":\"",
        pos1(rec.pos()),
        rec.mapq()
    );
    let mut cig = Vec::new();
    write_cigar(rec, &mut cig);
    json_escape(&cig, out);
    out.extend_from_slice(b"\",\"strand\":\"");
    out.push(if rec.flags() & 0x10 != 0 { b'-' } else { b'+' });
    out.extend_from_slice(b"\",\"seq\":\"");
    let mut seq = Vec::new();
    write_seq(rec, &mut seq);
    json_escape(&seq, out);
    out.extend_from_slice(b"\"}\n");
}

fn json_escape(s: &[u8], out: &mut Vec<u8>) {
    for &b in s {
        match b {
            b'"' => out.extend_from_slice(b"\\\""),
            b'\\' => out.extend_from_slice(b"\\\\"),
            b'\n' => out.extend_from_slice(b"\\n"),
            b'\t' => out.extend_from_slice(b"\\t"),
            b'\r' => out.extend_from_slice(b"\\r"),
            0x00..=0x1f => {
                let _ = write!(out, "\\u{b:04x}");
            }
            _ => out.push(b),
        }
    }
}
