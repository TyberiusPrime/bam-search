# bam-search

A fast, parallel search tool for indexed BAM files. Give it a BAM and a query
and it prints every matching read. Work is split across the genome on index
boundaries and distributed to worker threads, each with its own reader, so it
scales with your cores.

Output order is undefined though.

## Usage

```
bam-search <BAM> <QUERY> [options]
```

`<BAM>` must be indexed (a matching `.bai`/`.csi` next to it).

### Query syntax

A query is `field:search`.

| field        | matches against                                  |
|--------------|--------------------------------------------------|
| `name`       | read name (QNAME)                                |
| `seq`        | the read sequence (SEQ)                          |
| *two letters* | a BAM auxiliary tag, e.g. `RG`, `BC`, `NM`, `nM` |

The `search` term is, by prefix:

| form         | meaning                          | example          |
|--------------|----------------------------------|------------------|
| *(none)*     | substring match (default)        | `name:HWI-ST`    |
| `=`          | exact, whole-field match         | `seq:=ACGTACGT`  |
| `/`          | regular expression               | `RG:/sample_[0-9]+` |

Tag values are rendered as text before matching: strings verbatim, numbers as
decimal, `B` arrays comma-separated. So `NM:=3` matches an integer tag, and
`NM:/^[3-9]$` works too.

By default both mapped reads *and* the unmapped-reads pile at the end of the
file are searched. Output order is not defined (that is what makes it fast).

### Options

| option              | default        | description                                             |
|---------------------|----------------|---------------------------------------------------------|
| `-f, --format`      | `sam`          | output format — a preset or a `{...}` template (below)  |
| `-t, --threads`     | logical CPUs   | number of worker threads                                |
| `--chunk-size`      | `10M`          | genomic window per work unit (accepts `k`/`M`/`G`)      |
| `--no-unmapped`     | *off*          | skip the unmapped-reads pile                            |
| `-c, --count`       | *off*          | print only the number of matches                        |

The match count is always written to **stderr** (`N matches`), so it never
pollutes piped output. `--count` writes just the number to stdout instead.

## Output formats

Presets:

- **`sam`** — full SAM record, byte-identical to `samtools view` (all 11 columns + tags).
- **`tsv`** — `qname · rname · pos · strand · mapq · cigar · seq`.
- **`name`** — just the read name.
- **`json`** — one JSON object per line with the common fields.

Or a **template** — any string containing `{...}` placeholders:

```
bam-search reads.bam name:foo -f '{qname}\t{rname}:{pos}\t{strand}\t{seq}'
```

| placeholder                                   | value                          |
|-----------------------------------------------|--------------------------------|
| `{qname}` / `{name}`                          | read name                      |
| `{flag}`                                      | FLAG                           |
| `{rname}` / `{chr}`                            | reference name (`*` if unmapped) |
| `{pos}`                                        | 1-based position (`0` if unmapped) |
| `{pos0}`                                       | raw 0-based position           |
| `{mapq}`                                       | mapping quality                |
| `{cigar}`                                      | CIGAR (`*` if none)            |
| `{rnext}` `{pnext}` `{tlen}`                   | mate reference / position / template length |
| `{seq}`                                        | sequence                       |
| `{qual}`                                       | quality string (`*` if none)   |
| `{strand}`                                     | `+` or `-`                     |
| `{tid}`                                        | numeric reference id           |
| `{tag:XX}`                                     | value of aux tag `XX`          |

`\t` and `\n` are recognized in templates; write a literal brace as `{{` / `}}`.

## Examples

```sh
# reads whose name contains HWI-ST
bam-search reads.bam name:HWI-ST

# reads whose sequence is exactly this
bam-search reads.bam seq:=ACGTACGT

# read-group tag matching a regex, name-only output
bam-search reads.bam 'RG:/sample_[0-9]+' -f name

# how many reads carry barcode AAACCC (mapped or not)?
bam-search reads.bam -c BC:AAACCC

# custom columns, 16 threads
bam-search -t 16 reads.bam seq:GGGG -f '{qname}\t{rname}:{pos}\t{seq}'
```

## Building

```sh
cargo build --release
# binary at target/release/bam-search
```

The `rust-htslib` dependency builds a vendored htslib via `bindgen`, which needs
**libclang** and the **C standard-library headers**. In a bare shell you may
need to point it at them:

```sh
export LIBCLANG_PATH=/path/to/clang/lib
export BINDGEN_EXTRA_CLANG_ARGS="-I/path/to/libc/include"
```

Under Nix these come from the dev shell / package build environment.

## How it works

1. The BAM index (`index_stats`) tells us which references have reads.
2. Each reference is cut into fixed `--chunk-size` windows (see
   `chunked_genome.rs`); the windows form a work list.
3. Worker threads pull windows off an atomic cursor. Each thread keeps its own
   `IndexedReader`, `fetch`es the window, and matches records into a private
   buffer that is flushed to stdout under one lock.
4. A read straddling a window boundary is `fetch`ed by both neighbours; it is
   emitted only by the window its **start** falls into, so there are no
   duplicates and no misses.
5. One thread additionally sweeps the unmapped-reads pile unless `--no-unmapped`.

## Tests

```sh
cargo test
```

`tests/integration.rs` builds a small indexed BAM in a temp directory and drives
the search end-to-end (every query form, unmapped inclusion, boundary
de-duplication, count-only, SAM fidelity, and error handling).
