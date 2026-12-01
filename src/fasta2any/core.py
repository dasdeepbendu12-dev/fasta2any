"""High-level API: turn FASTA records into analysed table rows and write them out."""

from __future__ import annotations

import re
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path

from . import analysis as an
from .parser import FastaRecord, PathLike, read_fasta


@dataclass
class Options:
    """What to compute and which records to keep."""

    # columns
    include_sequence: bool = True
    revcomp: bool = False
    translate: bool = False
    frame: int = 1
    orf: bool = False
    composition: bool = False
    parse_headers: bool = False
    checksum: bool = False
    # filters
    min_length: int | None = None
    max_length: int | None = None
    id_pattern: str | None = None
    ids: set[str] | None = None
    seq_type: str | None = None
    unique: bool = False
    # misc
    source: bool = False
    _seen: set[str] = field(default_factory=set, repr=False)


def keep(record: FastaRecord, seq_type: str, opts: Options) -> bool:
    """Apply length / id / type / uniqueness filters."""
    n = len(record.sequence)
    if opts.min_length is not None and n < opts.min_length:
        return False
    if opts.max_length is not None and n > opts.max_length:
        return False
    if opts.ids is not None and record.id not in opts.ids:
        return False
    if opts.id_pattern and not re.search(opts.id_pattern, record.header):
        return False
    if opts.seq_type and seq_type.lower() != opts.seq_type.lower():
        return False
    if opts.unique:
        digest = an.md5(record.sequence)
        if digest in opts._seen:
            return False
        opts._seen.add(digest)
    return True


def analyze_record(record: FastaRecord, opts: Options | None = None,
                   seq_type: str | None = None, source: str | None = None) -> dict:
    """Build one output row for *record*."""
    opts = opts or Options()
    seq = record.sequence
    seq_type = seq_type or an.detect_type(seq)
    is_nuc = seq_type in (an.DNA, an.RNA)

    row: dict = {}
    if opts.source and source is not None:
        row["source_file"] = source
    row["id"] = record.id
    row["description"] = record.description
    if opts.parse_headers:
        for key, value in an.parse_header_fields(record.id, record.description).items():
            row[key] = value
    row["type"] = seq_type
    row["length"] = len(seq)
    row["gc_content"] = an.gc_content(seq) if is_nuc else None
    row["gc_skew"] = an.gc_skew(seq) if is_nuc else None
    row["n_count"] = seq.count("N") if is_nuc else None
    row["molecular_weight"] = an.molecular_weight(seq, seq_type)
    row["gravy"] = an.gravy(seq) if seq_type == an.PROTEIN else None
    if opts.checksum:
        row["md5"] = an.md5(seq)
    if opts.composition:
        for residue, count in an.composition(seq).items():
            row[f"count_{residue}"] = count
    if opts.revcomp:
        row["reverse_complement"] = an.reverse_complement(seq, seq_type) if is_nuc else None
    if opts.translate:
        row["translation"] = an.translate(seq, opts.frame) if is_nuc else None
    if opts.orf:
        orf = an.longest_orf(seq) if is_nuc else None
        row["orf_frame"] = orf[0] if orf else None
        row["orf_start"] = orf[1] if orf else None
        row["orf_end"] = orf[2] if orf else None
        row["orf_protein_length"] = len(orf[3]) if orf else None
        row["orf_protein"] = orf[3] if orf else None
    if opts.include_sequence:
        row["sequence"] = seq
    row["_sequence"] = seq  # internal, used for statistics; never written
    return row


def iter_rows(paths: Iterable[PathLike], opts: Options | None = None) -> Iterator[dict]:
    """Parse, filter and analyse every record in *paths*."""
    opts = opts or Options()
    for path in paths:
        name = "stdin" if str(path) == "-" else Path(path).name
        for record in read_fasta(path):
            seq_type = an.detect_type(record.sequence)
            if keep(record, seq_type, opts):
                yield analyze_record(record, opts, seq_type, source=name)


def columns_for(rows: list[dict]) -> list[str]:
    """Union of row keys in first-seen order, with ``sequence`` last and internals hidden."""
    cols: dict[str, None] = {}
    for row in rows:
        for key in row:
            if not key.startswith("_"):
                cols.setdefault(key, None)
    ordered = [c for c in cols if not c.startswith("count_")]
    counts = sorted(c for c in cols if c.startswith("count_"))
    # put count_* columns right before the long sequence-like columns
    tail_names = ("reverse_complement", "translation", "orf_frame", "orf_start", "orf_end",
                  "orf_protein_length", "orf_protein", "sequence")
    head = [c for c in ordered if c not in tail_names]
    tail = [c for c in ordered if c in tail_names]
    return head + counts + tail


def convert(input_path: PathLike, output_path: PathLike, fmt: str | None = None,
            opts: Options | None = None) -> dict:
    """Convert one FASTA file to *fmt* (inferred from *output_path* if omitted).

    Returns the summary statistics dictionary.
    """
    from .writers import write

    rows = list(iter_rows([input_path], opts))
    stats = an.summary_statistics(rows)
    fmt = fmt or Path(output_path).suffix.lstrip(".")
    write(rows, output_path, fmt, stats=stats)
    return stats
