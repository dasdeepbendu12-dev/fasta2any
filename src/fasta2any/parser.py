"""Streaming FASTA parser with transparent gzip / bzip2 / xz support."""

from __future__ import annotations

import bz2
import gzip
import io
import lzma
import sys
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import IO, Union

PathLike = Union[str, Path]

FASTA_EXTENSIONS = (
    ".fasta", ".fa", ".fna", ".ffn", ".faa", ".frn", ".fas", ".fsa", ".seq", ".mpfa",
)
COMPRESSED_EXTENSIONS = (".gz", ".bz2", ".xz")


class FastaFormatError(ValueError):
    """Raised when input does not look like FASTA."""


@dataclass
class FastaRecord:
    """A single FASTA entry."""

    id: str
    description: str
    sequence: str
    header: str = ""

    def __len__(self) -> int:
        return len(self.sequence)


def is_fasta_path(path: PathLike) -> bool:
    """Return True if *path* has a recognised (optionally compressed) FASTA extension."""
    name = Path(path).name.lower()
    for comp in COMPRESSED_EXTENSIONS:
        if name.endswith(comp):
            name = name[: -len(comp)]
            break
    return name.endswith(FASTA_EXTENSIONS)


def open_text(path: PathLike) -> IO[str]:
    """Open a (possibly compressed) text file. ``-`` means stdin.

    Compression is detected from magic bytes, not the file extension.
    """
    if str(path) == "-":
        return io.TextIOWrapper(sys.stdin.buffer, encoding="utf-8", errors="replace")
    p = Path(path)
    with open(p, "rb") as fh:
        magic = fh.read(6)
    if magic[:2] == b"\x1f\x8b":
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    if magic[:3] == b"BZh":
        return bz2.open(p, "rt", encoding="utf-8", errors="replace")
    if magic[:6] == b"\xfd7zXZ\x00":
        return lzma.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, "r", encoding="utf-8", errors="replace")


def parse_header(header: str) -> tuple[str, str]:
    """Split a header line (without ``>``) into ``(id, description)``."""
    header = header.strip()
    parts = header.split(None, 1)
    if not parts:
        return "", ""
    return parts[0], parts[1] if len(parts) > 1 else ""


def iter_fasta_handle(handle: IO[str]) -> Iterator[FastaRecord]:
    """Yield :class:`FastaRecord` objects from an open text handle."""
    header: str | None = None
    chunks: list[str] = []
    seen_content = False
    for lineno, raw in enumerate(handle, 1):
        line = raw.strip()
        if not line or line.startswith(";"):
            continue
        seen_content = True
        if line.startswith(">"):
            if header is not None:
                rid, desc = parse_header(header)
                yield FastaRecord(rid, desc, "".join(chunks), header)
            header = line[1:]
            chunks = []
        else:
            if header is None:
                raise FastaFormatError(
                    f"line {lineno}: sequence data found before the first '>' header "
                    "- is this really a FASTA file?"
                )
            chunks.append("".join(line.split()).upper())
    if header is not None:
        rid, desc = parse_header(header)
        yield FastaRecord(rid, desc, "".join(chunks), header)
    elif seen_content:
        raise FastaFormatError("no FASTA headers ('>') found")


def read_fasta(path: PathLike) -> Iterator[FastaRecord]:
    """Yield records from a FASTA file (plain, .gz, .bz2, .xz or ``-`` for stdin)."""
    handle = open_text(path)
    try:
        yield from iter_fasta_handle(handle)
    finally:
        if str(path) != "-":
            handle.close()
