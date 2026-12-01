"""fasta2any - convert FASTA files to CSV, TSV, Excel, TXT, JSON and Markdown."""

__version__ = "1.0.0"

from .analysis import (
    detect_type,
    gc_content,
    longest_orf,
    molecular_weight,
    reverse_complement,
    summary_statistics,
    translate,
)
from .core import Options, analyze_record, convert, iter_rows
from .parser import FastaRecord, read_fasta

__all__ = [
    "FastaRecord",
    "Options",
    "__version__",
    "analyze_record",
    "convert",
    "detect_type",
    "gc_content",
    "iter_rows",
    "longest_orf",
    "molecular_weight",
    "read_fasta",
    "reverse_complement",
    "summary_statistics",
    "translate",
]
