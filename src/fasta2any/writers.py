"""Output writers: CSV, TSV, Excel, TXT, JSON, Markdown and FASTA."""

from __future__ import annotations

import csv
import json
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from typing import IO, Callable

from .core import columns_for
from .parser import PathLike

EXCEL_CELL_LIMIT = 32767

FORMATS = {
    "csv": ".csv",
    "tsv": ".tsv",
    "xlsx": ".xlsx",
    "txt": ".txt",
    "json": ".json",
    "md": ".md",
    "fasta": ".fasta",
}
ALIASES = {"excel": "xlsx", "xls": "xlsx", "text": "txt", "tab": "tsv",
           "markdown": "md", "fa": "fasta"}


def normalize_format(fmt: str) -> str:
    fmt = fmt.lower().lstrip(".")
    fmt = ALIASES.get(fmt, fmt)
    if fmt not in FORMATS:
        raise ValueError(f"unknown format '{fmt}'. Choose from: {', '.join(FORMATS)}")
    return fmt


def _fmt(value) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return f"{value:.10g}"
    return str(value)


@contextmanager
def _open_out(path: PathLike) -> Iterator[IO[str]]:
    if str(path) == "-":
        yield sys.stdout
        sys.stdout.flush()
    else:
        Path(path).parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", encoding="utf-8", newline="") as fh:
            yield fh


def write_delimited(rows: list[dict], path: PathLike, delimiter: str = ",", **_) -> None:
    cols = columns_for(rows)
    with _open_out(path) as fh:
        writer = csv.writer(fh, delimiter=delimiter, lineterminator="\n")
        writer.writerow(cols)
        for row in rows:
            writer.writerow([_fmt(row.get(c)) for c in cols])


def write_csv(rows, path, **kw):
    write_delimited(rows, path, ",")


def write_tsv(rows, path, **kw):
    write_delimited(rows, path, "\t")


def write_txt(rows: list[dict], path: PathLike, stats: dict | None = None, **_) -> None:
    """Human-readable, column-aligned table with a commented summary header."""
    cols = columns_for(rows)
    table = [cols] + [[_fmt(r.get(c)) for c in cols] for r in rows]
    widths = [max(len(line[i]) for line in table) for i in range(len(cols))]
    with _open_out(path) as fh:
        if stats:
            fh.write("# fasta2any summary\n")
            for key, value in stats.items():
                fh.write(f"# {key:<20} {_fmt(value)}\n")
            fh.write("#\n")
        for n, line in enumerate(table):
            cells = [cell.ljust(widths[i]) for i, cell in enumerate(line)]
            fh.write("  ".join(cells).rstrip() + "\n")
            if n == 0:
                fh.write("  ".join("-" * w for w in widths) + "\n")


def write_md(rows: list[dict], path: PathLike, stats: dict | None = None, **_) -> None:
    cols = columns_for(rows)
    esc = lambda s: _fmt(s).replace("|", "\\|")
    with _open_out(path) as fh:
        if stats:
            fh.write("## Summary\n\n| Metric | Value |\n|---|---|\n")
            for key, value in stats.items():
                fh.write(f"| {key} | {esc(value)} |\n")
            fh.write("\n## Sequences\n\n")
        fh.write("| " + " | ".join(cols) + " |\n")
        fh.write("|" + "|".join("---" for _ in cols) + "|\n")
        for row in rows:
            fh.write("| " + " | ".join(esc(row.get(c)) for c in cols) + " |\n")


def write_json(rows: list[dict], path: PathLike, stats: dict | None = None, **_) -> None:
    cols = columns_for(rows)
    payload = {"summary": stats or {}, "sequences": [{c: r.get(c) for c in cols} for r in rows]}
    with _open_out(path) as fh:
        json.dump(payload, fh, indent=2)
        fh.write("\n")


def write_fasta(rows: list[dict], path: PathLike, width: int = 60, **_) -> None:
    """Write (filtered) records back out as FASTA, wrapped at *width* columns."""
    with _open_out(path) as fh:
        for row in rows:
            header = row["id"] + (f" {row['description']}" if row.get("description") else "")
            seq = row["_sequence"]
            fh.write(f">{header}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def write_xlsx(rows: list[dict], path: PathLike, stats: dict | None = None, **_) -> None:
    """Multi-sheet workbook: Sequences, Summary and a length histogram with chart."""
    try:
        from openpyxl import Workbook
        from openpyxl.chart import BarChart, Reference
        from openpyxl.styles import Alignment, Font, PatternFill
        from openpyxl.utils import get_column_letter
    except ImportError as exc:  # pragma: no cover
        raise RuntimeError("Excel output needs openpyxl: pip install openpyxl") from exc

    if str(path) == "-":
        raise ValueError("Excel output cannot be written to stdout; give a file name")

    header_font = Font(bold=True, color="FFFFFF")
    header_fill = PatternFill("solid", fgColor="2E7D32")

    def style_header(ws, ncols: int) -> None:
        for col in range(1, ncols + 1):
            cell = ws.cell(row=1, column=col)
            cell.font = header_font
            cell.fill = header_fill
            cell.alignment = Alignment(horizontal="center")
        ws.freeze_panes = "A2"

    def put(ws, r: int, c: int, value) -> None:
        if isinstance(value, str) and len(value) > EXCEL_CELL_LIMIT:
            value = value[: EXCEL_CELL_LIMIT - 15] + "...[truncated]"
        cell = ws.cell(row=r, column=c, value=value)
        if isinstance(value, str) and value.startswith("="):
            cell.data_type = "s"  # never let a header become a formula

    wb = Workbook()
    ws = wb.active
    ws.title = "Sequences"
    cols = columns_for(rows)
    for c, name in enumerate(cols, 1):
        ws.cell(row=1, column=c, value=name)
    for r, row in enumerate(rows, 2):
        for c, name in enumerate(cols, 1):
            put(ws, r, c, row.get(name))
    style_header(ws, len(cols))
    if rows:
        ws.auto_filter.ref = f"A1:{get_column_letter(len(cols))}{len(rows) + 1}"
    for c, name in enumerate(cols, 1):
        longest = max([len(name)] + [len(_fmt(r.get(name))) for r in rows[:500]])
        ws.column_dimensions[get_column_letter(c)].width = min(max(10, longest + 2), 60)

    # Summary sheet
    ss = wb.create_sheet("Summary")
    ss.append(["Metric", "Value"])
    for key, value in (stats or {}).items():
        ss.append([key, value])
    style_header(ss, 2)
    ss.column_dimensions["A"].width = 24
    ss.column_dimensions["B"].width = 18

    # Length distribution sheet + bar chart
    lengths = [r["length"] for r in rows]
    if lengths:
        hs = wb.create_sheet("Length distribution")
        hs.append(["Length bin", "Sequences"])
        lo, hi = min(lengths), max(lengths)
        nbins = min(20, max(1, len(set(lengths))))
        step = max(1, -(-(hi - lo + 1) // nbins))
        for b in range(nbins):
            start = lo + b * step
            if start > hi:
                break
            end = start + step - 1
            count = sum(start <= x <= end for x in lengths)
            hs.append([f"{start}-{end}" if step > 1 else str(start), count])
        style_header(hs, 2)
        hs.column_dimensions["A"].width = 18
        chart = BarChart()
        chart.title = "Sequence length distribution"
        chart.x_axis.title = "Length"
        chart.y_axis.title = "Sequences"
        chart.legend = None
        data = Reference(hs, min_col=2, min_row=1, max_row=hs.max_row)
        cats = Reference(hs, min_col=1, min_row=2, max_row=hs.max_row)
        chart.add_data(data, titles_from_data=True)
        chart.set_categories(cats)
        chart.width, chart.height = 22, 11
        hs.add_chart(chart, "D2")

    Path(path).parent.mkdir(parents=True, exist_ok=True)
    wb.save(path)


WRITERS: dict[str, Callable] = {
    "csv": write_csv,
    "tsv": write_tsv,
    "xlsx": write_xlsx,
    "txt": write_txt,
    "json": write_json,
    "md": write_md,
    "fasta": write_fasta,
}


def write(rows: list[dict], path: PathLike, fmt: str, stats: dict | None = None) -> None:
    """Write *rows* to *path* in format *fmt*."""
    WRITERS[normalize_format(fmt)](rows, path, stats=stats)
