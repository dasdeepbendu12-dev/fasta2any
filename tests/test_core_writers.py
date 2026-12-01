import csv
import json

import pytest
from openpyxl import load_workbook

from fasta2any import Options, convert, iter_rows
from fasta2any.core import columns_for
from fasta2any.writers import EXCEL_CELL_LIMIT, normalize_format, write


def test_rows_default_columns(small_fasta):
    rows = list(iter_rows([small_fasta]))
    cols = columns_for(rows)
    assert cols[:4] == ["id", "description", "type", "length"]
    assert cols[-1] == "sequence"
    assert "_sequence" not in cols
    assert rows[0]["gc_content"] == 75.0
    assert rows[2]["type"] == "protein" and rows[2]["gc_content"] is None


def test_filters(small_fasta):
    ids = lambda o: [r["id"] for r in iter_rows([small_fasta], o)]
    assert ids(Options(min_length=9)) == ["prot1"]
    assert ids(Options(max_length=8)) == ["seq1", "seq2", "seq3"]
    assert ids(Options(seq_type="protein")) == ["prot1"]
    assert ids(Options(seq_type="dna", unique=True)) == ["seq1", "seq2"]
    assert ids(Options(id_pattern="^seq[13]")) == ["seq1", "seq3"]
    assert ids(Options(ids={"seq2", "prot1"})) == ["seq2", "prot1"]


def test_extra_columns(small_fasta):
    opts = Options(revcomp=True, translate=True, orf=True, composition=True, checksum=True,
                   include_sequence=False)
    rows = list(iter_rows([small_fasta], opts))
    cols = columns_for(rows)
    assert "sequence" not in cols
    for c in ("reverse_complement", "translation", "orf_protein", "md5", "count_A"):
        assert c in cols
    assert rows[0]["reverse_complement"] == "GGCCGCAT"
    assert rows[0]["translation"] == "MR"
    assert rows[2]["reverse_complement"] is None


@pytest.mark.parametrize("fmt", ["csv", "tsv"])
def test_delimited_roundtrip(small_fasta, tmp_path, fmt):
    out = tmp_path / f"o.{fmt}"
    convert(small_fasta, out)
    with open(out, newline="") as fh:
        data = list(csv.DictReader(fh, delimiter="," if fmt == "csv" else "\t"))
    assert len(data) == 4
    assert data[0]["id"] == "seq1"
    assert data[0]["sequence"] == "ATGCGGCC"
    assert data[2]["gc_content"] == ""


def test_txt_and_md(small_fasta, tmp_path):
    convert(small_fasta, tmp_path / "o.txt")
    text = (tmp_path / "o.txt").read_text()
    assert text.startswith("# fasta2any summary")
    assert "seq1" in text and "-----" in text
    convert(small_fasta, tmp_path / "o.md")
    md = (tmp_path / "o.md").read_text()
    assert "## Summary" in md and "| seq1 |" in md


def test_json(small_fasta, tmp_path):
    stats = convert(small_fasta, tmp_path / "o.json")
    data = json.loads((tmp_path / "o.json").read_text())
    assert data["summary"]["sequences"] == 4 == stats["sequences"]
    assert data["sequences"][0]["id"] == "seq1"


def test_fasta_output_wraps(small_fasta, tmp_path):
    rows = list(iter_rows([small_fasta], Options(min_length=9)))
    write(rows, tmp_path / "o.fasta", "fasta")
    assert (tmp_path / "o.fasta").read_text() == ">prot1 a protein\nMKWVTFISLLLLFSSAYS\n"


def test_xlsx_sheets(examples, tmp_path):
    out = tmp_path / "o.xlsx"
    convert(examples / "genes.fasta", out, opts=Options(parse_headers=True))
    wb = load_workbook(out)
    assert wb.sheetnames == ["Sequences", "Summary", "Length distribution"]
    ws = wb["Sequences"]
    header = [c.value for c in ws[1]]
    assert header[0] == "id" and "organism" in header
    assert ws.max_row == 7
    summary = {r[0].value: r[1].value for r in wb["Summary"].iter_rows(min_row=2)}
    assert summary["sequences"] == 6
    assert wb["Length distribution"]._charts


def test_xlsx_truncates_and_escapes(tmp_path):
    fa = tmp_path / "big.fasta"
    fa.write_text(">big =SUM(A1)\n" + "A" * (EXCEL_CELL_LIMIT + 100) + "\n")
    out = tmp_path / "big.xlsx"
    convert(fa, out)
    ws = load_workbook(out)["Sequences"]
    header = [c.value for c in ws[1]]
    row = {h: c for h, c in zip(header, ws[2])}
    assert len(row["sequence"].value) <= EXCEL_CELL_LIMIT
    assert row["sequence"].value.endswith("[truncated]")
    assert row["description"].value == "=SUM(A1)"
    assert row["description"].data_type == "s"


def test_normalize_format():
    assert normalize_format("Excel") == "xlsx"
    assert normalize_format(".TSV") == "tsv"
    with pytest.raises(ValueError):
        normalize_format("pdf")
