import bz2
import gzip

import pytest

from fasta2any.parser import FastaFormatError, is_fasta_path, parse_header, read_fasta


def test_reads_multiline_records(small_fasta):
    recs = list(read_fasta(small_fasta))
    assert [r.id for r in recs] == ["seq1", "seq2", "prot1", "seq3"]
    assert recs[0].sequence == "ATGCGGCC"
    assert recs[0].description == "first test sequence"
    assert recs[1].description == ""


@pytest.mark.parametrize("opener,suffix", [(gzip.open, ".gz"), (bz2.open, ".bz2")])
def test_compressed_input(tmp_path, opener, suffix):
    p = tmp_path / f"x.fasta{suffix}"
    with opener(p, "wt") as fh:
        fh.write(">a\nacgt\n>b\nTTTT\n")
    recs = list(read_fasta(p))
    assert [(r.id, r.sequence) for r in recs] == [("a", "ACGT"), ("b", "TTTT")]


def test_blank_lines_comments_and_spaces(tmp_path):
    p = tmp_path / "x.fa"
    p.write_text("; comment\n\n>a desc\nAC GT\n\nNN\n")
    (rec,) = read_fasta(p)
    assert rec.sequence == "ACGTNN"


def test_not_fasta_raises(tmp_path):
    p = tmp_path / "x.fa"
    p.write_text("hello world\n")
    with pytest.raises(FastaFormatError):
        list(read_fasta(p))


def test_empty_file_yields_nothing(tmp_path):
    p = tmp_path / "x.fa"
    p.write_text("")
    assert list(read_fasta(p)) == []


def test_parse_header():
    assert parse_header("id1 some desc") == ("id1", "some desc")
    assert parse_header("id1") == ("id1", "")


@pytest.mark.parametrize("name,ok", [
    ("a.fasta", True), ("a.FA", True), ("a.faa.gz", True), ("a.fna.bz2", True),
    ("a.txt", False), ("a.csv", False),
])
def test_is_fasta_path(name, ok):
    assert is_fasta_path(name) is ok
