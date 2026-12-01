import csv
import gzip
import shutil

import pytest

from fasta2any import __version__
from fasta2any.cli import main, output_stem


def read_csv(path, delimiter=","):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


def run(*args):
    return main([str(a) for a in args])


def test_default_csv_next_to_input(small_fasta):
    assert run(small_fasta, "-q") == 0
    assert (small_fasta.parent / "small.csv").exists()


def test_multiple_formats_to_folder(small_fasta, tmp_path):
    out = tmp_path / "out"
    assert run(small_fasta, "-f", "csv,tsv,excel,txt,json,md", "-o", f"{out}/", "-q") == 0
    for ext in ("csv", "tsv", "xlsx", "txt", "json", "md"):
        assert (out / f"small.{ext}").exists()


def test_all_formats(small_fasta, tmp_path):
    assert run(small_fasta, "-f", "all", "-o", tmp_path / "all", "-q") == 0
    assert len(list((tmp_path / "all").iterdir())) == 6


def test_format_from_output_extension(small_fasta, tmp_path):
    assert run(small_fasta, "-o", tmp_path / "report.xlsx", "-q") == 0
    assert (tmp_path / "report.xlsx").exists()


def test_gzip_input(examples, tmp_path):
    assert run(examples / "genes.fasta.gz", "-o", tmp_path / "g.tsv", "-q") == 0
    rows = read_csv(tmp_path / "g.tsv", "\t")
    assert len(rows) == 6


def test_batch_directory_recursive(examples, tmp_path):
    data = tmp_path / "data"
    (data / "sub").mkdir(parents=True)
    shutil.copy(examples / "genes.fasta", data)
    shutil.copy(examples / "proteins.faa", data / "sub")
    (data / "notes.txt").write_text("not fasta")
    out = tmp_path / "out"
    assert run(data, "-r", "-f", "csv", "-o", out, "-q") == 0
    assert sorted(p.name for p in out.iterdir()) == ["genes.csv", "proteins.csv"]


def test_batch_non_recursive_skips_subfolders(examples, tmp_path):
    data = tmp_path / "data"
    (data / "sub").mkdir(parents=True)
    shutil.copy(examples / "proteins.faa", data / "sub")
    shutil.copy(examples / "rna.fasta", data)
    out = tmp_path / "out"
    assert run(data, "-o", out, "-q") == 0
    assert [p.name for p in out.iterdir()] == ["rna.csv"]


def test_combine(examples, tmp_path):
    out = tmp_path / "all.csv"
    assert run(examples / "genes.fasta", examples / "proteins.faa", "--combine", "-o", out, "-q") == 0
    rows = read_csv(out)
    assert len(rows) == 9
    assert {r["source_file"] for r in rows} == {"genes.fasta", "proteins.faa"}


def test_filters_and_columns(examples, tmp_path):
    out = tmp_path / "f.csv"
    assert run(examples / "genes.fasta", "--min-length", 100, "--unique", "--orf", "--translate",
               "--revcomp", "--no-sequence", "-o", out, "-q") == 0
    rows = read_csv(out)
    assert all(int(r["length"]) >= 100 for r in rows)
    assert "sequence" not in rows[0]
    orfs = {r["id"]: r for r in rows}
    assert orfs["contig_001"]["orf_protein"] == orfs["contig_006"]["orf_protein"]
    assert int(orfs["contig_001"]["orf_frame"]) > 0
    assert int(orfs["contig_006"]["orf_frame"]) < 0


def test_ids_file(examples, tmp_path):
    ids = tmp_path / "ids.txt"
    ids.write_text(">contig_002\ncontig_004 extra words\n")
    out = tmp_path / "ids.csv"
    assert run(examples / "genes.fasta", "--ids", ids, "-o", out, "-q") == 0
    assert [r["id"] for r in read_csv(out)] == ["contig_002", "contig_004"]


def test_stdout(small_fasta, capsys):
    assert run(small_fasta, "-f", "tsv", "-o", "-") == 0
    out = capsys.readouterr().out
    assert out.splitlines()[0].startswith("id\tdescription")
    assert len(out.splitlines()) == 5


def test_summary_printed(small_fasta, tmp_path, capsys):
    run(small_fasta, "--summary", "-o", tmp_path / "x.csv", "-q")
    err = capsys.readouterr().err
    assert "N50" in err and "total_length" in err


def test_single_file_output_with_many_targets_errors(small_fasta, tmp_path):
    with pytest.raises(SystemExit):
        run(small_fasta, "-f", "csv,tsv", "-o", tmp_path / "x.csv")


def test_missing_input_errors(tmp_path):
    with pytest.raises(SystemExit):
        run(tmp_path / "nope.fasta")


def test_bad_fasta_returns_1(tmp_path):
    bad = tmp_path / "bad.fasta"
    bad.write_text("not a fasta\n")
    assert run(bad, "-o", tmp_path / "bad.csv", "-q") == 1


def test_fasta_output_does_not_overwrite_input(small_fasta):
    assert run(small_fasta, "-f", "fasta", "--min-length", 9, "-q") == 0
    assert (small_fasta.parent / "small.converted.fasta").exists()
    assert ">seq1" in small_fasta.read_text()


def test_version(capsys):
    with pytest.raises(SystemExit):
        run("--version")
    assert __version__ in capsys.readouterr().out


@pytest.mark.parametrize("name,stem", [
    ("a.fasta", "a"), ("a.fa.gz", "a"), ("reads.v2.fna.bz2", "reads.v2"), ("x.seq", "x"),
])
def test_output_stem(name, stem):
    assert output_stem(name) == stem


def test_gzip_written_by_python(tmp_path):
    p = tmp_path / "z.fa.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(">z\nACGT\n")
    assert run(p, "-o", tmp_path / "z.csv", "-q") == 0
