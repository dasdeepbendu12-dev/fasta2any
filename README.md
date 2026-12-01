<div align="center">

# 🧬 fasta2any

**Turn any FASTA file into a clean CSV, TSV, Excel, TXT, JSON or Markdown table, with the sequence statistics you actually need already calculated.**

[![CI](https://github.com/dasdeepbendu12-dev/fasta2any/actions/workflows/ci.yml/badge.svg)](https://github.com/dasdeepbendu12-dev/fasta2any/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/python-3.9%20%7C%203.10%20%7C%203.11%20%7C%203.12%20%7C%203.13-blue)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
![Code style: ruff](https://img.shields.io/badge/lint-ruff-orange)
![Dependencies](https://img.shields.io/badge/dependencies-1%20(openpyxl)-brightgreen)

`>header` + `ACGT...` &nbsp;➜&nbsp; 📊 spreadsheet you can sort, filter and share

[Quick start](#-quick-start) •
[Features](#-features) •
[Examples](#-examples) •
[Output columns](#-output-columns) •
[Python API](#-python-api) •
[FAQ](#-faq)

</div>

---

## ✨ Why fasta2any?

FASTA is great for tools and painful for people. Opening a genome assembly or a protein set in Excel, sharing results with a lab mate, or filtering sequences by length usually means writing a one-off script. **fasta2any** does it in one command:

```bash
fasta2any my_sequences.fasta -f xlsx
```

…and you get a formatted Excel workbook with every sequence, its length, GC content, molecular weight and more, plus a **Summary** sheet (N50, total length, GC%) and a **length-distribution chart**.

- 🚀 **One command, many formats**: CSV, TSV, Excel, TXT, JSON, Markdown and filtered FASTA
- 🧪 **Bioinformatics built in**: GC content, GC skew, molecular weight, GRAVY, ORFs, translation, reverse complement
- 🔍 **Smart**: auto-detects DNA / RNA / protein and parses UniProt and NCBI headers
- 📁 **Batch ready**: convert whole folders, recurse into sub-folders, or merge everything into one table
- 🗜️ **Reads compressed files**: `.gz`, `.bz2`, `.xz`, detected automatically
- 🪶 **Lightweight**: pure Python, one dependency (`openpyxl`, only used for Excel)

---

## 🚀 Quick start

### 1. Install

```bash
pip install git+https://github.com/dasdeepbendu12-dev/fasta2any.git
```

Or from a clone (recommended if you want to run the tests):

```bash
git clone https://github.com/dasdeepbendu12-dev/fasta2any.git
cd fasta2any
pip install -e .
```

### 2. Convert

```bash
fasta2any examples/genes.fasta            # ➜ examples/genes.csv
fasta2any examples/genes.fasta -f xlsx    # ➜ examples/genes.xlsx
fasta2any examples/genes.fasta -f all     # ➜ csv, tsv, xlsx, txt, json and md at once
```

That's it. Run `fasta2any --help` any time for the full option list with examples.

> 💡 `python -m fasta2any ...` works too, handy if the `fasta2any` script is not on your PATH.

---

## 🧰 Features

### Output formats

| Format | Flag | Best for |
|---|---|---|
| **CSV** | `-f csv` (default) | Excel, R, pandas, Google Sheets |
| **TSV** | `-f tsv` | Unix tools (`cut`, `awk`, `sort`), R, sequences containing commas |
| **Excel** | `-f xlsx` / `-f excel` | Sharing with collaborators: styled headers, filters, frozen header row, Summary sheet, length chart |
| **TXT** | `-f txt` | Human-readable aligned table with a summary header |
| **JSON** | `-f json` | Web apps and pipelines (`{"summary": …, "sequences": […]}`) |
| **Markdown** | `-f md` | Reports, GitHub issues, lab notebooks |
| **FASTA** | `-f fasta` | Saving a filtered subset back to FASTA (wrapped at 60 columns) |

Combine them freely: `-f csv,xlsx,txt`, or use `-f all`.

### Sequence analysis

| Column / feature | DNA | RNA | Protein | Flag |
|---|:---:|:---:|:---:|---|
| ID and description (split from the header) | ✅ | ✅ | ✅ | always |
| Molecule type auto-detection | ✅ | ✅ | ✅ | always |
| Length | ✅ | ✅ | ✅ | always |
| GC content (%) and GC skew | ✅ | ✅ | – | always |
| Ambiguous base count (`N`) | ✅ | ✅ | – | always |
| Molecular weight (Da) | ✅ | ✅ | ✅ | always |
| GRAVY hydropathy score | – | – | ✅ | always |
| Reverse complement (IUPAC aware) | ✅ | ✅ | – | `--revcomp` |
| Translation (standard code, any frame) | ✅ | ✅ | – | `--translate [--frame -3..3]` |
| Longest ORF on both strands | ✅ | ✅ | – | `--orf` |
| Residue composition counts | ✅ | ✅ | ✅ | `--composition` |
| MD5 checksum | ✅ | ✅ | ✅ | `--md5` |
| UniProt / NCBI header parsing | ✅ | ✅ | ✅ | `--parse-headers` |

### Filtering

| Filter | Example |
|---|---|
| Minimum / maximum length | `--min-length 500 --max-length 10000` |
| Molecule type | `--type DNA` · `--type RNA` · `--type protein` |
| Header regex | `--grep "Homo sapiens"` · `--grep "^NM_"` |
| ID list file | `--ids wanted_ids.txt` (one ID per line, `>` optional) |
| Remove duplicate sequences | `--unique` |

### Dataset summary statistics

Printed with `--summary`, written to the **Summary** sheet in Excel, to the header of TXT files, and to the `summary` key in JSON:

`sequences` · `total_length` · `min/max/mean/median_length` · **`N50` / `L50`** · `N90` / `L90` · `overall_gc_content` · counts per molecule type

---

## 📚 Examples

### Convert one file to several formats

```bash
fasta2any genes.fasta -f csv,tsv,xlsx,txt -o results/
```
```
  ✔ genes.fasta -> results/genes.csv  (6 sequences)
  ✔ genes.fasta -> results/genes.tsv  (6 sequences)
  ✔ genes.fasta -> results/genes.xlsx  (6 sequences)
  ✔ genes.fasta -> results/genes.txt  (6 sequences)
```

### Pick the format from the output name

```bash
fasta2any assembly.fa.gz -o assembly_report.xlsx
```

### Batch-convert a folder

```bash
fasta2any my_project/ -r -f tsv -o converted/
```
Finds every `.fasta .fa .fna .ffn .faa .frn .fas .fsa .seq` file (compressed or not) in `my_project/` and all sub-folders, and writes one TSV per file.

### Merge many files into one table

```bash
fasta2any sample_*.fasta --combine -o all_samples.xlsx
```
Adds a `source_file` column so you can still tell the samples apart.

### Assembly QC in one line

```bash
fasta2any examples/genes.fasta --no-sequence --summary -f txt -o -
```
```
  Summary: genes
    sequences            6
    total_length         1460
    N50                  343
    L50                  2
    overall_gc_content   47.01
    ...
```

### Find genes: translation and ORFs

```bash
fasta2any genes.fasta --orf --translate --revcomp -f xlsx
```
Adds `translation`, `reverse_complement`, `orf_frame`, `orf_start`, `orf_end`, `orf_protein_length` and `orf_protein` columns. Negative frames mean the ORF is on the reverse strand; coordinates are always 1-based on the forward strand.

### Tidy up UniProt downloads

```bash
fasta2any uniprot_human.fasta --parse-headers --no-sequence -f csv
```
```
id,description,database,accession,entry_name,protein_name,organism,taxonomy_id,gene,...,length,molecular_weight,gravy
sp|P69905|HBA_HUMAN,...,Swiss-Prot,P69905,HBA_HUMAN,Hemoglobin subunit alpha,Homo sapiens,9606,HBA1,...,142,15257.36,0.0479
```

### Extract a subset back to FASTA

```bash
fasta2any reads.fasta --ids keep.txt --unique -f fasta -o subset.fasta
```

### Use it in a pipeline

```bash
zcat big.fa.gz | fasta2any - -f tsv -o - --no-sequence | sort -t$'\t' -k4,4nr | head
```

Ready-made inputs live in [`examples/`](examples) and sample outputs in [`examples/output/`](examples/output).

---

## 📋 Output columns

| Column | Meaning |
|---|---|
| `id` | First word of the header |
| `description` | Rest of the header |
| `type` | `DNA`, `RNA`, `protein` or `unknown` |
| `length` | Number of residues |
| `gc_content` | (G+C) / (A+C+G+T+U) × 100; ambiguous bases ignored |
| `gc_skew` | (G−C) / (G+C) |
| `n_count` | Number of `N` bases |
| `molecular_weight` | Average mass in Daltons (single strand for nucleic acids) |
| `gravy` | Kyte–Doolittle grand average of hydropathy (proteins) |
| `sequence` | The sequence itself (drop it with `--no-sequence`) |
| `source_file` | Input file name (with `--combine`) |
| *optional* | `reverse_complement`, `translation`, `orf_*`, `count_<residue>`, `md5`, parsed header fields |

---

## 🐍 Python API

```python
from fasta2any import Options, convert, iter_rows, read_fasta, gc_content, translate

# One-liner conversion (format taken from the extension)
stats = convert("genes.fasta", "genes.xlsx", opts=Options(orf=True, parse_headers=True))
print(stats["N50"], stats["overall_gc_content"])

# Work with the rows yourself, e.g. in pandas
import pandas as pd
df = pd.DataFrame(iter_rows(["genes.fasta"], Options(min_length=100))).drop(columns="_sequence")

# Low-level helpers
for rec in read_fasta("genes.fasta.gz"):
    print(rec.id, len(rec), gc_content(rec.sequence), translate(rec.sequence)[:10])
```

---

## 🧪 Development

```bash
git clone https://github.com/dasdeepbendu12-dev/fasta2any.git
cd fasta2any
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -e ".[dev]"
pytest            # 67 tests
ruff check .      # lint
```

CI runs the test suite on Python 3.9 to 3.13 (Linux) plus Windows and macOS on every push and pull request.

### Project layout

```
fasta2any/
├── src/fasta2any/
│   ├── parser.py     # streaming FASTA reader (.gz/.bz2/.xz/stdin)
│   ├── analysis.py   # GC, MW, ORFs, translation, header parsing, N50 …
│   ├── core.py       # filtering + row building (Options, iter_rows, convert)
│   ├── writers.py    # CSV / TSV / XLSX / TXT / JSON / MD / FASTA writers
│   └── cli.py        # the `fasta2any` command
├── tests/            # pytest suite
├── examples/         # sample FASTA inputs and outputs
└── .github/workflows/ci.yml
```

---

## ❓ FAQ

<details>
<summary><b>How is DNA vs RNA vs protein decided?</b></summary>

A sequence is nucleic acid when every character is a valid IUPAC nucleotide code and at least half are A/C/G/T/U/N. It is RNA if it contains U but no T. Everything else is protein. Filter with `--type` if you want to be strict.
</details>

<details>
<summary><b>My sequence is longer than 32,767 characters. What happens in Excel?</b></summary>

Excel cells hold at most 32,767 characters, so longer sequences are truncated in the `.xlsx` file and end with `...[truncated]`. All statistics are still computed on the full sequence. Use CSV/TSV, or `--no-sequence`, for chromosomes and long contigs.
</details>

<details>
<summary><b>How accurate is the molecular weight?</b></summary>

It uses average residue masses (the same approach as Biopython and ExPASy), e.g. human haemoglobin alpha comes out at 15,257 Da versus 15,258 Da on UniProt. Ambiguous residues are skipped, so sequences containing them give a lower bound.
</details>

<details>
<summary><b>Will it overwrite my input file?</b></summary>

No. If an output path would equal an input path (for example `-f fasta` next to the source), the output is renamed to `name.converted.fasta`.
</details>

<details>
<summary><b>Can it handle big files?</b></summary>

Parsing is streaming and memory-light, but the table for one output is held in memory so that column headers and summary stats can be written. Multi-gigabyte read sets are better handled with `--no-sequence`, or with dedicated tools like `seqkit`.
</details>

---

## 🤝 Contributing

Issues and pull requests are welcome. Please add a test for any new feature and run `pytest` and `ruff check .` before opening a PR.

## 📄 License

[MIT](LICENSE): free for academic and commercial use.

<div align="center">

Made with ☕ and 🧬 for everyone who has ever opened a FASTA file in Notepad.

</div>
