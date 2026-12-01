"""Command line interface: ``fasta2any``."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from . import __version__
from .analysis import summary_statistics
from .core import Options, iter_rows
from .parser import COMPRESSED_EXTENSIONS, FASTA_EXTENSIONS, FastaFormatError, is_fasta_path
from .writers import FORMATS, normalize_format, write

ALL_FORMATS = ["csv", "tsv", "xlsx", "txt", "json", "md"]

EPILOG = """\
examples:
  fasta2any genes.fasta                       # -> genes.csv
  fasta2any genes.fasta -f xlsx               # -> genes.xlsx (Sequences, Summary, chart)
  fasta2any genes.fasta -f csv,tsv,xlsx,txt   # several formats at once
  fasta2any genes.fa.gz -o report.xlsx        # gzip input, format from extension
  fasta2any data/ -r -f tsv -o out/           # batch convert a whole folder
  fasta2any data/*.fasta --combine -o all.csv # merge many files into one table
  fasta2any genes.fasta --min-length 300 --type DNA --translate --orf
  fasta2any proteins.faa --summary --no-sequence -f txt -o -
  cat genes.fasta | fasta2any - -f tsv -o -   # use in pipelines
"""


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="fasta2any",
        description="Convert FASTA files to CSV, TSV, Excel, TXT, JSON or Markdown "
                    "- with sequence statistics built in.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("inputs", nargs="+", metavar="INPUT",
                   help="FASTA file(s) or folder(s); .gz/.bz2/.xz accepted; '-' reads stdin")
    p.add_argument("-V", "--version", action="version", version=f"%(prog)s {__version__}")

    out = p.add_argument_group("output")
    out.add_argument("-f", "--format", default=None,
                     help="comma-separated: csv, tsv, xlsx (excel), txt, json, md, fasta, "
                          "or 'all' (default: from -o extension, else csv)")
    out.add_argument("-o", "--output", default=None,
                     help="output file, folder, or '-' for stdout "
                          "(default: next to each input file)")
    out.add_argument("-r", "--recursive", action="store_true",
                     help="search folders recursively")
    out.add_argument("--combine", action="store_true",
                     help="merge all inputs into one table (adds a source_file column)")
    out.add_argument("--summary", action="store_true",
                     help="print summary statistics (N50, GC%%, ...) to the terminal")
    out.add_argument("-q", "--quiet", action="store_true", help="no progress messages")

    cols = p.add_argument_group("extra columns")
    cols.add_argument("--no-sequence", action="store_true", help="omit the sequence column")
    cols.add_argument("--revcomp", action="store_true", help="add reverse complement")
    cols.add_argument("--translate", action="store_true",
                      help="add protein translation (standard genetic code)")
    cols.add_argument("--frame", type=int, default=1, choices=[1, 2, 3, -1, -2, -3],
                      help="reading frame for --translate (default: 1)")
    cols.add_argument("--orf", action="store_true",
                      help="add the longest ORF (both strands) and its protein")
    cols.add_argument("--composition", action="store_true",
                      help="add per-residue counts (count_A, count_C, ...)")
    cols.add_argument("--parse-headers", action="store_true",
                      help="split UniProt/NCBI headers into accession, organism, gene, ...")
    cols.add_argument("--md5", action="store_true", help="add an MD5 checksum per sequence")

    flt = p.add_argument_group("filters")
    flt.add_argument("--min-length", type=int, metavar="N", help="keep sequences >= N")
    flt.add_argument("--max-length", type=int, metavar="N", help="keep sequences <= N")
    flt.add_argument("--type", dest="seq_type", choices=["DNA", "RNA", "protein"],
                     type=lambda s: {"dna": "DNA", "rna": "RNA", "protein": "protein"}.get(s.lower(), s),
                     help="keep only this molecule type")
    flt.add_argument("--grep", metavar="REGEX", help="keep records whose header matches REGEX")
    flt.add_argument("--ids", metavar="FILE", help="keep only IDs listed in FILE (one per line)")
    flt.add_argument("--unique", action="store_true", help="drop duplicate sequences")
    return p


def collect_inputs(inputs: list[str], recursive: bool) -> list[Path | str]:
    files: list[Path | str] = []
    for item in inputs:
        if item == "-":
            files.append("-")
            continue
        path = Path(item)
        if path.is_dir():
            pattern = "**/*" if recursive else "*"
            found = sorted(f for f in path.glob(pattern) if f.is_file() and is_fasta_path(f))
            if not found:
                print(f"warning: no FASTA files found in {path}", file=sys.stderr)
            files.extend(found)
        elif path.is_file():
            files.append(path)
        else:
            raise FileNotFoundError(f"input not found: {item}")
    return files


def output_stem(path: Path | str) -> str:
    if path == "-":
        return "stdin"
    name = Path(path).name
    for ext in COMPRESSED_EXTENSIONS:
        if name.lower().endswith(ext):
            name = name[: -len(ext)]
    for ext in FASTA_EXTENSIONS:
        if name.lower().endswith(ext):
            return name[: -len(ext)]
    return Path(name).stem


def resolve_formats(arg: str | None, output: str | None) -> list[str]:
    if arg:
        if arg.strip().lower() == "all":
            return list(ALL_FORMATS)
        return list(dict.fromkeys(normalize_format(f.strip()) for f in arg.split(",") if f.strip()))
    if output and output != "-" and Path(output).suffix:
        return [normalize_format(Path(output).suffix)]
    return ["csv"]


def _tick() -> str:
    """A check mark if the terminal can show it, else plain ASCII (e.g. Windows cp1252)."""
    try:
        "\u2714".encode(sys.stderr.encoding or "ascii")
        return "\u2714"
    except (UnicodeEncodeError, LookupError):
        return "OK"


def print_summary(label: str, stats: dict) -> None:
    print(f"\n  Summary: {label}", file=sys.stderr)
    for key, value in stats.items():
        print(f"    {key:<20} {'' if value is None else value}", file=sys.stderr)


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        formats = resolve_formats(args.format, args.output)
        files = collect_inputs(args.inputs, args.recursive)
    except (ValueError, FileNotFoundError) as exc:
        parser.error(str(exc))
    if not files:
        parser.error("no input files to convert")

    ids = None
    if args.ids:
        ids = {line.split()[0].lstrip(">") for line in Path(args.ids).read_text().splitlines()
               if line.strip()}

    opts = Options(
        include_sequence=not args.no_sequence,
        revcomp=args.revcomp,
        translate=args.translate,
        frame=args.frame,
        orf=args.orf,
        composition=args.composition,
        parse_headers=args.parse_headers,
        checksum=args.md5,
        min_length=args.min_length,
        max_length=args.max_length,
        id_pattern=args.grep,
        ids=ids,
        seq_type=args.seq_type,
        unique=args.unique,
        source=args.combine,
    )

    groups: list[tuple[str, list[Path | str]]]
    if args.combine:
        groups = [("combined", files)]
    else:
        groups = [(output_stem(f), [f]) for f in files]

    out = args.output
    single_target = len(groups) == 1 and len(formats) == 1
    out_is_file = out is not None and (out == "-" or (not Path(out).is_dir() and bool(Path(out).suffix)))
    if out_is_file and not single_target:
        parser.error("-o points to a single file but several outputs would be produced; "
                     "give a folder instead (e.g. -o results/)")

    log = (lambda *a: None) if args.quiet or out == "-" else (lambda msg: print(msg, file=sys.stderr))
    failures = 0
    for stem, group in groups:
        try:
            rows = list(iter_rows(group, opts))
        except (FastaFormatError, OSError, UnicodeDecodeError) as exc:
            print(f"error: {group[0]}: {exc}", file=sys.stderr)
            failures += 1
            continue
        stats = summary_statistics(rows)
        for fmt in formats:
            if out_is_file:
                target: Path | str = out
            else:
                if out:
                    folder = Path(out)
                elif group[0] != "-" and not args.combine:
                    folder = Path(group[0]).parent
                else:
                    folder = Path.cwd()
                target = folder / f"{stem}{FORMATS[fmt]}"
                if target in [Path(g) for g in group if g != "-"]:
                    target = folder / f"{stem}.converted{FORMATS[fmt]}"
            try:
                write(rows, target, fmt, stats=stats)
            except (ValueError, OSError, RuntimeError) as exc:
                print(f"error: {exc}", file=sys.stderr)
                failures += 1
                continue
            src = "combined input" if args.combine else str(group[0])
            log(f"  {_tick()} {src} -> {target}  ({len(rows)} sequences)")
        if args.summary:
            print_summary(stem, stats)
    return 1 if failures else 0


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
