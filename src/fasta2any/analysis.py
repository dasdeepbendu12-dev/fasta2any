"""Sequence analysis helpers: type detection, GC content, molecular weight,
reverse complement, translation, header parsing and summary statistics."""

from __future__ import annotations

import hashlib
import re
import statistics
from collections import Counter
from collections.abc import Iterable, Sequence

DNA = "DNA"
RNA = "RNA"
PROTEIN = "protein"
UNKNOWN = "unknown"

NUCLEOTIDE_CHARS = set("ACGTUN")
IUPAC_NUCLEOTIDE = set("ACGTURYKMSWBDHVN")
GAP_CHARS = set("-.*")

# Average masses (Da) of nucleoside monophosphates; water removed per bond.
_DNA_WEIGHTS = {"A": 331.2218, "C": 307.1971, "G": 347.2212, "T": 322.2085}
_RNA_WEIGHTS = {"A": 347.2212, "C": 323.1965, "G": 363.2206, "U": 324.1813}
# Average masses (Da) of free amino acids.
_PROTEIN_WEIGHTS = {
    "A": 89.0932, "C": 121.1582, "D": 133.1027, "E": 147.1293, "F": 165.1891,
    "G": 75.0666, "H": 155.1546, "I": 131.1729, "K": 146.1876, "L": 131.1729,
    "M": 149.2113, "N": 132.1179, "O": 255.3134, "P": 115.1305, "Q": 146.1445,
    "R": 174.2010, "S": 105.0926, "T": 119.1192, "U": 168.0532, "V": 117.1463,
    "W": 204.2252, "Y": 181.1885,
}
_WATER = 18.0153

_COMPLEMENT = str.maketrans(
    "ACGTURYKMSWBDHVNacgturykmswbdhvn",
    "TGCAAYRMKSWVHDBNtgcaayrmkswvhdbn",
)
_RNA_COMPLEMENT = str.maketrans("ACGUacgu", "UGCAugca")

_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    a + b + c: _AMINO[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES)
    for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}

# Kyte-Doolittle hydropathy scale (used for GRAVY score).
_KYTE_DOOLITTLE = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}


def _clean(seq: str) -> str:
    return "".join(ch for ch in seq.upper() if ch not in GAP_CHARS)


def detect_type(seq: str) -> str:
    """Guess whether *seq* is DNA, RNA or protein.

    A sequence is called nucleotide when every residue is a valid IUPAC nucleotide
    code and at least half of them are A/C/G/T/U/N (so N-rich scaffolds stay DNA,
    while short peptides made of letters like K/R/S/D are still called protein).
    """
    s = _clean(seq)
    if not s:
        return UNKNOWN
    counts = Counter(s)
    core = sum(counts[c] for c in NUCLEOTIDE_CHARS)
    if core / len(s) >= 0.5 and set(counts) <= IUPAC_NUCLEOTIDE:
        if counts["U"] and not counts["T"]:
            return RNA
        return DNA
    return PROTEIN


def gc_content(seq: str) -> float | None:
    """GC percentage over unambiguous bases (A/C/G/T/U). ``None`` if none present."""
    s = seq.upper()
    gc = s.count("G") + s.count("C")
    total = gc + s.count("A") + s.count("T") + s.count("U")
    return round(100.0 * gc / total, 2) if total else None


def gc_skew(seq: str) -> float | None:
    """(G - C) / (G + C); ``None`` when there are no G or C bases."""
    s = seq.upper()
    g, c = s.count("G"), s.count("C")
    return round((g - c) / (g + c), 4) if g + c else None


def molecular_weight(seq: str, seq_type: str | None = None) -> float | None:
    """Approximate average molecular weight in Daltons (single strand for nucleic acids).

    Ambiguous / unknown residues are ignored, so the value is a lower bound for
    sequences containing them.
    """
    s = _clean(seq)
    seq_type = seq_type or detect_type(s)
    table = {DNA: _DNA_WEIGHTS, RNA: _RNA_WEIGHTS, PROTEIN: _PROTEIN_WEIGHTS}.get(seq_type)
    if not table:
        return None
    known = [table[ch] for ch in s if ch in table]
    if not known:
        return None
    return round(sum(known) - _WATER * (len(known) - 1), 2)


def reverse_complement(seq: str, seq_type: str | None = None) -> str:
    """Reverse complement of a DNA/RNA sequence (IUPAC aware)."""
    seq_type = seq_type or detect_type(seq)
    if seq_type == RNA:
        return seq.translate(_RNA_COMPLEMENT)[::-1]
    return seq.translate(_COMPLEMENT)[::-1]


def translate(seq: str, frame: int = 1, to_stop: bool = False) -> str:
    """Translate a nucleotide sequence with the standard genetic code.

    *frame* is 1, 2 or 3 (forward) or -1, -2, -3 (reverse strand).
    Codons containing ambiguous bases become ``X``.
    """
    if frame not in (1, 2, 3, -1, -2, -3):
        raise ValueError("frame must be one of 1, 2, 3, -1, -2, -3")
    s = _clean(seq).replace("U", "T")
    if frame < 0:
        s = reverse_complement(s, DNA)
    s = s[abs(frame) - 1:]
    protein = []
    for i in range(0, len(s) - 2, 3):
        aa = CODON_TABLE.get(s[i:i + 3], "X")
        if aa == "*" and to_stop:
            break
        protein.append(aa)
    return "".join(protein)


def longest_orf(seq: str, min_aa: int = 1) -> tuple[int, int, int, str] | None:
    """Find the longest ATG..stop open reading frame on both strands.

    Returns ``(frame, start, end, protein)`` with 1-based nucleotide coordinates on
    the forward strand, or ``None`` if no ORF is found.
    """
    s = _clean(seq).replace("U", "T")
    best: tuple[int, int, int, str] | None = None
    n = len(s)
    for strand in (1, -1):
        t = s if strand == 1 else reverse_complement(s, DNA)
        for offset in range(3):
            prot = translate(t[offset:], 1)
            for m in re.finditer(r"M[^*]*\*", prot):
                aa = m.group()[:-1]
                if len(aa) < min_aa or (best and len(aa) <= len(best[3])):
                    continue
                nt_start = offset + 3 * m.start()
                nt_end = offset + 3 * m.end()
                if strand == 1:
                    start, end = nt_start + 1, nt_end
                else:
                    start, end = n - nt_end + 1, n - nt_start
                best = (strand * (offset + 1), start, end, aa)
    return best


def gravy(seq: str) -> float | None:
    """Grand average of hydropathy (Kyte-Doolittle) for a protein sequence."""
    vals = [_KYTE_DOOLITTLE[c] for c in seq.upper() if c in _KYTE_DOOLITTLE]
    return round(sum(vals) / len(vals), 4) if vals else None


def composition(seq: str) -> dict[str, int]:
    """Residue counts, sorted alphabetically."""
    return dict(sorted(Counter(seq.upper()).items()))


def md5(seq: str) -> str:
    """MD5 checksum of the upper-cased sequence (handy for de-duplication)."""
    return hashlib.md5(seq.upper().encode()).hexdigest()


# ----------------------------------------------------------------------------
# Header parsing
# ----------------------------------------------------------------------------

_UNIPROT_RE = re.compile(r"^(sp|tr)\|([^|]+)\|(\S+)")
_UNIPROT_KEYS = {"OS": "organism", "OX": "taxonomy_id", "GN": "gene", "PE": "evidence", "SV": "version"}
_BRACKET_KV_RE = re.compile(r"\[(\w[\w ]*?)=([^\]]*)\]")
_BRACKET_ORG_RE = re.compile(r"\[([^\[\]=]+)\]\s*$")


def parse_header_fields(record_id: str, description: str) -> dict[str, str]:
    """Extract structured fields from common header styles.

    Supports UniProt (``sp|P69905|HBA_HUMAN ... OS=... OX=... GN=...``),
    NCBI pipe style (``gi|123|ref|NM_000518.5|``), NCBI protein
    (``... [Homo sapiens]``) and ``[key=value]`` tags (e.g. ``[gene=HBB]``).
    """
    fields: dict[str, str] = {}
    m = _UNIPROT_RE.match(record_id)
    if m:
        fields["database"] = "Swiss-Prot" if m.group(1) == "sp" else "TrEMBL"
        fields["accession"] = m.group(2)
        fields["entry_name"] = m.group(3)
        # Description runs until the first KEY= token.
        first_key = re.search(r"\s(?:OS|OX|GN|PE|SV)=", " " + description)
        fields["protein_name"] = (
            description[: first_key.start()].strip() if first_key else description
        )
        for key, value in re.findall(r"\b(OS|OX|GN|PE|SV)=(.+?)(?=\s(?:OS|OX|GN|PE|SV)=|$)", description):
            fields[_UNIPROT_KEYS[key]] = value.strip()
        return fields

    if "|" in record_id:
        parts = [p for p in record_id.split("|") if p]
        for i in range(0, len(parts) - 1, 2):
            fields[parts[i]] = parts[i + 1]
        fields.setdefault("accession", parts[-1])
    else:
        fields["accession"] = record_id

    for key, value in _BRACKET_KV_RE.findall(description):
        fields[key.strip()] = value.strip()
    m = _BRACKET_ORG_RE.search(description)
    if m:
        fields.setdefault("organism", m.group(1).strip())
    return fields


# ----------------------------------------------------------------------------
# Summary statistics
# ----------------------------------------------------------------------------


def n50(lengths: Sequence[int], fraction: float = 0.5) -> tuple[int, int]:
    """Return ``(N50, L50)`` (or Nx/Lx for another *fraction*)."""
    if not lengths:
        return 0, 0
    ordered = sorted(lengths, reverse=True)
    target = sum(ordered) * fraction
    running = 0
    for i, length in enumerate(ordered, 1):
        running += length
        if running >= target:
            return length, i
    return ordered[-1], len(ordered)


def summary_statistics(rows: Iterable[dict]) -> dict[str, object]:
    """Compute dataset-level statistics from analysed rows."""
    rows = list(rows)
    lengths = [r["length"] for r in rows]
    types = Counter(r["type"] for r in rows)
    stats: dict[str, object] = {"sequences": len(rows)}
    if not rows:
        return stats
    gc_num = gc_den = 0
    for r in rows:
        seq = r.get("_sequence", "")
        if r["type"] in (DNA, RNA):
            g = seq.count("G") + seq.count("C")
            gc_num += g
            gc_den += g + seq.count("A") + seq.count("T") + seq.count("U")
    n50_v, l50_v = n50(lengths)
    n90_v, l90_v = n50(lengths, 0.9)
    stats.update(
        {
            "total_length": sum(lengths),
            "min_length": min(lengths),
            "max_length": max(lengths),
            "mean_length": round(statistics.mean(lengths), 2),
            "median_length": statistics.median(lengths),
            "N50": n50_v,
            "L50": l50_v,
            "N90": n90_v,
            "L90": l90_v,
            "overall_gc_content": round(100 * gc_num / gc_den, 2) if gc_den else None,
        }
    )
    for t in (DNA, RNA, PROTEIN, UNKNOWN):
        if types.get(t):
            stats[f"{t}_sequences"] = types[t]
    return stats
