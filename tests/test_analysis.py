import pytest

from fasta2any import analysis as an


@pytest.mark.parametrize("seq,expected", [
    ("ATGCGTACGT", "DNA"),
    ("AUGCGUACGU", "RNA"),
    ("ACGTACGTACGTACGTNNRY", "DNA"),
    ("ACGTNNNNRY", "DNA"),
    ("KRSDKRSD", "protein"),
    ("MKWVTFISLLLLFSSAYS", "protein"),
    ("", "unknown"),
    ("ACGT-ACGT", "DNA"),
])
def test_detect_type(seq, expected):
    assert an.detect_type(seq) == expected


def test_gc_content():
    assert an.gc_content("GGCC") == 100.0
    assert an.gc_content("ATGC") == 50.0
    assert an.gc_content("ATGCNN") == 50.0  # N ignored
    assert an.gc_content("NNNN") is None


def test_gc_skew():
    assert an.gc_skew("GGGC") == 0.5
    assert an.gc_skew("AAAA") is None


def test_reverse_complement():
    assert an.reverse_complement("ATGCN") == "NGCAT"
    assert an.reverse_complement("AUGC", "RNA") == "GCAU"
    assert an.reverse_complement("ACGTRY") == "RYACGT"


def test_translate():
    assert an.translate("ATGGCCTAA") == "MA*"
    assert an.translate("ATGGCCTAA", to_stop=True) == "MA"
    assert an.translate("AUGGCC") == "MA"
    assert an.translate("ATGNNNTAA") == "MX*"
    assert an.translate("TTAGGCCAT", frame=-1) == "MA*"
    assert an.translate("CATGGCC", frame=2) == "MA"
    with pytest.raises(ValueError):
        an.translate("ATG", frame=4)


def test_codon_table_complete():
    assert len(an.CODON_TABLE) == 64
    assert an.CODON_TABLE["TGG"] == "W"
    assert an.CODON_TABLE["TGA"] == "*"


def test_longest_orf_forward_and_reverse():
    fwd = "CC" + "ATGAAAGGGTTTTAA" + "CC"
    frame, start, end, prot = an.longest_orf(fwd)
    assert (frame, start, end, prot) == (3, 3, 17, "MKGF")
    rev = an.reverse_complement(fwd)
    frame, start, end, prot = an.longest_orf(rev)
    assert frame < 0 and prot == "MKGF"
    assert an.reverse_complement(rev[start - 1:end]) == "ATGAAAGGGTTTTAA"
    assert an.longest_orf("CCCCCC") is None


def test_molecular_weight():
    # single amino acid: free glycine
    assert an.molecular_weight("G", "protein") == 75.07
    # dipeptide loses one water
    assert an.molecular_weight("GG", "protein") == round(2 * 75.0666 - 18.0153, 2)
    assert an.molecular_weight("ATGC", "DNA") == pytest.approx(1253.8, abs=0.1)
    assert an.molecular_weight("NNNN", "DNA") is None


def test_gravy():
    assert an.gravy("II") == 4.5
    assert an.gravy("") is None


def test_composition_and_md5():
    assert an.composition("aacg") == {"A": 2, "C": 1, "G": 1}
    assert an.md5("acgt") == an.md5("ACGT")


def test_n50():
    assert an.n50([2, 3, 4, 5, 6, 7, 8, 9, 10]) == (8, 3)
    assert an.n50([]) == (0, 0)


def test_parse_uniprot_header():
    f = an.parse_header_fields(
        "sp|P69905|HBA_HUMAN",
        "Hemoglobin subunit alpha OS=Homo sapiens OX=9606 GN=HBA1 PE=1 SV=2",
    )
    assert f["database"] == "Swiss-Prot"
    assert f["accession"] == "P69905"
    assert f["entry_name"] == "HBA_HUMAN"
    assert f["protein_name"] == "Hemoglobin subunit alpha"
    assert f["organism"] == "Homo sapiens"
    assert f["taxonomy_id"] == "9606"
    assert f["gene"] == "HBA1"


def test_parse_ncbi_headers():
    f = an.parse_header_fields("gi|4504349|ref|NP_000509.1|", "hemoglobin subunit beta [Homo sapiens]")
    assert f["gi"] == "4504349"
    assert f["ref"] == "NP_000509.1"
    assert f["organism"] == "Homo sapiens"
    f = an.parse_header_fields("lcl|ORF1", "[gene=HBB] [protein=beta globin]")
    assert f["gene"] == "HBB" and f["protein"] == "beta globin"


def test_summary_statistics():
    rows = [
        {"type": "DNA", "length": 4, "_sequence": "GGCC"},
        {"type": "DNA", "length": 4, "_sequence": "AATT"},
        {"type": "protein", "length": 10, "_sequence": "M" * 10},
    ]
    s = an.summary_statistics(rows)
    assert s["sequences"] == 3
    assert s["total_length"] == 18
    assert s["overall_gc_content"] == 50.0
    assert s["DNA_sequences"] == 2 and s["protein_sequences"] == 1
    assert an.summary_statistics([]) == {"sequences": 0}
