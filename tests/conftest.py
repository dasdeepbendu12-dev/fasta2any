from pathlib import Path

import pytest

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"


@pytest.fixture
def examples():
    return EXAMPLES


@pytest.fixture
def small_fasta(tmp_path):
    p = tmp_path / "small.fasta"
    p.write_text(
        ">seq1 first test sequence\nATGC\nGGCC\n"
        ">seq2\nATATATAT\n"
        ">prot1 a protein\nMKWVTFISLLLLFSSAYS\n"
        ">seq3 duplicate of seq2\nATATATAT\n"
    )
    return p
