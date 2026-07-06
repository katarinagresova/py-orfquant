"""Sequence utilities: revcomp, translation, genetic codes."""

from __future__ import annotations

from pyorfquant.sequence import genetic_code, revcomp, translate


def test_revcomp():
    assert revcomp("ATGC") == "GCAT"
    assert revcomp("AAAN") == "NTTT"


def test_translate_standard():
    assert translate("ATGAAATAA") == "MK*"
    assert translate("ATGAAATAA", to_stop=True) == "MK"
    # trailing partial codon dropped
    assert translate("ATGAA") == "M"


def test_translate_stops():
    assert translate("TAATAGTGA") == "***"


def test_mito_code_differs():
    # vertebrate mito: TGA -> W (not stop), ATA -> M
    assert translate("TGA", table_id="2") == "W"
    assert translate("ATA", table_id="2") == "M"
    assert translate("TGA", table_id="1") == "*"


def test_fuzzy_codon_resolution():
    # GCN always Ala regardless of N -> resolvable
    assert translate("GCN") == "A"
    # ambiguous across amino acids -> X
    assert translate("NNN") == "X"


def test_genetic_code_tables():
    assert genetic_code("1")["ATG"] == "M"
    assert genetic_code("2")["AGA"] == "*"
    assert genetic_code("5")["AGA"] == "S"
