"""ORF enumeration vs ORFquant get_orfs ground truth."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from pyorfquant.orfs import find_orfs, orf_protein
from pyorfquant.sequence import translate

REF = Path(__file__).parents[1] / "data" / "reference"


def _load_ref():
    orfs = REF / "ref_get_orfs.tsv"
    seqs = REF / "ref_get_orfs_seqs.tsv"
    if not orfs.exists() or not seqs.exists():
        pytest.skip("run scripts/dump_orfquant_ref.R to generate get_orfs fixtures")
    return (pd.read_csv(orfs, sep="\t"),
            pd.read_csv(seqs, sep="\t").set_index("seq_name")["sequence"].to_dict())


@pytest.mark.groundtruth
def test_find_orfs_matches_orfquant():
    ref, seqs = _load_ref()
    for name, seq in seqs.items():
        got = find_orfs(name, seq, start_codons=("ATG",), get_all_starts=True)
        exp = ref[ref["seq_name"] == name]
        got_set = set(zip(got["start"], got["end"], strict=True))
        exp_set = set(zip(exp["start"], exp["end"], strict=True))
        assert got_set == exp_set, f"{name}: {got_set} != {exp_set}"


@pytest.mark.groundtruth
def test_find_orfs_frames_match():
    ref, seqs = _load_ref()
    for name, seq in seqs.items():
        got = find_orfs(name, seq, start_codons=("ATG",), get_all_starts=True)
        exp = ref[ref["seq_name"] == name]
        merged = got.merge(exp, on=["start", "end"], suffixes=("_got", "_exp"))
        assert (merged["frame_got"] == merged["frame_exp"]).all()


def test_stop_excluded_and_width_multiple_of_3():
    # ATG AAA CCC GGG TAA -> ORF 4-15, width 12, stop excluded
    orfs = find_orfs("t", "GGGATGAAACCCGGGTAACCC")
    row = orfs.iloc[0]
    assert (row.start, row.end) == (4, 15)
    assert (row.end - row.start + 1) % 3 == 0


def test_no_downstream_stop_is_dropped():
    assert find_orfs("t", "ATGAAACCCGGGAAA").empty


def test_near_cognate_starts_optional():
    # CTG start only found when near-cognate starts are enabled
    seq = "GGCTGAAACCCTAAG"  # CTG at pos 3
    assert find_orfs("t", seq, start_codons=("ATG",)).empty
    got = find_orfs("t", seq, start_codons=("ATG", "CTG", "GTG", "TTG"))
    assert not got.empty


def test_orf_protein_no_trailing_stop():
    seq = "GGGATGAAACCCGGGTAACCC"
    prot = orf_protein(seq, 4, 15)
    assert prot == translate("ATGAAACCCGGG")
    assert "*" not in prot
