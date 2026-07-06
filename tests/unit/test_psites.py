"""Splice-aware P-site placement."""

from __future__ import annotations

from pyorfquant.psites import (
    aligned_length,
    cigar_match_blocks,
    has_indel,
    place_psite,
)


def test_cigar_match_blocks_unspliced():
    assert cigar_match_blocks("30M", 100) == [(100, 129)]


def test_cigar_match_blocks_spliced():
    # 12M100N18M starting at 100 -> blocks 100-111 and 212-229
    assert cigar_match_blocks("12M100N18M", 100) == [(100, 111), (212, 229)]


def test_cigar_soft_clip_ignored():
    assert cigar_match_blocks("3S27M", 100) == [(100, 126)]
    assert aligned_length("3S27M") == 27


def test_has_indel():
    assert has_indel("10M2I18M")
    assert has_indel("10M2D18M")
    assert not has_indel("12M100N18M")


def test_place_psite_unspliced_plus():
    # offset 12 into a 30M read at 100 -> 112
    assert place_psite([(100, 129)], "+", 12) == 112


def test_place_psite_unspliced_minus():
    # minus strand: 5' end is the genomic right end (129); offset 12 -> 117
    assert place_psite([(100, 129)], "-", 12) == 117


def test_place_psite_spliced_plus_first_block():
    blocks = [(100, 111), (212, 229)]  # 12M100N18M
    assert place_psite(blocks, "+", 5) == 105  # within first block


def test_place_psite_spliced_plus_second_block():
    blocks = [(100, 111), (212, 229)]  # first block width 12
    # offset 12 lands at start of the second block
    assert place_psite(blocks, "+", 12) == 212
    assert place_psite(blocks, "+", 14) == 214


def test_place_psite_spliced_minus():
    # minus strand: 5' end is genomic 229; first (in tx order) block is 212-229
    blocks = [(100, 111), (212, 229)]
    assert place_psite(blocks, "-", 5) == 224  # 229 - 5
    # offset 18 exhausts the 18-wide second-in-genome/first-in-tx block -> next
    assert place_psite(blocks, "-", 18) == 111  # end of 100-111 block


def test_place_psite_offset_beyond_read():
    assert place_psite([(100, 109)], "+", 50) is None
