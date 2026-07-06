"""Stop-codon readthrough enumeration and detection."""

from __future__ import annotations

import numpy as np

from pyorfquant.readthrough import detect_readthrough, readthrough_region


def test_readthrough_region_finds_next_in_frame_stop():
    # ORF: ATG GCT GCT TAA (end=9, stop at 10-12), then GCT GCT GCT TAA ...
    seq = "ATGGCTGCTTAA" + "GCTGCTGCT" + "TAA" + "GGG"
    #      1        10-12  13......21   22-24
    region = readthrough_region(seq, orf_end=9)
    assert region == (13, 21)  # readthrough ORF up to (excl) the stop at 22-24


def test_readthrough_region_none_without_downstream_stop():
    seq = "ATGGCTTAA" + "GCTGCTGCTGCT"  # no in-frame stop after the ORF stop
    assert readthrough_region(seq, orf_end=6) is None


def test_detect_readthrough_periodic_signal():
    # ORF stop at 10-12; readthrough region 13..(next stop). Give frame-0 signal.
    seq = "ATGGCTGCTTAA" + "GCT" * 30 + "TAA" + "GGG"
    cov = np.zeros(len(seq))
    cov[[p - 1 for p in range(1, len(seq) + 1) if p % 3 == 1]] = 6.0
    hit = detect_readthrough(seq, orf_end=9, coverage=cov)
    assert hit is not None
    assert hit["start"] == 13
    assert hit["pval"] < 0.05


def test_detect_readthrough_no_signal():
    seq = "ATGGCTGCTTAA" + "GCT" * 30 + "TAA"
    cov = np.zeros(len(seq))  # no P-sites -> no readthrough
    assert detect_readthrough(seq, orf_end=9, coverage=cov) is None
