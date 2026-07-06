"""Quantification: unique-feature ratio, ORFs_pM, and total_Psites deconvolution."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from pyorfquant.quantify import (
    deconvolve_overlapping,
    orfs_pm,
    quantify_orfs,
    unique_feature_ratio,
)


def test_unique_feature_ratio_capped_at_one():
    assert unique_feature_ratio(np.array([5.0, 5.0]), np.array([2.0, 2.0])) == 1.0
    assert unique_feature_ratio(np.array([1.0]), np.array([1.0, 3.0])) == pytest.approx(0.5)
    assert np.isnan(unique_feature_ratio(np.array([]), np.array([1.0])))


def test_orfs_pm_length_normalised_to_1e6():
    pm = orfs_pm(np.array([100.0, 100.0]), np.array([100.0, 200.0]))
    assert pm.sum() == pytest.approx(1e6)
    # equal counts, half the length -> twice the density
    assert pm[0] == pytest.approx(2 * pm[1])


def test_quantify_orfs_single_orf_per_gene():
    orfs = pd.DataFrame({
        "orf_id": ["a", "b"], "transcript_id": ["t1", "t2"],
        "gene_id": ["g1", "g2"], "start": [1, 1], "end": [30, 60],
        "p_sites": [90.0, 60.0],
    })
    out = quantify_orfs(orfs)
    assert (out["orf_pct_p_sites"] == 100.0).all()
    assert (out["p_sites_norm"] == out["p_sites"]).all()


def test_deconvolve_overlapping_total_psites():
    """Two ORFs sharing one feature; assigned P-sites sum to observed reads.

    Features (length 100 each): f1 unique to A (reads 100 -> cov 1.0),
    f2 shared A,B (reads 200 -> cov 2.0), f3 unique to B (reads 50 -> cov 0.5).
    Raw P-sites: A=300, B=250.
      unqs[A] = 1.0 / mean(1.0,2.0) = 0.6667;  unqs[B] = 0.5 / mean(2.0,0.5) = 0.4
      exon reads = 350;  adj = 0.6667*300 + 0.4*250 = 300;  scale = 350/300
      P[A] = 300 * 0.6667*scale = 233.33;  P[B] = 250 * 0.4*scale = 116.67
    """
    features = [
        {"orfs": {"A"}, "reads": 100.0, "length": 100, "is_junction": False},
        {"orfs": {"A", "B"}, "reads": 200.0, "length": 100, "is_junction": False},
        {"orfs": {"B"}, "reads": 50.0, "length": 100, "is_junction": False},
    ]
    assigned = deconvolve_overlapping({"A": 300.0, "B": 250.0}, features)
    assert assigned["A"] == pytest.approx(233.333, rel=1e-4)
    assert assigned["B"] == pytest.approx(116.667, rel=1e-4)
    # total_Psites property: assigned P-sites sum to observed exon reads
    assert assigned["A"] + assigned["B"] == pytest.approx(350.0, rel=1e-6)


def test_deconvolve_non_overlapping_is_identity_scale():
    """Disjoint ORFs each form their own group; each keeps its own reads."""
    features = [
        {"orfs": {"A"}, "reads": 120.0, "length": 60, "is_junction": False},
        {"orfs": {"B"}, "reads": 80.0, "length": 40, "is_junction": False},
    ]
    assigned = deconvolve_overlapping({"A": 120.0, "B": 80.0}, features)
    # single unique feature => unqs=1 => assigned == exon reads == raw
    assert assigned["A"] == pytest.approx(120.0)
    assert assigned["B"] == pytest.approx(80.0)
