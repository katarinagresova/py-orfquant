"""Multitaper F-test vs ORFquant take_Fvals_spect ground truth."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from pyorfquant.periodicity import (
    fval_to_pvalue,
    in_frame_fraction,
    orf_periodicity,
    take_fvals_spect,
)

REF = Path(__file__).parents[1] / "data" / "reference"


def _load_covs():
    p = REF / "ref_ftest_covs.tsv"
    if not p.exists():
        pytest.skip("run scripts/dump_orfquant_ref.R to generate F-test fixtures")
    covs = {}
    for line in p.read_text().splitlines():
        name, vals = line.split("\t")
        covs[name] = np.array([float(x) for x in vals.split(",")])
    return covs


def _load_ref():
    import csv

    p = REF / "ref_ftest.tsv"
    if not p.exists():
        pytest.skip("run scripts/dump_orfquant_ref.R to generate F-test fixtures")
    out = {}
    with open(p) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            out[row["cov_name"]] = row
    return out


@pytest.mark.groundtruth
def test_fstat_matches_orfquant():
    covs = _load_covs()
    ref = _load_ref()
    for name, cov in covs.items():
        r = ref[name]
        if r["fstat"] == "NA":
            # flat vector -> R returns NA (0 residual / degenerate); ours returns
            # a finite value or the gate rejects it. Only assert on testable ones.
            continue
        fstat, _spec = take_fvals_spect(cov)
        assert fstat == pytest.approx(float(r["fstat"]), rel=1e-4), name
        pval = fval_to_pvalue(fstat)
        assert pval == pytest.approx(float(r["pval"]), rel=1e-3, abs=1e-12), name


@pytest.mark.groundtruth
def test_spec_close_to_orfquant():
    # adaptive spectrum can differ by a few % (documented); loose tolerance.
    covs = _load_covs()
    ref = _load_ref()
    for name, cov in covs.items():
        r = ref[name]
        if r["spec"] == "NA":
            continue
        _, spec = take_fvals_spect(cov)
        assert spec == pytest.approx(float(r["spec"]), rel=0.10), name


def test_in_frame_fraction():
    cov = np.array([3, 0, 0, 3, 0, 0, 3, 0, 0], dtype=float)
    assert in_frame_fraction(cov) == pytest.approx(1.0)
    assert in_frame_fraction(np.zeros(9)) == 0.0


def test_orf_periodicity_gating():
    # strongly periodic -> tested, low p; flat -> gated out (NaN)
    periodic = np.array([5, 0, 0] * 30, dtype=float)
    res = orf_periodicity(periodic)
    assert not np.isnan(res["pval"]) and res["pval"] < 0.05

    flat = np.array([2] * 30, dtype=float)
    res_flat = orf_periodicity(flat)  # in-frame fraction 1/3 < cutoff 0.5 -> gated
    assert np.isnan(res_flat["pval"])
