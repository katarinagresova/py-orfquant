"""Diagnostic visualisations (optional; requires the ``viz`` extra).

Lightweight matplotlib helpers for the kinds of plots ORFquant's
``plot_ORFquant_results`` produces: ORF-category composition, P-site periodicity
(frame) profiles, and per-ORF coverage tracks. Import lazily so the core package
has no hard matplotlib dependency.
"""

from __future__ import annotations

import numpy as np
import pandas as pd


def _mpl():
    try:
        import matplotlib.pyplot as plt
    except ImportError as e:  # pragma: no cover
        raise ImportError(
            "plotting needs matplotlib: install with `pip install py-orfquant[viz]`"
        ) from e
    return plt


def plot_category_composition(orfs: pd.DataFrame, column: str = "category_tx", ax=None):
    """Bar chart of detected-ORF counts per category.

    Highlights the out-of-CDS categories (uORF/overl_uORF/dORF/overl_dORF/novel).
    """
    plt = _mpl()
    from .models import OUT_OF_CDS_CATEGORIES

    counts = orfs[column].value_counts()
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 4))
    colors = ["#d1495b" if c in OUT_OF_CDS_CATEGORIES else "#4c72b0"
              for c in counts.index]
    ax.bar(counts.index, counts.to_numpy(), color=colors)
    ax.set_ylabel("detected ORFs")
    ax.set_title(f"ORF categories ({column})")
    ax.tick_params(axis="x", rotation=45)
    for lbl in ax.get_xticklabels():
        lbl.set_ha("right")
    return ax


def plot_frame_profile(coverage: np.ndarray, ax=None):
    """Bar chart of total P-site signal by codon frame (0/1/2).

    A translated ORF has most signal in frame 0.
    """
    plt = _mpl()
    cov = np.asarray(coverage, dtype=float)
    frames = [cov[0::3].sum(), cov[1::3].sum(), cov[2::3].sum()]
    if ax is None:
        _, ax = plt.subplots(figsize=(3, 4))
    ax.bar([0, 1, 2], frames, color=["#2a9d8f", "#e9c46a", "#e76f51"])
    ax.set_xticks([0, 1, 2])
    ax.set_xlabel("frame")
    ax.set_ylabel("P-sites")
    ax.set_title("Periodicity")
    return ax


def plot_orf_coverage(coverage: np.ndarray, ax=None):
    """Stem-style P-site coverage along an ORF, coloured by frame."""
    plt = _mpl()
    cov = np.asarray(coverage, dtype=float)
    x = np.arange(len(cov))
    colors = np.array(["#2a9d8f", "#e9c46a", "#e76f51"])[x % 3]
    if ax is None:
        _, ax = plt.subplots(figsize=(10, 3))
    ax.bar(x, cov, color=colors, width=1.0)
    ax.set_xlabel("position in ORF (nt)")
    ax.set_ylabel("P-sites")
    return ax
