"""Multitaper 3-nt periodicity F-test.

Port of ORFquant's ``take_Fvals_spect`` (line 174) and the p-value in
``calc_orf_pval`` (line 317). Replaces the ``multitaper`` R package with SciPy
DPSS + a hand-rolled Thomson harmonic F-test, calibrated to reproduce
``multitaper::spec.mtm(..., Ftest=TRUE)``. The implementation is shared with the
``py-ribostan`` port, which validated it to ~1e-9 against R.

ORFquant specifics reproduced:
- pad the coverage vector to length 50 when shorter than 25;
- ``nFFT = 1024`` when the (padded) length < 512, else ``2 * 2**ceil(log2(n))``;
- mandatory Slepian centring; the F-test uses raw (non-adaptive) eigencoefficients;
- F evaluated at the Fourier bin nearest 1/3;
- p-value = ``F.sf(Fstat, 2, 2k-2)`` (ORFquant hardcodes ``k=24`` -> df2=46).
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from scipy.signal.windows import dpss
from scipy.stats import f as f_dist

K_TAPERS = 24
NW_BANDWIDTH = 12


def _default_nfft(n: int) -> int:
    if n < 512:
        return 1024
    return 2 * (2 ** math.ceil(math.log2(n)))


@lru_cache(maxsize=8192)
def _dpss_bundle(taper_n: int, nw: int, k: int):
    """Cached DPSS tapers + derived DC-gain terms for one coverage length.

    DPSS is a tridiagonal eigenproblem; ORF coverage lengths recur heavily, so
    memoising by ``(taper_n, nw, k)`` turns a per-ORF eigensolve into a dict hit.
    Returns ``(tapers, ratios, h, hsq)`` where ``h`` is the per-taper DC gain and
    ``hsq = sum(h**2)``. The arrays are shared read-only — callers must not
    mutate them (``take_fvals_spect`` never does).
    """
    tapers, ratios = dpss(taper_n, nw, Kmax=k, sym=True, return_ratios=True)
    h = tapers.sum(axis=1)  # H_k = DC gain of each taper
    hsq = float(np.sum(h * h))
    return tapers, ratios, h, hsq


@lru_cache(maxsize=8192)
def _line_twiddle(npts: int, nfft: int) -> np.ndarray:
    """Single-bin DFT twiddle vector for the Fourier bin nearest frequency 1/3.

    ``rfft(v, n=nfft)[ci]`` for a length-``npts`` vector ``v`` equals
    ``v @ exp(-2πi·ci·arange(npts)/nfft)`` (zero-padding adds no terms), so we
    evaluate only that one bin instead of a length-``nfft`` FFT of which every
    other output is discarded.
    """
    ci = min(max(round(nfft / 3.0), 1), nfft // 2)  # bin nearest 1/3, DC excluded
    return np.exp(-2j * np.pi * ci * np.arange(npts) / nfft)


def take_fvals_spect(
    x: np.ndarray,
    k: int = K_TAPERS,
    nw: int = NW_BANDWIDTH,
    want_spec: bool = True,
) -> tuple[float, float]:
    """Return ``(Fstat, spec)`` at the Fourier bin nearest frequency 1/3.

    Mirrors ORFquant's ``take_Fvals_spect``: pad to 50 if ``len(x) < 25``, build
    ``k`` symmetric DPSS tapers (time-bandwidth ``nw``), Slepian-centre, and
    evaluate Thomson's harmonic F-test.

    ``want_spec=False`` skips the adaptive-spectrum iteration (returning ``nan``
    for ``spec``); the detection path discards ``spec``, so this removes a
    per-ORF loop from the hot path.
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    taper_n = 50 if n < 25 else n
    tapers, ratios, h, hsq = _dpss_bundle(taper_n, nw, k)
    if n < 25:
        remain = 50 - n
        half = remain // 2
        x = np.concatenate([np.zeros(half), x, np.zeros(remain % 2 + half)])
    npts = len(x)
    nfft = _default_nfft(npts)

    # Slepian centring: subtract the taper-weighted mean (freq-0 amplitude).
    sk0 = tapers @ x
    x = x - np.sum(h * sk0) / hsq

    # Single-bin DFT at the line frequency (bin nearest 1/3), not a full FFT.
    ykf = (tapers * x) @ _line_twiddle(npts, nfft)  # (k,)

    cf = np.sum(h * ykf) / hsq  # complex line amplitude mu(f)
    num = (k - 1) * (np.abs(cf) ** 2) * hsq
    den = np.sum(np.abs(ykf - cf * h) ** 2)
    fstat = float(num / den) if den > 0 else 0.0

    spec = _adaptive_spectrum(ykf, ratios, x) if want_spec else float("nan")
    return fstat, float(spec)


def fval_to_pvalue(fstat: float, k: int = K_TAPERS) -> float:
    """Thomson F -> p-value: ``F(2, 2k-2)`` upper tail (ORFquant: k=24, df2=46)."""
    return float(f_dist.sf(fstat, 2, 2 * k - 2))


def in_frame_fraction(coverage: np.ndarray) -> float:
    """Fraction of P-sites at in-frame positions (1,4,7,... -> index 0,3,6,...).

    Matches ``calc_orf_pval``: ``sum(psit[seq(1,len,by=3)]) / sum(psit)``.
    """
    cov = np.asarray(coverage, dtype=float)
    total = cov.sum()
    if total == 0:
        return 0.0
    return float(cov[0::3].sum() / total)


def orf_periodicity(
    coverage: np.ndarray,
    cutoff_fr_ave: float = 0.5,
    k: int = K_TAPERS,
    nw: int = NW_BANDWIDTH,
) -> dict[str, float]:
    """Periodicity test for one ORF's P-site coverage vector.

    Reproduces ``calc_orf_pval`` gating: the F-test runs only when there are more
    than 2 covered positions **and** the in-frame fraction exceeds
    ``cutoff_fr_ave``; otherwise ``pval`` is ``NaN`` (ORFquant then drops such
    ORFs via the ``pval < 0.05`` filter).

    Returns
    -------
    dict with keys ``fstat``, ``spec``, ``pval``, ``in_frame_fraction``,
    ``p_sites`` (sum of coverage).
    """
    cov = np.asarray(coverage, dtype=float)
    p_sites = float(cov.sum())
    infr = in_frame_fraction(cov)
    result = {
        "fstat": float("nan"),
        "spec": float("nan"),
        "pval": float("nan"),
        "in_frame_fraction": infr,
        "p_sites": p_sites,
    }
    if int((cov > 0).sum()) > 2 and infr > cutoff_fr_ave:
        fstat, spec = take_fvals_spect(cov, k=k, nw=nw)
        result["fstat"] = fstat
        result["spec"] = spec
        result["pval"] = fval_to_pvalue(fstat, k=k)
    return result


def _adaptive_spectrum(ykf: np.ndarray, ratios: np.ndarray, x: np.ndarray) -> float:
    """Thomson adaptive-weighted multitaper PSD at one frequency."""
    sk = np.abs(ykf) ** 2
    var = np.sum(x * x) / len(x)
    s = (sk[0] + sk[1]) / 2.0 if len(sk) > 1 else sk[0]
    for _ in range(100):
        b = s / (ratios * s + (1 - ratios) * var)
        w = (b**2) * ratios
        denom = np.sum(w)
        if denom == 0:
            break
        s_new = np.sum(w * sk) / denom
        if abs(s_new - s) < 1e-10 * s:
            s = s_new
            break
        s = s_new
    return s
