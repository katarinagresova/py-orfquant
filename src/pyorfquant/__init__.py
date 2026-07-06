"""py-orfquant: splice-aware ORF/uORF detection and translatome quantification.

A Python reimplementation of the ORFquant R package (Calviello et al.), targeting
ORFquant's *functionality and numerical results* — not a line-by-line port. See
``docs/DESIGN.md`` for scope and ``docs/ALGORITHMS.md`` for the algorithm spec.

Public API
----------
- :func:`pyorfquant.annotation.load_annotation` — GTF + FASTA -> Annotation
- :func:`pyorfquant.psites.psites_from_bam` — genomic BAM -> P-site tracks
- :func:`pyorfquant.pipeline.run_orfquant` — end-to-end from a genomic BAM
- :func:`pyorfquant.pipeline.detect_and_classify` — end-to-end from coverage
- :func:`pyorfquant.orfs.find_orfs` — enumerate ORFs in a transcript
- :func:`pyorfquant.periodicity.orf_periodicity` — 3-nt periodicity F-test
- :func:`pyorfquant.classify.classify_orfs` — uORF/dORF/... categories
- :class:`pyorfquant.sequence.Genome` — indexed FASTA access
"""

from __future__ import annotations

import logging as _logging

# Import first (redundant alias marks it a deliberate re-export, not dead code):
# pins BLAS thread pools before the numpy import chain below initialises them.
from . import _threadpin as _threadpin
from .annotation import load_annotation
from .classify import classify_orf_tx, classify_orfs
from .detect import detect_translated_orfs_in_tx
from .io import (
    write_bed12,
    write_detected_gtf,
    write_protein_fasta,
    write_results_table,
)
from .models import (
    ORF,
    OUT_OF_CDS_CATEGORIES,
    Annotation,
    ORFquantResult,
)
from .orfs import find_orfs, orf_protein
from .periodicity import fval_to_pvalue, orf_periodicity, take_fvals_spect
from .pipeline import detect_and_classify, run_orfquant
from .psites import PsiteTracks, psites_from_bam, read_offsets
from .quantify import deconvolve_overlapping, quantify_orfs
from .select import reduce_gene_regions, select_txs
from .sequence import Genome, genetic_code, revcomp, translate

# Library best practice: attach a NullHandler so importing the package never
# emits log output on its own; the CLI (or the caller) configures handlers.
_logging.getLogger("pyorfquant").addHandler(_logging.NullHandler())

__version__ = "0.1.0"

__all__ = [
    "ORF",
    "OUT_OF_CDS_CATEGORIES",
    "Annotation",
    "Genome",
    "ORFquantResult",
    "PsiteTracks",
    "__version__",
    "classify_orf_tx",
    "classify_orfs",
    "deconvolve_overlapping",
    "detect_and_classify",
    "detect_translated_orfs_in_tx",
    "find_orfs",
    "fval_to_pvalue",
    "genetic_code",
    "load_annotation",
    "orf_periodicity",
    "orf_protein",
    "psites_from_bam",
    "quantify_orfs",
    "read_offsets",
    "reduce_gene_regions",
    "revcomp",
    "run_orfquant",
    "select_txs",
    "take_fvals_spect",
    "translate",
    "write_bed12",
    "write_detected_gtf",
    "write_protein_fasta",
    "write_results_table",
]
