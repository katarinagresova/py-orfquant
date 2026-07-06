# py-orfquant — Design & Scope

*Status: v0.2 — full pipeline implemented and validated end-to-end against a real
ORFquant run (chr22 fixtures). This document states **what we are building and
why**, the architecture, the ground-truth strategy, and the scope boundaries. It
is the contract the rest of the repo is written against.*

---

## 1. Motivation

The lab studies translated ORFs and, in particular, **uORFs and other ORFs
outside the annotated CDS**. Two tools exist internally:

- **ORFquant** (R/Bioconductor, Calviello *et al.*) — the *trusted* tool. It is
  splice-aware, works in genomic coordinates, calls ORFs with a multitaper 3-nt
  periodicity F-test, quantifies them, and classifies each one relative to the
  annotated CDS (uORF, dORF, N-/C-extension, nested, novel, …). It is old, has
  heavy/broken dependencies (`devtools`, `Gviz`, `tidyverse`, `GenomicFiles`),
  and is slow (~10 h, 6 cores, 20 GB for a transcriptome).
- **RiboStan** — a partial rewrite. Its **CDS-level** quantification was shown
  to correlate well with ORFquant, but its **uORF / out-of-CDS** path is broken
  (see [`RIBOSTAN_DIFFERENCES.md`](RIBOSTAN_DIFFERENCES.md)). A newer branch tried
  to fix it and introduced further regressions. A separate `py-ribostan` port
  exists that faithfully reproduces RiboStan (bugs included).

**Goal:** a clean, fast, modular **Python reimplementation of ORFquant's
functionality**, with ORFquant itself as the ground truth, so the lab gets
ORFquant's trusted ORF/uORF calls without ORFquant's install pain or runtime.

This is **not** a line-by-line R→Python transliteration. We keep the
*functionality and the numerical results*, but use idiomatic, vectorised Python
and a modular API that is easy to extend (dORFs, custom ORF sets, new codon
models, etc.).

---

## 2. What ORFquant does (the functionality we must reproduce)

Pipeline, genomic coordinate space throughout, splice-aware:

```
GTF + genome FASTA ─► prepare_annotation  ─► annotation object
                                              (exons/CDS/UTR per tx, tx-space CDS
                                               coords, start/stop codons, genetic
                                               codes, junctions)

genomic Ribo-seq BAM + read-length offsets ─► prepare_psites ─► P-site tracks
                                              (all / unique / unique+mismatch,
                                               strand-specific, splice-aware)

per gene region:
  select_txs           pick the minimal representative transcript set
  detect_translated    enumerate ORFs in each tx (all frames, start codons),
                       score 3-nt periodicity (multitaper F-test), keep p<0.05
  quantify             assign P-sites to ORFs, deconvolve overlapping ORFs,
                       normalise to P_sites / percentages / TPM-like ORFs_pM
  classify             label each ORF vs the annotated CDS (uORF/dORF/…)
  readthrough          detect stop-codon readthrough (residual periodic signal)

outputs: detected-ORF GTF, protein FASTA, results table
```

The scientifically load-bearing pieces, in priority order:

1. **ORF enumeration** (`get_orfs`) — where candidate ORFs (and hence uORFs)
   come from. Stop-codon-**exclusive** transcript coordinates.
2. **Multitaper 3-nt periodicity F-test** (`take_Fvals_spect` / `calc_orf_pval`)
   — the translation-evidence test. Must match numerically.
3. **ORF classification decision tree** (`annotate_ORFs`) — the uORF/dORF/etc.
   labels the lab cares about. Order-sensitive `if` cascade (see below).
4. **Quantification** (`select_quantify_ORFs`) — unique-feature deconvolution +
   `total_Psites` group normalisation.
5. **Splice-aware annotation & P-site placement** — the genomic/spliced machinery
   that distinguishes ORFquant from transcriptome-space tools.

Full algorithm detail: [`ALGORITHMS.md`](ALGORITHMS.md).

---

## 3. Architecture

Modular `src/pyorfquant/`, one concern per module, dependencies pointing
"downwards" (io/sequence/intervals at the bottom, pipeline at the top):

| Module | Reproduces (ORFquant R) | Responsibility |
|---|---|---|
| `sequence.py` | `FaFile_Circ`, `getSeq`, `translate` | Indexed FASTA access (pysam), strand-aware extraction, circular-chrom wrap, genetic-code translation with alt-init codons |
| `intervals.py` | GRanges/GRangesList tx↔genome ops | Splice-aware `map_tx_to_genome` / `map_genome_to_tx`, exon-block math, strand handling. Tidy DataFrames + NumPy, no S4 |
| `annotation.py` | `prepare_annotation_files`, `load_annotation` | GTF → per-transcript exon/CDS/UTR models, tx-space CDS coords, start/stop codons, genetic-code-per-chrom, junctions, gene↔tx table |
| `psites.py` | `prepare_for_ORFquant`, `get_ps_fromsplice{plus,min}` | Genomic BAM → splice-aware P-site tracks (all/unique/unique+mm), offset application, junction counts |
| `orfs.py` | `get_orfs` | Enumerate ORFs in a transcript sequence (3 frames, start-codon policy, stop-exclusive) |
| `periodicity.py` | `take_Fvals_spect`, `calc_orf_pval` | Multitaper Thomson F-test at 1/3, p-value, in-frame fraction |
| `detect.py` | `detect_translated_orfs`, `select_start` | ORF detection wiring, start selection |
| `select.py` | `select_txs` (+ shared `select_parsimony`) | Per-region feature build (exon bins + junctions) and the parsimonious set-cover; reused for ORF-level selection in `quantify` |
| `quantify.py` | `select_quantify_ORFs` | ORF-genomic feature build, ORF-level parsimony (via `select.select_parsimony`), unique-feature `unqs`/`unqs_adj` deconvolution, `total_Psites` group scaling, iterative `cutoff_pct` pruning |
| `classify.py` | `annotate_ORFs`, `annotate_splicing` | ORF category trees (tx / tx-compatible / genomic), NMD flag, splice annotation |
| `readthrough.py` | `get_reathr_seq`, `detect_readthrough` | Stop-codon readthrough detection |
| `pipeline.py` | `ORFquant`, `run_ORFquant` | Per-region driver + whole-run orchestration, parallelism |
| `io.py` | GTF/FASTA/RData writers | Detected-ORF GTF, protein FASTA, results tables (parquet) |
| `models.py` | the `list` slots | Typed containers (`Annotation`, `ORF`, `ORFquantResult`) |
| `plots.py` | `plot_ORFquant_results` | Diagnostic visualisations (matplotlib) |
| `cli.py` | `run_ORFquant` CLI | Command-line entry point |

**Design rules**

- **Tidy tables over objects.** Annotation and intervals are pandas/NumPy
  columnar structures keyed by `transcript_id` / `orf_id`, not S4 objects. This
  is memory-lean and vectorises naturally.
- **1-based, closed intervals everywhere** (matching GTF/BAM-1based/GRanges), so
  coordinate math ports directly and comparisons with R fixtures are literal.
- **Explicit returns, no globals.** ORFquant's `<<-` global side effects
  (`load_annotation`) become ordinary return values.
- **Strand handled explicitly.** R's `resize(fix="start")` is strand-aware while
  `shift()` is genomic; we make every strand branch visible in code.
- **Pure functions with typed inputs/outputs**, so each stage is independently
  testable against an ORFquant fixture.

---

## 4. Ground-truth testing strategy

**ORFquant is the source of truth.** ORFquant cannot be fully installed here
(its `devtools`/`Gviz`/`tidyverse` chain fails on missing system libs), but its
functions are self-contained R and can be **`source()`-d directly** with only the
light packages that *are* installed (`Biostrings`, `multitaper`,
`GenomicFeatures`, `GenomicRanges`). `scripts/dump_orfquant_ref.R` sources
`ORFquant/R/orfquant.R` and dumps reference outputs to
`tests/data/reference/*.{parquet,tsv}`. Python must reproduce them.

Coverage tiers:

| Tier | What | How ground truth is generated |
|---|---|---|
| **A — numerical core** | `get_orfs`, `take_Fvals_spect`, `calc_orf_pval`, `select_start`, `from_tx_togen` | Call the sourced ORFquant function on fixed inputs; dump outputs. Python must match (coords exact; F-stat/p-value ~1e-6). |
| **B — classification** | `annotate_ORFs` tx & genomic decision trees | A faithful R replica of the exact `if`-cascade (lines 2782–2800 / 2928–2980) is dumped over a grid of (start, stop, ann_start, ann_stop, strand) cases. Python's `classify.py` must match every label. |
| **C — annotation build** | `prepare_annotation_files` on real chr22 GENCODE v47 | ✅ `cds_txs_coords` / start-stop codons / `stop_in_gtf` dumped from the real ORFquant chain; `load_annotation` matches all 70 coding transcripts. |
| **D — end-to-end** | full `run_ORFquant` (P-sites + ORFs) | ✅ P-site tracks (all/uniq/uniq_mm + junctions) match position-for-position; `run_orfquant` reproduces the 5 chr22 ORFs exactly (category, pval, P_sites, ORFs_pM, protein), **and** the richer 7-gene chr22 uORF fixture (16 ORFs: uORF/dORF/overl_dORF/nested/novel, multi-ORF-per-gene) matches ORFquant's ORF set and quantification exactly — incl. the `select_quantify_ORFs` parsimony + `total_Psites` deconvolution + `cutoff_pct` pruning. See [`GROUND_TRUTH.md`](GROUND_TRUTH.md). |

Test data: committed chr22 fixtures (`tests/data/fixtures/`: region GTF, indexed
genomic BAM, offset table) carved from GENCODE v47 + a real GENCODE-Pilot Ribo-seq
sample; the genome FASTA lives at the `wf-transcode-ribostan/resources` path (large,
not committed; tests skip if absent).

---

## 5. Deliberate divergences from ORFquant (and why)

1. **No BSgenome / `.2bit` / `Rannot` blobs.** We read the GTF and an indexed
   FASTA directly each run. Simpler, no forging/installation step. The `FaFile`
   (FASTA) path is the only supported genome source; circular-chromosome wrap is
   reproduced for organellar contigs.
2. **No `rstan` / no L-BFGS-B by default.** ORFquant's optional `optimiz` step is
   off by default; the default quantifier is the unique-feature + `total_Psites`
   heuristic, which we port directly. The optimiser can be added later.
3. **Multitaper R package → SciPy DPSS + hand-rolled Thomson F-test**, calibrated
   to `multitaper::spec.mtm` (this is already validated to ~1e-9 in `py-ribostan`
   and reused here).
4. **Parallelism via `multiprocessing`/`joblib`**, not `doMC`/`foreach`.
5. **Bugs are fixed, not reproduced** (unlike the `py-ribostan` port, which
   deliberately mirrors RiboStan's bugs). Every ORFquant bug we fix is logged in
   [`OPEN_ISSUES.md`](OPEN_ISSUES.md) with the exact R line, so the divergence is
   auditable and can be toggled if strict parity is ever needed.

---

## 6. Implemented vs. deferred

**Implemented + validated against ORFquant (77 tests, ruff clean):**
- `sequence`, `intervals`, `annotation` (GTF→models, stop_codon folded into CDS),
  `orfs`, `periodicity`, `detect` (select_start + calc_orf_pval), `classify`.
- `psites` (genomic BAM → all/uniq/uniq_mm P-site tracks + junctions), `select`
  (isoform-parsimony `select_txs`), `quantify` (full `select_quantify_orfs`:
  ORF-level parsimony + unique-feature `unqs`/`unqs_adj` deconvolution +
  `total_Psites` group scaling + iterative `cutoff_pct` pruning → per-gene
  P_sites/pct/ORFs_pM), `pipeline.run_orfquant` (whole run), `readthrough`,
  `io` (TSV/parquet/GTF/FASTA/BED12), `cli`.
- Ground-truth harness: component fixtures + the real ORFquant chain on both the
  shallow chr22 fixture (5 ORFs) and the multi-ORF chr22 uORF fixture (16 ORFs).

**Deferred / partial (tracked in `OPEN_ISSUES.md` §B'/C):**
- `ORF_category_Tx_compatible` / `ORF_category_Gen` (B5c).
- Optional L-BFGS-B quantifier (B6); parallelism over regions (B8); GFF2 GTF (B10).

The scientifically decisive, uORF-relevant pieces (ORF enumeration, periodicity,
classification, splice-aware P-sites) are done and verified against real ORFquant
output.

---

## 7. Naming & conventions

- Package import name `pyorfquant`; distribution `py-orfquant`.
- snake_case functions, PascalCase dataclasses, NumPy-style docstrings.
- Each module names the exact ORFquant function(s) it reproduces in its
  module docstring, with R line references, so parity is traceable.
- `ruff` + `mypy` clean; tests via `pytest` (`groundtruth` marker for
  fixture-dependent tests).
