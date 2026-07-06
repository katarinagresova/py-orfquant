# py-orfquant — testing handoff

Self-contained context for working on **testing** `py-orfquant`. Updated
2026-07-06. Reflects the actual state of `~/py-orfquant`.

**Milestone (2026-07-03):** the genomic Ribo-seq BAMs + GENCODE v47 reference at
`/fast/AG_Ohler/Katarina/wf-transcode-ribostan/resources` unblocked the full
pipeline. The genomic P-site pipeline, `run_orfquant`, `select_txs`, quantify,
readthrough, and the writers/CLI are implemented and validated **end-to-end
against a real ORFquant run** on chr22 fixtures.

**Update (2026-07-06):** the full `select_quantify_ORFs` stage is now ported
(ORF-level parsimony + `unqs`/`unqs_adj` deconvolution + `total_Psites` scaling +
iterative `cutoff_pct` pruning), validated on a new 7-gene / 16-ORF chr22 uORF
fixture that matches ORFquant's ORF set and quantification exactly. Closed
OPEN_ISSUES B3b + B5b. **77 tests pass, ruff clean.**

---

## 1. What py-orfquant is (one paragraph)

A Python reimplementation of the **ORFquant** R package (the lab's trusted,
splice-aware ORF/uORF caller): de-novo ORF enumeration, multitaper 3-nt
periodicity translation calling, isoform-parsimony transcript selection,
quantification, and ORF classification vs the annotated CDS (uORF / dORF /
extension / nested / novel). It exists because ORFquant is old/slow with a broken
dependency chain, and RiboStan's uORF/out-of-CDS path is buggy. **ORFquant is the
ground-truth oracle.** Not a line-by-line port — same results, idiomatic Python.

## 2. Repo layout & module status

```
~/py-orfquant/
  src/pyorfquant/
    sequence.py    # FASTA (pysam) + translation + genetic codes 1/2/3/5   [TESTED]
    intervals.py   # splice-aware tx<->genome mapping                       [TESTED]
    annotation.py  # GTF -> Annotation; folds stop_codon into CDS           [TESTED vs ORFquant]
    orfs.py        # find_orfs = ORFquant get_orfs                          [TESTED vs ORFquant]
    periodicity.py # multitaper Thomson F-test                              [TESTED vs ORFquant]
    detect.py      # select_start + calc_orf_pval + F-test filter           [TESTED vs ORFquant]
    classify.py    # ORF category tree (uORF/dORF/...)                      [TESTED vs ORFquant]
    psites.py      # genomic BAM -> P-site tracks + GenomeCoverage          [TESTED vs ORFquant]
    select.py      # select_txs parsimony + shared select_parsimony         [TESTED vs ORFquant e2e]
    quantify.py    # select_quantify_orfs: ORF parsimony + unqs/unqs_adj     [TESTED vs ORFquant e2e]
                   #   deconvolution + total_Psites + cutoff_pct pruning
    pipeline.py    # run_orfquant (BAM->ORFs) + detect_and_classify         [TESTED vs ORFquant]
    readthrough.py # stop-to-stop readthrough enumeration + test            [TESTED]
    io.py          # results TSV/parquet, protein FASTA, GTF, BED12         [TESTED]
    cli.py         # `py-orfquant` CLI wired to run_orfquant                [smoke-tested]
    models.py plots.py
  tests/
    unit/          sequence,intervals,orfs,periodicity,classify,psites,quantify,io,readthrough
    integration/   test_annotation_pipeline.py (synthetic),
                   test_ground_truth_{annotation,psites,orfs}.py (real chr22 vs ORFquant),
                   test_ground_truth_uorf.py (7-gene / 16-ORF multi-ORF fixture)
    data/reference/  ref_*.tsv (component GT) + gt_*.tsv (end-to-end GT, incl gt_chr22_uorf_orfs.tsv)
    data/fixtures/   chr22_region.*, chr22_uorf_region.* (GTF/BAM/+.bai), rl_cutoff.txt, chr22_uorf_rl_cutoff.txt
  scripts/
    dump_orfquant_ref.R                 # component fixtures (get_orfs, F-test, classify grid)
    dump_orfquant_ground_truth.R        # end-to-end chain: annotation + P-sites + ORFs
    dump_orfquant_uorf_ground_truth.R   # same chain on the multi-ORF uORF fixture
    build_test_fixtures.py              # rebuilds the chr22 region GTF/BAM/offsets
    build_uorf_fixtures.py              # carves the 7-gene multi-ORF uORF fixture
```

## 3. Environments

- **Python**: `uv` venv at `~/py-orfquant/.venv` (Python 3.12).
  ```bash
  cd ~/py-orfquant
  uv venv --python 3.12 && uv pip install -e '.[dev,viz]'   # if .venv missing
  .venv/bin/python -m pytest -q      # 77 tests
  .venv/bin/ruff check src tests scripts
  ```
- **Genome FASTA** for the end-to-end tests is large and lives outside the repo.
  Tests auto-detect it at
  `/fast/AG_Ohler/Katarina/wf-transcode-ribostan/resources/GRCh38.primary_assembly.genome.subset.fa`
  or `~/RiboStan/chr22.fa`; override with `PYORFQUANT_CHR22_FASTA`. If absent,
  the end-to-end tests **skip** (component tests still run).
- **R (to regenerate ground truth)**: conda env `ribostan` (R 4.5.3).
  ```bash
  source /home/kgresov/software/miniforge3/etc/profile.d/conda.sh
  conda run -n ribostan Rscript ~/py-orfquant/scripts/dump_orfquant_ground_truth.R
  ```

## 4. Current test status — 77 pass, ruff clean

| Test file | Kind | Checks against |
|---|---|---|
| `unit/test_orfs.py` | component GT | `ref_get_orfs.tsv` (coords/frames exact) |
| `unit/test_periodicity.py` | component GT | `ref_ftest.tsv` (F rel 1e-4, p rel 1e-3) |
| `unit/test_classify.py` | component GT | `ref_classify_tx.tsv` (category grid) |
| `unit/test_{sequence,intervals,psites,quantify,io,readthrough}.py` | unit | translation, mapping, CIGAR/place_psite, deconvolution math, writers, readthrough |
| `integration/test_ground_truth_annotation.py` | **Tier C** | `gt_cds_txs_coords.tsv`, `gt_start_stop_codons.tsv`, `gt_stop_in_gtf.txt` (70 coding tx exact) |
| `integration/test_ground_truth_psites.py` | **Tier D (P-sites)** | `gt_P_sites_{all,uniq,uniq_mm}.tsv` + `gt_junctions.tsv` (position-for-position exact) |
| `integration/test_ground_truth_orfs.py` | **Tier D (e2e)** | `gt_orfs.tsv` — `run_orfquant` reproduces ORFquant's 5 ORFs: tx, coords, category, pval, P_sites, ORF_pct, ORFs_pM, protein |
| `integration/test_ground_truth_uorf.py` | **Tier D (e2e, multi-ORF)** | `gt_chr22_uorf_orfs.tsv` — exact ORF set (16, no extras/misses) + category, protein, raw & assigned P_sites, ORF_pct, ORFs_pM, pval on overlapping/uORF genes |
| `integration/test_annotation_pipeline.py` | integration | synthetic genome end-to-end |

End-to-end tests carry `@pytest.mark.groundtruth` and skip if the genome FASTA or
`gt_*.tsv` fixtures are missing.

## 5. How ground truth is generated

ORFquant **cannot be installed** here (`devtools`/`Gviz`/`tidyverse` chain fails),
but its functions `source()` cleanly against the light Bioconductor packages in
the `ribostan` env. Two dumpers:

- `dump_orfquant_ref.R` — component fixtures (individual functions on fixed
  inputs; classification grid from a verbatim copy of the `annotate_ORFs` cascade).
- `dump_orfquant_ground_truth.R` — the **real ORFquant chain**
  `prepare_annotation_files` → `prepare_for_ORFquant` → `run_ORFquant` on the
  committed chr22 fixtures, dumping annotation tables, P-site tracks and final ORF
  calls. It supplies the missing helpers: `FaFile_Circ` from the RiboseQC clone
  (`~/RiboseQC/R/FaFile_Circ.R`), and shims for `disjointExons` (→ `exonicParts`,
  legacy 3 columns) and `reduceByYield` (→ a streaming fold). These are exact for
  non-circular chr22.

To regenerate fixtures from scratch: `build_test_fixtures.py` (region GTF/BAM/
offsets) then `dump_orfquant_ground_truth.R` (the `gt_*.tsv`). For the multi-ORF
uORF fixture: `build_uorf_fixtures.py` then `dump_orfquant_uorf_ground_truth.R`
(`gt_chr22_uorf_orfs.tsv`). Both dumpers use the same shims and both tools run on
the identical committed fixture, so quantification is directly comparable.

## 6. What is validated vs still open

**Validated exactly vs ORFquant:** annotation (cds_txs_coords, start/stop codons,
stop_in_gtf), P-site tracks (all/uniq/uniq_mm + junctions), ORF detection
(get_orfs → select_start → F-test), classification, and the full `run_orfquant`
ORF set with quantification — on both the shallow chr22 fixture (5 ORFs) and the
multi-ORF chr22 uORF fixture (16 ORFs incl. uORF/dORF/overl_dORF/nested/novel),
where the `select_quantify_ORFs` parsimony + `total_Psites` deconvolution +
`cutoff_pct` pruning reproduce ORFquant's ORF set and assigned P_sites exactly.

**Open (see `OPEN_ISSUES.md` B'/C):**
- `ORF_category_Tx_compatible` / `ORF_category_Gen` not computed (B5c).
- The degenerate `unqs_adj` imputation branches (all-NA / all-zero features) are
  ported faithfully but not triggered by any committed fixture, so untested e2e.
- `mypy` config exists but is not enforced.

## 7. Coordinate & behaviour contract

- All intervals **1-based, closed**.
- **Detected ORF ranges EXCLUDE the stop codon**; **annotated CDS in
  `cds_tx_coords` INCLUDE it** (the loader folds the GTF `stop_codon` feature into
  the CDS, matching `makeTxDbFromGFF`, so `stop_in_gtf=True`). `classify_orf_tx`
  takes a stop-*inclusive* `cds_end` and subtracts 3.
- Starts are **ATG only** by default (`canonical_start_only`).
- `select_start` keeps one start per stop (most 5' with >=50% average in-frame).
- Classification is **last-true-wins** (uORF before overl_uORF, dORF before overl_dORF).
- F-test: k=24 tapers, nw=12, pad <25→50, p = `pf(F, 2, 46)`.
- P-sites: drop secondary/supplementary/duplicate/indel reads; offset by
  soft-clip-adjusted length; unique = `mapq>50`, unique+mm additionally `len(MD)>3`.
- Region gate: `>4` distinct P-site positions.

## 8. Related repos / files

- `~/ORFquant/R/orfquant.R` — the R source being ported. Line refs in `ALGORITHMS.md`/`OPEN_ISSUES.md`.
- `~/RiboseQC` — source of `FaFile_Circ` (used by the ground-truth dumper).
- `/fast/AG_Ohler/Katarina/wf-transcode-ribostan/` — genomic BAMs + GENCODE v47 reference.
- `~/py-ribostan` — mature RiboStan Python port; origin of the F-test.
- `~/RiboStan`, `~/RiboStan-old` — the R packages; buggy uORF path (`RIBOSTAN_DIFFERENCES.md`).
- Memory: `py-orfquant-project.md`, `ribostan-uorf-bugs.md`.
