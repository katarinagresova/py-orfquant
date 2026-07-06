# Ground-truth testing against ORFquant

ORFquant is the source of truth. This doc explains how reference fixtures are
generated and what is (and isn't) covered.

## Why not a full ORFquant install

ORFquant's `DESCRIPTION` depends on `devtools`, `Gviz`, `tidyverse`, and
`GenomicFiles`. In the lab R env (`conda: ribostan`, R 4.5.3) that chain fails to
build (`devtools` -> `ragg` needs system freetype; `Gviz`/`tidyverse` are heavy).
So `library(ORFquant)` is not available here.

**But ORFquant's functions are self-contained R** and `source()` cleanly against
the light Bioconductor packages that *are* installed (`Biostrings`, `multitaper`,
`GenomicFeatures`, `GenomicRanges`, `IRanges`, plus `GenomicAlignments`,
`Rsamtools`, `rtracklayer`, `txdbmaker` for the P-site/annotation chain). We
therefore **`source()` the functions directly** and call them on fixed inputs —
including the *whole* `prepare_annotation_files` → `prepare_for_ORFquant` →
`run_ORFquant` chain. This gives true ORFquant output without the install.

Three helpers ORFquant expects at run time are supplied by the dumper: the real
`FaFile_Circ` class from the RiboseQC clone (`~/RiboseQC/R/FaFile_Circ.R`), and
shims for two functions removed/absent in this Bioconductor: `disjointExons`
(→ `GenomicFeatures::exonicParts`, trimmed to the legacy `gene_id`/`tx_name`/
`exonic_part` columns) and `reduceByYield` (→ a streaming open/yield/map/fold).
Both are exact for the non-circular chr22 fixtures.

## Generating fixtures

**Component fixtures** (individual functions):
```bash
conda run -n ribostan Rscript scripts/dump_orfquant_ref.R
```
writes to `tests/data/reference/`:

| Fixture | ORFquant function | What it pins |
|---|---|---|
| `ref_get_orfs.tsv` (+ `_seqs.tsv`) | `get_orfs` | ORF coordinates (all frames, ATG starts, **stop-exclusive**) |
| `ref_ftest.tsv` (+ `_covs.tsv`) | `take_Fvals_spect` | multitaper F-stat, spectrum, `pf(F,2,46)` p-value |
| `ref_classify_tx.tsv` | `annotate_ORFs` tx cascade (verbatim, lines 2782-2800) | category over a (start,stop) grid incl. the order-sensitive boundaries |

**End-to-end fixtures** (the real ORFquant chain on committed chr22 data):
```bash
conda run -n ribostan Rscript scripts/dump_orfquant_ground_truth.R
```
runs `prepare_annotation_files` + `prepare_for_ORFquant` + `run_ORFquant` on
`tests/data/fixtures/{chr22_region.gtf, chr22_region.bam, rl_cutoff.txt}` and
writes to `tests/data/reference/`:

| Fixture | ORFquant stage | What it pins |
|---|---|---|
| `gt_cds_txs_coords.tsv` | `prepare_annotation_files` | transcript-space CDS coords (70 coding tx, stop-inclusive) |
| `gt_start_stop_codons.tsv`, `gt_stop_in_gtf.txt` | " | genomic start/stop codon positions; stop-in-CDS flag |
| `gt_P_sites_{all,uniq,uniq_mm}.tsv` | `prepare_for_ORFquant` | per-position P-site tracks (all / mapq>50 / mapq>50 & mismatch) |
| `gt_junctions.tsv` | " | annotated-junction read counts |
| `gt_orfs.tsv` | `run_ORFquant` | final ORF calls: tx, coords, category, pval, P_sites, ORF_pct, ORFs_pM, protein |

The committed chr22 fixtures come from `scripts/build_test_fixtures.py`, which
carves a multi-gene window (`chr22:36.05–36.60 Mb`: MYH9, EIF3D, APOL cluster,
TXN2, FOXRED2) out of GENCODE v47 + a real GENCODE-Pilot Ribo-seq sample, and
derives the P-site offset table by a start-codon metagene.

The classification grid uses a **verbatim copy** of ORFquant's last-true-wins `if`
cascade (a pure function of four coordinates), so it is genuine ORFquant logic.

## What the tests assert

- `test_orfs.py` / `test_periodicity.py` / `test_classify.py` — Python reproduces
  the component fixtures exactly (coords/frame; F rel 1e-4, p rel 1e-3; every
  category incl. the order-sensitive boundaries).
- `test_ground_truth_annotation.py` — `load_annotation` matches
  `gt_cds_txs_coords.tsv` for all 70 coding transcripts, plus start/stop codon
  positions and `stop_in_gtf`.
- `test_ground_truth_psites.py` — `psites_from_bam` matches the ORFquant P-site
  tracks **position-for-position** (all/uniq/uniq_mm) and junction counts.
- `test_ground_truth_orfs.py` — `run_orfquant` reproduces ORFquant's 5 chr22 ORFs
  exactly: transcript, coordinates, category, p-value, P_sites, ORF_pct_P_sites,
  ORFs_pM, and protein sequence.
- `test_annotation_pipeline.py` — synthetic-genome smoke test (uORF + CDS).

Run: `pytest -q` (69 tests). Ground-truth tests carry the `groundtruth` marker and
`skip` if the genome FASTA or `gt_*.tsv` fixtures are absent.

## Coverage tiers (from DESIGN.md)

- **A — numerical core** (`get_orfs`, F-test): ✅ matches ORFquant.
- **B — classification**: ✅ matches the R cascade.
- **C — annotation build**: ✅ real chr22 GENCODE v47 vs `prepare_annotation_files`.
- **D — end-to-end `run_ORFquant`**: ✅ P-site tracks and the full ORF set (with
  quantification) match a real ORFquant run on the chr22 fixtures.

## Remaining ground-truth gaps

The chr22 sample is shallow — ORFquant calls 5 ORFs (N_truncation / nested / dORF
/ ORF_annotated), one per gene, with no clean out-of-CDS uORF and no multi-ORF
gene. A deeper BAM or a different locus would add: an end-to-end **uORF** call
(the lab's headline case, currently validated only at the component level), a
**multi-ORF-per-gene** gene to exercise the overlapping `total_Psites`
deconvolution, and `ORF_category_Tx_compatible` / `ORF_category_Gen` coverage. See
`OPEN_ISSUES.md` §B'/C.
