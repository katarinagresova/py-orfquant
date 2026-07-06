# ORFquant vs RiboStan — functionality and implementation

*What the two tools do, where they agree, and where they differ — in
functionality and in how each is implemented. Based on a full read of
`ORFquant/R/orfquant.R`, `RiboStan-old/R/*.R`, and `RiboStan/R/*.R`. This is the
lab-facing answer to "what is the difference between ORFquant and RiboStan-old".*

---

## 1. One-paragraph summary

Both tools take Ribo-seq footprints + a genome annotation and quantify
translation with a multitaper 3-nt periodicity test — they share **the same
F-test code lineage** (Dermot Harnett authored the periodicity code in both).
But they solve **different problems in different coordinate systems**:

- **ORFquant** is a **de-novo ORF discovery + classification** tool. It works in
  **genomic** coordinates, is **splice-aware**, enumerates *all* candidate ORFs
  in every reading frame of every transcript, tests each for periodicity,
  quantifies overlapping ORFs against each other, and **classifies each ORF
  relative to the annotated CDS** (uORF / dORF / N-/C-extension / nested / novel
  / readthrough …). Its whole reason for being is finding and labelling ORFs,
  especially non-canonical ones.
- **RiboStan** is an **isoform-aware CDS quantification** tool. It works in
  **transcriptomic** coordinates (reads pre-aligned to a transcriptome),
  estimates per-isoform ribosome-footprint densities (RITPM) via an EM/Stan
  optimiser, and adds two bolt-ons: uORF discovery (via `ORFik::findUORFs`) and a
  periodicity filter. It does **not** enumerate ORFs in all frames, does **not**
  classify ORFs into categories, and its uORF/periodicity path is buggy (§5).

They were found to **agree on CDS-level quantification** — which makes sense,
because both reduce to "count periodic P-sites per coding region". They **diverge
on everything about ORF *discovery and classification***, which is exactly what
`py-orfquant` targets.

---

## 2. Functionality comparison

| Capability | ORFquant | RiboStan-old |
|---|---|---|
| **Input alignment space** | **Genomic** BAM (splice-aware) | **Transcriptomic** BAM (reads on transcript FASTA) |
| **Splice awareness** | Yes — P-sites placed across junctions; ORFs mapped tx↔genome | No — everything is in transcript space already |
| **Annotation build** | `prepare_annotation_files`: TxDb + BSgenome/FaFile, exon/CDS/UTR, tx-space CDS coords, start/stop codons, junctions, genetic codes per chrom | `load_annotation`: import GTF, filter valid CDS, build `cdsgrl`/`exonsgrl`/`trspacecds` |
| **P-site offset calibration** | External offsets file (`read_length`,`cutoff`) fed to `prepare_for_ORFquant` | Computed internally (`get_offsets`, CDS-inclusion max) |
| **ORF enumeration** | **Yes** — all ATG→stop ORFs, all 3 frames, every transcript | **No** — only annotated CDS + `ORFik::findUORFs` on 5′UTRs |
| **Near-cognate starts** | Optional (`canonical_start_only=FALSE`) | uORFs: ATG/CTG/GTG (via ORFik); CDS: whatever is annotated |
| **Periodicity test** | Multitaper F-test per ORF, `pval<0.05` to call translated | Same F-test, used only to *filter* uORFs |
| **Start selection** | `select_start` — picks one start per stop from in-frame signal | none (uses annotated / ORFik starts) |
| **Transcript / isoform selection** | `select_txs` — parsimonious feature-based set cover per gene | EM over all isoforms simultaneously |
| **Quantification** | Unique-feature deconvolution + `total_Psites` group normalisation (no EM) | **EM / Stan** simplex MLE distributing multimappers across isoforms → RITPM |
| **ORF classification (uORF/dORF/…)** | **Yes** — 3 category trees + splice + NMD flags | **No** (only a boolean `uORF` flag on ORFik hits) |
| **Readthrough detection** | Yes (`detect_readthrough`, beta) | No |
| **Codon occupancy / elongation** | No | Yes (`model_TE.R`: RUST/GLM) |
| **KL-divergence offset QC** | No | Yes (`kl_div.R`) |
| **Outputs** | Detected-ORF GTF, protein FASTA, per-ORF results, TPM-like `ORFs_pM` | RITPM vector, gene-level expr, periodicity table |

**Net:** ORFquant = ORF *discovery + classification* (genomic, splice-aware).
RiboStan = isoform *quantification + codon models* (transcriptomic). They overlap
only in the periodicity engine and the "count P-sites per CDS" core. RiboStan's
uORF feature is a shallow add-on; ORFquant's is the whole point.

---

## 3. Implementation comparison

### 3.1 Coordinate system & data model
- **ORFquant**: genome-space GRanges/GRangesList; heavy use of
  `mapToTranscripts`/`mapFromTranscripts`/`pmapToTranscripts` to move between
  transcript and genome space; a large `GTF_annotation` list (23 slots). Circular
  chromosome handling via a bespoke `FaFile_Circ` S4 class.
- **RiboStan**: transcript-space throughout; a compact `anno` list
  (`cdsgrl`, `exonsgrl`, `trspacecds`, `cdsstarts`, `uORF`, …). Reads are already
  on transcripts, so no splice mapping is needed for the core path.

### 3.2 ORF finding
- **ORFquant** `get_orfs`: `Biostrings::translate` each frame → find `M`/`*`
  residues → pair each ATG with nearest downstream in-frame stop; **stop-exclusive**
  ranges; all nested starts retained; then `select_start` collapses per stop.
- **RiboStan-old**: no ORF finder for CDS (uses annotated CDS after validity
  filtering: multiple-of-3, has M start & `*` stop, stop stripped). uORFs come
  from `ORFik::findUORFs` on 5′UTRs (extended into the CDS).
- **RiboStan-new**: replaced ORFik with a custom C++ `find_orfs_cpp`
  (`find_uorfs.R`) — ATG/CTG/GTG starts, appends CDS to UTRs, filters exact CDS
  duplicates. (This is where a regression was introduced — §5.)

### 3.3 Periodicity F-test (shared lineage, subtle differences)
Both implement the **same** multitaper Thomson F-test at 1/3 (K=24 tapers, NW=12,
pad short vectors to 50, nFFT 1024/`2·2^⌈log₂n⌉`, `pf(F,2,46)`):
- **ORFquant** `take_Fvals_spect` returns `c(F, spec)`; the p-value is computed
  correctly in `calc_orf_pval` as `pf(F, 2, 46)`, gated on in-frame fraction. **It
  works.**
- **RiboStan-old** `ftestvect`: the p-value line is **dead code** after an early
  `return(c(Fmax_3nt, spect_3nt))`, and the caller mislabels the returned spectral
  power as `p.value`. **It is broken** (§5).

So the *engine* is common, but ORFquant wires it correctly and RiboStan-old does
not.

### 3.4 Quantification
- **ORFquant**: deterministic. Per gene, ORFs compete for shared exon-bin /
  junction features; unique-feature coverage ratios estimate each ORF's share, and
  a `total_Psites` group normalisation makes assigned P-sites sum to observed. An
  optional L-BFGS-B fit exists but is off by default. **No probabilistic read
  reassignment.**
- **RiboStan**: probabilistic. A Stan (or EM in `py-ribostan`) simplex MLE
  `maximise Σ_reads log(M·n)` distributes multimapping reads across isoforms →
  RITPM. This is the RSEM/Salmon mixture model.

Both were reported to agree at CDS level because, for a well-expressed single-
isoform gene, "unique-feature share × total P-sites" and "EM isoform density"
converge to the same per-CDS count.

### 3.5 Dependencies & runtime
- **ORFquant**: `devtools`, `Gviz`, `tidyverse`, `GenomicFiles`, `doMC`,
  `multitaper`, BSgenome forging. Heavy, partly unbuildable today; ~10 h / 6 cores
  / 20 GB for a transcriptome.
- **RiboStan**: `rstan` (or ORFik in old), `multitaper`, standard Bioc. Lighter,
  but `rstan` compilation is itself often broken.

---

## 4. Where they agree vs. disagree (practical)

- **Agree**: CDS-level translation quantity for expressed protein-coding genes
  (validated by the lab). Both rest on periodic P-site counting per coding region.
- **Disagree / ORFquant-only**: which ORFs *exist* (all-frame enumeration),
  which start codon, the uORF/dORF/extension/nested/novel **category**, splice
  relationship to the CDS, readthrough. These are precisely the things RiboStan
  either doesn't do or does with broken code.

---

## 5. Why RiboStan's uORF / out-of-CDS calling is unreliable

Three defects, all in the periodicity path, present in **RiboStan-old**:

1. **Dead p-value code** (`periodicity_tests.R:50–53`): `ftestvect` returns
   `c(Fmax_3nt, spect_3nt)` and the `pf(...)` p-value below the `return` is never
   reached. The caller then labels **spectral power** as `p.value`, so
   `filter(p.value < 0.05)` filters on power, not significance.
2. **Filter overwritten** (`periodicity_tests.R:81`): `orfs <- anno$trspacecds[]`
   discards the P-site-based ORF subset, so the test runs on *all* ORFs with
   misleading length normalisation.
3. **No multiple-testing correction**: raw `p < 0.05` across thousands of uORFs.

**RiboStan-new** fixed all three (real `pf(F,2,2k−2)`, `anno$trspacecds[orfs]`, BH
q-values, nested-uORF pruning) — but its custom C++ uORF finder introduced a
**new** regression: on the minus strand, `.append_cds_to_utrs` reorders exons by
genomic position while `pmapFromTranscripts` maps hits back by true 5′→3′ order,
so minus-strand uORFs are *found in one coordinate frame and placed in another*.
Net: the "fixed" version broke minus-strand uORF placement — matching the lab's
observation that the fixes "introduced problems into parts that worked before".

**ORFquant avoids all of this**: it wires the F-test correctly, enumerates ORFs
in genomic space with explicit strand handling, and classifies each ORF's
position relative to the CDS. That is why `py-orfquant` ports ORFquant rather than
patching RiboStan.

Full, itemised RiboStan issues and what `py-orfquant` does instead:
[`RIBOSTAN_DIFFERENCES.md`](RIBOSTAN_DIFFERENCES.md). ORFquant's own bugs (which
we fix): [`OPEN_ISSUES.md`](OPEN_ISSUES.md).
