# Open issues & known problems to address later

*Critical review of ORFquant behaviours that a faithful port must decide about,
plus `py-orfquant`'s own TODOs. Each ORFquant item cites the exact R line in
`ORFquant/R/orfquant.R`. "Decision" = what `py-orfquant` does. Because ORFquant is
the trusted ground truth, some bugs we **reproduce** (to match results) and flag
for a future corrected mode; genuinely harmful ones we **fix** and log here so the
divergence is auditable.*

Severity: 🔴 affects results (esp. uORF/out-of-CDS calls) · 🟡 correctness edge ·
🟢 cosmetic/perf.

---

## A. ORFquant bugs & quirks

### A1 🔴 Classification `if`-cascade is order-sensitive (last-true-wins)
`annotate_ORFs` lines 2782–2800 (tx) and 2928–2980 (genomic) are sequential
`if`s, not `if/elif`; the *intended* label only emerges because later assignments
overwrite earlier ones. A true `uORF` first matches `overl_uORF` then is
overwritten by `uORF`; a true `dORF` first matches `overl_dORF` then `dORF`.
**Decision:** `classify.py` encodes the intended semantics explicitly, ordering
`uORF` before `overl_uORF` and `dORF` before `overl_dORF`, and verifies every
branch against a dumped R grid. **This is the single most important correctness
item for the lab's uORF/out-of-CDS goal.**

### A2 🔴 Stop-codon convention coupling (`stop_in_gtf`)
`ann_stop = end(cds_txs_coords) − 3` (line 2779) assumes the annotated CDS
includes the stop codon. `cds_txs_coords` comes straight from `cdsBy(txdb,"tx")`
with no stop adjustment (contrast the `start_stop_codons` geometry at 3722–3726).
A GTF whose CDS *excludes* the stop mislocates every annotated stop → every
`same-stop` / `Alt_stop` / uORF-vs-CDS boundary shifts by 3 nt.
**Decision:** `annotation.py` detects the convention (like `stop_in_gtf`) and
normalises CDS ranges to a single documented convention before classification;
`classify.py` asserts the convention it received.

### A3 🔴 `max_cdsok` splice reference is stale for out-of-CDS ORFs
`max_cdsok` is initialised once (line 2564) and reassigned **only** inside the
`sum(overl)>0` branch (line 2900). For ORFs that don't overlap the CDS — exactly
the uORFs/dORFs/novel ORFs of interest — `annotate_splicing(ref_cds=max_cdsok)`
(line 2983) gets a stale/empty reference, so `annotation_wrt_longest` is
order-dependent garbage for them.
**Decision:** set the splice reference (`max_cds[gene]`) explicitly per ORF.

### A4 🔴 `canonical_start_only` ignored on a single core
The `alt_init_codons` / ATG-only restriction is applied only in the `%dopar%`
branch (lines 3176–3178); the serial branch (3191–3207) never applies it, so a
1-core run can call **near-cognate-start uORFs** that a multi-core run wouldn't.
Directly changes which uORFs are found.
**Decision:** apply the start-codon policy uniformly regardless of parallelism.

### A5 🟡 F-test `df2` hardcoded to 46
`calc_orf_pval` lines 349/351: `pf(q, df1=2, df2=(2*24)-2)` uses the literal 24,
not the `tapers` argument. Changing `tapers` changes F but not df2.
**Decision:** default `tapers=24` reproduces ORFquant exactly; we expose `tapers`
and compute `df2 = 2*tapers − 2` correctly, defaulting to the value that matches.

### A6 🟡 `select_start` percent-vs-fraction unit bug
Global filter (line 242) compares `ave_pct_fr` (a percentage, 0–100) against
`cutoff_ave = 0.5` (a fraction) → passes almost everything (near no-op). The
per-segment selection (line 277) uses the fraction correctly.
**Decision:** reproduce the effective behaviour (the global filter is ~inert) but
document it; a corrected mode compares against `50`.

### A7 🟡 `prepare_for_ORFquant` offset-table column mismatch
Error text (line 4012) says columns `rl`,`cutoff`,`compartment`, but the code
reads `read_length` and `cutoff` by name (lines 4346/4359). A file with `rl`
silently yields no P-sites.
**Decision:** `psites.py` accepts `read_length`+`cutoff`+compartment, validates
explicitly, and errors loudly on a bad header.

### A8 🟡 uniq_mm bigWig branch assigns to wrong variable
Line 4074 writes `input_P_sites_uniq` instead of `input_P_sites_uniq_mm`, leaving
`P_sites_uniq_mm` empty and clobbering `P_sites_uniq`.
**Decision:** fixed in the port.

### A9 🟡 Indel reads discarded wholesale; novel junctions dropped
Reads with `I`/`D` in the CIGAR are dropped entirely (lines 4228–4238); junctions
not in the annotation are dropped (lines 4300–4309).
**Decision:** reproduce for parity; expose a flag to keep indel reads later.

### A10 🟡 `from_tx_togen` positional index assumption
Assumes `mapFromTranscripts` returns one range per input in order (line 608 loop);
a dropped out-of-bounds ORF would misalign `ORF_id_tr`.
**Decision:** map by `xHits`/`transcriptsHits`, not positional index.

### A11 🟢 Dead / no-op code
`resSpec2 = dropFreqs(...)` (line ~182, unused); `nostarts` never forwarded
(Stop_Stop forced F); `ps_unq` computed unused; `select_txs`/`select_quantify_ORFs`
`while` loops run exactly once (`change` computed after assignment);
`load_annotation` uses `<<-` globals.
**Decision:** drop dead code; implement the `while` loops as a single pass;
return values explicitly.

### A12 🟢 `trann` positional 5-column rename is fragile
Line 3645 renames surviving biotype/name columns positionally, assuming exactly 5
— brittle across GENCODE (`gene_type`) vs Ensembl (`gene_biotype`) vs `gene_symbol`.
**Decision:** map columns by name with explicit fallbacks.

---

## B. py-orfquant implementation status

The genomic Ribo-seq BAMs + GENCODE v47 reference at
`/fast/AG_Ohler/Katarina/wf-transcode-ribostan/resources` unblocked the whole
end-to-end pipeline. Ground truth is generated by the real ORFquant chain
(`scripts/dump_orfquant_ground_truth.R`: `prepare_annotation_files` →
`prepare_for_ORFquant` → `run_ORFquant`, sourced against the light Bioconductor
packages in the `ribostan` conda env; `FaFile_Circ` comes from the RiboseQC clone,
and `disjointExons`/`reduceByYield` are shimmed via `exonicParts`/a streaming
fold). Comparison is on the committed chr22 fixtures.

| # | Item | Status |
|---|---|---|
| B1 🔴 | End-to-end `run_orfquant` parity (Tier D) | **DONE.** `run_orfquant` reproduces ORFquant's 5 chr22-fixture ORFs exactly: transcript, coords, category, p-value, P_sites, ORF_pct_P_sites, ORFs_pM, protein. (`tests/integration/test_ground_truth_orfs.py`) |
| B2 🔴 | `psites.py` on a real genomic BAM | **DONE.** all / unique / unique+mismatch P-site tracks and annotated junction counts match ORFquant's `prepare_for_ORFquant` position-for-position (`test_ground_truth_psites.py`). |
| B3 🟡 | `quantify.py` `total_Psites` deconvolution | **DONE for the validated case.** `quantify_orfs` (single-ORF-per-gene) is exact vs ground truth; `deconvolve_overlapping` implements the unique-feature + `total_Psites` group scaling with a hand-verified unit test. Remaining: the `unqs_adj` NA-imputation and iterative per-ORF-% cutoff fallbacks (see B3b). |
| B4 🟡 | `readthrough.py` | **DONE (core).** stop-to-stop enumeration + periodicity test on the residual region; unit-tested. Not yet compared to ORFquant's beta output. |
| B5 🟡 | `select_txs` parsimony set-cover | **DONE.** nested removal + single greedy covering pass ported; selects the transcripts that reproduce the exact ORF set. |
| B6 🟡 | Optional L-BFGS-B `optimiz` quantifier | not implemented (off by default in ORFquant too). |
| B7 🟢 | `io.py` writers, `cli.py` | **DONE.** results TSV/parquet, protein FASTA, detected-ORF GTF, BED12; CLI wired to `run_orfquant`. |
| B8 🟢 | Parallelism over gene regions | not yet; correctness first. Regions are independent, so `joblib` over `reduce_gene_regions` is a drop-in later. |
| B9 🟡 | Circular-chromosome wrap in `sequence.py` | single-wrap only; chr22 fixture is not circular. |
| B10 🟡 | Compressed / GFF2 GTF support | still open; standard GENCODE/Ensembl GTF (used now) works. The `RiboStan/test.gc32.gtf` GFF2 export still needs a `convert_gtf`-equivalent. |

## B'. New known differences (introduced by the end-to-end port)

### B3b 🟡 Overlapping-ORF quantification fallbacks not reproduced
`deconvolve_overlapping` implements the main path (unique-feature ratio →
`total_Psites` group scaling). ORFquant additionally imputes `unqs_adj` for ORFs
with no unique feature and iterates a per-ORF-percentage cutoff
(`cutoff_pct=2`) until stable (`select_quantify_ORFs` 1569–1778, 2021–2046).
These only reshape borderline low-coverage overlapping ORFs; the chr22 fixture has
one ORF per gene so they are untested. Needs a multi-ORF-per-gene fixture.

### B5b 🟡 Representative isoform among genomically-identical ORFs
When several isoforms of a gene yield the *same* genomic ORF, ORFquant keeps one
representative (recording the rest in `compatible_with`). The kept transcript
depends on the TxDb transcript ordering. We match it by ordering the
compatible-ORF collapse by GTF appearance (`select._annotation_order`), which
reproduces all 5 chr22-fixture representatives — but this tie-break is not
guaranteed identical to ORFquant's TxDb order on every dataset. The **genomic
ORF, category, p-value and quantification are invariant** to this choice; only the
`transcript_id` label and its transcript-space coordinates can differ.

### B5c 🟡 `ORF_category_Tx_compatible` not computed
ORFquant reports both `ORF_category_Tx` (vs the host transcript's CDS) and
`ORF_category_Tx_compatible` (vs the most-compatible reference transcript). We
compute `category_tx` (matches `ORF_category_Tx` exactly on the fixture) but not
the `_compatible` variant, which needs the full `annotate_ORFs` compatible-tx
resolution. Genomic categories (`ORF_category_Gen`) are likewise not yet produced.

## C. Validation gaps to close
- **Deeper / uORF-bearing fixture.** The chr22 sample is shallow: ORFquant calls
  5 ORFs (N_truncation / nested / dORF / ORF_annotated), no clean out-of-CDS
  uORF. The scientifically-critical uORF path is validated at the component level
  (classification grid, periodicity, detection on real transcripts) but a
  deeper BAM / different locus would give an end-to-end uORF + a multi-ORF-per-gene
  gene to exercise B3b.
- `spec_coef` (adaptive spectrum) differs by ≤~8% from R (as in `py-ribostan`);
  used only for nested-ORF tie-breaks; changed no call in testing.
