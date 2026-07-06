# ORFquant algorithm reference

*Implementation-oriented reference for the ORFquant pipeline, distilled from a
full read of `ORFquant/R/orfquant.R` (v1.00.0) and `FaFile_Circ.R`. Line numbers
refer to `orfquant.R`. This is the spec `py-orfquant` is written against;
divergences and bugs we fix are logged in [`OPEN_ISSUES.md`](OPEN_ISSUES.md).*

## Coordinate contract (internalise first)

- **Transcript space**: 1-based, 5′→3′ along the spliced mRNA, always
  `strand="+"`. All ORF ranges, coverage vectors, and the CDS `cds_txs_coords`
  live here.
- **Genome space**: real chromosome coords + true strand. Produced from tx space
  only via `from_tx_togen` (`mapFromTranscripts` then `setdiff(introns)`).
- **Detected-ORF ranges EXCLUDE the stop codon** (`get_orfs`); widths are always
  multiples of 3. **Annotated CDS (`cds_txs_coords`) INCLUDE the stop codon.**
  Every start/stop comparison in classification hinges on this: ORFquant uses
  `ann_stop = end(CDS) − 3` (tx space) and `sto_or = end(ORF) + 3` (genome space)
  to reconcile the two conventions.
- R `resize(fix="start")` is **strand-aware** (5′ end); `shift()` is **genomic**.
  Every strand branch must be explicit in Python.

---

## 1. Annotation build — `prepare_annotation_files` / `load_annotation`

GTF + genome → the `GTF_annotation` object. Key slots we reproduce:

| Slot | Space | Content |
|---|---|---|
| `exons_txs` | genome | exons per transcript (GRangesList, by tx_id) |
| `cds_txs` | genome | CDS exons per transcript (stop-inclusive) |
| `cds_txs_coords` | **tx** | one range per coding tx: `start = 5′UTRlen+1`, `width = CDSlen` (via `pmapToTranscripts`, chunked by 20000) |
| `start_stop_codons` | genome | width-1 start/stop positions; stop = **first nt of the stop codon**; per-gene representative flags (`reprentative_*`, *sic*) |
| `fiveutrs`/`threeutrs` | genome | UTR minus CDS, reduced, `gene_id` |
| `introns_txs` | genome | introns per transcript |
| `junctions` | genome | unique introns, `type="J"`, tx/gene lists |
| `genetic_codes` | table | per-chromosome NCBI code id: `1` default, `2` vertebrate-mito (`chrM`/`MT`/…), `3` yeast-mito (`Mito`), `5` inverterbrate-mito (`dmel_mitochondrion_genome`) |
| `trann` | table | `gene_id, gene_biotype, gene_name, transcript_id, transcript_biotype` |
| `stop_in_gtf` | scalar | `"*"` if annotated CDS includes stop; drives the stop-codon geometry |

Stop-codon derivation (lines 3722–3726) branches on `stop_in_gtf`: from the last
CDS nt, `shift(-2)` to the codon's first nt, and if the stop is *not* in the CDS,
`shift(+3)` to the base after the CDS. **A wrong `stop_in_gtf` shifts every stop
by 3 nt.**

`FaFile_Circ`: a FASTA wrapper marking organellar contigs circular; `getSeq`
applies strand-aware reverse-complement itself (stock `scanFa` doesn't) and
supports a **single** circular wrap (errors on double-wrap).

---

## 2. P-sites — `prepare_for_ORFquant`

Genomic BAM → three strand-specific width-1 P-site tracks with `$score` (read
count): **all**, **unique** (`mapq>50`), **unique+mismatch** (`mapq>50 &
nchar(MD)>3`). Streamed in chunks of 5,000,000 alignments (`reduceByYield`).

Per read: drop duplicates/secondary (BAM flags) and any read whose CIGAR has
`I`/`D`; strip soft-clips (`S`) and compute `len_adj = qwidth − soft_clips` — this
is matched against the offset table's `read_length`. For read length `rl` with
offset `ct`:

- **Unspliced** (no `N`): P-site at 5′ + `ct` (`+` strand `start+ct`; `−` strand
  `end−ct`).
- **Spliced**: locate which matched (`M`) block the P-site (offset `ct` from the
  5′ end) lands in, by cumulative matched length; place it there. Terminal blocks
  handled inline; middle-block cases go through `get_ps_fromsplice{plus,min}`
  (which walk the M-blocks and place the residual offset).

Offset table columns (the *code* names): **`read_length`**, **`cutoff`**, +a 3rd
compartment column (`"nucl"` = all non-circular chromosomes). Junctions are
counted and matched to annotated junctions only.

*Bugs to fix, not reproduce:* uniq_mm bigWig branch assigns to the wrong variable
(line 4074); error message names `rl`/`compartment` but code reads
`read_length`/`cutoff`. See `OPEN_ISSUES.md`.

---

## 3. ORF enumeration — `get_orfs` (line 47)

Per transcript, per frame `u ∈ {0,1,2}`:
1. `pept = translate(seq[u+1:])`. **Starts = residues == "M"** ⇒ ATG-only under
   the standard code (near-cognate starts only if the genetic-code table maps
   them to M — e.g. via `canonical_start_only=FALSE`).
2. Start nt of peptide index `i`: `3i + u − 2`. Stop marker: `3j − 3 + u` (last nt
   before the stop codon).
3. Each start pairs with the nearest downstream in-frame stop; ORF `[start, stop
   marker]` — **stop codon excluded**, width % 3 == 0.
4. `get_all_starts=TRUE` (default) keeps every nested ATG; `FALSE` reduces to the
   longest per stop.

Returns a GRangesList `frame_0/1/2`, `seqnames="<tx>_frame_<u>"`, mcols
`type="ORF"`, `score`. Frame is dropped by the caller (all frames pooled per tx).
`Stop_Stop=TRUE` (RiboTaper-style no-start mode) exists but is **not used** by the
pipeline.

---

## 4. Multitaper 3-nt periodicity F-test — `take_Fvals_spect` (174) / `calc_orf_pval` (317)

The translation-evidence test. **This must match numerically** (verified: the
formula below reproduces `multitaper::spec.mtm(..., Ftest=TRUE)` bit-for-bit).

For a P-site coverage vector `x` of an ORF (length `N`), `K=24` tapers, `NW=12`:

1. **Data zero-pad** if `N < 25`: pad to length 50, `floor((50−N)/2)` left,
   `ceil` right.
2. **FFT length** `nFFT = 1024` if data length `< 512`, else `2·2^⌈log₂N⌉`.
3. **DPSS** `v_k(t)`, k=1..K (unit energy). `H_k = Σ_t v_k(t)` (taper DC gain);
   odd-order tapers' DC forced to 0 in centring.
4. **Slepian centring**: subtract `ĉ = (Σ_k H_k·Σ_t v_k(t)x(t)) / Σ_k H_k²` from
   `x`.
5. **Eigencoefficients** `J_k(f) = FFT{v_k·x, zero-padded to nFFT}`, positive
   freqs only (DC dropped).
6. **Harmonic F at frequency bin nearest 1/3**:
   ```
   μ(f)  = (Σ_k J_k(f)·H_k) / Σ_k H_k²
   F(f)  = (K−1)·|μ(f)|²·Σ_k H_k²  /  Σ_k |J_k(f) − μ(f)·H_k|²
   ```
   distributed `F(2, 2K−2)` under H₀ (no harmonic).
7. **p-value** (`calc_orf_pval`): `pf(F, df1=2, df2=46, lower.tail=FALSE)`.
   ⚠ `df2` is hardcoded `2·24−2 = 46`, *not* `2·tapers−2`.

Gates before testing (`calc_orf_pval`): `sum(x>0) > 2` **and** in-frame fraction
`infr = sum(x[1,4,7,…])/sum(x) > cutoff` (`cutoff = cutoff_fr_ave = 0.5`). Not
tested ⇒ `pval = NA` ⇒ dropped by the `pval < 0.05` filter.

`spec_coef` = adaptive-weighted spectrum at the same bin (used only for tie-breaks;
adaptive weights don't affect the F-test). Our `periodicity.py` reuses the
`py-ribostan` implementation, already validated to ~1e-9 against R.

---

## 5. Start selection — `select_start` (line 209)

Among nested ATG ORFs sharing a stop, pick one start: walk candidate starts most-
upstream first, and select the first start from which the segment to the next
candidate carries in-frame P-site fraction ≥ `cutoff_ave` (0.5, a *fraction* here
— correct units). Falls back to the shortest ORF. (There is a separate
percent-vs-fraction unit bug in the *global* filter at line 242 that is nearly a
no-op — see `OPEN_ISSUES.md`.)

---

## 6. Transcript selection — `select_txs` (line 636)

Flatten a gene region into disjoint exon bins (`type="E"`) + junctions
(`type="J"`), count P-sites per feature (`Σ score·width`), then pick a minimal
transcript set that (a) covers all read-bearing ("good") features and (b) among
ties prefers transcripts with fewer unsupported *internal* ("bad") features.
Reads are assigned to *features*, and isoform ambiguity is resolved by
parsimonious set-cover. Region gate: `Σ signal > 4`. The `while` loop **runs once**
(a `change` computed-after-assignment quirk).

---

## 7. Detection wiring — `detect_translated_orfs` (line 404)

Per selected transcript: build tx-space coverage from genomic P-sites
(`mapToTranscripts` + weighted `coverage`), `get_orfs`, `select_start`,
`calc_orf_pval`, keep `pval < 0.05` (or `pval_uniq` if `uniq_signal`), translate to
protein, `from_tx_togen` to genomic coords, attach gene/tx metadata. Then
deduplicate ORFs with identical genomic structure (`compatible_with`). Returns
`ORFs_tx_position`, `ORFs_genomic_position`, `ORFs_features`.

---

## 8. Quantification — `select_quantify_ORFs` (line 1157)

**No EM.** Multimappers are pre-weighted in `$score`; `P_sites_uniq` is unique
reads only. Steps:

1. Build features (exon bins + junctions) across the region's ORFs; count `reads`
   / `unique_reads`. Junction coverage uses a **fixed length of 60**.
2. Remove nested ORFs (feature-set subset of another with strictly more features);
   greedy set-cover to select ORFs (single pass).
3. **Unique-feature ratio**: `unqs[i] = min(1, mean(cov[unique features]) /
   mean(cov[all features]))` — the fraction of an ORF's coverage attributable to
   it. Multi-case deconvolution (`unqs_adj`) resolves ORFs with no unique feature
   by subtracting others' expected contributions.
4. Optional `optimiz` (**off by default**): L-BFGS-B fit of per-ORF `[0,1]` scale
   factors minimising mean-abs-diff between predicted and observed per-feature
   coverage. *Not* an EM.
5. `scaling="total_Psites"` (default): group ORFs (`orfgrps`, lines 1890-1919),
   then rescale each group so `Σ assigned P-sites = Σ observed feature P-sites`.
   Then `P_sites[i] = P_sites_raw[i] · min(1, final_scale·unqs)`.
   **The grouping is NOT connected components** — it is order-dependent and
   quirky: iterating features in genomic order, a feature whose members are *all*
   still ungrouped appends each as a *separate singleton*, and the merge step
   (`which(orfgrps %in% fezzo)`) matches only *singleton* groups (an R
   list→character coercion artefact). So ORFs that first co-occur in an all-new
   feature stay separate unless a later feature re-links a singleton. This is
   **load-bearing**: it isolates e.g. a uORF sharing only its (all-new) first
   exon with the host CDS into its own group, letting its scale reach 1 and its
   `P_sites` equal `P_sites_raw`. `pyorfquant.quantify._orfquant_groups`
   reproduces this exactly (getting it "right" as true components drops the uORF).
6. `ORF_pct_P_sites` (per-gene %), `ORF_pct_P_sites_pN` (length-normalised %).
7. Cutoffs, iterated until none removed (each round re-runs steps 3-6 on the
   survivors): `cutoff_pct=2` (min % of gene translation; the only active
   default), `cutoff_cums=NA`, `cutoff_P_sites=NA`. ORFs below the cutoff are
   dropped from the results, not just zeroed.

*Signature defaults differ from the docstring* (`NA/2/NA` vs `99/1/10`) — we take
the signature values.

`pyorfquant` ports the full function in `quantify.select_quantify_orfs`, run
per gene region between detection and classification (as in ORFquant), so the
final ORF set is already pruned and quantified before classification.

---

## 9. ORF classification — `annotate_ORFs` (line 2549)

The uORF/dORF/etc. labels. Produces per ORF: `ORF_category_Tx` (vs CDS on the
ORF's own transcript), `ORF_category_Tx_compatible` (vs a compatible,
protein-coding-preferred transcript — **the biologically meaningful label; used in
the FASTA/GTF export**), `ORF_category_Gen` (vs the gene's longest CDS in genome
space), and `NC_protein_isoform` (N/C terminus vs longest protein).

### Transcript-space tree (lines 2782–2800)

If host transcript has no CDS ⇒ `"novel"`. Else, with detected ORF `(sta, sto)`
(stop-exclusive) and annotated `(ann_sta, ann_sto = end(CDS) − 3)`:

**Same stop** (`sto == ann_sto`):
- `sta == ann_sta` → `ORF_annotated`
- `sta < ann_sta` → `N_extension`
- `sta > ann_sta` → `N_truncation`

**Different stop** — ⚠ the R is a **sequential `if` cascade where the last true
statement wins**. As a correct `if/elif` (ordered to give the intended labels):
- `sta < ann_sta & sto < ann_sta` → **`uORF`** (entirely upstream, no CDS overlap)
- `sta < ann_sta & ann_sta ≤ sto < ann_sto` → **`overl_uORF`** (upstream, overlaps CDS out of frame)
- `sta < ann_sta & sto > ann_sto` → `NC_extension`
- `sta > ann_sto & sto > ann_sto` → **`dORF`** (entirely downstream)
- `ann_sta < sta ≤ ann_sto & sto > ann_sto` → **`overl_dORF`** (downstream, overlaps CDS)
- `ann_sta < sta & sto < ann_sto` → `nested_ORF`
- `sta == ann_sta & sto < ann_sto` → `C_truncation`
- `sta == ann_sta & sto > ann_sto` → `C_extension`

> **Critical for the lab:** `uORF` must be tested **before** `overl_uORF`, and
> `dORF` before `overl_dORF` — a naive `elif` in R source order mislabels every
> out-of-CDS ORF. `py-orfquant` encodes the intended (last-wins) semantics
> explicitly and tests them against a dumped R grid.

### Genome-space tree (lines 2856–2981)

If ORF doesn't overlap gene CDS ⇒ `novel` / `novel_Upstream` / `novel_Downstream`
/ `novel_Internal` (by position relative to the nearest CDS gene's genomic span,
strand-aware). If it overlaps ⇒ `overlaps_CDS` refined to `exact_start_stop`,
`Alt5_start`, `Alt3_start`, `Alt5_stop`, `Alt3_stop`, and the four
`Alt{5,3}_start_Alt{5,3}_stop` combinations (with `+3` stop reconciliation).

`NC_protein_isoform`: compare first/last `segm=10` aa of the ORF protein vs the
longest CDS protein → `same` / `N` / `C` / `N_C`.

NMD flag: `NMD_candidate = (last exon-exon junction position − ORF stop) > 0`.

*Bug to fix:* `max_cdsok` (splice reference for `annotation_wrt_longest`) is stale
for out-of-CDS ORFs (only assigned in the overlap branch) — set the reference
explicitly per ORF. See `OPEN_ISSUES.md`.

### `annotate_splicing` (line 2092)

Per-exon splice classification vs a reference CDS: `same/up/down_{5ss,3ss}`
combinations (± `CDS_spanning;` prefix), `new_CDS*`, `missing_CDS`, with
`_5prime/_3prime/_notoverl` suffixes for terminal/internal runs.

---

## 10. Readthrough — `get_reathr_seq` (895) / `detect_readthrough` (979)

Remove P-sites already explained by detected ORFs; on the residual in-frame signal
past each ORF's stop, test successive stop-to-stop segments for periodicity
(`pct_fr ≥ 0.5 & pval ≤ 0.05`) and extend through consecutive periodic segments.
Beta feature.

---

## 11. Orchestration — `ORFquant` (3033) / `run_ORFquant` (3116)

Per gene region (`reduce`d gene loci with `> 4` P-sites): `select_txs` →
`detect_translated_orfs` → `select_quantify_ORFs` → `annotate_ORFs` →
`detect_readthrough`. Parallel over regions via `doMC`/`foreach`. Outputs:
`*_final_ORFquant_results` (RData), `*_Detected_ORFs.gtf`, `*_Protein_sequences.fasta`
(header `ORF_id_tr|gene_biotype|gene_id|ORF_category_Gen|ORF_category_Tx_compatible`),
plus a TPM-like `ORFs_pM` (P_sites/width normalised to 1e6).

Key defaults: `all_starts=T`, `canonical_start_only=T` (ATG only),
`cutoff_fr_ave=.5`, `cutoff_pct=2`, `scaling="total_Psites"`, p-value `< 0.05`,
region gate `> 4` P-sites.

> *Bug:* `canonical_start_only` is applied only in the multi-core branch — a
> single-core run silently uses alt-init starts. We apply the start-codon policy
> uniformly. See `OPEN_ISSUES.md`.
