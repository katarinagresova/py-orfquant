# Differences vs RiboStan (to address / keep in mind)

*RiboStan-specific behaviours the lab should be aware of when comparing
`py-orfquant` output to RiboStan, and RiboStan defects `py-orfquant` deliberately
does **not** inherit (it ports ORFquant, not RiboStan). Line refs are to
`RiboStan-old/R/*.R` unless marked `[new]` (the `RiboStan/` branch).*

See also [`ORFQUANT_VS_RIBOSTAN.md`](ORFQUANT_VS_RIBOSTAN.md) for the full
functional/implementation comparison.

---

## 1. RiboStan defects `py-orfquant` avoids by design

### D1 🔴 Periodicity p-value is dead code (uORF calling filters on the wrong quantity)
`periodicity_tests.R:50–53` — `ftestvect` returns `c(Fmax_3nt, spect_3nt)` and the
`pf()` p-value below the early `return` is unreachable. `ftest_orfs` then labels
the returned **spectral power** as `p.value` (`colnames(...) <- c("spec_coef",
"p.value","orf_id")`), so `periodicity_filter_uORFs(... p.value < 0.05)` filters
on power, not significance. **Present in RiboStan-old; the whole uORF filter is
statistically meaningless.**
→ `py-orfquant` computes `pf(F, 2, 2k−2)` correctly (`periodicity.py`), as
ORFquant's `calc_orf_pval` does.

### D2 🔴 F-test runs on all ORFs, not the P-site-bearing subset
`periodicity_tests.R:81` — `orfs <- anno$trspacecds[]` overwrites the intended
`anno$trspacecds[orfs]`, so every CDS is tested with misleading length
normalisation.
→ `py-orfquant` tests only ORFs with coverage, matching ORFquant.

### D3 🔴 Minus-strand uORF search is exon-order-scrambled `[new]`
`find_uorfs.R` `.append_cds_to_utrs` / `.set_exon_rank` return `reduce()`-ordered
(ascending-genomic) exons; `extractTranscriptSeqs` then builds the scanned
sequence as `revcomp(each exon)` in that order, while `pmapFromTranscripts` maps
hits back by true 5′→3′ order. On the minus strand the two orderings disagree, so
a uORF is **found in one coordinate frame and placed in another**. This is the
regression the "fixed" branch introduced into previously-working code.
→ `py-orfquant` enumerates ORFs in explicit transcript order with strand handled
once, and validates minus-strand ORF coordinates against ORFquant fixtures.

### D4 🟡 No multiple-testing correction (old); BH added late (new)
RiboStan-old uses raw `p<0.05` across thousands of uORFs (~250 expected false
positives even if calibrated). RiboStan-new adds BH q-values + nested-uORF pruning
`[new]`.
→ `py-orfquant` follows ORFquant's per-ORF `pval<0.05` for *calling* translated
ORFs (ORFquant does not BH-correct — it tests candidate ORFs, not a huge screen),
but exposes BH/pruning as an optional post-filter for discovery-screen use.

### D5 🟡 `trgiddf$uORF` always FALSE → gene-level expr doesn't exclude uORFs
(Documented in `py-ribostan`.) A transcript_id is compared against `<tx>_<n>` uORF
ids, so the flag never fires; `gene_level_expr` silently includes uORFs.
→ `py-orfquant` tracks ORF category explicitly, so uORF exclusion is unambiguous.

### D6 🟢 `get_metacodon_profs` parallelism typo (`'paralell'`); `testthat` in Imports
Cosmetic/packaging; not relevant to ORF calling. Noted for completeness.

---

## 2. Genuine functional differences (not bugs) to keep in mind

| Aspect | RiboStan | py-orfquant (ORFquant) | Implication for comparison |
|---|---|---|---|
| **Alignment space** | transcriptomic BAM | genomic BAM, splice-aware | Inputs are *not* interchangeable; a RiboStan run and an ORFquant run start from different BAMs |
| **P-site offsets** | computed internally (`get_offsets`, CDS-inclusion) | external offsets file | offset values may differ; expose a `get_offsets`-equivalent later for parity |
| **Quantification** | EM/Stan isoform simplex → RITPM | unique-feature + `total_Psites` (no EM) | per-isoform densities can differ where isoforms share all reads (non-identifiable); gene/CDS totals agree |
| **ORF set** | annotated CDS + ORFik/C++ uORFs | all-frame de-novo ORFs, all categories | py-orfquant finds many more candidate ORFs |
| **uORF start codons** | ATG/CTG/GTG (ORFik/C++) | ATG by default (`canonical_start_only=T`); near-cognate optional | different uORF inventories; set the start policy explicitly when comparing |
| **Output units** | RITPM (TPM-like density) | P_sites, `ORF_pct_P_sites`, `ORFs_pM` | not the same scale; compare ranks / within-gene fractions |
| **Codon occupancy / elongation, KL QC** | present (`model_TE.R`, `kl_div.R`) | absent (out of ORFquant scope) | if the lab needs these, port them from `py-ribostan`, not ORFquant |

---

## 3. Migration / comparison guidance for the lab

- To reproduce RiboStan's **CDS quantification** correlation: compare
  `py-orfquant` per-gene P-site totals against RiboStan gene-level RITPM. Expect
  strong correlation (both count periodic P-sites per coding region).
- To get the **uORF/out-of-CDS calls RiboStan couldn't do reliably**: use
  `py-orfquant`'s `ORF_category_Tx_compatible` (uORF / overl_uORF / dORF /
  overl_dORF / nested_ORF / novel …). This is the intended replacement for the
  broken `periodicity_filter_uORFs` path.
- When a discrepancy appears, first check it isn't one of D1–D3 (RiboStan wrong)
  vs a real biological difference. The ORFquant path is the trusted reference.
- `py-ribostan` (separate repo) faithfully reproduces RiboStan **including its
  bugs** — useful as a bug-for-bug oracle when auditing why an old RiboStan number
  came out the way it did. `py-orfquant` is the *corrected, trusted* path.
