# py-orfquant performance analysis

Analysis only — **no code changed**. Written while the first whole-genome
benchmark run (SRR15513199, TransCODE pilot) was finishing, to keep a correct
baseline before optimising. Every item below is **performance only and must
preserve the exact ORF set** (validate against the baseline run + the chr22
ground-truth tests in `tests/integration/`).

## Status: implemented (2026-07-06)

P0–P4 and P6 are implemented; P5 left as-is (as recommended). Validation on the
chr22 fixture: all 77 tests pass, the serial and parallel (`--jobs`) paths are
byte-identical, and the detected ORF table is identical to the pre-optimisation
baseline to 9 decimal places — same ORF set, coordinates, categories, proteins,
and P-site counts. The only residual difference is in `pval`/`pval_uniq`/`fstat`
at the ~1e-13 relative level, from replacing the padded FFT with the single-bin
DFT (P1.2); this is float summation-order noise, far below any decision boundary
and the `rel=1e-4` ground-truth tolerance. Chr22 test-suite wall-time dropped
~11.6s → ~1.9s. A whole-genome re-run + baseline `diff` on `orf_id` is still the
definitive check.

Where each item landed:
- P0 — `Annotation` now carries `exon_blocks_by_tx`, `strand_by_tx`,
  `seqname_by_tx`, `tx_order`, `exons_by_seq_strand` (built once in
  `load_annotation`); `select.py`, `annotation.exon_blocks`/`transcript_sequence`
  and `pipeline.py` read those instead of scanning the 3M-row `exons` table.
- P1 — `periodicity._dpss_bundle` (cached tapers + DC-gain terms),
  `_line_twiddle` single-bin DFT, and a `want_spec` flag so the detection path
  skips the adaptive-spectrum loop.
- P2 — `detect.detect_translated_orfs_in_tx` computes the gating F-test first and
  defers the second; `select_start` works in tuples; `find_orfs` skips the
  redundant sort on the `get_all_starts` path.
- P3 — `load_annotation(..., cache_dir=...)` (pickle keyed by GTF/FASTA
  path+mtime+size, version in the filename); `--cache-dir` CLI flag.
- P4 — `sequence.genetic_code` is `@cache`d.
- P6 — `pyorfquant/_threadpin.py` pins BLAS/OpenMP to 1 thread before numpy
  imports (honours a user-set value).

## Baseline observed (SRR15513199, GENCODE v47, whole genome)

| Phase | Time | Notes |
|---|---|---|
| `load_annotation` | ~63–74 s | GTF parse (3.06 M feature rows) + pandas group-bys |
| `psites_from_bam` | ~35 s | per-read Python loop over 2.53 M reads |
| region scan (serial) | **~6–7 h** | 60,887 regions; ~17 % pass the P-site gate |
| region scan (16 fork workers) | ~30–60 min | linear-ish; see §6 |

The region scan dominates by two orders of magnitude, so it is where all the
attention should go. Parallelism (already added) divides it by ~N cores but
leaves the **redundant per-region work** in place; the items below remove that
work and compose with parallelism.

---

## P0 — Eliminate full-DataFrame scans in the hot loops (biggest win by far)

The region loop repeatedly filters the **entire** `annotation.exons` table
(~3.06 M rows) with boolean masks, once (or several times) *per region* and *per
selected transcript*. These are O(N_exons) each and run ~10⁴–10⁵ times.

Concrete offenders:

1. **`select._annotation_order(annotation)`** — [select.py:37](../src/pyorfquant/select.py#L37), called from `select_txs` [select.py:163](../src/pyorfquant/select.py#L163). Rebuilds a dict over `annotation.exons["transcript_id"].tolist()` (3 M elements) **on every gated-in region** (~10⁴×). Order-of-magnitude: ~0.15 s × ~10⁴ ≈ **~25 min of pure repeated work**, all identical.
   → Compute **once** and cache on the `Annotation` (or pass in). Trivial, huge.

2. **`select._build_features` / `_junction_members`** — [select.py:119](../src/pyorfquant/select.py#L119), [select.py:98](../src/pyorfquant/select.py#L98). Each does `annotation.exons[(seqname==)&(strand==)&…]` over all 3 M rows, per region.
   → Pre-group exons by `(seqname, strand)` **once** (dict of small frames or, better, per-seqname numpy arrays of `start/end/tx`), and slice per region. Or attach a coarse interval index (bucket by seqname → sorted starts) so a region only touches its own exons.

3. **`annotation.exon_blocks` and `transcript_sequence`** — [annotation.py:240](../src/pyorfquant/annotation.py#L240), [annotation.py:249](../src/pyorfquant/annotation.py#L249). Each does `annotation.exons[annotation.exons["transcript_id"] == tx]` — a full 3 M-row scan. `transcript_sequence` calls `exon_blocks` **and** re-scans itself → ~3 full scans per selected transcript, for thousands of selected transcripts.
   → Build `exon_blocks_by_tx: dict[str, list[(start,end)]]` (+ `seqname/strand` per tx) **once** in `load_annotation` (the loader already computes `exon_blocks_by_tx` internally at [annotation.py:173](../src/pyorfquant/annotation.py#L173) — expose it on `Annotation` and reuse). Then `exon_blocks`/`transcript_sequence` become O(exons-in-this-tx).

**Expected impact:** this is almost certainly the dominant serial cost. Replacing
these repeated O(3 M) scans with one-time indexing should cut the region-scan
wall-time by ~10× or more *before* any parallelism, and it makes each fork
worker cheaper too. **Do this first.**

Risk: low (pure reindexing; same values). Coordinate/ordering must be preserved
(e.g. `_annotation_order` must stay GTF-appearance order — it feeds the
`select.select_parsimony` set-cover tie-breaks that pick which transcripts, and
downstream which ORFs, ORFquant keeps).

---

## P1 — Multitaper F-test (`periodicity.take_fvals_spect`) — the hot inner call

Called for essentially every surviving candidate ORF; two independent wins:

1. **DPSS tapers are recomputed every call.** [periodicity.py:47](../src/pyorfquant/periodicity.py#L47) calls `scipy.signal.windows.dpss(taper_n, nw, Kmax=24, …)` per ORF. DPSS is a tridiagonal eigenproblem; `taper_n` is the ORF coverage length, and lengths recur heavily across ORFs.
   → `functools.lru_cache` (or a module dict) keyed by `(taper_n, nw, k)` returning `(tapers, ratios, h, hsq)`. Bound the cache; cache hit rate will be high. Big win, zero numerical change.

2. **A full FFT is computed but only one bin is used.** [periodicity.py:62](../src/pyorfquant/periodicity.py#L62) does `np.fft.rfft(tapers * x, n=nfft, axis=1)` with `nfft=1024` (for short ORFs) then immediately takes `yk[:, ci]` — the single bin nearest 1/3 [periodicity.py:64-65](../src/pyorfquant/periodicity.py#L64). `_adaptive_spectrum` also only uses that one bin.
   → Replace the length-1024 FFT (×24 tapers) with a **single-bin DFT**: `ykf = (tapers * x) @ exp(-2πi·ci·arange(npts)/nfft)`. O(k·npts) instead of O(k·nfft·log nfft), and it removes the pad-to-1024 waste for short ORFs. Precompute the twiddle vector per `(npts, nfft)` (also cacheable). Numerically identical to the used bin.

3. **`_adaptive_spectrum` runs a ≤100-iteration loop per ORF** ([periodicity.py:129](../src/pyorfquant/periodicity.py#L129)) to produce `spec`, which the docs note is used **only** for nested-ORF tie-breaks and "changed no call in testing" (OPEN_ISSUES C).
   → Compute `spec` **lazily** (only when a tie-break actually needs it), or at least skip it on ORFs that will be dropped. Removes a per-ORF iterative loop from the common path.

Risk: low/medium. (1) and (2) are exact; (3) changes *when* `spec` is computed — keep it available where the tie-break reads it.

---

## P2 — Detection loop (`detect.py`)

1. **`pval_uniq` is computed for every ORF even when unused.** [detect.py:181-182](../src/pyorfquant/detect.py#L181) runs `_orf_pval` twice (all-reads and unique) per ORF, but the default gate uses `pval` (`uniq_signal=False`) and `pval_uniq` is only *reported* for kept ORFs.
   → Compute `pval` first; **only for ORFs passing the gate**, compute `pval_uniq`. Roughly halves F-test calls among frame-passing ORFs in the common path. (When `uniq_signal=True`, gate on `pval_uniq` first instead.)

2. **Per-transcript pandas churn.** `select_start` builds `r._asdict()` rows and multiple small `DataFrame`s ([detect.py:87-111](../src/pyorfquant/detect.py#L87)); `find_orfs` builds and `sort_values` a DataFrame per transcript ([orfs.py:98-102](../src/pyorfquant/orfs.py#L98)).
   → Work in plain lists / numpy inside these functions; construct a single DataFrame at the end of `detect_translated_orfs_in_tx`. Reduces per-transcript constant overhead (matters because it runs for every selected transcript).

Risk: low, but `select_start`'s selection order and the last-true-wins semantics must be preserved exactly.

---

## P3 — Annotation load caching (per-sample, one-time, but ×N samples)

`load_annotation` re-parses the same 521 MB GTF (~63–74 s) for **every** sample.
Across ~22 TransCODE samples that is ~25 min of identical parsing.
→ Cache the parsed `Annotation` to disk (pickle/parquet) keyed by GTF path +
mtime; load it in <5 s on subsequent samples. Alternatively parse the GTF with
`polars`/`pyarrow` (already a dep) instead of the current pandas path.
In the Snakemake benchmark this could be a separate `build_annotation` rule whose
output all samples depend on.

Risk: low (serialisation only). Must invalidate on GTF change.

---

## P4 — Sequence micro-optimisations

- **`genetic_code(table_id)` rebuilds a dict every call** ([sequence.py:53](../src/pyorfquant/sequence.py#L53)) via `dict(_STANDARD)`; called from `find_orfs`, `translate`, `orf_protein`.
  → `lru_cache` it (return an immutable/shared dict; callers only read).
- **`translate` / `find_orfs` codon scan is a pure-Python loop** ([sequence.py:109](../src/pyorfquant/sequence.py#L109), [orfs.py:67-68](../src/pyorfquant/orfs.py#L67)).
  → Optional: encode the sequence to a small int array and vectorise stop-finding per frame with numpy. Moderate effort; do only if profiling still flags it after P0/P1.

Risk: low.

---

## P5 — P-site extraction (`psites_from_bam`) — modest

~35 s for 2.53 M reads in a per-read Python loop ([psites.py:267](../src/pyorfquant/psites.py#L267)). Small vs the region scan, so low priority. If needed later: batch `fetch` results and vectorise CIGAR/offset handling, or gate on read length earlier. Leave for now.

---

## P6 — Parallelism & memory follow-ups

- **fork + copy-on-write is defeated by pandas object columns.** Observed
  per-worker RSS ~2.4 GB (16 workers). CPython refcount updates touch object
  headers, so pages holding the 3 M-row exon table (Python `str` columns for
  `transcript_id`/`seqname`) get copied into every worker. Converting the hot
  structures P0 introduces (dicts of tuples / numpy arrays, category dtypes) both
  speeds up access **and** shrinks the forked footprint.
- **Pin BLAS threads to 1** (`OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=…=1`) so the
  per-region workers don't each spawn a competing BLAS threadpool (nested
  oversubscription); the multitaper arrays are tiny so single-threaded BLAS is
  strictly better here. Set it in the environment before numpy import (e.g. in
  the SLURM script or via `os.environ.setdefault` at the top of the package).
  (We did **not** hit the classic fork+BLAS deadlock in the run, but pinning is
  still the right call.)
- **Progress-log lag:** ordered `ProcessPoolExecutor.map` head-of-line-blocks the
  progress display when one worker gets a gene-dense chunk. Cosmetic only (total
  throughput unaffected); could switch the *logging* to `as_completed` counting
  while keeping ordered assembly, if the lag is annoying.

---

## Recommended order

1. **P0** (index the annotation; kill the per-region/per-tx full scans) — expected ~10× on the region scan, low risk. Do before anything else.
2. **P1** (DPSS cache + single-bin DFT; lazy `spec`) — the next-largest chunk.
3. **P2** (defer `pval_uniq`; de-pandas the inner loop).
4. **P3** (annotation cache) — big lever specifically for running *all* samples.
5. **P4/P6** micro + memory, guided by a fresh profile.
6. **P5** only if still relevant.

## How to validate each change

- `pytest -q` (77 tests, incl. chr22 ground-truth: ORF set, coords, category, pval, P_sites, protein must stay exact).
- Re-run the benchmark on SRR15513199 and `diff` the ORF table against the baseline produced now (join on `orf_id`; expect zero differences for P0–P2, P4; P3 is load-only).
- Keep the serial path (`--jobs 1`) equivalent to parallel (already asserted byte-identical on the fixture).
