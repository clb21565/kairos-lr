# kairos-lr: handoff notes

State of the `e2e` branch on 2026-12-03, for a colleague (or their coding agent) picking up the
work. Read this, then `README.md`, `docs/features.md` (every file and column) and
`docs/testing.md`. To run it yourself, see `docs/quickstart.md`.

## What this is

Two tools merged into one:

- **kairos** (Nextflow, short reads; Brown et al., bioRxiv 2023.10.24.563791 / Nat Commun 2024):
  derep-detect (HGT regions from shared ORFs between contigs), assess (salmon on 150 bp windows
  around region ends), and time-based in situ calls.
- **kairos-lr** (Snakemake, long-read assemblies): detect only. It had dropped assess and the
  time-based part, which the paper's claims depend on.

The `e2e` branch is kairos-lr's Snakemake layout with assess and in situ calling rebuilt, plus a
Python port of the R in situ logic (`get_isHGTs_weekly`, written for an influent/effluent
time series).

## Pipeline map

```
catalogue.fa (one dereplicated FASTA, built beforehand: tools/build_catalogue.sh)
 │
 ├─ DETECT ─ prodigal ─ mmseqs ORF clusters (99%) ─ kairos-dd-v2 ─ regions-v2
 │                                                                   │
 │        kairos_region_metadata.tsv + kairos_region_overlaps.tsv ◄──┘
 │              │                                  │
 │        get_hgt-v2.py (needs GTDB)           build_features.py
 │        criteria 1/2 → <name>.hgt/           every region pair → features/
 │        (report only; nothing                events.tsv, breakpoints.tsv, flanks.bed,
 │         downstream reads it)                empty_sites.tsv, junctions.fa, contigs.bed,
 │                                             summary.tsv
 ├─ ASSESS (per sample) ─ strobealign / bwa-mem2 (short), minimap2 (long), whole catalogue
 │        count_features.py → breakpoint_counts (junction reads, flank depth),
 │        empty_site_counts, contig_counts
 │
 └─ CALL ─ detect_state.py → states.tsv (present / partial / absent / undetermined)
           insitu.py      → insitu_events.tsv, insitu_excluded.tsv
```

Rules: `workflow/rules/*.smk`. Scripts: `scripts/`. Top-level targets and config checks:
`Snakefile`.

## Core ideas (and why)

- **Input is one catalogue.** The tool does no assembly or dereplication. In situ calls compare
  samples on the same reference, so every sample is mapped to the whole catalogue (competitive
  mapping: a read goes to its best contig).
- **A segment is one contig's copy of a shared region.** Its **breakpoints** are where shared
  sequence meets the contig's own sequence. Reads spanning a breakpoint (junction reads) show
  *this host* carries the segment. Reads on the segment alone would not, because the segment
  is shared.
- **Refinement** (`build_features.py`): region ends from regions-v2 are ORF boundaries. The two
  copies are aligned (minimap2 asm5) so the breakpoints sit where the contigs really stop
  matching. Hits are split at indels > `features.max_indel`, and collinear pieces are chained
  (`features.max_gap`). Pairs that cannot be aligned keep ORF ends (`refined = False`) and are
  left out of in situ calls by default (`call.unrefined: exclude`). Segment ends on the
  alignment window edge are flagged `capped`. Counts are in `features/summary.tsv`.
- **Empty site:** the contig with the segment cut out, built from the carrier sequence (no
  "empty" sister contig needed). Reads across it show hosts *without* the segment.
- **Present** = every breakpoint has ≥ k (2) junction reads, the segment has ≥ 2 breakpoints
  (internal region), and the host contig's own sequence (contig minus all regions) is covered.
  **Absent** = fewer than k reads, although the flank depth predicts enough (Poisson, α = 0.05,
  λ = flank depth × (L − 2a)/L × `absent_fraction`). **Partial** = some evidence, not present.
  **Undetermined** = too shallow.
- **In situ event** (within a group, at time t): the recipient's segment is present at t,
  was not present at any earlier time (partial does not count as seen), and is not present in
  another compartment at t (rules out same-day import). The donor's segment was present
  earlier (gives the direction); if both appear together, the direction is `unresolved`. Tier A
  if the recipient was confidently absent at t−1, else B. Same-lineage pairs are never HGT
  (lineage filter, needs GTDB).
- **Pooling:** samples with the same group, timepoint and compartment are one observation. Their
  reads are summed by default (`call.pool: observation`); `call.pool: sample` calls each
  library on its own. Slides and explanations currently assume one sample per observation.

## How detect and call relate

Both read the same region files, so the regions are identical. But:

- `build_features` makes an event for **every** region pair in `kairos_region_overlaps.tsv`,
  whatever the taxonomy. Assess and call run on all of them.
- `get_hgt` criterion 2 (pairs of taxonomically discordant contigs) is a subset of those pairs.
  Its output is a report only.
- Taxonomy comes back only in `insitu.py`'s lineage filter, a separate rule (discordant at any
  rank where both are named). It mostly agrees with criterion 2 but is not the same code.
- Criterion 1 (a region's taxonomy differs from its own contig's) has no partner contig, so it
  has no event and is never assessed.
- Join the two on `region_idx_1/2` ↔ `region_idx_contig1/2`. The `.hgt/` tables have one row
  per shared ORF pair, so compare distinct region pairs, not rows.

Proposed, not done: add the criterion-2 rank and `hgt_groups` ID to `events.tsv` /
`insitu_events.tsv`, and use one lineage rule for both.

## Status

| what | state |
|---|---|
| unit tests (`tests/`, 53) | pass |
| simulated study (`.tests/run_sim.py`) | all checks pass, without GTDB |
| spike-in (`.tests/run_spikein.py`) | 9/9 planted events as expected |
| conda envs + SLURM profile (tier 2) | passed on the HPC |
| real subset (tier 4) | smoke test only (one assembly as catalogue, 4 short-read samples, 1 ONT): runs end to end; results not interpretable |
| full plant catalogue (298 assemblies) | built, ~240 GB after dereplication: too big for the pipeline as is (see open issues) |
| benchmarking | planned (spike-ins on real backgrounds; LongTrack FMT data, PRJNA1101882; the kairos paper's SBR data, PRJNA1020581, set up in `benchmarks/sbr/`) |

Priorities (as of late November 2026): (1) evaluate the pipeline (benchmarks), (2) kairos-lr
paper in Q1 2027, (3) in parallel, scale to the plant-wide catalogue.

## Open issues and known limits

- **get_hgt filters that are documented but not applied:** the criterion-2 docstring says
  internal regions only, and `--min-region-len 1000` is parsed but never used. Decide whether
  they are rules; if so, apply them in one place both branches use.
- **Window cap:** `capped` segments are only flagged, not re-aligned with a bigger window.
- **`absent_fraction` (f)** decides what "absent" rules out (1.0 = the whole host population).
  A rare carrier below detection can make a tier-A call wrong. Ideas: report an upper bound on
  the prior carrier share, pool λ over all earlier timepoints, use empty-site reads, calibrate
  with spike-ins.
- **Same-species pseudo-events** from sister contigs (strain variants) are removed only by the
  lineage filter, so a run without GTDB keeps them.
- **Plant-wide catalogue size:** kairos-dd's pandas all-vs-all self-join per ORF cluster,
  128 GB ORF clustering, GTDB taxonomy (~3.5 h per 4.4 Gbp at 650 GB) and assess memory
  (~12 B/bp per mapping job) don't scale to 240 GB. Agreed to keep one plant-wide catalogue
  (parallel basins share an influent, and cross-basin evidence matters). Options: length cutoff,
  chunked self-join, taxonomy only on event contigs, assess on a reduced reference.
- **Shared compartments across groups:** `insitu.py` handles each group independently, so a
  shared influent does not count as "seen before" for every basin. Possibly needs a fix
  for the plant design.
- **No duplicate marking** in assess.
- **`call.contig_breadth_ratio`** never binds with the defaults (0.5 × (1 − e^−d) < 0.5).
- **Region groups "exploding"** in get_hgt's union-find grouping: known, shelved.
- **Classify the junction flank, not the whole contig** (enhancement, shelved 2026-12-15:
  logical but a new rule and a lot of compute). Taxonomy is called per contig, so a contig that
  is largely mobile element is classified by the element rather than by its host. Measured on
  the mphA element's 140 carriers: 15% have under 500 bp that is not the element, 60% under
  2 kb, 17 are at least 80% element, and only 66 of 140 have a taxonomy row at all. Their
  junction classes resolve to domain only in 96.8% of cases, against 39% catalogue-wide. The
  host lives in the chromosomal flank beyond the element, so extracting that flank per junction
  and classifying it is the measurement that would name a host; where the flank is a few
  hundred bp it would fail honestly instead of returning a confident domain. Cost: flank
  extraction per junction plus a second taxonomy pass. The same quantity is what a long read
  spanning element + unique flank gives directly in one observation, so the long-read work may
  reach it first and more cheaply.

## Working on the code

- Code, unit tests, simulations and dry runs run locally. Real runs (GTDB taxonomy, full
  catalogues, aligner benchmark) go to SLURM: `slurm/*.sbatch`, `profiles/slurm`.
- After a change: `python -m pytest tests/` and `python .tests/run_sim.py` (tools on PATH, or
  `--use-conda`). If you touch `insitu.py`, also run `python .tests/run_spikein.py`.
- A new config key goes in `config/config.yaml` (with a comment), `workflow/schemas/config.schema.yaml`
  and the README config table. A new output column goes in `docs/features.md`.
- Scripts are standalone (argparse, `main(argv)`), so tests call `main([...])` directly.
- `.gitignore` has `*sh` and `*txt`: use `git add -f` for new shell scripts.
- Other docs: `docs/testing.md` (test tiers 0–5), `docs/spikein.md` (planted-event benchmark),
  `benchmarks/sbr/README.md`.
