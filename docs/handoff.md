# kairos-lr: handoff notes

State of the `e2e` branch on 2026-12-16, for a colleague (or their coding agent) picking up the
work. Read this, then `README.md`, `docs/features.md` (every file and column) and
`docs/testing.md`. To run it yourself, see `docs/quickstart.md`.

This file is the project's memory, deliberately: reasoning, measurements, corrections and dead
ends live here rather than in a chat log or an assistant's private notes, because those are not
version-controlled, not reviewable and not yours. Two conventions follow from that. Wrong
positions are kept, struck through and dated, because the wrong version of an argument is the
one that comes back when only the conclusion is written down. And a claim nobody has checked is
filed under "NOT verified" rather than stated, however plausible it sounds.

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
| unit tests (`tests/`, 226) | pass (221 on a VM without `mappy`: `test_build_features` and `test_junction_classes` cannot collect) |
| simulated study (`.tests/run_sim.py`) | all checks pass, without GTDB |
| spike-in (`.tests/run_spikein.py`) | 9/9 planted events as expected |
| conda envs + SLURM profile (tier 2) | passed on the HPC |
| real subset (tier 4) | smoke test only (one assembly as catalogue, 4 short-read samples, 1 ONT): runs end to end; results not interpretable |
| full plant catalogue (298 assemblies) | built, ~240 GB after dereplication: too big for the pipeline as is (see open issues) |
| benchmarking | planned (spike-ins on real backgrounds; LongTrack FMT data, PRJNA1101882; the kairos paper's SBR data, PRJNA1020581, set up in `benchmarks/sbr/`) |

Priorities (as of late November 2026): (1) evaluate the pipeline (benchmarks), (2) kairos-lr
paper in Q1 2027, (3) in parallel, scale to the plant-wide catalogue.

## Open issues and known limits

- **An `unresolved` event's tier depends on which side is `segment_1`**
  ([#5](https://github.com/clb21565/kairos-lr/issues/5), found 2026-12-21). `call_group` keeps
  one row per (event, timepoint), and when both orientations qualify as unresolved it keeps the
  first and skips the second, so `tier` and `prev_state` come from `segment_1`'s prior state
  alone. An event whose `segment_1` was `undetermined` upstream and whose `segment_2` was
  `absent` is reported tier B, although the other orientation is tier A. Directed events are
  unaffected (a directed call already wins, and its orientation is set by the donor's prior
  presence). ~~The error can only lower a tier, **so the Aalborg West 102 are all genuine
  tier A**; what may be undercounted is how many of the 18,294 tier B events are really A.~~
  ~~Suggested fix: pick the orientation with the stronger prior state (absent > partial >
  undetermined > not_observed), since an unresolved event's labels carry no directional claim.~~
  **Both struck 2026-12-28** — the error goes both ways and the suggested fix would have made
  it worse. See "2026-12-28, an independent review of insitu.py" below. 51 of the 102 are
  unresolved, so this is live in that run.
- **A resolved ambiguous host can stop being discordant with the donor**
  ([#6](https://github.com/clb21565/kairos-lr/issues/6), found 2026-12-22). The lineage filter
  runs before `--ambiguous-host` and compares *contigs*; when resolve then names the host at a
  shallower rank, that rank can agree with the donor or stop short of where they differ, and the
  event is still reported with its tier. `recipient_host_relation` holds the answer and no code
  reads it (`drop` tests the consensus depth only). Reproduced end to end: recipient
  *Agitococcus*, donor *Pseudomonas* (discordant at order, so the event passes the filter), the
  donor itself a candidate host for the recipient's junction, consensus *Gammaproteobacteria* --
  kept at tier A with `recipient_host_relation unresolved`. Only ambiguous events that resolve
  are affected, so on Aalborg West this is live for the 13 tier A events at a shared recipient
  junction. Unlike #5 the error keeps an event that should go, rather than lowering a tier.
  Preferred fix in the issue: a `--host-relation discordant|any` flag defaulting to `discordant`,
  with `event_cards.py` flagging it beside `shallow discordance`.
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

## 2026-12-15/16, SBR deep run: what was measured, what was wrong, what is unverified

Reconstructed from the session transcript on 2026-12-16 after the conversation record was lost
between 03:41 and 05:51. Code and results survived; this is the reasoning, recorded here so it
does not depend on a chat log again.

**The one-line result.** On this catalogue a called event cannot usually be pinned to one
receiving contig, and the honest claim is about a *group of organisms*, not a contig. That is
what `insitu.py --ambiguous-host resolve` computes and what `tools/taxon_movement.py` aggregates.

### Measurements worth keeping

- **Junction sharing.** 362,174 breakpoints in 173,461 classes: 76.0% shared, 23.8% unique,
  0.2% repeat. Median 13 loci per shared breakpoint, p99 84, max 228; max 122 contigs in a class.
- **Reads exist that the aligner does not credit.** At *unique* junctions raw k-mer counts
  match BAM-credited counts; at shared junctions raw/credited is **13-36x**. The mphA partner
  junctions carry **10-158 raw junction reads in all four observations with 0-1 credited**.
  Pooling is therefore sound as a negative and unsound as a positive: a pooled `present` says
  the junction sequence is in the sample, carried by one of up to 228 loci, and for an in situ
  call the recipient's identity is the entire claim. Hence `call.shared_junction: block_absent`
  as the default.
- **Power is the binding constraint, measured four independent ways.** Expected spanning reads
  at the mphA partner junctions: **lambda 0.37-1.55 for 22 of 24**, against the **lambda of about
  4.7** a confident `absent` needs at k=2. 18 of 24 expect fewer than one read. Greedy
  dereplication raised credited depth 2.6x at the median (max 5.8x) and still left
  875_PPQYX0519D_HS at 1.32x and `not_detected` in all four observations.
- **Catalogue redundancy** (raw 1.35 M-contig catalogue, sampled): 86.5% of bases also sit on
  another contig, median contig has 99.75% of its 31-mers elsewhere, median 31-mer on 10
  contigs, **49.7% of contigs have no unique 150 bp window anywhere**. NOTE: measured on the
  raw catalogue, not on `sbr_derep.fa`, which is what the deep run maps against. Re-profile
  before quoting.
- **The element has 140 carriers in the catalogue**, not the 28 of the published pair list
  (117 at >=50% of the 2,194 bp element, 83 at >=90%); 115 were never compared. 140 is a floor,
  since at 99% identity only about three quarters of 31-mers survive intact.
- **Host consensus.** Of 88,737 shared classes, 60.7% agree at phylum or deeper (39.3%
  domain-only); with `--informative-rank phylum` that becomes 89.2%, and with `--min-assigned 2`
  on top 82.7%. Report as the bracket **61-83%**. `--min-assigned 2` barely bites: only 195
  classes have fewer than two classified candidates, so the agreement is between independent
  contigs.
- **mphA specifically**: of the 140 carriers' 1,181 junction classes, 726 (61.5%) have no
  informative consensus, 178 (15.1%) domain only, **277 (23.5%) phylum or deeper** -- five times
  less resolvable than a typical class here. Of the 277: **187 Myxococcota** (Polyangia 144,
  Myxococcota A 36, Polyangiales 7), 58 Pseudomonadota, 32 unnamed.
- **GTDB split**: `Myxococcota` and `Myxococcota A` are two phyla post-r214, so a class holding
  both disagrees at phylum and collapses to domain. Our resolution is *suppressed* relative to
  Brown et al.'s single phylum; `--merge-gtdb-suffixes` is the comparison-to-2024 reading and
  is off by default, because a GTDB split is a real distinction.
- **The lineage filter was the blocker, not depth or redundancy.** On the mmseqs catalogue:
  945 refined candidates, minus 867 `lineage_same` and 77 `lineage_unresolved`, leaves **1**.
  `ambiguous_host` touched exactly one event. On the greedy catalogue `lineage_same` falls to
  16 of 51 and `lineage_unresolved` becomes 61% of what is left: the binding constraint moved
  from redundancy to taxonomy coverage.
- **The sequence gate** (`tools/event_contig_overlap.py`, `excess_ratio` = shared k-mers over
  the pair's own summed region length): median 0.99 over the 32 not_same events, 29 of 32 at
  or below 2. `discordant` gives 1 event, `not_same` 32, `sequence` 31 (2 tier A). The gate
  removed 5 genome-sharers. **12 of the 16 `lineage_same` events share a lineage but not a
  genome** -- candidate within-lineage transfer the filter removes by construction.
- **Dereplication**: single-linkage k-mer clustering chains catastrophically (largest group
  12,039 contigs at containment 0.4) and was replaced by greedy coverage with junction top-up,
  which keeps 100% of junction classes at every novelty for about 10% extra contigs. Greedy at
  novelty 0.2 cut candidate events 5.3x while cutting contigs only 1.8x, because candidates come
  from contig *pairs*. Cost recorded: 1188_EWOJK0017V_HS was `present` in 3 of 4 observations
  and was folded into a representative detected in none, losing 45 segments. Representatives
  are chosen by length; detectability is unknowable at derep time.

### Positions that were wrong and were corrected

Kept because the wrong version is the one that comes back.

1. **mphA is "cannot evaluate", not "refuted".** 146_TBBIJ6883B_HS is the predicted **donor**,
   not a candidate recipient. The recipients are not individually resolvable, so the published
   transfer is neither confirmed nor contradicted by this run.
2. **"Abundant but unattributable" recipients: no.** The MAPQ-0 check was designed to show
   redundant contigs holding high tied depth; median q0 is 0.99x. There was never much to lose.
3. **"Pooling destroys the in situ contrast": no.** Segments changing state were 115,364 under
   pool against 115,655 under block_absent. The flat call count was the lineage filter.
   **Challenged 2026-12-29**: on the mphA contigs the two rule sets agree on 0 of 45 segment rows
   and their candidate sets are disjoint. Equal totals, different membership -- the comparison
   has to be an overlap, not two counts. See the 2026-12-29 section.
4. **The hardcoded `--max_overlap 1` was not a silent bug.** Of 182 removed pairs touching an
   mphA carrier the median ORF fraction is exactly 1.00 -- pure containment. Keep it at 1.0 for
   complex communities; the pairs a 0.9 threshold would remove have a median of 17 unshared
   ORFs, which is strain variation and exactly where within-lineage HGT would live.
5. **Dereplication was pursued for about four hours as a route to more calls.** It is reference
   hygiene: it did not make a single mphA receiver detectable, and the power arithmetic said so
   in advance.

### Claims on the record that are NOT verified

- ~~`ev0001_rec_pAR` ... data-integrity question~~ **Closed 2026-12-16** by the author: the
  `ev0001_*` contigs were added to the SBR catalogue deliberately, as planted spike-ins, so that
  detect could be reused. Not a data-integrity problem. Ignore events touching `ev0001_*`.
- The deck's funnel (1.48 M -> 15,445 -> 655 -> 50 -> 0) predates block_absent, pool and greedy
  and was never re-derived.
- `tools/derep_loss.py` has never been run, so "up to 40% of a removed contig's sequence leaves
  the catalogue before detect" is unmeasured.
- The ~77% Myxococcota share after folding unnamed species is an extrapolation from
  catalogue-wide genus counts, not from the 32 classes.
- Why Brown pair 146_TBBIJ6883B_HS x 614_BKBAA7920Q has `in_catalogue 1, n_events 0` is still
  unexplained; the ORF filter was ruled out.
  **Lead, 2026-12-29**: 4 of 146's 5 segment rows are capped at partial by the contig-edge rule,
  so they never reach `insitu.py`. Check whether the segment pairing with 614 is one of them.
- Region-taxonomy reuse being unsafe is asserted, not tested.
- `lambda = 0` at shared junctions on contigs at depth 80 (`flank_depth` is MAPQ-filtered while
  `contig_depth` is not): `p_miss` stays safe at 1, but the carrier-fraction model dies silently.
  A lambda = NA fix plus a MAPQ-0 flank depth was offered three times and never built.

### The run that would close the mphA case — done 2026-12-16, and it does not close it

A class-level time course of the Myxococcota junctions **across all samples, not only the six
deep ones**: a class with no reads early and reads later is a transfer into a named group,
during these weeks, in this reactor. Built as `tools/class_timecourse.py` +
`benchmarks/sbr_deep/class_timecourse.sh` (327cccd), run on the 23-sample series.

**The result is null, and the null is the finding.**

```
79 junction classes over 9 timepoints in ML
Never seen at all:                                        7
Present early and late:                                  70
Appear after timepoint 2, host already present:           1   JC0043729
Appear after timepoint 2, host not present until then:    0
Seen early but not later:                                 0
Seen only later but under 2 reads:                        1
```

70 of 79 classes were already joined to their host when the series began, so these weeks
establish nothing about them. That is the same power ceiling the deep run hit, reached a fifth
independent way: the sampled window starts after the biology it is meant to catch.

**The single arrival is not yet evidence.** JC0043729: first seen 2020-03-31, 5 junction reads
late against 0 early, host flank 45 early / 62 late, in 3 of 11 ML samples. Taking the flank as
the power denominator, the late junction rate is 5/62 ≈ 8%, so ~3.6 early reads were expected
and 0 seen: p ≈ 0.03. Across 79 classes tested, about 2 hits that good are expected from noise
alone. One is what the null predicts. It is a candidate, not a result, and it should not be
reported as a transfer without the two checks below.

**Two checks this result is suspended on.**

1. *Which catalogue?* The driver defaults to `CAT=results/detect/sbr_derep`, but the 187
   Myxococcota classes were placed by `host_consensus` on the **greedy** catalogue
   (`sbr_greedy`). 79 classes rather than 187 is consistent with the run having been built on
   the mmseqs-dereplicated catalogue instead, in which case these class IDs are not the deck's.
   ~~`cut -f1 results/class_timecourse/patterns.tsv | sort -u | wc -l` and the `CAT` line in
   `class_tc_*.out`.~~ **Both wrong, corrected 2026-12-28 after they were run.** Column 1 of
   `patterns.tsv` is `kmer`, not `junction_class` (`tools/class_timecourse.py:186`), so that
   count is distinct k-mers and says nothing about classes — it returned 4339. And
   `class_timecourse.sh` never echoes `CAT`: it is a shell variable (line 51) printed nowhere,
   so there is no `CAT` line in any log. The checks that do answer it:

       awk -F'\t' 'NR>1 && $3=="junction"{print $2}' results/class_timecourse/patterns.tsv \
           | sort -u | wc -l
       grep -h -E 'class_timecourse: |not in --fasta|already built' logs/class_tc_*.out | sort -u

   The second is `cmd_make`'s stderr — `N classes, M breakpoints, …` — and a catalogue mismatch
   also surfaces there as `contigs not in --fasta`. If both are ambiguous, compare the contigs
   `patterns.tsv` gives for `JC0043729` against the contigs each catalogue's
   `junction_classes.tsv` + `breakpoints.tsv` give for that id: the same class id can exist in
   both catalogues and name different junctions.
2. *Time, or depth?* The deep ML libraries are ~36 Gbp against ~5 Gbp for the regular ones. Deep
   ML sits at both 2020-03-20 and 2020-04-10, which is what makes the test survivable at all —
   but if JC0043729's 5 late reads are concentrated in `DEEP_2020-04-10_ML`, "appeared" means
   "was sequenced deeper". Read `junction_per_10M` per sample in `timecourse.tsv`, not the raw
   counts. **CLOSED 2026-12-28: it is not a depth artefact** — and the influent rows the ML-only
   report never counted say something worse. See "2026-12-28, JC0043729 read per sample" below.

**What this means for the paper.** On present evidence the SBR series cannot demonstrate HGT
*during* the sampled weeks: the elements are already in place at t0 and the libraries are too
shallow to establish absence. That is a defensible, publishable negative about the design, and
it is the argument for the long-read Aalborg West work, where one read carries element plus
unique host flank in a single observation.

## 2026-12-16, the long-read run (Aalborg West): state and traps

Short reads have hit their ceiling on the SBR data (above), so the weight moves to long reads,
where one read can carry element plus unique host flank in a single observation. AAI9 (influent,
48 GB of reads) and AAAS11 (activated sludge, 108 GB) — the sludge is ~2x deeper than the
influent, and the whole claim rests on influent absence being real, so `prev_lam` and the
reverse control (`config_reverse.yaml`) are the guards, not decoration.

Set up in `benchmarks/wwtp_lr/`: `README.md`, `config.yaml`, `config_reverse.yaml`,
`build_catalogue.sh`, `samples.tsv`, plus `slurm/wwtp_lr_catalogue.sbatch`. Ordering is by
compartment, not by date (`call.order_by: compartment`, with `compartment_order`,
`prior_compartments`, `observed_compartments` in `scripts/insitu.py`, covered by
`tests/test_insitu_compartment.py`). Catalogue built, ~22 GB.

**Three traps, each found the expensive way:**

- **The taxonomy table (d092080, 89d9ab3).** `build_catalogue.sh` read `<sample>_contigs.tsv`,
  which exists in the myloasm output but whose lineage column is `metabuli_tax` — Metabuli, not
  the GTDB mmseqs assignment everything else uses. `subset_taxonomy.py` would have sniffed it
  and run happily: a silent classifier swap underneath the lineage filter. The correct input is
  `<sample>_assembly.assignRes2.tsv` (9 columns, headerless, passthrough). **The taxonomy table
  must be rebuilt from that pair before the driver resumes.**
- **Array tasks sharing one sample sheet (eacaf89).** See `class_timecourse.sh`: 24 tasks wrote
  one path, each truncating it while others read, so `SLURM_ARRAY_TASK_ID` resolved to a
  different sample per task and 14 of 24 samples were counted — some twice, ten never — while
  the run reported success. Per-task sheets and job-tagged scratch files now; `check_counts`
  validates existing counts so a resubmit repairs the directory instead of reporting on damaged
  counts. Any array driver written here should copy that pattern.
- **Unnamed rules take default resources (c39e77a).** The profile sized `derep_catalogue`
  (mmseqs) at 128 G but never `derep_catalogue_kmer`, which `derep.tool: kmer` actually selects;
  it took the 16 G default and was OOM-killed twice. `kmer_derep` memory is catalogue bp ÷
  `derep.scale`, **not** contig count: 22 Gbp at the default scale 50 is ~440 M hashes. Now
  scale 200 (~110 M hashes, ~30 G) with 250 G / 24 h in the profile.

- **minimap2 splits its index every 8 Gbp (2026-12-17).** Both `align` jobs failed with
  `no SQ lines present in the header`: the dereplicated catalogue is 297,065 contigs, 11.34 Gbp
  (the input FASTA is 12 GB, not the ~22 GB written above), so minimap2 built a multi-part index,
  which drops the `@SQ` header and gives one primary per part, i.e. no competitive mapping. Now
  `-I 1000G`. Not yet run at full size. `run_derep_detect` also had no resources of its own and
  now gets 128 G, a figure extrapolated from simulated data. `run_regions` and `build_features`
  are still on the 16 G / 12 h default.
- **Small writes to BioCloud's `/projects` are ~20x slower (2026-12-17).** `dd` on bio-node02:
  128 KB writes 2.0 MB/s, 16 MB writes 43.6 MB/s (reads 16 and 30). `merge_results` (`cat`, 128 KB)
  ran at 1.2 MB/s, i.e. hours for 18.9 GB. `merge_results` and `align` now write through
  `dd bs=16M`; the unsorted BAM sits next to the final one and only sort parts use `align_tmpdir`,
  since `/tmp` has 261 GB free. `stage_catalogue` likely has the same problem, not yet changed
  because editing it would rerun Prodigal (~9 h). Cause not verified: `/projects` is 85% full, and
  CephFS forces synchronous writes when the cluster is flagged near-full; ask the admins.

- **Junction classes were built at the short-read scale (2026-12-18).** `junction_classes.py`
  used ±`window_half` (75 bp) with the sr preset whatever the reads. On Aalborg West that put
  1,591,785 of 2,811,690 breakpoints (56.6%) in shared classes (unique 1,219,882, repeat 23), in
  682,117 classes with ≥ 2 loci, 89% of them inside one sample's assembly (myloasm keeps strain
  haplotypes apart). 286,888 shared breakpoints are the only breakpoint in their class: the other
  loci carry the junction where detect placed no breakpoint. A 150 bp window is a tie only for a
  150 bp read; a long read carries kb of flank, so these classes pool reads that were never
  ambiguous and `block_absent` blocks calls for nothing. Now `assess.junction_class_half`
  (`short: 75`, `long: 1000`, asm5 preset beyond a 500 bp window), long when every sample is
  long-read. **Unmeasured:** how much the class count falls at ±1000 on this catalogue, and whether
  `window_reads_tied` ≈ 0 at the ±75 shared breakpoints in the running `count_features` output —
  that is the direct test that the reads were never tied. 1000 is a judgement (reads counted need
  ≥ 100 bp overhang; ONT reads are mostly ≫ 2 kb), not a measurement. mappy always builds a
  single-part index, so the 8 Gbp split that broke `align` did not touch junction classes.

**Known gaps, not yet addressed:**

- **Mixed short + long runs get one junction-class scale (2026-12-18).** Classes are built once
  per catalogue, so a run with both read types is classed at ±75 bp (`junction_class_half.short`).
  Both are still counted and called (`detect_state` does not look at read type; `pool:
  observation` sums them), but long reads lose the copy their placement told apart, and
  `block_absent` blocks more breakpoints than long reads alone would need. It is not the other
  way round because pooling sums short and long reads per breakpoint, which needs both counted
  over one set of loci: short-read classes stay correct for short reads, while long-read classes
  would undercount short-read ties and could produce false absent calls. A real fix keeps class
  counts per read type and combines them in `detect_state` before calling. Today the Snakefile
  only warns. Aalborg West (ONT only) is not affected.

- The five report tools (`event_dossier`, `taxon_movement`, `breakpoint_view`, `call_funnel`,
  `call_report`) all key on `timepoint`, which is a constant (2026-01-01) in a
  compartment-ordered run. Their tables will be vacuous or mislabelled until they report
  `order_by`/`compartment` instead.
- No pre-flight measurement of the long-read catalogue's junction sharing and per-junction host
  context bp — which is precisely the claim the long-read plan rests on, and is measurable from
  the assemblies alone, before any mapping. (SBR, for comparison: 76% of junctions shared at a
  median of 13 loci; 15% of mphA carriers have under 500 bp of non-element sequence.)

## 2026-12-18, junction classes on long reads: measurements, corrections, open questions

Explainer with figures (definitions, window size, pipeline, read counts, short vs long reads):
https://claude.ai/artifact/DHrcheFTC786akcsaoeyBn

**Aalborg West at ±75 bp (the classes the finished counts were made with).** 2,811,690
breakpoints: shared 1,591,785 (56.6%), unique 1,219,882, repeat 23. 682,117 classes with ≥ 2
loci, 89% of them with every locus in one sample's assembly. 286,888 shared breakpoints are alone
in their class (`n_bps` 1): the other loci carry the junction where no contig pair diverged, so
detect placed no breakpoint there. `count_features` ran over 16 h per sample on 1 CPU (48 h limit).

| sample | status | breakpoints | with_span | span | tied | tied ÷ (span + tied) |
|---|---|---|---|---|---|---|
| AAI9 (INF) | unique | 1,219,882 | 283,646 | 3,382,515 | 153,423 | 4.3% |
| AAI9 (INF) | shared | 1,591,785 | 485,338 | 9,276,891 | 5,924,710 | **39%** |
| AAAS11 (AS) | unique | 1,219,882 | 1,086,907 | 11,301,808 | 13,087 | 0.1% |
| AAAS11 (AS) | shared | 1,591,785 | 1,420,151 | 22,325,272 | 1,972,819 | 8.1% |

`span` and `tied` are read totals over the group's breakpoints, `with_span` counts breakpoints.
The two read groups do not overlap (MAPQ ≥ 1 vs 0), though their rules differ slightly (span:
≥ 100 bp each side; tied: ≥ 100 bp inside the 150 bp window). The influent ties 37x more even at
unique junctions and has spanning reads at far fewer breakpoints; shorter influent reads would
explain both, unchecked (`mean_read_len` in `breakpoint_counts.tsv`).

**The window change and its risk.** `b6728cf` added `assess.junction_class_half` (short 75,
long 1000, asm5 above a 500 bp window), long when every sample is long-read. It was pushed
*before* the tie numbers above, which show long reads do tie. The next driver start for Aalborg
West builds ±1000 classes and reruns `junction_classes` and both `count_features`. Now pinned:
`junction_class_half: {long: 75}` in `benchmarks/wwtp_lr/config.yaml` until measured (the
command line is unchanged, so nothing reruns). Mixed short + long runs use
the short scale (known gap, below).

**Corrections, kept on the record:**
- ~~Tied ÷ span = 64% (AAI9 shared)~~: the groups are disjoint, the share is tied ÷ (span + tied)
  = 39%.
- ~~Small windows pool confident reads and lose host resolution~~: under `block_absent` (the
  default) present and partial use the breakpoint's own reads (MAPQ ≥ 1); class span only blocks
  absent. A too-small window costs blocked absent calls (lost events), not resolution. Docstring
  in `junction_classes.py` corrected.
- ~~±1000 windows collapse more junctions~~ (a misreading worth preventing): a larger window
  demands a longer identical stretch, so it splits classes, never merges them.

**The trade-off.** A read is tied between two copies when its overhang o is shorter than the
copies' identical stretch d. The window declares copies with d ≥ W one class. Too small
(W < d < o): blocked absent calls, lost events. Too large (o < d < W): truly tied reads lose
their class, a locus can be called absent in the influent, a **false event**. The costs are
asymmetric. Read length does not give W: a junction falls uniformly along a crossing read, so the
share of crossing reads with overhang below W is about W ÷ mean read length (not N50).

**Experiment, built 2026-12-19 (`tools/tie_audit.py`, `slurm/tie_audit.sbatch`), not yet run.** minimap2 keeps secondaries (`--secondary=yes -N 5`), so each
tied read in the BAM names the loci it ties with. On AAI9: for W in 75 / 250 / 1000 / 4000,
count tied reads whose tie partners fall in different classes (cost), and breakpoints that stop
being shared (benefit); also tie-set completeness and overhang vs read length. Outcomes: cost ~0
at every W, a large fixed W; cost starts at some W, a measured W just below; cost and benefit
rise together, per-read tie sets (pool and block absent only over loci a read actually ties
with); tie sets mostly incomplete, realign with a larger `-N` or the best fixed W plus repeat
handling. Set the acceptance bar before running (proposed: < 1% of influent breakpoints present
in the sludge depend on split ties). Measures the counting against the aligner's own ambiguity,
not against truth; `.tests/run_sim.py` with copies diverging at known distances would give truth.

**Question 1, short reads in a class.** Present needs ≥ `min_reads` reads with MAPQ ≥ 1 at the
breakpoint's *own* locus (spanning reads plus bridging pairs); there is no class-level present
call. A shared breakpoint whose reads all tie can therefore never be present under
`block_absent`, only not-absent. Short-read evidence is still placed when a read crosses a
differing base 75-125 bp out (beyond the window, within a 150 bp read's reach) or a bridging
pair's flank mate lands beyond the identical stretch. With `shared_junction: pool` the class
span counts toward present, and the host is named only at the rank the candidates agree on
(`ambiguous_host: resolve`). This is the SBR observation above (raw/credited 13-36x at shared
junctions) seen from the calling side.

**Question 2, are classes worth it for long reads?** Hypothesis (Connor): classes were built
because short reads cannot resolve microdiversity; long reads may, making classes cost without
benefit (the `junction_classes` mapping and counting 682k classes' loci). The 39% influent tie
share says reads do not always resolve. Two kinds of tie must be told apart: between copies
identical over the read's whole span (no technology resolves these; they need a class, per-read
tie sets or stronger dereplication) and between copies that differ within the span (reads should
resolve these; ties there mean the error rate defeats the divergence). Test: for each tied read,
take its equal-score secondary, align the two loci over the read's span, and bin ties by
divergence and read length. Mostly identical-copy ties: the hypothesis holds, and per-read tie
sets from the BAM (already there, no window, no extra mapping) replace classes. Many ties
between differing copies: classes stay for long reads. Turning classes off with nothing in their
place is not an option on these numbers: tied reads would go uncounted and the influent could
show false absence. Also worth timing `count_features` with and without `--junction-loci` on one
sample, so the expense is a number.

**The tie audit as built (2026-12-19).** One pass answers both questions. For a random sample of
shared/repeat breakpoints (default 5,000; classes above 50 loci skipped and counted) it gathers
every alignment, primary and secondary, spanning any locus of the ±75 class, and per W in
75 / 250 / 1000 / 4000 reports `blocked`, `open`, `risk` (open while ≥ `min_reads` reads carry
the junction, their credit gone to another class), `risk_new` (the cost of moving off ±75) and
`gained` (absent calls a larger W makes possible with no read tying onto the locus: the benefit).
Each tied read is compared with each tie partner base by base through the read (`kind`
identical / differing, divergence, identical stretch either side of the junction): Question 2.
Choices to know when reading it:
- A secondary is a tie only when the primary is itself tied (MAPQ < 1) and the secondary scores
  ≥ 0.99 of it (`--tie-frac`). Without the first condition a MAPQ 60 long read's 99.5%-identical
  secondary counted as a tie (caught by the test).
- Class at W is checked pairwise (own ±W window against each ±75 locus, junction_classes.py's
  hit rule); the file's classes also join transitively. The summary reports how many file loci
  the direct check at ±75 misses; at ±75 the file's class is used as is.
- Reads with only a secondary at the own locus (`secondary_only`: primary outside the ±75 class)
  show the class incomplete but are not counted as carried, since their primary's MAPQ is not
  visible from the loci fetched.
- `open` ignores power (`lam`): it says absent *may* be called, not that it would be.
- The bar needs the sludge counts (AAAS11 still counting): run on AAI9 now, then
  `--reuse` with `SLUDGE=AAAS11` re-summarises in seconds.

**The tie audit result (AAI9, 2026-12-19): no window choice changes an influent absent call;
±1000 adds one false one.** 4,718 shared breakpoints audited (282 of the 5,000 not, presumably
classes > 50 loci). Blocked at ±75: 1,442.

| W | gained | risk | blocked | stop_shared |
|---|---|---|---|---|
| 250 | 89 | 2 | 1,113 | 1,086 |
| 1000 | 144 | 35 | 687 | 2,491 |
| 4000 | 180 | 75 | 250 | 3,913 |

- Question 2: 23,591 tie pairs, 54% identical over the read, 46% differing by a median 0.41%
  with the nearest difference a median 104 bp from the junction. Below the read error rate:
  long reads in the influent do not resolve this microdiversity. Tied reads' median length is
  821 bp against a sample mean of 2,782 bp: ties come from the short tail. Only 53 of 7,270 tied
  reads (0.7%) have no tie partner inside the ±75 class.
- **Truth from the assembly.** Contig names carry their sample, and a junction on an `AAI9_`
  contig was assembled from AAI9's reads, so it is present in AAI9. 962 of the sampled
  breakpoints are such loci. Self loci opened to an absent call, errors whatever their label:
  ±250 5 (1 risk, 4 gained), ±1000 16 (10, 6), ±4000 27 (20, 7). So `risk` undercounts the true
  cost, and some `gained` are present junctions. All 7 such "gained" loci have exactly one
  confident read (own = span = carried = 1): the 2-read threshold, not reads lost elsewhere.
- **Power.** detect_state calls absent only when n < 2 and P(N < 2 | λ) ≤ 0.05 (λ ≥ 4.7,
  λ = flank_depth × (L − 2·overhang)/L). Applied per breakpoint: `callable` is 0 at every W among
  the non-self breakpoints, **including ±75** (3,275 open, none callable), and `gained_called`
  is 0 at every W. The single callable one is self locus `BP1498584` from ±1000 up (flank depth
  7.7, 4 tied reads, 1 confident): a false absence. Ties suppress flank depth too (MAPQ ≥ 1), so
  where junction reads tie λ usually collapses and the call is undetermined
  (`BP2435704`: 136 carried reads, flank depth 1.2); the danger is a flank that resolves around
  a junction that does not. Per breakpoint, not per segment (the call sums n and λ over a
  segment's breakpoints); 0 of 4,718 bounds the rate below ~0.06% (95%).
- **Reading.** Keep ±75 for Aalborg West (±250 is equal after power and would cost two 16 h
  recounts). ±1000 is strictly worse here; the `long: 1000` default from `b6728cf` and its
  config comment ("placed uniquely ... wherever copies differ within ±1 kb") are contradicted
  by these numbers on this influent. **Decision (user, 2026-12-19): the `long: 1000` default
  stays**; Aalborg West keeps its ±75 pin in `benchmarks/wwtp_lr/config.yaml`. The per-read tie rule (block
  absent only where ≥ min_reads reads carry the locus) made no error on truth either, but gains
  nothing after power here: shelved for this run, may matter for a deeper influent. The
  semi-synthetic simulation (real catalogue contigs of sampled classes, mutated
  off-catalogue strains at ~0.4%, ONT reads at AAI9's length distribution, calibrated by
  re-running the tie audit on it) is the truth for the absent side if it is ever needed.
- ~~The per-read rule gets every gained call with no risk~~: circular, and after power there is
  nothing to get. ~~The per-read rule is worse than ±250 on truth~~ (said before the power
  check): neither makes an actual error.
- **Open, larger:** the influent could not call absence at any sampled shared junction even at
  ±75. Whether it can at unique junctions decides whether Aalborg West can yield in situ
  events at all (per-status count of callable breakpoints over the whole of
  `AAI9.breakpoint_counts.tsv`).

**Fast trials on a slice (`tools/slice_run.py`, `slurm/slice_run.sbatch`, 2026-12-19).** A full
`count_features` is 16 h per sample, too slow between trials. The slice keeps chosen breakpoints
(e.g. the tie audit's 4,718 plus random unique ones) closed so calls stay whole: every event with
a seed breakpoint, with all its breakpoints and empty sites, and every locus of their ±75 classes.
The BAMs are **cut, not remapped** (`samtools view -M -L` through pysam: whole event contigs,
±5 kb around other loci), so every tie and secondary is the full run's. `make` cuts features,
catalogue and BAMs; `count` and `call` run `count_features.py` / `detect_state.py` with the run's
merged config; `verify` compares the slice's counts with the full run's row by row and fails on
any difference: **trust a slice only after verify passes.** `count` writes the full run's
`mean_read_len` into the slice's counts (count_features takes it from the first 100,000 reads it
meets, which differ in a slice, and it sets λ). `seed_breakpoints.tsv` lets `tie_audit.py
--breakpoints ... --n-bps 0` re-audit exactly the seeds: on the AAI9 seeds its summary must come
back unchanged, a second check. Limits: the alignment is fixed (aligner settings need a remap,
which changes ties), and classes are complete only at ±75 and larger windows. AAAS11's BAM
exists while its full count runs, so its slice gives the sludge counts for the audited breakpoints
early (with the slice's own read length until the full count lands; re-run `count`). AAAS11's full count had run 1 d 15 h on 2026-12-19, against 16 h for AAI9; its reads
are 108 GB against 48 GB, so ~36 h is what depth alone predicts. Tested in
`tests/test_slice_run.py` and on the `.tests/sim` run (counts and states identical); **not yet
run on Aalborg West**.

**First slice run on Aalborg West (2026-12-20): verify passed, ~20x faster, not minutes.** Seeds:
the AAI9 tie audit's breakpoints + 5,000 random unique (9,718), closed to 53,941 breakpoints,
19,634 events, 17,615 event contigs, 2.83 Gbp of regions. Every count table with a full-run
counterpart matched row for row on both samples (AAAS11's contig table had none yet). BAMs
27.7 of 58 GB (AAI9) and 51.9 of 101 GB (AAAS11): whole event contigs hold the abundant
contigs and so half the reads. `make` 1 h 45 m once, `count` 2 h 57 m for both samples (against
16 h + ~48 h), `call` 33 s. To reach minutes: take contig coverage from the full run's
`contig_counts.tsv` instead of cutting whole contigs (not written yet), and/or fewer seeds.

**AAAS11's full count hit the 48 h `count_features` limit in its contig step (2026-12-20).**
Breakpoint, junction-class and empty-site tables written (the empty sites alone 11 h), the
contig table not; a time extension was refused. The three tables were copied to
`rescue/AAAS11/` before the job died (Snakemake deletes a failed job's outputs; the BAM, an
input, is safe), the driver stopped so `retries: 1` would not rerun 48 h for nothing.
`tools/contig_counts.py` + `slurm/contig_counts.sbatch` compute only the contig table with
count_features' own `contig_own`, in parallel (byte-identical to count_features on the toy run
and `.tests/sim`), and put all four back. Then, before restarting the driver:
`snakemake -s Snakefile -d . --configfile config/config.yaml benchmarks/wwtp_lr/config.yaml
--cleanup-metadata results/assess/AAAS11/AAAS11.{breakpoint,empty_site,contig,junction_class}_counts.tsv`
and a `-n` dry run that must not list `count_features` for AAAS11.

**`count_features.py` runs in parallel (2026-12-22).** `--threads N` (the rule's threads: 16 in the
SLURM profile, `threads` elsewhere) hands chunks of breakpoints, classes, empty sites and contigs
to N processes, each with its own BAM handle. The counting functions are unchanged and results go
back in input order, so the tables are byte-identical to one process's: checked against the old
script on every `.tests/sim` and `.tests/spikein` BAM and on 2,000 synthetic long-read breakpoints
(25.3 s before, 13.6 s with 2 processes on 2 CPUs). `mean_read_len` depends on which 100,000 reads
come first, so workers return their read lengths in order. A worker killed for memory raises
`BrokenProcessPool` at once instead of hanging until the time limit. **Timed on the Aalborg
West slice (job 4275679, 16 CPUs): `count` about 10 min for both samples against 2 h 57 m on one,
`verify` identical on every table.** Minutes for breakpoints / classes / empty sites / contigs:
AAI9 1.3 / 0.9 / 0.1 / 0.7, AAAS11 2.1 / 1.9 / 0.2 / 2.3. That is more than 16x, so something
besides the CPUs helped (cached files or a quieter disk are guesses). Scaled up from the slice, a
full recount should take 1-2 h for AAI9 and 3-4 h for AAAS11: an estimate, not a measurement.
Memory at full size is not measured either; the profile's 32 G is a guess. Each feature still
makes its own BAM lookups, so long reads are decoded many times over; one pass per contig would
fix that but is not worth the rewrite at these times. The rule changed, so Snakemake may want to recount finished samples: do a
`-n` first, and use `--rerun-triggers mtime` to keep finished counts.

**The full Aalborg West run finished (2026-12-20) and made in situ calls** (its call directory is
`results/call_aalborg_w`, NOT `results/call`, which holds the SBR result), so a slice can now be
checked at the level that matters: `slice_run.py call` runs `insitu.py` after `detect_state.py`
(as `call.smk` does, taxonomy from the full run), and `verify-calls` compares the slice's states,
event segments and in situ events/exclusions with the full run's for the slice's events.
Segments are matched by contig + breakpoints + empty site, because `detect_state` renumbers them.
Two state columns depend on more than the segment and are listed apart: `contig_window_prop/_pass`
(every breakpoint on the contig) and a segment's `shared_start/end` (every event sharing it).
`insitu` reads them only with `seen: window` or the sequence gate, which Aalborg West does not
use; `verify-calls` refuses a config that does. `make --events results/call/insitu_events.tsv`
seeds a slice with the full run's calls. On `.tests/sim` (seeded by its one in situ event):
counts, states, event segments and the event identical.


## Aalborg West, the first in situ calls (2026-12-20)

From `tools/insitu_summary.py --call-dir results/call_aalborg_w --states --junction-classes ...`.

**The open question is answered: AAI9 can call absence at unique junctions.** 3,366 unique
segments are `absent` in the influent against 355 shared ones -- 90% of its absent calls are at
unique junctions, though 355 is not zero, so shared junctions are not absolutely blocked. The
rate is what the power work predicted: 3,366 of ~568k unique influent segment-observations
(0.6%) and 355 of ~1.46 M shared ones (0.02%). Absence is callable, and it is rare and
concentrated where the tie audit said it would be. Aalborg West can therefore yield in situ
events, which `benchmarks/wwtp_lr` now has.

**The headline count is 18,396 events, and that is not the result.** The evidence set is the
**102 tier A** events, where the recipient was confidently `absent` in the influent; tier A and
`prev_state absent` are the same 102 rows, as `insitu.py`'s tier rule implies. The other 18,294
are tier B resting on an `undetermined` prior (17,452) or a `partial` one (842), and in this
design `undetermined` is overwhelmingly a power limit in the influent, not a negative. **Never
report the two added together.** Of the 102: 51 directed and 51 unresolved (`order_by:
compartment` with one timepoint gives no later observation, so `persistence` is NA for every
row); 89 at a unique recipient junction, 13 shared. The directed-and-unique intersection is the
set worth reading one by one, and `insitu_summary.py` now prints it.

**777,568 events were excluded, 81% of them for `lineage_unresolved`** (627,361), then
`lineage_same` 112,581, `unrefined` 31,283, `ambiguous_host` 6,343. As on SBR the lineage filter
is the binding constraint, and taxonomy coverage, not redundancy, is what it is binding on.
`ambiguous_host` is small here (6,343, and `resolve` kept the rest), which is the long reads
doing what they were meant to do: 16,746 of 18,396 events have neither end capped.

**The 102 is a lower bound by construction, and the paper's claims have to match that**
(user's reading, 2026-12-20, agreed). Three independent refusals stand between a real transfer
and a tier A call, and each one was put there on purpose: `block_absent` refuses absence at any
shared junction (only 355 of 3,721 absent calls are shared, so most of the shared half of the
catalogue cannot produce an event at all); the Poisson depth test refuses absence wherever the
influent's λ collapses, which is why 17,452 of the kept events are tier B on an `undetermined`
prior; and the lineage filter removed 627,361 candidates for unresolved taxonomy alone, where
four of five removals are a contig GTDB could not place -- a database gap, not a biological one.
**A high false-negative rate is therefore expected, and the funnel is the honest picture of
why.** What this licenses: existence and characterisation -- these transfers happened, this is
what moved and into what, with the evidence per event. What it does not license: any rate claim
(per lineage, per genome, per unit time), because its denominator is exactly what those three
filters destroyed. Do not convert 102, or 18,396, into a frequency.

Sizing the false negatives, if a reviewer asks for a number rather than the argument, needs no
new run: `.tests/run_spikein.py` gives end-to-end recall on planted events (known truth), and
the funnel above gives the loss at each stage on real data. The two bound it from both sides --
recall where truth is known, and how much of the catalogue each filter removes before truth
could matter. The spike-in recall is the number to quote; the funnel says which stage to blame.

**Lineage spread of the kept events.** Discordant at phylum 7,015, class 3,474, order 2,669,
species 2,192, genus 1,620, family 1,386, domain 40. The commonest recipient/donor phylum pairs
are within-phylum (Pseudomonadota 5,298, Bacteroidota 4,331) -- the filter only requires
discordance at *some* rank. 322 distinct phylum pairs. Host placement reached genus for 4,484
and species for 3,479; 957 distinct host taxa, led by Gammaproteobacteria (1,490),
Pseudomonadota (1,365), Bacteroidia (1,087), Agitococcus (974).

**Reading them one at a time (`tools/event_cards.py`, 2026-12-20).** One card per event: the
shared segment drawn on both contigs, every sample's state beside it (junction reads against the
lambda the flank predicted, p_miss, empty-site reads, contig depth and breadth, tied window
reads), the lineage pair and host taxon, and a checklist of what supports and what weakens the
call -- never a verdict. Cards are ordered by fewest weaknesses. It writes one self-contained
HTML file (`--out`) and optionally the same data as JSON (`--json`). The prior observation's
numbers come from the event row's `prev_lam` / `prev_p_miss` / `prev_empty_reads` (added
2026-12-15, `77dccbf`; it falls back to the prior states rows without them), **not** from rows
picked out of `states.tsv` by compartment, which is the wrong observation whenever the design
orders by timepoint -- the first version did that and flagged every planted spike-in event as
weak. On `.tests/spikein` 5 of 6 planted events now come back with no weakness, and the sixth
(`prev_state undetermined`) is flagged `thin host`. The flags are `shared junction`, `no
empty-site reads`, `shallow discordance` (species or genus only), `capped end`, `unrefined`,
`thin host` (prior contig depth < 5) and `ties dominate` (> half the prior window reads MAPQ 0).

**The sequence to look at (`tools/event_regions.py`, 2026-12-20).** Cuts each chosen event's
recipient and donor segment out of the catalogue with +-5 kb (`--flank`) and writes
`regions.fa` plus the features twice: `local.bed` in each record's own coordinates, for the
extracted FASTA, and `catalogue.bed` in contig coordinates, to use beside the full run's BAM
(it cuts no BAMs; `slice_run.py make` already does, with the same pad). Marked: the segment,
each breakpoint with its class status, the empty site's two flank blocks and, with `--gff`, the
ORFs. The empty site's `junction_pos` indexes the empty-site sequence (left flank joined to
right flank), **not the contig**, so there is no single contig base to mark -- the first version
drew it at position 0. Selection is `event_cards.py`'s, imported from it so there is one
definition. Checked on `.tests/sim`: extracted sequence byte-identical to `samtools faidx` on
the same interval, local and catalogue coordinates offset by exactly the region start.

`--dotplot` aligns each event's donor region against its recipient with mappy at `--preset`
(asm10 by default) and draws one plot per event, recipient on x, donor on y, the segment shaded
on both axes and the breakpoints ruled; it also writes `pairs.paf`. **This is the `excess_ratio`
gate by eye:** a diagonal confined to the shaded square is a shared element, one running on
through the flanks means the two contigs are copies of a genome and the pair is not transfer.
Each plot reports the aligned bp and what share of it falls outside the segment, flagged over
20%. Pairs that do not align at all are flagged too -- segments come from ORF clusters, not from
this alignment. Tested on synthetic pairs: element 0% outside, same contig twice > 50%, reverse
strand placed in forward coordinates, unrelated pair no alignment, and the CIGAR walk pinned
both ways.

**The genes over those regions (`tools/region_genes.py`, 2026-12-20).** Annotate `regions.fa`
with PROKKA and this draws one gene map per event: recipient above, donor below, **aligned at
the start of the shared segment and drawn to one scale**, the segment shaded, its breakpoints
ruled, CDS as arrows above the line forward and below it reverse, and the `pairs.paf` blocks as
grey ribbons between the two tracks. Where the dotplot says whether the match stops at the
breakpoints, this says what the matching part *is* and what host context sits in the flanks.
Colour is read off PROKKA's product words (mobility/MGE, resistance, hypothetical, other) by two
plain regexes, and the product is printed beside the gene so a wrong call is visible. It also
writes `genes.tsv`: one row per CDS with its coordinates in both systems and its `place`
(`segment`, `crossing`, `flank_left`, `flank_right`). The annotation must be of `regions.fa`,
not of the catalogue -- a GFF whose sequences are all catalogue contigs is refused rather than
drawn in the wrong coordinates. Run:

    prokka --outdir regions/PROKKA --prefix regions --kingdom Bacteria --cpus 8 regions/regions.fa
    python tools/region_genes.py --regions regions/ --prokka regions/PROKKA --out regions/genes.html

**How many ambiguous events survived resolve on Aalborg West is not on the record** -- only
the 6,343 removed are. It is in the run's stderr, or one pass over `insitu_events.tsv` counting
rows with `recipient_junction_contigs > 0` and (`recipient_junction_repeat` or
`recipient_junction_discordant > 0`). Worth having beside #6, which applies to exactly those rows.

**Not yet checked.** Whether the 51 directed tier A events survive reading individually; whether
their recipients concentrate in a few contigs (5,239 recipient contigs over 18,396 events means
they do not in general); and the `unrefined` 31,283, which `--unrefined keep` would let through.

## 2026-12-22, get_hgt's rank rule and lineage parsing were wrong; CI added

An audit of the branch ran the suite (273 pass), `run_sim.py` and `run_spikein.py` (9/9
planted events), and then went at `scripts/get_hgt-v2.py`, which **no test had ever
executed**: both integration tests skip taxonomy (`gtdb_db` empty), so criteria 1 and 2, the
union-find grouping and the donor-recipient annotation never ran outside a real HPC job. Two
defects were sitting there.

**1. A pair was counted at several ranks at once.** `hgt_levels` compared each rank only with
the rank immediately above it, so a pair diverging at phylum but sharing a *class name* was
counted again at order. The README's claim -- "the most inclusive taxonomic rank at which
discordance occurs" -- was not what the code did, and the per-rank counts in `.hgt/` were
inflated by an unknown amount. `insitu.py`'s `lineage_relation` had the rule right all along,
which is why the two never agreed. Now `discordance_rank()` walks d->s and places each pair at
the first rank where both are named and differ, stopping at the first unnamed rank, exactly as
`insitu.py` does. `tests/test_get_hgt.py::test_discordance_rank_matches_insitu` pins the two
implementations together so they cannot drift again.

**Expect the per-rank counts to fall**, for two reasons: no more double counting, and a pair
whose lineages run out above a rank is no longer counted below it. Anything quoted from
`.hgt/` before 2026-12-22 has to be regenerated. The union-find grouping runs on `allHGT2`,
so group sizes change too -- possibly relevant to the shelved "exploding groups" issue, since
some of those edges were double-counted ranks.

**2. GTDB names were being mangled in the report.** `read_taxonomy` stripped rank prefixes with
`r"[a-z]_" -> ""`, which also ate a letter out of every GTDB suffix:
`Myxococcota_A` -> `MyxococcotA`, `Pseudomonas_E` -> `PseudomonaE`, `coli_D` -> `colD`. Both
sides mangled identically, so *discordance calls were unaffected*; what was wrong is every
taxon name written into `.hgt/` and the group report -- including the Myxococcota /
Myxococcota_A distinction the whole SBR reading turns on. Now parsed by rank prefix, which also
fixes a latent one: an mmseqs lineage that begins with a root / no-rank entry
(`-_root;d_Bacteria;...`) was split positionally and shifted every name one rank too deep.

Each level's frame now carries a `discordant_rank` column, so the union of the levels still
says where each row came from (part of the "add the criterion-2 rank to events.tsv" item
above, not all of it).

**3. Two rules could not run outside the repo root.** `reuse_contig_taxonomy` and
`derep_catalogue_kmer` called `python tools/...` by a bare relative path, which snakemake
resolves against the **run** directory (`-d`), not the repo. The invocation in
`docs/quickstart.md` fails with FileNotFoundError. Both are features Aalborg West depends on
(`contig_taxonomy` reuse, `derep.tool: kmer`); they worked only because the HPC jobs are
submitted from the repo root. Now anchored to `TOOLS_DIR` (`workflow.basedir`), like
`SCRIPTS_DIR`, and guarded by `tests/test_workflow_paths.py`.

**4. CI.** `.github/workflows/test.yml`: unit tests on 3.12 and 3.13, and `run_sim.py` started
from a directory *outside* the repo, which is what makes point 3 stay fixed. Spike-in weekly.
`ruff` advisory for now -- note that ruff flags `min_region_len` in `get_hgt-v2.py` as assigned
and never used, i.e. the documented `--min-region-len` filter, so the lint job would have
reported that known issue from day one. Still open: `minlen` in `config/config.yaml` is read
into `MINLEN` in the Snakefile and used by no rule, while the README documents it as
"minimum ORF/region length considered". Decide whether these two are rules; if so, apply them
in one place both branches use.

**Not done here:** the three scripts still parse lineages in two places (`get_hgt-v2.py` and
`insitu.py`). A shared `scripts/lineages.py` is the real fix; the cross-check test is the
cheap guard until then.

## 2026-12-28, JC0043729 read per sample: CHECK 2 closed, and the influent was never counted

`timecourse.tsv`'s per-sample rows for JC0043729, read while the run of record was launching.
Two findings: the arrival is **not** a sequencing-depth artefact, and the influent carries the
junction earlier and at a higher rate than the reactor does, which the `COMPARTMENT=ML` report
cannot see by construction.

### CHECK 2 is closed: not depth

Only **one** of the five late ML junction reads is in a deep library:

| sample | reads searched | flank | junction |
|---|---|---|---|
| SBR_2020-03-31_ML | 35.7 M | 6 | 2 |
| SBR_2020-04-07_ML | 45.8 M | 5 | 2 |
| DEEP_2020-04-10_ML | 225.4 M | 14 | 1 |

Four of the five come from ordinary libraries. The strongest single piece of absence evidence
in the whole series is the deep library at t0: `DEEP_2020-03-20_ML`, **203.0 M reads searched,
31 flank reads, 0 junction reads**. The table reproduces the recorded summary exactly: early
flank 45, late flank 62, 5 junction reads in 3 of 11 ML samples.

**A correction to how CHECK 2 was posed.** It said to read `junction_per_10M` rather than raw
counts. That is not safe *across library types* here: the deep libraries give fewer hits per
read for flank as well as junction (at 2020-04-10, flank 0.62 per 10M in the deep library
against 1.75 per 10M in the regular one), so per-10M rates are not comparable between them —
probably read length or prep, not biology, since exact 31-mer matching scales with read length.
The flank control *is* comparable, because flank and junction come from the same reads: within
the deep library the ratio is 1/14 = 0.07 against the pooled late 5/62 = 0.08. Consistent.
**Normalise by flank, not by library size.**

### The influent carries the junction, earlier, and richer

The report was run `COMPARTMENT=ML`, so only reactor rows were counted. The INF rows:

| sample | reads searched | flank | junction |
|---|---|---|---|
| SBR_2020-03-22_INF | 36.0 M | 0 | 1 | <- 9 days before the first ML read
| DEEP_2020-03-31_INF_10 | 803.8 M | 24 | 4 | <- 10% hospital feed, the day of the first ML reads
| DEEP_2020-04-03_INF_10 | 274.8 M | 14 | 2 |

**7 junction reads in the influent against 5 in the reactor**, starting earlier, and relative
to its own host flank the influent rate is higher: ~~4/25 = 0.16 and 2/17 = 0.12~~ **4/24 = 0.17 and 2/14 = 0.14**
(corrected 2026-12-28: 25 and 17 match no column in the table above it; the tabled flank counts
are what the k-mer pass produced) against ML's late 5/62 = 0.08. They concentrate in the hospital-sewage-blend samples, which is the study's
experimental manipulation.

That is the signature of **import with the feed, not transfer inside the reactor** — this file's
own rule for reading the time course (an element whose junction arrives from outside is
immigration). JC0043729 was the single candidate holding the null open; it now has a positive
alternative explanation rather than merely insufficient power. **The SBR null is firmer than it
was, not weaker.**

### What would settle it, and what this does not establish

- **Per-locus counts.** The counts are summed over a class's loci, so the INF hits and the ML
  hits may be at different loci of the same class. This is the one check that would settle
  import against transfer, and it has not been done.
- The 2020-03-22 INF read has `flank 0` — no host sequence seen in that sample at all — so it
  carries little on its own. The weight is on the two deep INF samples.
- **Conditional on CHECK 1**, still unanswered: if the 79 classes were built on `sbr_derep`
  rather than `sbr_greedy`, JC0043729 may not be one of the deck's Myxococcota classes and none
  of this is about the right element.
- The multiple-testing point is unchanged: about 2 hits this good are expected from 79 classes
  by chance.

The INF series is free to look at — counting is keyed per sample and already done, so only the
report rebuilds (seconds). Use a different `OUT` or it overwrites the ML `timecourse.txt`.
**The command below as first written does not work** (found in audit, 2026-12-28): `COUNTS` is
`$OUT/counts` (class_timecourse.sh:63), so a fresh `OUT` has no counts, and the script rebuilds
patterns, skips counting and exits 1 at the completeness guard (:200-208). Bring the counts:

    mkdir -p results/class_timecourse_inf
    cp -al results/class_timecourse/counts results/class_timecourse_inf/counts
    COMPARTMENT=INF EXCLUDE='SBR_2020-04-10_INF' OUT=results/class_timecourse_inf \
        REPORT=1 bash benchmarks/sbr_deep/class_timecourse.sh

**The design point this makes.** The SBR series needs INF as a *prior compartment* — the thing
an element must not have been seen in — and `COMPARTMENT=ML` discards exactly that evidence.
That is the same argument as `call.order_by: compartment`, which the Aalborg West run already
does the right way round. It strengthens the publishable negative: the transfers the design was
meant to catch were not only too shallow to see, the compartment they would arrive from was
sampled and shows the element coming in.

## 2026-12-28, an independent review of insitu.py: #5 and #6 confirmed, and both are worse

Before launching the SBR run of record (`benchmarks/sbr_deep/final_run.sh`), a fresh agent with
no prior context was given `scripts/insitu.py`, the repro environment and four neutral questions
— what decides the tier of a both-unresolved event, in which direction the error goes, what the
discordance claim rests on after `--ambiguous-host resolve`, and whether the planned run has to
wait. It was told not to treat this file or the issue tracker as established. Every code claim
below was then checked against the source by hand; the empirical repros are the agent's.

**Nothing here is fixed in code.** This section is the review's record, not a change log.

### 1. #5 is confirmed, and the direction claim in "Open issues" above was wrong

`call_group` (`scripts/insitu.py:329`) tries the orientations in the fixed order
`((segment_1, segment_2), (segment_2, segment_1))` and drops the second when both are
unresolved (`:345-347`). Swapping the two columns of `event_segments.tsv`, with identical state
data, flips the reported tier — and with it `recipient_contig`, `recipient_segment`,
`recipient_reads`, `prev_lam`, `prev_p_miss` and `persistence`. It is not only a tier bug: it
decides which contig the row names as the host.

What was wrong here before: "the error can only lower a tier, so the Aalborg West 102 are all
genuine tier A". That holds only if `tier` is read as a statement about the *named*
`recipient_segment`, and that reading contradicts `unresolved`, which says the labels carry no
directional claim. Read as an event-level claim — which is what "102 tier A in situ events"
means in a paper — tier A requires that **whichever** side received the element was confidently
absent beforehand. The review produced an unresolved event reported tier A whose other possible
recipient was `partial` upstream, i.e. carried earlier evidence, the strongest reason not to
call tier A, hidden entirely by column order:

```
UNRESOLVED, one side absent / other side partial at t1:
  segment_1=S1 -> unresolved A S1 absent
  segment_1=S2 -> unresolved B S2 partial
```

So it inflates as well as deflates, and the count is **not invariant under a relabelling of the
input**, which disqualifies it as a published number whichever reading is preferred.

Directed events are unaffected, and structurally so, not by luck: orientation 1 being directed
needs `segment_2` present in a prior compartment before `t` (`:335-338`), while orientation 2
reaching the same `t` needs `recipient_new(segment_2)`, which returns `None` exactly then
(`:312-313`). At most one orientation can be directed, and the `rows[key]["direction"] ==
"directed"` guard at `:348` is defensive dead code. **Directed tier-A counts are sound.**

### 2. The fix suggested in #5 is backwards

"Pick the orientation with the stronger prior state" maximises reported tier A on precisely the
events whose direction is unknown. The defensible rule for an unresolved event is the **weaker**
side, or reporting both sides and leaving the tier to the reader. There is no `donor_prev_state`
column today (`:389`, `:480` carry one `prev_state`), so the discarded side is not in the output
at all. Posted as a correction on the issue, so the wrong fix is not implemented later from the
issue text.

### 3. #6 is confirmed, and `amb` is scoped too narrowly to fix it as the issue proposes

`recipient_host_relation` is computed at `:588-590` and read nowhere in the pipeline except a
display table in `tools/insitu_summary.py:93`. The only filter is consensus depth:

```python
need = RANKS.index(args.host_min_rank) + 1
drop = amb & (pd.Series(depth, index=out.index) < need)
```

Beyond the issue: `amb` is `repeat | recipient_junction_discordant > 0` (`:568-570`), but the
resolve block computes `recipient_host_*` for **every** row. So under the run of record's own
settings (`lineage_filter: sequence`, `ambiguous_host: resolve`, `host_min_rank: p`): a
recipient contig with no GTDB assignment gives `lineage_relation unresolved`, the sequence gate
keeps it, and if the only named candidate host for its junction is the donor's own species the
event is reported at **tier A with `recipient_host_relation: same`** — an in situ HGT event
whose resolved host is the donor's species — while the script prints `ambiguous host: 0 events
have a shared recipient junction`. A `--host-relation` flag scoped to `amb`, as #6 proposes,
misses this class entirely; scoped to all events it would drop every unclassified recipient,
undoing what `lineage_filter: sequence` exists for. The scoping is the open design question.

Also noted: there are no `donor_host_*` columns, so symmetric ambiguity on the donor side is
not measured at all.

### 4. The run did not have to wait, and `final_run.sh` said otherwise

`rule insitu` (`workflow/rules/call.smk:49-66`) consumes only `states.tsv`, `segments.tsv`,
`event_segments.tsv`, the taxonomy table, the junction tables and detect's FASTA — all outputs
of detect/assess, none of them touched by editing `scripts/insitu.py`. Alignment and junction
counting over the 36 Gbp deep libraries do **not** repeat for either defect: re-deriving the
event table is one Python process over tables already on disk. "Running before they are fixed
means running twice" (final_run.sh header, benchmarks/sbr_deep/README.md) was true only of a
minutes-long leaf rule, and is corrected there.

Recoverability from what the run writes, if the fixes land after it:

| defect | recoverable from `insitu_events.tsv`? |
|---|---|
| #5 | **No.** Only the arbitrarily chosen side's `prev_state` is written. Recoverable from `states.tsv` in the same call dir, but only by reimplementing the state-combining rule outside the script. |
| #6 | **Yes.** `recipient_host_relation` is written for every row: `same` is a false positive and can be dropped; `discordant` is sound; `unresolved` is a weakened claim to report as a caveat. Do *not* reduce this to "keep only discordant" — that discards the unclassified recipients the sequence gate exists to rescue. |
| §3's wider class | **Yes**, same columns, written regardless of `amb`. |

### What this review did NOT establish

- **Whether the Aalborg West 102 actually inflate.** The repros are constructed cases; the real
  data is on BioCloud and was not read. The honest status of that number is now *unverified in
  both directions*, not "all genuine". Re-run `rule insitu` after the fix and compare, rather
  than arguing it either way.
- Any claim about the SBR result itself. Nothing here touches the power arithmetic or the null.

### To decide, before the fixes are written

1. #5: weaker side, or both sides' `prev_state` as new columns with the tier left alone? (New
   columns mean `docs/features.md`.)
2. #6: what is `--host-relation` scoped to, given §3 — all events, or amb plus the `same` case?
3. Whether `donor_host_*` columns are worth it, or whether the donor side stays unmeasured.

Incidental: `tests/test_get_hgt.py` needs `networkx`, which is in `.github/envs/ci.yml` and
`workflow/envs/python.yaml` but not `environment.yml`, so it errors in the launcher venv.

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

## 2026-12-28, CHECK 1 answered: the time course ran on the wrong catalogue

The 2026-12-16 class time course was built on `results/detect/sbr_derep`, the driver's default
— not on `sbr_greedy`, where `host_consensus` placed the 187 Myxococcota classes the deck
reports. **The class ids in `results/class_timecourse/` are not the deck's class ids.**

Proven by contig identity, not by inference. `patterns.tsv` gives `JC0043729` three contigs:

    12022_ZYTXN5029K   4681_SMAIH8416T   9906_NJJXB7326T

Joining each catalogue's `junction_classes.tsv` to its `breakpoints.tsv` for that id returns
those same three contigs for `sbr_derep`, and a single different contig,
`30234_ETWDT7513P_HS`, for `sbr_greedy`. The id exists in both catalogues and names a
different junction in each — which is why "79 classes rather than 187" was never diagnostic on
its own, and why an id alone is not a reference to a junction unless the catalogue is named
with it.

`cmd_make`'s log line, recovered from `logs/class_tc_*.out`:

    class_timecourse: 80 classes, 443 breakpoints, 74 classes with junction k-mers,
    4338 distinct k-mers (k=31, >= 12 bp each side; 408 k-mers dropped for spanning classes)

**What this costs, and what it does not.** The deck's 187 Myxococcota classes have never been
tested across the series: the central mphA/Myxococcota question is open again, not answered in
the negative. Everything stated about `JC0043729` — the arrival, the five late reads, CHECK 2's
depth result, the influent-import reading of 2026-12-28 — is about a `sbr_derep` junction, and
does not transfer to the greedy class of that name. The k-mer counting itself is sound: those
numbers are real counts at real junctions, correctly attributed to the contigs in
`patterns.tsv`. What is wrong is which junctions were chosen and what organisms they were
believed to belong to.

The wider SBR negative does **not** rest on this run. The power ceiling was reached four other
independent ways on the deep data (elements in place at t0, libraries too shallow to establish
absence); the time course was the fifth and the only one that is now withdrawn.

**Still open: was the selection coherent at all?** `select_classes` logs how many ids it took
from `class_hosts.min2.tsv` before `cmd_make` intersected them with the catalogue's class
table. `grep -h 'classes selected' logs/class_tc_*.out | sort -u`:

- **80 selected** → `class_hosts.min2.tsv` is itself a `sbr_derep` product. The series is then
  a sound experiment about 80 genuinely Myxococcota-placed derep classes, simply not the
  deck's, and its null is reportable once relabelled.
- **187 selected** → greedy ids were looked up in the derep table and the 80 survivors are id
  collisions. The junctions followed would then carry no host placement at all, and the whole
  series is void rather than mislabelled.

**The re-run.** `final_run.sh` step 4 rebuilds the junction-class host table on `sbr_greedy`
for exactly this reason, and prints the array command pointed at it. The series has to be
re-counted from scratch: `OUT` must be a new directory (`results/class_timecourse_greedy`), or
the existing `patterns.tsv` is reused and the catalogue silently stays wrong — the
"k-mers already built in $OUT, reusing them" branch is what makes a stale `OUT` dangerous.
`CAT=results/detect/sbr_greedy` and `CLASS_HOSTS=` the rebuilt table must both be set.

**Why it was not caught for twelve days.** Nothing in the run recorded its catalogue: `CAT` was
a shell variable the script never printed, and the first attempt to settle this (2026-12-16)
asked for a `CAT` line in the logs that could not exist, and for `cut -f1 patterns.tsv`, whose
column 1 is the k-mer. Both wrong commands were run on 2026-12-28 and returned confident
numbers (4339 distinct k-mers) that answered nothing. `class_timecourse.sh` now writes its
catalogue and selection to the log and to `$OUT/provenance.<tag>.txt` (dd0b184).

## 2026-12-28, an audit of the time-course write-up: three defects in the method itself

A session with no hand in the experiment or the write-up checked the report page against the
code, treating this file as unverified. It confirmed the parameters, the six outcome
predicates, the flank placement, the sample timeline, the commits and the arithmetic. Three
findings are about the method and survive the catalogue mistake. None is fixed in code.

**1. `RANK=phylum TAXON=Myxococcota` cannot reach 151 of the 187 classes.** `host_consensus.py`
writes ONE consensus rank per class, the deepest rank its candidates agree on (`consensus()`,
:72-84; columns at :171-179) -- there are no per-rank columns. `select_classes`
(class_timecourse.py:105) filters `ch[rank_col] == "phylum"` BEFORE matching the taxon
(:110-114). Of the 187 (Polyangia 144, Myxococcota A 36, Polyangiales 7), *Polyangia* carries
`consensus_rank == "class"` and *Polyangiales* `"order"`: neither passes the rank test. Only the
36 at phylum rank are selectable. `class_timecourse.sh` documented this invocation as "the 187
Myxococcota classes" until 103b99b, so the code and its header were both wrong.

**This changes the re-run.** Pointing the series at `sbr_greedy` is necessary and not
sufficient: with the same defaults it would follow ~36 of 187 and produce a second null about a
second wrong set. The selection needs to match membership in a lineage at or below the named
rank, not equality with it. That is the next code change here, ahead of re-counting.

**2. The arrival test's denominator is 74, not 79.** `cmd_report` builds its universe as the
classes with junction k-mers UNION every class appearing in a counts file
(class_timecourse.py:287-291). The log says 80 classes built, 74 with junction k-mers, and the
report says 79 -- so ~5 classes entered on flank reads alone. A class with no junction k-mer
cannot produce a junction read, so it lands in "never seen at all" by construction: up to 5 of
that bucket's 7 are an artefact, and the multiple-testing denominator should be 74. Worth a
line in the report output naming how many classes carry junction k-mers.

**3. The flank control is never tested for uniqueness.** `cmd_make` drops a k-mer only when it
belongs to more than one (class, kind) pair (:166, :180); nothing tests a flank k-mer against
the rest of the catalogue. Against this file's own catalogue profile (median 31-mer on 10
contigs; median contig with 99.75% of its 31-mers elsewhere), a flank read may mean "some contig
carrying this sequence was present" rather than "this host was". Every rate in the time-course
analysis rests on it: 5/62, the 3.6 expected early reads, p ~ 0.03, 4/24, 1/14. The error
direction is not obvious -- an inflated flank makes the host look better covered, which makes an
absent junction look more like absence than it is, i.e. it flatters arrival calls.

Smaller corrections the audit forced, applied above and on the report page: the influent rate
denominators; the broken `COMPARTMENT=INF` command; `DEEP_2020-03-31_INF_hosp` is recorded in
`runs.tsv` as "Reactor 0 10%_FEED (hospital; check)" and must not be described as neat hospital
sewage; the read-length explanation for the deep libraries' lower per-10M flank rate is refuted
by its own arithmetic (deep reads are LONGER, which would raise the per-read hit rate), so that
difference is unexplained; the "four independent ways" the power ceiling was measured are three,
since the lambda 22-of-24 and 18-of-24 figures are two readings of one computation; and those
lambda figures come from the carrier-fraction model this file's unverified list says dies
silently at shared junctions, which is what the mphA partner junctions are.

The CHECK 1 conclusion stands, with one caveat: it rests on a single class id, and the argument
is that `CAT` sets `--classes`, `--breakpoints` and `--fasta` from one prefix
(class_timecourse.sh:158-160), so the class->contig mapping identifies the catalogue. Replicate
it on a second id when the logs are next in front of you.

Report page (owner-only): https://claude.ai/artifact/5943o7YKLQAKQWbGMVkzvo
As of 2026-12-28 that page carries METHOD AND STATUS ONLY: the author asked for the withdrawn
results to be taken out of it, since they are confusing and wrong until the re-run. It quotes
no number from the 2026-12-16 run, and points here for all of them. THIS FILE IS THE RECORD OF
THE WITHDRAWN ANALYSIS -- do not assume the page still holds it. Earlier versions of the page,
which did, are in its version history.

## 2026-12-29, pool against block_absent on the mphA contigs: the two rule sets agree on nothing

> **Read the STOP section below this one first (2026-12-29).** The author halted this line of
> work; parts of what follows were argued from a printed table rather than from the files, and at
> least two claims made in the same sitting were wrong.

`contig_tracks.py --compare-call-dir` put `call_deep_final` (`shared_junction: pool`) beside
`call_deep_final_strict` (`block_absent`) over the three mphA contigs: 45 event x segment rows,
40 distinct segments, on 252_OGYXM7861O_HS (30), 375_GFGIA8953L (10) and 146_TBBIJ6883B_HS (5).

**The two calls give the same verdict on 0 of 45 rows**, and their candidate sets are disjoint:

                                        pool    block_absent
    present at the first timepoint        24              --
    only 1 breakpoint, capped at partial  14              --
    never present                         --              41
    not in the observed compartment        2               2   (different rows)
    recipient gates pass                   5               2   (no row in common)

pool's candidates are EV0031091 (SG0023786, 252) and EV0034850, EV0037276, EV0039479, EV0039480
(375). block_absent's are EV0020379 (SG0053206) and EV0031110 (SG0023801), both on 252, and pool
blocks both as *present at the first timepoint*. Not one segment is a candidate under both.

**The mechanism, from the code, not inferred.** `detect_state.load_counts` under `pool` replaces a
shared breakpoint's own span with its class span (`span = class_span`, the count over every locus
in the class, taken at a lower MAPQ bar); under `block_absent` the class count only lifts `absent`
to `undetermined` and never feeds `n`. So on a shared junction pool reads *the class is in the
sample* as *this segment is present* -- at every timepoint, including the first, which is what
`present at the first timepoint` means on 24 rows -- while block_absent leaves `n` at the
segment's own count, which never reaches `min_reads`, which is what `never present` means on 41.
The same rows, read two ways. Neither reading is an absence of the element.

This is a counterexample to **"pooling destroys the in situ contrast: no"** in *Positions that
were wrong* above. That position rests on a count: 115,364 segments changed state under pool
against 115,655 under block_absent. The counts match and the *membership* does not. On this
contig set pooling does not thin the contrast, it moves it: it manufactures five candidates whose
arrival may belong to any locus in the class, and it buries the two segments whose own,
untied reads arrive late. Treat the aggregate as unmeasured for identity, and re-derive it as an
overlap, not as two totals, before quoting it again.

**What was done about it (same day).** `contig_tracks.py` now carries `n_span`, `n_span_own`,
`n_span_class` and `junction_loci` into the bundle -- without them the bundle could show the two
calls disagreeing on every segment and could not say why -- and `segment_verdict` separates
evidence a segment owns from evidence its class holds:

- `present at the first timepoint, on tied reads` -- the t0 presence that blocks the arrival is
  the class's span, so the block is the rule set's, not the contig's.
- `never present on its own reads` -- the junction is in the sample, this contig's copy of it is
  not distinguishable. Says the companion call reads the same rows as present.
- `recipient gates pass` with *the arrival is the junction class's ... any locus in the class
  could be the one that arrived* -- a candidate for the class, not for this contig.

Six tests pin the three. **Re-run the bundle and reprint the table**: every row above should now
say which of the two it is, and the five pool candidates should declare whether their arrival is
their own or the class's. That is the one thing this comparison cannot yet tell you, and it
decides whether anything here is worth calling.

**146_TBBIJ6883B_HS, the predicted donor, has no route to a call under either rule set.** Four of
its five rows are `only 1 breakpoint, capped at partial` (the contig-edge cap, `detect_state.py:281`),
the fifth is present at t0. A segment capped at partial never reaches `insitu.py`, which reads
only `present`. This is a strong lead on *Why Brown pair 146_TBBIJ6883B_HS x 614_BKBAA7920Q has
`in_catalogue 1, n_events 0`* in *Claims ... NOT verified*: check whether the segment that pairs
with 614 is one of the four capped ones. If it is, that question is answered and the answer is
the cap, not the ORF filter and not the biology. **Not yet checked.**

The cap is not confined to 146: 10 of 252's 30 rows and 13 of the 40 distinct segments are capped
at partial. Together with SG0023777 (above), the contig-edge cap is now the single largest reason
a segment on these contigs cannot be called, ahead of every biological filter.

## 2026-12-29, STOP: the 146 -> 252 diagnosis is unresolved and the session above is not trustworthy

The author stopped this line of work to go through it by hand. **Nothing in this section or in the
2026-12-29 section above should be used until that review has happened.** The assistant's reading
changed three times in one sitting and at least two of its statements were plainly wrong. What
follows is the commands and their output, and the list of what is unchecked. The interpretations
are deliberately left out.

### What was run, and what came back

1. `contig_tracks.py --compare-call-dir` over the mphA contigs: 45 event x segment rows, the two
   calls agreeing on none of them (table in the section above).
2. 146_TBBIJ6883B_HS's five segments in `call_deep_final/states.tsv`: **2 present, 18 partial**.
3. `events.tsv` does contain an event pairing the two contigs: **EV0015056**, 146 region
   21594-23788 (one breakpoint, `_end_edge_`) with 252 region 617-2811 (two breakpoints,
   `_start_edge_`). Its segments are **SG0011269 (146)** and **SG0049423 (252)**.
4. SG0049423's rows, pool then block_absent:

       2020-03-20 ML  present       n=51 (26/25)  own=0  class=51  loci=15  lam=0.10  p_miss=0.9954
       2020-03-31 INF present       n=52 (35/17)  own=0  class=52  loci=15  lam=0.04  p_miss=0.9994
       2020-04-03 INF present       n=15  (9/6)   own=0  class=15  loci=15  lam=0.00  p_miss=1.0000
       2020-04-10 ML  present       n=78 (32/46)  own=1  class=78  loci=15  lam=1.03  p_miss=0.7259

       2020-03-20 ML  undetermined  n=0   (0/0)   own=0  class=51  loci=15  lam=0.10  p_miss=0.9954
       2020-03-31 INF undetermined  n=0   (0/0)   own=0  class=52  loci=15  lam=0.04  p_miss=0.9994
       2020-04-03 INF undetermined  n=0   (0/0)   own=0  class=15  loci=15  lam=0.00  p_miss=1.0000
       2020-04-10 ML  undetermined  n=1   (0/1)   own=1  class=78  loci=15  lam=1.03  p_miss=0.7259

   Those are the numbers. **Whether `own=0` with `present` and both boundaries confirmed is a
   defect, an expected consequence of `shared_junction: pool`, or a misreading of what
   `n_span_own` sums over, is NOT settled.** It was asserted to be a defect in conversation. It
   has not been checked against `load_counts`, against a second event, or against anything else.

### Where the assistant was wrong, so the same mistakes are not repeated

- Claimed 146 "can never be present, so it can never be a donor", from the contig-edge breakpoint
  cap. **Wrong**: 146 has 2 present rows (check 2). The cap explanation for this pair is dead.
- Claimed 146's and 252's event ids were disjoint, so the pair was "never proposed". **Wrong**:
  EV0015056 pairs them (check 3). That claim was made from a printed table, not from `events.tsv`.
- Claimed the absence of an event from both `insitu_events.tsv` and `insitu_excluded.tsv` proves
  it failed the gates in `call_group` silently. The code reading behind it (bare `continue` at
  `scripts/insitu.py:330` and `:345`, exclusions written only for rows that already passed) was
  not wrong on its face, but it was used to support the two wrong claims above and has not been
  tested against this event.

### Unchecked, and needed before any of this means anything

- **SG0011269, 146's own side of EV0015056, was never looked at.** Only 252's side was printed.
- **Which two rows are 146's `present` ones** (segment, timepoint, compartment) was never printed.
- EV0015056 appears in the bundle under 252 (as SG0049423) but not under 146. Why a bundle lists
  one side of an event and not the other is unexplained.
- The two bundles built this day were not the same contig set: EV0031088 is in the second and not
  the first. The 45-row table and the later three-row output are therefore not strictly comparable.
- Whether `lam` ~ 0 with 51 class reads at the same junction is the MAPQ-filtered `flank_depth`
  problem already on the unverified list, or something else, is a guess.
- Nothing here was checked against a second event, a second contig pair, or the simulation.

### The state of the question

Why the Brown mphA pair 146_TBBIJ6883B_HS -> 252_OGYXM7861O_HS produces no in situ event is
**still open**. Position 1 in *Positions that were wrong and were corrected* -- that mphA is
"cannot evaluate", not "refuted" -- is unaffected by anything here and still stands.

The code committed this day (79a59c0, c27ef73, 814e4e3) is tested and does what its messages say:
it carries the own-vs-class columns into the bundle, words the verdicts, and prints them. That is
independent of whether the readings above are right. The report page's section 07
(https://claude.ai/artifact/J2fYm2zdP29eb91Ju5k3Rt) states the 2026-12-29 comparison in a
confident voice and **has not been marked with this caveat**.

## 2026-12-28, where to pick this up

State at the end of the day. The **run of record is submitted** (`final_run.sh`, after the two
preflight fixes); nothing below should start until it has finished, because step 4 writes the
host table the time course needs. Check it with `squeue -u $USER`, `tail -f sbr_final_<job>.out`,
and read the base-config section of `results/call_deep_final/report/provenance.txt` once it
starts -- the driver's base layer is an untracked workdir `config.yaml`.

**Do not `git pull` in that checkout while the driver runs.** Bash reads a running script by
byte offset and `final_run.sh`'s header has changed since it was submitted. Pull when it is done.

### The work, in order

1. **Re-run the class time course properly.** This is the experiment the 2026-12-16 run was
   supposed to be, and its results are withdrawn, so there is currently NO time-course result.
   The full runbook, with every output file and how to read a positive, is
   `benchmarks/sbr_deep/README.md`, "The intended experiment, start to finish". The three
   commands, for orientation:

       DET=results/detect/sbr_greedy
       HOSTS=results/call_deep_final/report/class_hosts.sbr_greedy.min2.tsv

       python tools/lineage_classes.py --class-hosts $HOSTS \
           --taxonomy $DET.assignRes2.tsv --within Myxococcota --min-assigned 2 \
           --out myxococcota.greedy.ids

       CAT=$DET IDS=myxococcota.greedy.ids OUT=results/class_timecourse_myxo \
       EXCLUDE='SBR_2020-04-10_INF' sbatch --array=1-23 benchmarks/sbr_deep/class_timecourse.sh

       CAT=$DET IDS=myxococcota.greedy.ids OUT=results/class_timecourse_myxo \
       EXCLUDE='SBR_2020-04-10_INF' REPORT=1 bash benchmarks/sbr_deep/class_timecourse.sh

   **Use `IDS=`, never `RANK`/`TAXON`** -- the rank filter is the defect that reaches only ~36
   of the 187 classes. **Check the rank breakdown `lineage_classes.py` prints before counting**:
   it should total about 187 (Polyangia 144, Myxococcota A 36, Polyangiales 7). It is the
   cheapest moment to catch a wrong host table or catalogue, and the 2026-12-16 run is what
   happens when that check is skipped. `OUT` must be a new directory or stale k-mers are reused.
   Then report INF as well as ML (README), because import with the feed is the live alternative
   to transfer in the reactor.

2. **Fix `select_classes`** so `--rank`/`--taxon` means membership rather than rank equality,
   and `class_timecourse.sh`'s defaults stop being a trap. `tools/lineage_classes.py` is the
   working selection and the reference behaviour; folding it in is the tidy version, not a
   blocker for step 1.

3. **`insitu.py`, issues #5 and #6.** Both confirmed and both worse than the tracker said. Two
   decisions are needed from the author before the code is written: whether an unresolved
   event takes the weaker side's tier or reports both sides as new columns, and what
   `--host-relation` is scoped to, given that `amb` misses the donor-species case. See "an
   independent review of insitu.py". Re-deriving afterwards is `--forcerun insitu`, minutes.

4. **The two method limits**, neither fixed and both affecting any time-course result: the
   flank control is never tested for catalogue-wide uniqueness, and the report's class universe
   admits classes with no junction k-mers. See "an audit of the time-course write-up".

5. **Visualising a contig set.** `tools/contig_tracks.py` writes one small JSON bundle of
   everything the run knows about a chosen set of contigs -- GC, detect's regions and their
   criterion-2 level, refined segments, breakpoints and their junction classes, CARD hits,
   per-sample binned depth from the assess BAMs, junction and empty-site counts, the class
   time course, and the states.tsv rows -- for the browser page at
   https://claude.ai/artifact/9V6t178s2EJj3DsKgvHiam (source `~/projects/kairos/pages/`,
   rebuild with `contig_tracks_build.py`; the page also opens a bundle from disk, so a new
   bundle needs no republish). **Contigs are selected from the run's own CARD annotation**
   (carriers of the gene, plus the partners sharing a segment that contains it), deliberately
   not from the 2024 paper's contig list. Depth exists only for samples that have a BAM, which
   on SBR is the six deep libraries: the weekly series is k-mer only.

   **Open finding from the first real bundle (252_OGYXM7861O_HS, mphA).** A step-by-step
   walkthrough is at https://claude.ai/artifact/J2fYm2zdP29eb91Ju5k3Rt (source
   `~/projects/kairos/pages/mpha-call-walkthrough.html`). The short version:

   - 252's region 1 (2-17,572, `_start_edge_`) is 94-100% MAPQ-0 in five of six libraries and
     84% in `DEEP_2020-04-10_ML`, where bins with no MAPQ-20 depth fall from 72% to 6%. The
     sequence is present throughout; what arrives is an organism carrying *this* contig's
     variant. `contig_state` is `present` in every library and blocks nothing.
   - Two unique-class junctions 47 bp apart at the region's right edge (BP0016581 at 17,572,
     BP0061350 at 17,525) read 0 across five libraries with the flank covered 2-8x, then carry
     24 and 20 reads on 10 April with the flank at 37x. Two independent reads of one arrival.
   - **SG0023777 cannot be called, at any evidence level.** Its region runs off the contig's
     left end, so it has one breakpoint; `detect_state.py:281` requires
     `n_breakpoints >= call.min_boundaries` (2) for `present`, so it is capped at `partial`,
     and `insitu.py` only ever reads `present`. It is confidently absent at 2020-03-20
     (lambda 5.04, p_miss 0.039) and 2020-03-31 (6.68, 0.0096) and then carries 24 reads --
     the cleanest arrival on the contig, and the one with no route to a call. Six of the seven
     partner contigs at that edge pair through it. The seventh (375_GFGIA8953L, SG0023783) has
     a breakpoint at each end, is called `present`, and passes the recipient gates as a tier-B
     candidate. Every event on SG0023777 is also `refined: False`, so `call.unrefined: exclude`
     is a second, independent block -- though BP0016581's junction class being *unique* is
     evidence the breakpoint is a real boundary, which is what that rule assumes it is not.
   - `insitu_events.tsv` and `insitu_excluded.tsv` are both empty for these contigs, so
     SG0023783 seems never to have reached `insitu.py` as a candidate: grep `EV0031088` in
     `insitu_excluded.tsv` to find out why (it carries no `hgt_level`, so probably the lineage
     filter).
   - The deep sheet has no influent library on 2020-04-10, so same-day import cannot be ruled
     out on the day the element appears. `SBR_2020-04-10_INF` is one of the four excluded days.

6. **Long-read Aalborg West** remains the active scientific thread: `tools/region_genes.py` has
   still not been run on BioCloud over the PROKKA output in `regions/`, and the 51 directed
   tier A events have not been read one at a time with `event_cards.py`.

### What is true about SBR right now, in one paragraph

The series cannot demonstrate HGT during the sampled weeks: on the deep data the elements are
already in place at t0 and the libraries are too shallow to establish absence, measured on the
mphA partner junctions directly (lambda 0.37-1.55 at 22 of 24 against the ~4.7 a confident
absence needs -- with the caveat that this file's unverified list flags the carrier-fraction
model at shared junctions). That is the publishable negative about the study design, and the
argument for long reads. The mphA/Myxococcota question itself is OPEN: it has never been tested
on the right classes. Nothing from the 2026-12-16 time course belongs in a deck, a talk or a
draft -- the report page at https://claude.ai/artifact/5943o7YKLQAKQWbGMVkzvo now carries method
and status only, and the withdrawn numbers stay in this file with their corrections.
