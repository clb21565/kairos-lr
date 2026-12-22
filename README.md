# kairos-lr

[![tests](https://github.com/clb21565/kairos-lr/actions/workflows/test.yml/badge.svg)](https://github.com/clb21565/kairos-lr/actions/workflows/test.yml)

A Snakemake pipeline that detects horizontal gene transfer (HGT) in a metagenomic contig catalogue, tracks each transferred region in sequenced samples, and calls transfers that happened within the sampled system over time (in situ HGT).

> **Status:** pre-release / actively developed. Interfaces, config keys, and output schemas may still change before the first tagged version.

## Overview

The workflow has three stages; each can be run on its own (`snakemake detect | assess | call`).

1. **Detect** (once, on the catalogue): finds regions shared between contigs and classifies them as HGT by taxonomy.
   - **ORF calling:** Prodigal (meta mode), parallelized by splitting the input.
   - **Clustering:** mmseqs2 on nucleotide ORFs (99% identity) to find genes shared between contigs.
   - **derep-detect and regions:** shared ORFs are merged into regions, and region pairs are found.
   - **Taxonomy:** mmseqs2 against GTDB, per contig and per region.
   - **HGT classification:** taxonomic discordance at seven ranks, union-find grouping, and taxonomy-based donor–recipient inference.
   - **Annotation:** CARD, mobileOG-db and RIPDB (all optional).
   - **Junction features:**
     - The two copies of each shared region are aligned, so the shared segment ends where the contigs stop matching, not at ORF boundaries. Hits are split at large indels and collinear pieces are chained; pairs that cannot be aligned keep their ORF ends and are marked unrefined (see `docs/features.md`).
     - The ends of each segment are its breakpoints. For each one the workflow records the contig's own sequence next to it (the flank) and the contig with the segment removed (the empty site).
2. **Assess** (per sample): maps every sample's reads to the whole catalogue (competitive mapping) and counts reads at each feature.
   - **Junction reads:** reads spanning a breakpoint, and read pairs bridging it.
   - **Flank depth:** the read depth next to each breakpoint; it sets the detection limit.
   - **Empty-site evidence:** split or deletion reads, long-insert read pairs, and short reads realigned in a second pass.
3. **Call** (all samples):
   - **States:** samples sharing a group, timepoint and compartment form one observation. By default their reads are pooled (`call.pool: observation`); with `call.pool: sample`, each sample is called on its own and the per-sample states are combined. Each segment in each observation is called present, partial, absent or undetermined. Present means that both region boundaries have junction reads and the host contig's own sequence is detected. Absent uses a Poisson detection limit.
   - **In situ events:** a recipient whose segment appears at time *t* after being absent, with a donor that carried it earlier. Each event gets an evidence tier, a direction and a persistence flag.

The design (feature definitions, detection limit, in situ rules) is described in `docs/features.md` (every feature file and column) and in the docstrings of each script in `scripts/`.

### Detection criteria (detect)

- **Criteria 1:** a region's taxonomic assignment differs from its host contig's assignment.
- **Criteria 2:** two taxonomically discordant contigs share an overlapping internal region (via pairwise homology search).

For each pair/region, the pipeline records the most inclusive taxonomic rank at which discordance occurs (`domain` … `species`), then groups all implicated contigs globally using a union-find over every HGT event found at any rank. Where a paired contig shares the region's taxon rather than the host contig's, it is flagged as the putative donor.

### In situ calls (call)

Within a group, at timepoint *t* (`scripts/insitu.py`):

- **Present** means the full region is seen: every boundary (breakpoint) of the segment has junction reads, and the contig's own sequence (the contig minus its regions) is covered. Contig-end regions with one boundary, or junction reads without the host contig, are `partial`.
- **Recipient new:**
  - its segment is present in an observed compartment at *t*;
  - it was not present in any prior compartment at an earlier timepoint (partial evidence does not count as seen before);
  - it is not present in another compartment at *t*, which rules out same-day import (e.g. influent → effluent).
- **Donor first:** the other contig's segment was present at an earlier timepoint; this is what gives the direction. If both appear at *t*, the event is reported with direction `unresolved`.
- **Segment ends:** events whose segment could not be aligned (`refined = False`) are left out by default (`call.unrefined`), because their breakpoints sit at ORF ends inside shared sequence.
- **Lineage:** HGT is between lineages. Events whose recipient and donor contigs have the same lineage are never reported. By default (`call.lineage_filter: discordant`), the lineages must also be known to differ at some rank. Removed events go to `insitu_excluded.tsv`.
- **Tier:** `A` if the recipient's segment was confidently absent at the previous timepoint; `B` if it was partial there (some junction reads), or undetermined (immigration or below detection).
- **Persistence:** whether the segment is still present at the next timepoint.

## Quick start on your own toy data

See **`docs/quickstart.md`**: build a catalogue from a few assemblies, write a sample sheet, and run
everything with `config/toy.yaml` (no GTDB needed). To check the install first, run the simulated
study: `python .tests/run_sim.py --use-conda`.

## Installation

```bash
git clone https://github.com/clb21565/kairos-lr.git
cd kairos-lr
conda env create -f environment.yml     # Snakemake launcher env
conda activate kairos-lr
```

Each rule's tools come from its own conda env in `workflow/envs/`, created on first use with `--use-conda` (on by default in the SLURM profile).

## Input

1. **A dereplicated contig catalogue** (FASTA). Build it beforehand:
   - Long-read assemblies of the study's samples are preferred, because they keep each transferred region and its flanks on one contig. Short-read assemblies work when a study has no long reads.
   - Prefix the contigs with their assembly ID, pool them, and dereplicate at 99%.
   - Contig names must be unique and contain no spaces.
2. **A sample sheet** (TSV; needed for assess and call; see `config/samples.example.tsv`). One row per sequenced sample:

   | column | needed for | example | notes |
   |---|---|---|---|
   | `sample` | always | `CB_2020-08-04_INF` | unique ID |
   | `reads` | assess | `r1.fq.gz,r2.fq.gz` | one path, or two comma-separated for paired-end |
   | `read_type` | assess | `short_pe`, `short_se`, `ont`, `hifi` | picks the aligner and the detection model |
   | `timepoint` | in situ | `2020-08-04` or `12` | only the order matters (numbers, dates or text) |
   | `group` | in situ | `CB` | in situ calls compare samples within one group (e.g. site) |
   | `compartment` | in situ | `INF`, `EFF` | free text; config says which compartments are observed / prior |
   | `assembly` | optional | `CB_0804_INF` | provenance only |

   A sample sequenced with both short and long reads gets two rows (different `sample` IDs, same group, timepoint and compartment). The rows are pooled in the call stage unless `call.pool: sample`.

## Configuration

Edit `config/config.yaml`. The essentials:

| key | description |
|---|---|
| `catalogue` | catalogue FASTA |
| `samples` | sample sheet (empty: detect only) |
| `derep.enabled`, `derep.tool` | optional whole-contig dereplication before detect. `results/detect/<name>.derep/clusters.tsv` maps input contigs to representatives either way |
| `derep.min_seq_id`, `derep.coverage`, `derep.cov_mode`, `derep.method` | `tool: mmseqs` (default): one contig contained in another; defaults = original kairos (0.99 identity, 0.6 coverage of the shorter contig). Below `coverage: 1.0` a removed contig can take sequence of its own out of the catalogue before detect runs -- `tools/derep_loss.py` measures how much |
| `derep.k`, `derep.scale`, `derep.novelty` | `tool: kmer`: keep a contig when `novelty` of its content is not in the reference yet. Folds the contained case too, and merges the mutually overlapping copies containment cannot reach (on the SBR catalogue mmseqs merged 1 of 42,972 event-bearing contigs). Single threaded |
| `contig_taxonomy` | an mmseqs `assignRes` table from an earlier run, used instead of assigning the whole catalogue against GTDB again. Filtered to this catalogue's contigs, with the match rate reported, so a table from the wrong catalogue fails loudly. Region taxonomy still runs: region names come from the detect run that made them |
| `max_overlap` | a contig pair is redundant, and is dropped before regions are called, when it shares this fraction of the SMALLER contig's ORF clusters. Default 1.0 (what kairos has always run) removes only a pair whose smaller contig is wholly inside the larger -- the ORF-level twin of `derep.coverage`. Lower it to catch assemblies of one organism that merely overlap; note a short contig that is only a mobile element shares all of its ORFs with every carrier, so lowering it drops those events too. `<name>.kairos_redundant_overlaps.tsv` lists what was removed |
| `min_unshared_orfs` | the same judgement as a count: a pair is also redundant when the smaller contig has at most this many ORFs the pair does not share. A count says the same thing about a 4-ORF contig and a 400-ORF one, where a fraction removes short contigs for being short -- on the SBR catalogue the pairs `max_overlap: 0.9` would remove have a median of 17 ORFs of their own. Default 0 is exactly `max_overlap: 1.0` and changes nothing |
| `call.order_by`, `call.compartment_order` | `timepoint` (default): an event is a change over time. `compartment`: no time series, so the compartments are the order -- for a paired influent/sludge design, `prior: [INF]`, `observed: [AS]`, which must be disjoint. The result is a hypothesis about where an element came from, not evidence it moved during an interval; `order_by` is on every event |
| `call_dir` | output folder of the call stage (default `results/call`); a second sample set on the same catalogue can use its own and reuse detect |
| `gtdb_db` | mmseqs-formatted GTDB database (taxonomy, get_hgt, lineage filter). Empty = no taxonomy (toy runs; needs `call.use_taxonomy: false`, `call.lineage_filter: none`) |
| `features.max_gap`, `features.max_indel` | chaining of alignment pieces into one shared segment |
| `ripdb`, `mobileog`, `card` | protein databases for annotation (each optional) |
| `assess.short_aligner` | `strobealign` (default) or `bwa-mem2` |
| `assess.short_read_length` | read length the strobealign index is built for |
| `assess.long_read_presets` | minimap2 preset per long `read_type` (`map-ont`, `map-hifi`, `lr:hq`) |
| `assess.junction_classes`, `assess.junction_class_identity`, `assess.junction_class_max_loci` | count junction windows that occur at several catalogue loci together (default on; ≥ 99% over the full window; at most 500 copies listed) |
| `assess.junction_class_half` (`short`, `long`) | window half width the classes are built at, the reads' scale: ±75 bp for short reads, ±1000 bp when every sample is long-read (a mixed run uses `short`) |
| `call.observed_compartments` / `call.prior_compartments` | where recipients are looked for / what counts as seen before (empty = all compartments) |
| `call.min_reads`, `call.alpha`, `call.absent_fraction` | detection limit: ≥ *k* junction reads per boundary; absent when P(< *k* reads \| carried) ≤ α |
| `call.min_boundaries`, `call.contig_min_breadth`, `call.contig_breadth_ratio` | present needs this many boundaries (2 = internal regions) and the host contig's own sequence covered |
| `call.lineage_filter` | `discordant` (default), `not_same`, `sequence` or `none`: which events to keep by recipient/donor lineage; `sequence` also keeps a pair whose lineages cannot be compared when the sequence says they share only their regions |
| `call.sequence_gate` | measure shared sequence per event (`excess_ratio`) and drop pairs over `max_excess` | `false` |
| `call.max_excess` | shared sequence over the pair's own regions: above this is a genome, not an element | `2.0` |
| `call.overlap_k` | k for that measure | `31` |
| `call.unrefined` | `exclude` (default) or `keep`: events whose segment ends were not placed by alignment |
| `call.shared_junction` | what a junction shared with other catalogue loci may do: `block_absent` (default, the class count only prevents `absent`), `pool` (it also drives `partial`/`present`) or `ignore` |
| `call.ambiguous_host` | `resolve` (default), `exclude` or `keep`: events whose recipient junction is also carried by a discordant lineage (or a repeat). `resolve` names the taxon the candidate hosts agree on and keeps the event when it reaches `call.host_min_rank` |
| `call.host_min_rank` | `p` (default): shallowest rank that counts as placing a transfer in a host |
| `call.seen` | what counts as present in the in situ rules: `present` (strict, default), `partial` (partial counts too) or `window` (original kairos breakpoint-window rule); for comparison runs |

Every key is documented in the file and validated against `workflow/schemas/`.

## Usage

```bash
snakemake --use-conda -j 8                    # everything that the inputs allow
snakemake --use-conda -j 8 detect             # catalogue only
snakemake --use-conda -j 8 assess             # needs only the features, not taxonomy
snakemake --use-conda -j 8 call
snakemake --profile profiles/slurm            # on SLURM; edit partition/resources in the profile
```

On SLURM, submit from the repo root. Each script reads `$WORKDIR/config.yaml` (default: the repo's `config/config.yaml`):

```bash
WORKDIR=/path/to/run sbatch slurm/kairos_driver.sbatch        # 1-CPU driver job; each rule is its own job (profiles/slurm)
WORKDIR=/path/to/run sbatch slurm/kairos_single_node.sbatch   # alternative: everything in one 64-CPU / 650G job
```

Any config key can be overridden on the command line, e.g. `--config catalogue=cat.fa samples=samples.tsv`.

## Output

| path | contents |
|---|---|
| `results/detect/<name>.hgt/` | HGT tables per rank and criterion, groups, group report, donor–recipient pairs |
| `results/detect/<name>-{card,mobileog,ripdb}.tsv` | annotations |
| `results/detect/<name>.features/events.tsv` | one row per region pair: refined shared segment and breakpoints on each contig, `refined`, `n_hits`, `capped_1/2` |
| `results/detect/<name>.features/summary.tsv` | refined / unrefined / chained / window-capped counts (check this first) |
| `results/detect/<name>.features/breakpoints.tsv`, `flanks.bed`, `empty_sites.tsv`, `junctions.fa`, `contigs.bed` | the features assess counts reads at (see `docs/features.md`) |
| `results/assess/<sample>/<sample>.bam` | reads mapped to the catalogue |
| `results/assess/<sample>/<sample>.breakpoint_counts.tsv` | spanning reads, bridging pairs and flank depth per breakpoint |
| `results/assess/<sample>/<sample>.empty_site_counts.tsv` | empty-site evidence per empty site |
| `results/detect/<name>.features/junction_classes.tsv`, `junction_loci.tsv` | breakpoints grouped by junction window copies in the catalogue, and every locus of the shared classes |
| `results/assess/<sample>/<sample>.junction_class_counts.tsv` | spanning reads per shared junction class, over all its loci |
| `results/assess/<sample>/<sample>.contig_counts.tsv` | depth and breadth of each event contig's own sequence (contig minus its regions) |
| `results/assess/<sample>/<sample>.coverage.tsv` | contig coverage and breadth (`samtools coverage`) |
| `results/call/states.tsv` | present / partial / absent / undetermined per observation and segment, with reads per boundary, contig state, expected reads (λ) and carrier fraction |
| `results/call/segments.tsv`, `event_segments.tsv` | segment definitions and which segments make up each event |
| `results/call/insitu_events.tsv` | in situ HGT events: recipient, donor, direction, tier, persistence, lineages and their relation |
| `results/call/insitu_excluded.tsv` | events removed by the unrefined, lineage or ambiguous-host filter, with the reason |

## Testing

See `docs/testing.md`:
- `python -m pytest tests/` runs the unit tests.
- `python .tests/run_sim.py` runs a simulated study end to end in about 10 s and checks the results against the simulation.
- Tiers 2–5 cover runs on SLURM with real data.

## Visualization

[see HGT_viz repo for current draft streamlit app](https://github.com/clb21565/hgt_viz)

## Repository structure

```
kairos-lr/
├── Snakefile                  # entry point; config, sample sheet, targets
├── config/
│   ├── config.yaml
│   ├── toy.yaml               # overlay for small runs without GTDB
│   └── samples.example.tsv
├── workflow/
│   ├── rules/                 # orf_calling, clustering, hgt_detection, taxonomy,
│   │                          # hgt_classification, annotation, features, assess, call
│   ├── envs/                  # per-rule conda envs
│   └── schemas/               # config and sample sheet validation
├── scripts/                   # kairos-dd-v2, regions-v2, get_hgt-v2, build_features,
│                              # count_features, detect_state, insitu
├── profiles/slurm/            # SLURM profile (per-rule resources)
├── slurm/                     # sbatch scripts: driver job, single-node job
├── tests/                     # unit tests (pytest)
├── .tests/                    # simulated study (make_sim_data.py, run_sim.py)
├── CLAUDE.md                  # orientation for coding agents (points to docs/handoff.md)
├── docs/                      # quickstart, handoff, features, testing, spikein
└── environment.yml            # Snakemake launcher env
```

## License

GNU General Public License v3.0 ([GPL-3.0](LICENSE)).
