# SBR spike-in: one planted in situ HGT event with a selective sweep

A single donor/recipient pair planted into real SBR metagenome reads (Brown et al. 2024,
BioProject PRJNA1020581), using the isolate genomes, plasmids and IS91 copy published with the
kairos preprint (Zenodo 24932344).

![Design of the benchmark: the planted event and its sweep on the oracle catalogue (stage 1),
and what changes on the real catalogue (stage 2)](experiment.svg)

*Rebuild the figure with `python make_figure.py`.*

| Stage | Catalogue | Reads | State |
|---|---|---|---|
| 1 | oracle: the planted contigs only | planted only, no background | run — `late_B`, 1/1 |
| 1b | oracle + 4 chimeric decoys | planted only, no background | run — `late_B`, 1/1, no false positives |
| 2 | published SBR catalogue + planted contigs | planted + 18 real SBR runs | prepared, not run |

## The planted event

| Role | Sequence | Source |
|---|---|---|
| Donor chromosome | `p1b4` (`s__Escherichia_coli_D`) | `wgs/p1b4.fna`, SBR isolate WGS |
| Donor plasmid | `Ec_real_spike` (206 kb), IS91 at 167,635–169,806 | `plasmids/Ec_real_spike.fasta` |
| Recipient chromosome | `p1b9` (`s__Aeromonas_rivipollensis`) | `wgs/p1b9.fna`, SBR isolate WGS |
| Recipient plasmid | `Ar_real_nospike` (278 kb), no IS91 | `plasmids/Ar_real_nospike.fasta` |
| Element | IS91, 2,193 bp, no TSD (rolling-circle) | `plasmids/IS_to_introduce.single.fasta` |

`p1b4` carries `Ec_real_nospike` in full (206,252 of 206,270 bp in one alignment) and `p1b9`
carries `Ar_real_nospike` in full, so the pairings are the ones the isolates actually have.

The donor carries IS91 **on both its chromosome and its plasmid**: the plasmid copy is already
in the published sequence, and `spikein.py` plants the chromosomal one. Halfway through the
series the recipient chromosome acquires a copy. Both donor contigs carry the element, so both
count as the planted donor (`donor_contigs` in `truth.tsv`); the recipient's own plasmid never
changes and is there as a decoy.

Donor and recipient are discordant at **family** (GTDB puts *Aeromonas* in Enterobacterales),
so the event passes the default `lineage_filter: discordant`. It is not a deep-branching pair.

## The sweep

The acquisition is beneficial, so the carrier haplotype sweeps. The `enrichment` scenario grows
the carrier logistically from a founder depth at the transfer towards a carrying capacity, while
the empty haplotype decays exponentially; the carrier fraction is an *outcome*, not an input.
With `carrier_n0=0.5, carrier_k=30, growth_rate=0.5, empty_decay=0.1` and a pre-transfer
recipient depth of 10x:

| Days since transfer | Empty | Carrier | Carrier fraction |
|---|---|---|---|
| 0 | 10.00 | 0.50 | 0.05 |
| 2 | 8.19 | 1.32 | 0.14 |
| 5 | 6.07 | 5.13 | 0.46 |
| 9 | 4.07 | 18.12 | 0.82 |
| 12 | 3.01 | 26.17 | 0.90 |

The donor stays at 10x throughout; the recipient's plasmid tracks the recipient total
(10.5x -> 29.2x), as a single-copy replicon in both haplotypes would.

This is deliberately a *threshold* test rather than a best case: at the transfer the carrier is
at 0.5x, far below what two junction reads need, so kairos should first call the event one or
two timepoints later (`late_A` / `late_B` in the scorer). Where the call first fires measures
the detection limit directly.

## Timepoints and backgrounds

Nine mixed-liquor samples from one reactor (0.1 O1), transfer at the middle one, so four
timepoints before and four after. Influent was only sequenced on three dates in triplicate, so
each timepoint takes one unused influent replicate (`runs.tsv`). Influent is the prior-only
compartment: the donor flows in, the recipient does not.

See `runs.tsv` for the sample-to-run table and `backgrounds.tsv` for the spike-in driver.

## Running it

Everything runs from `benchmarks/sbr_spikein`. Stages 1 and 1b are one script each; set
`SMK_ARGS` to change how Snakemake runs (default `--use-conda`).

```bash
cd benchmarks/sbr_spikein
bash fetch_zenodo.sh                 # genomes, plasmids, prebuilt catalogue -> data/
bash run_oracle.sh 1                 # stage 1  -> build/score.tsv
bash run_oracle.sh 1b                # stage 1b -> build_chim/score.tsv (reuses build/reads)
```

`run_oracle.sh 1` runs `spikein.py build` (with the timepoints, days and transfer index of this
design), simulates every sample with `spikein.py reads`, runs `snakemake assess call` on
`build/oracle_catalogue.fa` without GTDB, re-calls with the planted lineages
(`oracle_lineages.tsv`, `lineage_filter: discordant`) and scores against `build/truth.tsv`.
Do **not** add `--oracle-empty` to the build: see "The empty contig must stay out of the
catalogue" below.

**Stage 1, oracle catalogue, no background** (cheap, runs on a small VM) establishes the
ceiling — what kairos can do when assembly and the community are not in the way.

**Stage 1b, chimeric decoys**: `run_oracle.sh 1b` builds the decoys with `spikein.py chimeras`,
appends them to the oracle catalogue in `build_chim/`, and reruns on stage 1's reads.

**Stage 2, published catalogue and real backgrounds** (HPC). The reads are the same planted
reads as stage 1, with one real SBR run prepended per sample. Run stages 1 and 1b first: the
reads job rewrites `build/reads` in place.

```bash
bash fetch_reads.sh                  # 18 runs, ~90 Gb; re-run to resume
#   or as a SLURM array (needs internet on compute nodes), one task per run, from the repo root:
#   sbatch --array=0-17%6 slurm/fetch_reads.sbatch
n=$(( $(wc -l < build/samples.tsv) - 2 ))
BUILD=$PWD/build BACKGROUNDS=$PWD/backgrounds.tsv SIM=iss \
    sbatch --array=0-$n ../../slurm/spikein_reads.sbatch

BUILD=build bash make_stage2_catalogue.sh            # -> stage2/catalogue.fa, stage2/samples.tsv
cd ../..
EXTRA_CONFIG=benchmarks/sbr_spikein/config.yaml sbatch slurm/kairos_driver.sbatch assess call
```

**Stage 2 as actually run (2026-12-11): without `SBR_2020-04-10_INF`.** Its background,
`SRR26192789` (influent rep3 of the 04-07 batch), would not download on the HPC: the
compute-node transfers failed md5 twice, and later neither login nor compute nodes could
connect to ENA at all. ENA's file server was also refusing connections intermittently that day
(a download elsewhere needed ~10 retries and then passed md5). The sample was dropped rather
than chased: influent only feeds the seen-before prior, the last date can precede nothing, the
call fires in mixed liquor from 04-03, and the 04-03 and 04-07 influent replicates come from
the same batch. To reproduce: simulate reads with `--array=0-16` (row 17 is that sample) and,
after `make_stage2_catalogue.sh`, drop it from the sheet, or its planted-only reads from stage 1
join the run without a background:

```bash
grep -v '^SBR_2020-04-10_INF' stage2/samples.tsv > stage2/s.tmp && mv stage2/s.tmp stage2/samples.tsv
```

**`iss` and CPUs.** `iss generate --coverage_file` hands each CPU a share of the genomes; a CPU
left without one writes no temp file, and `iss` then crashes joining them
(`FileNotFoundError: .../iss.tmp.1_R1.fastq`). Influent samples hold only two planted
sequences, so they hit this with 8 CPUs. `spikein.py` now always runs `iss` on one CPU (the
planted samples are a few hundred kb, so this costs little); with an older checkout, submit
the reads array with `sbatch --cpus-per-task=1`.

`make_stage2_catalogue.sh` refuses a build that still contains the empty recipient contig, for
the reason in the next-but-one section. Set `CHIMERAS=chimeras/chimeras.fa` to carry the decoys
into stage 2 as well.

Scoring differs from stage 1 in one way: the catalogue contigs are real, so
`call.use_taxonomy: true` and the GTDB step supplies their lineages, while the planted contigs'
lineages are in `stage2/catalogue.planted_lineages.tsv`. Score as before against
`build/truth.tsv`; a reported event whose recipient is not the planted one is a false positive.

Cost, from the tier-4 figures in `docs/handoff.md`: the catalogue is 1.12 Gbp, so taxonomy runs
about an hour and the align jobs want roughly 13 GB each at 12 B/bp.

Note that the prebuilt catalogue already holds **37 contigs carrying a near-full IS91 copy**
(>=90% of the element), so stage 2 also tests whether kairos prefers the planted donor over
pre-existing carriers — the scorer reports those as `same_element`. Two other caveats for
stage 2: the isolates were recovered from these same reactors, so near-identical contigs in the
catalogue can depress flank MAPQ; and `p1b8` (`Citrobacter freundii`) carries ~250 kb of the
recipient's plasmid, a cross-family near-duplicate that is a confounder in its own right.

The catalogue is short-read fragmented (N50 1,587 bp; 8,962 contigs >=10 kb of 1.35 M), so
planting intact windows is itself an optimistic assumption: a real assembly usually breaks at
an IS insertion.

## Stage 1 result (oracle catalogue, no background)

The event is recalled as `late_B` (1/1 as expected). Both planted donors are found — the donor
chromosome (`EV0000007`) and the donor plasmid (`EV0000006`) — and the lineage relation is
discordant at family, as intended.

| Date | Planted carrier | State | n | n_span | lambda | empty | Estimated carrier frac | True |
|---|---|---|---|---|---|---|---|---|
| 03-20 .. 03-27 | 0 | absent | 0 | 0 | 12-15 | 11-17 | 0.00 | 0.00 |
| 03-29 (transfer) | 0.5x | absent | 1 | 1 | 17.5 | 12 | 0.057 | 0.05 |
| 03-31 | 1.3x | partial | 2 | 1 | 12.3 | 8 | 0.081 | 0.14 |
| 04-03 | 5.1x | present | 17 | 14 | 12.4 | 6 | 1.13 | 0.46 |
| 04-07 | 18.1x | present | 38 | 25 | 27.3 | 8 | 0.915 | 0.82 |
| 04-10 | 26.2x | present | 63 | 36 | 35.2 | 5 | 1.022 | 0.90 |

Two things to follow up:

- **Detection threshold.** The call first fires at 5.1x carrier depth (and ~46% carrier
  fraction); 1.3x gives one boundary only (`partial`) and 0.5x nothing. The call is therefore
  two timepoints late relative to the transfer, which is the honest answer for a sweep that
  starts from a founder population — not a miss.
- **`carrier_frac_depth` looks biased high.** All three well-powered timepoints overestimate
  (1.13, 0.915, 1.022 against 0.46, 0.82, 0.90), and 1.13 is above the 1.0 a fraction can take.
  One event at one depth cannot separate bias from Poisson error; a calibration run over a grid
  of known carrier fractions with replicates is the way to settle it, and the `enrichment`
  scenario now makes that cheap.

## Stage 1b: chimeric decoys in the catalogue

The same reads, run against the oracle catalogue with the four chimeras of
`chimera_pairs.tsv` appended (`chimeras` subcommand; no reads of their own).

**No false positives.** Chimeras blow the candidate space up by about seventeen times — 186
detect-stage events against 11 without them, 177 of which involve a chimera, and 258 of 316
segments sit on one — and *none* of them is called. They are not excluded by a filter either;
they simply never reach `present`, because nothing supports their junctions. This is the
read-support claim of the preprint's `assess` holding up under a deliberately hostile
catalogue.

**But they suppress true evidence.** The chimeras are built from the same plasmids the planted
reads come from, so they compete for those reads and win ambiguity:

| Contig | Without chimeras | With chimeras |
|---|---|---|
| `ev0001_don_pEC` (donor plasmid) | depth 5.71, breadth 0.70 | depth 0.07, breadth 0.016 |
| `ev0001_rec_pAR` (recipient plasmid) | depth 25.48, breadth 0.97 | depth 2.52, breadth 0.35 |
| `ev0001_don` (donor chromosome) | depth 9.99, breadth 1.00 | depth 9.99, breadth 1.00 |

Both plasmids lose their contig-presence call. Stage 1 reported the event twice, once per
planted donor; here only the donor *chromosome* route survives, so the call rests entirely on
the donor having a chromosomal copy as well. The outcome is still `late_B`, 1/1 — but a donor
whose only copy sat on a plasmid would have been lost.

The mechanism is the one in the next section: a catalogue entry that duplicates real sequence
drags its source below the MAPQ filter. Chimeras do not fabricate events; they hide them.

## The empty contig must stay out of the catalogue

The first run put the empty recipient in the oracle catalogue with `--oracle-empty`, on the
grounds that a real catalogue assembled from pre- and post-transfer samples would contain it.
**Nothing was called at all.** Carrier and empty are identical apart from the 2,193 bp insert,
so competitive mapping gives almost every recipient read MAPQ 0 and the `min_mapq 20` filter
discards it:

```
ev0001_rec         depth 0.011   breadth 0.002     (should be ~26x)
ev0001_rec_empty   depth 0.002   breadth 0.001     (should be ~3x)
```

`contig_state` then stays `not_detected` and the whole-contig presence rule caps every segment
at `partial`, so no event can ever be called. kairos does not need the empty contig — empty
sites are reconstructed from the carrier in `build_features` — but a catalogue built the
obvious way will contain one, and dereplication will not remove it: mmseqs does not align
across an internal insert of >=100 bp, so the two versions never merge. Worth a same-locus
near-duplicate check when building a catalogue for kairos.
