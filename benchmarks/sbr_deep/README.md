# SBR deep samples: native in situ calls, as in Brown et al. 2024

The stage-2 SBR spike-in (`benchmarks/sbr_spikein`) gave one native in situ call from 1.6 M
candidates; `tools/call_funnel.py` showed why: 98.6% of segment states were `undetermined`
at ~5 Gbp per sample. Brown et al. 2024 (Nat Commun, doi 10.1038/s41467-024-49742-8) ran
their in situ analysis on the 6 deeply sequenced samples (mean 36 Gbp). This benchmark does
the same with kairos-lr, on the same catalogue.

| sample | run | date | compartment | note |
|---|---|---|---|---|
| DEEP_2020-03-20_ML | SRR26192777 | 2020-03-20 | ML | Reactor 0.1 O1 |
| DEEP_2020-03-31_INF_hosp | SRR26192772 | 2020-03-31 | INF | "Reactor 0 10%_FEED", hospital (check) |
| DEEP_2020-03-31_INF_0 | SRR26192773 | 2020-03-31 | INF | 0% feed, municipal |
| DEEP_2020-03-31_INF_10 | SRR26192775 | 2020-03-31 | INF | 10% feed |
| DEEP_2020-04-03_INF_10 | SRR26192774 | 2020-04-03 | INF | 10% feed |
| DEEP_2020-04-10_ML | SRR26192776 | 2020-04-10 | ML | Reactor 0.1 O1 |

Dates and compartments from SRA BioSample metadata, not the run aliases (see
`benchmarks/sbr/config.yaml`). An in situ call: segment new in ML on 04-10 (not present in ML
03-20 or in the influent), donor present earlier (ML 03-20 or influent 03-31 / 04-03).

Run from the repo root, after stage 2 (reuses its catalogue, detect and GTDB taxonomy):

```bash
RUNS_FILE=benchmarks/sbr_deep/runs.tsv sbatch --array=0-5 slurm/fetch_reads.sbatch   # 6 runs, 116 GB gz
EXTRA_CONFIG=benchmarks/sbr_deep/config.yaml sbatch slurm/kairos_driver.sbatch assess call
python tools/call_funnel.py --call-dir results/call_deep --observed ML
```

Download: 12 files, 5.8-23.3 GB each (SRR26192775 is 2 x 23.3 GB). ENA throttles each
connection (0.6-2 MB/s measured 2026-12-12, and it refuses about half of new connections on bad
days), so `fetch_reads.sh` splits every file over 512 MB into 8 HTTPS byte ranges fetched in
parallel, each resumed after a drop; the joined file must match ENA's md5. All 6 tasks at once
is 48 connections; if ENA refuses many, lower it: `FETCH_SEGMENTS=4` or `--array=0-5%3`.
A segment keeps trying while bytes arrive and gives up after `FETCH_STALLS` (30) attempts in
a row with nothing (about an hour); each array task then waits 10 min and resumes, up to
`FETCH_ROUNDS` (12) rounds. The log prints MB so far and MB/s every 10 min.
Re-submit to resume: finished files are skipped, segments in `reads/<file>.segs/` continue
with every byte already received. Joining needs about twice the largest file free (47 GB).
Check speed first (one segment-sized range, from a compute node):
`srun -p shared curl -s -r 0-104857599 -o /dev/null -w '%{speed_download}\n' https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR261/077/SRR26192777/SRR26192777_1.fastq.gz`

Outputs go to `results/call_deep` (config `call_dir`), so stage 2's `results/call` stays.
No planted reads: every call is native. The 4 planted contigs remain in the catalogue so detect
is reused; ignore events touching `ev0001_*`.

## The run of record (`final_run.sh`)

The command above is the first of seven call dirs this benchmark produced (`results/call_deep`,
`_derep`, `_derep_ba`, `_derep_pr`, `_greedy`, `_greedy_pr`, `_greedy_seq`), built by layering
up to four config files, some stages run by hand. Each answered a question — the answers are in
`docs/handoff.md` — but the catalogue and the counting rule move between them, so none of them
is a run to quote numbers from. `config_final.yaml` is that stack flattened: the greedy
catalogue, `shared_junction: pool` with `ambiguous_host: resolve`, and `lineage_filter:
sequence`. `config_final_strict.yaml` repeats only the `call` stage under the shipped default
(`block_absent`), so the two differ in the counting rule alone.

    bash benchmarks/sbr_deep/final_run.sh --dry-run    # preflight + snakemake -n
    bash benchmarks/sbr_deep/final_run.sh --submit     # the whole thing, one driver job

It refuses to start without the greedy catalogue, the reads, or a clean working tree
(`ALLOW_DIRTY=1` overrides), writes the commit and both configs to
`results/call_deep_final/report/provenance.txt` before anything runs, then produces
`insitu_summary`, `call_funnel`, `call_report` (pool against block_absent as a state-change
table), `taxon_movement` and the Brown pairs under both counting rules.

Two things it deliberately does not do. It does not run the class time course — that is an
array job, and it is the one piece of SBR compute that genuinely has to be redone, because the
2026-12-16 series reported 79 classes where the deck has 187 and may have been built on
`sbr_derep` rather than `sbr_greedy`. Step 4 rebuilds the host table on the right catalogue and
prints the submission. And it does not fix issues #5 and #6, which touch exactly what this
config turns on; it warns, but running first is the right order — `rule insitu` consumes only
detect/assess outputs, so fixing `scripts/insitu.py` later costs one `--forcerun insitu` of a
few minutes, not another pass over the reads. Until that happens, do not quote unresolved
tier-A counts from the run (directed ones are unaffected): both issues are worse than the
tracker says, recorded in `docs/handoff.md` under the 2026-12-28 review.

This run will not change a conclusion. The SBR result is a negative established five
independent ways, and no catalogue or counting rule reaches the power it would take to
overturn it.

## Junction reads without an aligner (`junction_kmers.sh`, `tools/shared_junctions.py`)

`sbatch benchmarks/sbr_deep/junction_kmers.sh` counts reads carrying exact junction k-mers for
the mphA-pair segments plus random controls and sets them against `states.tsv`
(`$CALL_DIR/junction_kmers/report.tsv`). Result on the derep deep run (2026-12-15): at junctions
unique in the catalogue raw ≈ credited reads; shared junctions (855 of 1012 segments) lose their
reads to the other contigs, and the mphA partner junctions are among them. To see which contigs
share a flagged junction, with their segments, states, lineage and events with the mphA contig:

    python tools/shared_junctions.py --jk-dir results/call_deep_derep/junction_kmers \
        --call-dir results/call_deep_derep --fasta results/detect/sbr_derep.fa \
        --taxonomy results/detect/sbr_derep.assignRes2.tsv --anchor 146_TBBIJ6883B_HS \
        --out results/call_deep_derep/junction_kmers/shared_partners.tsv

## One summary of a run (`tools/call_report.py`)

Junction-class status, the state table (including the rows whose junction is shared and the
rows where the class count beats the segment's own reads), state changes against an earlier
run, every `insitu_*` file with its reasons and tiers, and the Brown et al. pairs:

    python tools/call_report.py --call-dir results/call_deep_derep \
        --features results/detect/sbr_derep.features \
        --compare results/call_deep_derep_preclass \
        --pairs results/call_deep_derep/brown2024_pairs.tsv > report.txt

## Looking at the reads behind a call (`tools/breakpoint_view.py`)

Every called event, drawn from the BAMs: per sample and per contig, depth at MAPQ >= 20 against
depth at any MAPQ (the gap is reads tied with another catalogue copy), the reads at each
breakpoint (spanning / tied / soft-clipped), the reads supporting the **empty site** — the same
contig without the segment — and the `states.tsv` row the call was made from. One self-contained
HTML page, no server.

    python tools/breakpoint_view.py \
        --events-file results/call_deep_greedy_seq/insitu_events.tsv \
        --features results/detect/sbr_greedy.features \
        --samples benchmarks/sbr_deep/samples.tsv \
        --call-dir results/call_deep_greedy_seq \
        --taxonomy results/detect/sbr_greedy.assignRes2.tsv \
        --card results/detect/sbr_greedy-card.tsv \
        --out results/call_deep_greedy_seq/breakpoints.html

31 events is well inside `--max-events` (60). Add `--events-file
results/call_deep_greedy_seq/insitu_excluded.tsv` to look at what was excluded as well, or
`--contigs 146_TBBIJ6883B_HS,875_PPQYX0519D_HS` for every event touching the mphA pair.
It reads each BAM at the event's own coordinates, so it costs seconds per event, not a pass
over 36 Gbp; run it on a login node.

What to look for in these data specifically: a carrier junction with reads only at MAPQ 0
(light depth far above dark) is the shared-junction problem, not a transfer; an event whose
recipient shows empty-site reads and no spanning reads before the call timepoint, and spanning
reads after, is the shape the spike-in produced (carrier 0.0 -> 0.88 over the series).

## Did a junction class arrive during the series?

The contig-level call cannot name which of a class's loci received an element, and on this
catalogue that is usually the whole difficulty. The class-level question is answerable with the
same reads: a junction class that `tools/host_consensus.py` places in one group of organisms,
with no reads early in the series and reads later, is that element arriving in that group
during the sampled weeks.

Counting is by exact k-mer, not by alignment, for a measured reason: at shared junctions raw
k-mer counts run 13-36x above what the aligner credits, because a read matching several loci
equally gets MAPQ 0 and is dropped. A class is a set of exactly such loci.

    sbatch --array=1-24 benchmarks/sbr_deep/class_timecourse.sh   # one sample per task
    REPORT=1 bash benchmarks/sbr_deep/class_timecourse.sh         # the series, once they finish

It uses only reads already on disk: the 18 regular runs of `benchmarks/sbr_spikein` (9 ML and
9 INF, 2020-03-20 to 2020-04-10) and the 6 deep runs here. Samples whose FASTQ files are missing
are skipped with a warning and named in the run log, so a partial series is visible rather than
silent. Counting is resumable; a sample already counted is skipped.

`TAXON` (default Myxococcota) and `CLASS_HOSTS` (default `class_hosts.min2.tsv`) choose the
classes, or `IDS=file` names them directly. `COMPARTMENT=ML` restricts the question to the
reactor, where a recipient would be.

`EXCLUDE` leaves samples out of the series by name, space separated — for a run that will not
finish, or a library not to be trusted. Pass it to **both** steps, since each rebuilds the sheet,
and shorten the array to match: the task → sample mapping is positional, so every task's sample
shifts. Counting is keyed by sample name and resumable, so a task landing on an already-counted
sample skips it.

    EXCLUDE='SBR_2020-04-10_INF' sbatch --array=1-23 benchmarks/sbr_deep/class_timecourse.sh
    EXCLUDE='SBR_2020-04-10_INF' REPORT=1 bash benchmarks/sbr_deep/class_timecourse.sh

Dropping an INF sample does not shorten the series under the default `COMPARTMENT=ML`: the
report counts ML rows only, and 2020-04-10 keeps its timepoint through `SBR_2020-04-10_ML` and
`DEEP_2020-04-10_ML`. An ML sample is the opposite case — losing one loses a timepoint from the
window the arrival call is made over.

Three counts per class per sample carry the argument:

| kind | what it means |
|---|---|
| `junction` | the element joined to this host: the signal |
| `flank` | host sequence 300 bp away, per locus: was a candidate host there at all? |
| `element` | optional `--element-fasta`: was the element in the system beforehand? |

The flank control is what separates the two readings. A class whose junction appears late while
its host flank was present from the start is an element moving into a resident population. A
class whose junction and flank both appear late is an organism arriving that already carried it,
which is immigration, not transfer. `timecourse.txt` counts these separately and accounts for
every class followed, including those never seen at all.

Rehearsed on a synthetic catalogue of 187 classes at 6 loci each, with three arrivals planted
at the fifth timepoint: all three are recovered, the five resident classes are not called, and
the arithmetic closes at 94 of 94 classes followed. Throughput is about 50k reads/s per task.

What it cannot do: a class is still not a contig, and a class with few reads on either side of
the boundary is a coin toss. Read the counts in `timecourse.tsv`, not the count of classes in
`timecourse.txt`.

## The intended experiment, start to finish (2026-12-28)

The 2026-12-16 series answered a different question than the one asked: it ran on the derep
catalogue while the Myxococcota classes were placed on the greedy one, and `RANK=phylum` can
only ever select the classes whose consensus stops AT phylum. Its results are withdrawn
(docs/handoff.md). This is the run that asks the intended question. Nothing below reuses any
output of that run; every step writes into a new directory.

**The question.** Of the junction classes of the mphA element that `host_consensus` places
inside Myxococcota -- at any rank, so Polyangia and Polyangiales count -- does any have no
junction reads in the first two timepoints and reads later, while its host flank was there from
the start? That class is the element entering that group during the sampled weeks.

### 0. Prerequisites

The run of record (`final_run.sh`) has finished on the greedy catalogue, so these exist:

    DET=results/detect/sbr_greedy                       # catalogue, classes, breakpoints
    HOSTS=results/call_deep_final/report/class_hosts.sbr_greedy.min2.tsv   # step 4's table

Check them before anything else; the whole point of this run is that the class ids, the
sequence and the host placement come from ONE catalogue:

    ls -l $DET.fa $DET.features/junction_classes.tsv $DET.features/breakpoints.tsv \
          $DET.assignRes2.tsv $HOSTS

### 1. Choose the classes (do NOT use RANK/TAXON)

`select_classes` matches the consensus rank for equality, so `--rank phylum --taxon Myxococcota`
reaches only the ~36 classes resolved AT phylum and misses the ~151 at class or order rank.
Select by lineage membership instead and pass the ids:

    python tools/lineage_classes.py \
        --class-hosts $HOSTS --taxonomy $DET.assignRes2.tsv \
        --within Myxococcota --min-assigned 2 --out myxococcota.greedy.ids

Membership is read out of the taxonomy, so no taxon name is hardcoded, and a name that occurs
both inside and outside Myxococcota is refused rather than silently included. Expected output,
to read BEFORE counting: a line per consensus rank with the classes at it. The deck's figure is
187 classes (Polyangia 144, Myxococcota A 36, Polyangiales 7) on this catalogue; a total far
from that means the host table, the taxonomy or the catalogue is not the one it should be.
`wc -l myxococcota.greedy.ids` is the number of classes the experiment will follow.

### 2. Count (array of 23, ~2 h wall)

    CAT=$DET IDS=myxococcota.greedy.ids OUT=results/class_timecourse_myxo \
    EXCLUDE='SBR_2020-04-10_INF' sbatch --array=1-23 benchmarks/sbr_deep/class_timecourse.sh

`OUT` must be new: an existing `$OUT/patterns.tsv` is REUSED ("k-mers already built"), which
would count the old k-mers under a new command line. The log now records `CAT`, the selection
and the exclusions, and `$OUT/provenance.<tag>.txt` keeps them beside the results.

Check when the array finishes:

    grep -h 'class_timecourse:' logs/class_tc_*.out | sort -u    # classes, breakpoints, k-mers
    ls results/class_timecourse_myxo/counts/*.tsv | wc -l        # expect 23

### 3. Report both compartments

ML is where a recipient would be; INF is where an immigrant would come from. Run both, into
separate prefixes, and read them together -- a junction present in the influent before it
appears in the reactor is import with the feed, not transfer inside it.

    CAT=$DET IDS=myxococcota.greedy.ids OUT=results/class_timecourse_myxo \
    EXCLUDE='SBR_2020-04-10_INF' REPORT=1 bash benchmarks/sbr_deep/class_timecourse.sh

    cp -a results/class_timecourse_myxo/timecourse.txt \
          results/class_timecourse_myxo/timecourse.ML.txt
    COMPARTMENT=INF CAT=$DET IDS=myxococcota.greedy.ids \
    OUT=results/class_timecourse_myxo EXCLUDE='SBR_2020-04-10_INF' \
    REPORT=1 bash benchmarks/sbr_deep/class_timecourse.sh
    mv results/class_timecourse_myxo/timecourse.txt \
       results/class_timecourse_myxo/timecourse.INF.txt

Reporting into the SAME `OUT` is deliberate here: `COUNTS` is `$OUT/counts`, so a fresh
directory would have no counts and the script would stop at the completeness guard. Copy the
first report aside before the second overwrites it, as above.

### 4. What comes out

| file | what it holds |
|---|---|
| `timecourse.tsv` | one row per class per sample: `junction`, `flank`, `element`, `reads_searched`, `junction_per_10M`, `timepoint`, `compartment`, `t_index` |
| `timecourse.ML.txt` / `.INF.txt` | the six outcomes, with every class accounted for, and each arrival listed with its counts |
| `patterns.tsv`, `kmers.txt` | the k-mers searched, with the class and contig each belongs to |
| `counts/<sample>.tsv`, `.total` | per-sample counts and reads searched |
| `provenance.<tag>.txt` | catalogue, host table, selection, compartment, exclusions |

**How to read it.** The headline is the outcome breakdown in `timecourse.ML.txt`, and the
number that decides whether the experiment had any power is "present early and late": those
classes were already joined when the series began and these weeks say nothing about them. On
the deep data the expectation is that most classes land there -- the sampling window opens
after the biology. A real positive is a class under "appear after timepoint 2 with the host
already present", and it is only a candidate until:

1. its reads are not concentrated in the two deep ML libraries (read `junction` against the
   same class's `flank` within each sample; `junction_per_10M` is NOT comparable between deep
   and regular libraries, which differ in per-read hit rate for flank as well as junction);
2. the INF report does not show the same junction earlier or at a higher rate relative to its
   own flank -- that is import with the feed;
3. per-locus counts show the ML and INF reads at the same locus of the class, not different
   ones (summed class counts cannot tell these apart);
4. the count survives multiple testing: at p ~ 0.03 per class, one hit in ~190 classes is what
   noise produces. Read the counts, not the count of classes.

**Two limits that will still be there.** The flank control is not tested for uniqueness against
the rest of the catalogue, so a flank read may mean "some contig with this sequence was here"
rather than "this host was", which flatters an absence. And the report's class universe admits
classes that have flank k-mers but no junction ones; they cannot produce a junction read and
land in "never seen at all" by construction, so take the denominator for any multiple-testing
arithmetic from the `classes with junction k-mers` figure in the `class_timecourse:` log line,
not from the report's class count.
