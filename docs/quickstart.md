# Quick start: run kairos-lr on your own toy data

This takes a few assemblies and the reads of a few samples, and runs all three stages
(detect → assess → call) on a laptop or a small VM, without the GTDB database. It is meant
for learning the pipeline and checking it on data you know. Real runs need GTDB and usually
SLURM; see the README.

The same steps were run on the simulated study (3 assemblies, 5 samples, 2 CPUs, 3 GB RAM):
31 jobs, about 10 s without conda, one in situ event found as simulated.

## 0. Install

You need Linux, conda or mamba, about 8 GB RAM and a few GB of disk for the conda envs.

```bash
git clone https://github.com/clb21565/kairos-lr.git
cd kairos-lr
git checkout e2e                          # the merged detect + assess + call pipeline
conda env create -f environment.yml       # launcher env: snakemake, pandas, wgsim
conda activate kairos-lr
```

Each rule gets its own conda env from `workflow/envs/` the first time it runs
(`--use-conda`). The first run spends 10–30 minutes building those.

## 1. Check the install on simulated data

```bash
python .tests/run_sim.py --use-conda        # simulated study, end to end
```

The unit tests are optional and need pysam, mappy and pytest, which the launcher env does not have:

```bash
conda create -n kairos-test -c conda-forge -c bioconda python=3.12 pandas numpy scipy pysam mappy pytest
conda run -n kairos-test python -m pytest tests/
```

`run_sim.py` should end with `all checks passed`. It writes to `.tests/sim/`. That directory
also works as a ready-made toy data set if you have none of your own: `catalogue.fa`, `reads/`,
`samples.tsv`, and `truth.tsv` (what was simulated).

## 2. What your toy data needs

| input | what | notes |
|---|---|---|
| assemblies | one FASTA per sample (`.fa`/`.fasta`, gzipped or not) | long-read assemblies are best: they keep a mobile segment and its flanks on one contig. Short-read assemblies work. |
| reads | per sample: short paired-end/single-end and/or ONT/HiFi FASTQ | reads are mapped to the catalogue to see which segments are in which sample |
| time | a `timepoint` per sample | in situ calls need ≥ 2 timepoints in a group (≥ 3 to see persistence) |

What can come out of it:

- **Detect:** finds region pairs whenever two catalogue contigs share ≥ 1 kb of ORFs at
  ≥ 99% identity (plasmids, transposons, phages, also strain variants). Almost any real data
  set has some.
- **Call:** an in situ event needs a segment that is confidently **absent** in a host at one
  timepoint, **present** in the same host later, and present in a donor earlier. Absent is only
  called when the host's flanks are deep enough (about 5 expected junction reads, roughly ≥ 6×
  short-read depth on that contig). **Toy data often gives zero in situ events. That is fine:**
  check that `states.tsv` makes sense instead.

## 3. Set up a run directory

Keep data and results outside the repo:

```
run/
├── assemblies.txt     # one assembly path per line
├── samples.tsv
├── toy.yaml           # copied from config/toy.yaml
└── reads/ ...
```

```bash
RUN=/path/to/run
cp config/toy.yaml $RUN/
```

## 4. Build the catalogue

The pipeline takes **one dereplicated contig catalogue**. `tools/build_catalogue.sh` builds it
from many assemblies. It renames contigs `<assembly file name>__<contig id>`, drops contigs
under `min_len`, and clusters at 99% identity over 95% of both contigs (mmseqs `easy-linclust`).

```bash
conda env create -f tools/build_catalogue.yaml     # once: seqkit + mmseqs2
conda activate kairos-catalogue
ls /path/to/assemblies/*.fasta > $RUN/assemblies.txt
bash tools/build_catalogue.sh $RUN/assemblies.txt $RUN/catalogue 1000 8   # min_len, threads
conda activate kairos-lr
```

This writes `$RUN/catalogue/catalogue.fa` (the path `toy.yaml` expects) and `clusters.tsv`.

If you already have a dereplicated FASTA, point `catalogue:` at it. Contig names must be
unique and contain no spaces.

## 5. Write the sample sheet

`$RUN/samples.tsv`, tab-separated, one row per sequencing library:

```
sample	reads	read_type	timepoint	group	compartment
d01_sr	reads/d01_R1.fq.gz,reads/d01_R2.fq.gz	short_pe	1	A	INF
d01_ont	reads/d01.ont.fq.gz	ont	1	A	INF
d08_sr	reads/d08_R1.fq.gz,reads/d08_R2.fq.gz	short_pe	8	A	INF
d15_sr	reads/d15_R1.fq.gz,reads/d15_R2.fq.gz	short_pe	15	A	INF
```

- `sample`: unique ID per row.
- `reads`: one path, or two comma-separated paths for `short_pe`. Relative paths are relative to
  the run directory.
- `read_type`: `short_pe`, `short_se`, `ont` or `hifi`.
- `timepoint`: numbers, dates (`2024-03-01`) or text. Only the order matters.
- `group`: samples are compared over time within a group (a site, a reactor, a person).
- `compartment`: free text (e.g. `INF`, `AS`). With one compartment, use any constant.
- Optional `assembly` column: provenance only.

Rows with the same group, timepoint and compartment form one **observation**. By default their
reads are pooled (e.g. short + long reads of one sample), which lowers the detection limit. Set
`call.pool: sample` in `toy.yaml` to call each library on its own.

## 6. Edit `toy.yaml`

Check at least:

- `catalogue`, `samples`: paths (relative to the run directory).
- `threads`, `mmseqs_split_memory`: fit your machine.
- `assess.short_read_length`: the length of your short reads (strobealign builds its index for it).

`gtdb_db: ""` skips taxonomy and `get_hgt`, and in situ events are reported without the lineage
filter (same-species pairs are **not** removed). To include them, set `gtdb_db` to an mmseqs GTDB
database (`mmseqs databases GTDB gtdb tmp`, about 100 GB on disk), `call.use_taxonomy: true` and
`call.lineage_filter: discordant`. GTDB taxonomy needs hundreds of GB of RAM on a real catalogue.

## 7. Run

```bash
KLR=/path/to/kairos-lr
snakemake -s $KLR/Snakefile -d $RUN \
    --configfile $KLR/config/config.yaml $RUN/toy.yaml \
    --use-conda -c 8 -n          # dry run: lists the jobs
snakemake -s $KLR/Snakefile -d $RUN \
    --configfile $KLR/config/config.yaml $RUN/toy.yaml \
    --use-conda -c 8
```

`toy.yaml` overrides only the keys it sets; everything else comes from `config/config.yaml`.
To run one stage: add `detect`, `assess` or `call` at the end of the command.

On a SLURM cluster, add `--profile $KLR/profiles/slurm`, and set `slurm_partition` (and
`slurm_account` if your cluster needs one) in that profile first.

## 8. What to look at, in this order

| file | check |
|---|---|
| `results/detect/toy.features/summary.tsv` | how many region pairs (`events`); how many had their ends placed by alignment (`refined`) or not (`unrefined`); `window_capped` should be near 0 |
| `results/detect/toy.features/events.tsv` | one row per region pair: contigs, shared segment, breakpoints, `identity`, `shared_len` |
| `results/assess/<sample>/<sample>.breakpoint_counts.tsv` | junction reads (`span`, `bridge`) and `flank_depth` per breakpoint |
| `results/call/states.tsv` | per observation and segment: `present` / `partial` / `absent` / `undetermined`, with `n`, `lam` (expected reads), `contig_state` |
| `results/call/insitu_events.tsv` | in situ events: recipient, donor, `direction`, `tier`, `persistence` |
| `results/call/insitu_excluded.tsv` | events removed, with `reason` (`unrefined`, `lineage_same`, …) |

`docs/features.md` explains every file and column.

A good sanity check on toy data: pick a contig you know is in a sample at good depth. Its
segments should be `present` there, with `flank_depth` close to the contig's coverage in
`<sample>.coverage.tsv`.

## Troubleshooting

| symptom | cause / fix |
|---|---|
| `call.use_taxonomy needs gtdb_db` | you set `gtdb_db: ""` but not `call.use_taxonomy: false` and `call.lineage_filter: none` |
| mmseqs killed (out of memory) | lower `mmseqs_split_memory`; keep `cluster_method: easy-linclust` |
| `No minimap2 preset for read_type` | `read_type` must be `short_pe`, `short_se`, `ont` or `hifi` (or add a preset under `assess.long_read_presets`) |
| `short_pe samples need two comma-separated read files` | paired-end rows need `R1,R2` with no space after the comma |
| 0 events in `events.tsv` | no two catalogue contigs share ≥ 1 kb of ORFs at 99%. Expected for very small data sets; more assemblies, or `minlen` lower, gives more |
| everything `undetermined` | the reads are too shallow on those contigs to call absent; it is not a bug |
| no `insitu_events.tsv` | every sample needs a `timepoint` |
