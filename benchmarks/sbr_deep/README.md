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
RUNS_FILE=benchmarks/sbr_deep/runs.tsv sbatch --array=0-5%3 slurm/fetch_reads.sbatch   # 6 runs, ~295 Gb of bases
EXTRA_CONFIG=benchmarks/sbr_deep/config.yaml sbatch slurm/kairos_driver.sbatch assess call
python tools/call_funnel.py --call-dir results/call_deep --observed ML
```

Outputs go to `results/call_deep` (config `call_dir`), so stage 2's `results/call` stays.
No planted reads: every call is native. The 4 planted contigs remain in the catalogue so detect
is reused; ignore events touching `ev0001_*`.
