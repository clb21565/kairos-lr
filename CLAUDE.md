# kairos-lr

Snakemake pipeline: detect HGT regions in a contig catalogue, count reads at their junctions in
each sample (assess), and call in situ HGT events over time (call).

Start with `docs/handoff.md`: design, current state, open issues, conventions. Then `README.md`
and `docs/features.md` (every output file and column).

- Work on branch `e2e`.
- Tests after any change: `python -m pytest tests/` and `python .tests/run_sim.py` (needs
  snakemake, pandas, pysam, mappy, prodigal, mmseqs2, strobealign, minimap2, samtools, wgsim,
  seqkit on PATH; or add `--use-conda`). For `scripts/insitu.py` also `python .tests/run_spikein.py`.
- Toy run on real data without GTDB: `docs/quickstart.md` with `config/toy.yaml`.
- Heavy runs (GTDB taxonomy, full catalogues) belong on SLURM (`profiles/slurm`, `slurm/`),
  not on a laptop or small VM.
- New config keys: `config/config.yaml` + `workflow/schemas/config.schema.yaml` + README table.
  New output columns: `docs/features.md`.
- `.gitignore` ignores `*sh` and `*txt`; `git add -f` new shell scripts.
