# Paired long-read influent / activated sludge

Aalborg West: **AAI9** (influent) and **AAAS11** (activated sludge), 24-hour composites, one
sampling, long reads. The in situ rule needs an
order, and there is no time series, so the compartments are the order: `call.order_by:
compartment`, influent before sludge.

## What an event here claims

The element is in the influent on one contig, and in the sludge joined to a different
organism, and is not in the influent joined to that organism. **A hypothesis about where an
element came from.** Not evidence that a transfer happened in the reactor: two communities
sampled once each cannot show that, and the sludge community integrates weeks of influent
while the influent sample represents a day of it.

## Reading the output

| column | why it matters here |
|---|---|
| `order_by` | `compartment`, so the row is a spatial claim, not a temporal one |
| `prev_lam`, `prev_p_miss` | how well powered the influent absence was. **The whole claim rests on this.** A tier A event with `prev_lam` below `call.min_reads` is an absence nobody could have detected |
| `tier` | A: the recipient's junction was confidently absent in the influent. B: it was partial there, so immigration or low abundance is as good an explanation |
| `recipient_host_taxon`, `_rank` | the host named as a group where the contig cannot be named (`ambiguous_host: resolve`) |
| `direction` | `directed`: the donor side was seen in the influent first |

## Runs

```bash
# forward: did anything arrive in the sludge's organisms
EXTRA_CONFIG=benchmarks/wwtp_lr/config.yaml \
  sbatch slurm/kairos_driver.sbatch detect assess call

# reverse control: the same rule the other way round, call only
EXTRA_CONFIG="benchmarks/wwtp_lr/config.yaml benchmarks/wwtp_lr/config_reverse.yaml" \
  sbatch slurm/kairos_driver.sbatch call

python tools/call_report.py --call-dir results/call_wwtp_lr \
    --compare results/call_wwtp_lr_reverse \
    --features results/detect/wwtp_lr.features
```

The reverse run should give far fewer events. Comparable numbers both ways means the signal is
detection-limit asymmetry rather than biology.

## Why long reads should do better than the SBR short reads did

Everything that defeated the SBR analysis was short-read specific. A 150 bp read inside a mobile
element has no unique anchor, so it ties at MAPQ 0 and is discarded: 86.5% of catalogue bases sit
on another contig, 76% of junction windows recur at a median of 13 loci, and the mphA receivers
sat at ~1x coverage with 48-100% of their windows unanchored. A long read spanning the element
into kilobases of host flank is self-anchoring -- the host is named by the same read that carries
the element, with no catalogue attribution step to fail.

## Reused from the earlier long-read run

`contig_taxonomy` points at that run's `assignRes2.tsv`, so the catalogue is not assigned against
GTDB again -- the expensive part of detect. Nothing else from that run is used: it is keyed on
contig names, so it survives everything else having changed, and the log reports what fraction of
this catalogue's contigs it covers. A low fraction means the table was built from a different
catalogue, and the lineage filter would be running on very little.

Region taxonomy is **not** reused. Region names come from the detect run that made them, so an
old table describes different regions; it is also only a few thousand sequences.

## Before running

```bash
sbatch slurm/wwtp_lr_catalogue.sbatch
```

That is a batch job, not a login-node one: the assemblies are large and filtering them is a
full pass over each. It concatenates the two myloasm assemblies into `results/catalogues/aalborg_w.fa` (contigs
below `MINLEN`, default 2000 bp, dropped) and the two `<sample>_assembly.assignRes2.tsv` into
`aalborg_w.contig_taxonomy.tsv`. `RESULT` (default `~/projects/kairos-lr/kairos-lr/result`) is
the directory holding one subdirectory per sample; set `FASTA_DIRS` if the assembly FASTA is not
beside its assignRes2 table (`%s` stands for the sample name). Contig names are already sample-prefixed
(`AAAS11_u7146749ctg`), so names stay unique and the earlier run's taxonomy joins straight on.
It refuses to finish if any name repeats.

`assignRes2.tsv` is native mmseqs assignRes -- nine columns, no header, contig first and
lineage last -- which is the layout the pipeline reads, so `tools/subset_taxonomy.py` recognises
the shape and passes it through unconverted (it logs `mmseqs assignRes: passed through`). It then
keeps only the rows whose contig is in this catalogue, so rows for contigs `MINLEN` dropped fall
out by themselves. Check the match rate it prints: a low one means the tables and the catalogue
are not from the same assemblies, and the lineage filter would be running on very little.
- Both samples share one `group`, so the two compartments are compared with each other.
Paths, already set: reads `/projects/MA/HGT/data/{AAI9,AAAS11}.fastq.gz`, assemblies
`/projects/MA/HGT/wastewater_myloasm/<sample>/results/`.

One thing the data already decides for us: AAAS11 is 108 GB of reads and AAI9 is 48 GB, so
the sludge is sequenced about twice as deeply as the influent. The claim rests entirely on
influent absence being real, and this asymmetry runs against it -- an organism rare in the
influent is likelier to be missed there for want of reads. `prev_lam` is the column that
shows whether a given absence was detectable, and the reverse control is what shows whether
the asymmetry is driving the result.
- `assess.long_read_presets.ont` is `lr:hq` here (R10.4 / Q20+); use `map-ont` for older
  chemistry.
