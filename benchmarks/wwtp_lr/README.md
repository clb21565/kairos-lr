# Paired long-read influent / activated sludge

Two 24-hour composites from one plant, one sampling, long reads. The in situ rule needs an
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

## Before running

- Fill in `samples.tsv` (read paths, `read_type` `ont` or `hifi`) and `catalogue` in `config.yaml`.
- Both samples share one `group`, so the two compartments are compared with each other.
- Sequence the influent as deeply as the budget allows relative to the sludge. The claim rests
  entirely on influent absence being real, so that is where the power has to be.
- `assess.long_read_presets.ont` is `lr:hq` here (R10.4 / Q20+); use `map-ont` for older
  chemistry.
