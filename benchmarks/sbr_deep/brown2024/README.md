# Brown et al. 2024 potential HGTs

`potential_pairs.tsv`: the contig pairs of Supplementary Data 5-9 of Brown et al. 2024 (Nat Commun
15:5412, doi 10.1038/s41467-024-49742-8; CC BY 4.0), "predicted cross-phylum / class / order /
family / genus horizontal gene transfers", on the same catalogue as `benchmarks/sbr_spikein`.

| column | meaning |
|---|---|
| `contig1`, `contig2` | the pair, sorted |
| `discordant_level` | the highest rank at which the paper lists the pair as discordant (first file it appears in) |
| `orfs1`, `orfs2` | ORF numbers (prodigal `_N`) of the identical ORFs on each contig |
| `mphA` | 1 if an identical ORF is annotated macrolide 2'-phosphotransferase (mphA): the paper's main case, contig `146_TBBIJ6883B_HS` ORF 18 (23.8 kb), 27 pairs |
| `annotation` | the paper's annotations of the identical ORFs |

4,610 pairs on 3,579 contigs (all in the catalogue; 20 under 1 kb). The paper's 12,685 potential
and 1,608 in situ HGTs are not listed per pair in the supplement; Source Data Fig. 6C gives in
situ counts per phylum pair (within-phylum included), Fig. 7D the mphA contig's abundance.

Follow them through kairos-lr with `tools/compare_pairs.py`, and draw read recruitment at the
breakpoints of chosen events with `tools/breakpoint_view.py` (see the docstrings).

## Why the mphA recipients are never detected (`mpha_kmer_redundancy.tsv`)

`tools/kmer_redundancy.py` on the prebuilt catalogue (Zenodo 24932344), canonical 31-mers,
150 bp windows, for the 28 contigs of the mphA pairs:

    python tools/kmer_redundancy.py --catalogue SBRs_prebuilt_catalogue.fasta.gz \
        --contigs mpha_contigs.txt --out-contigs mpha_kmer_redundancy.tsv \
        --out-matrix mpha_kmer_containment.tsv

The predicted **donor** `146_TBBIJ6883B_HS` is unique: 9.4% of its 31-mers occur on another
catalogue contig (that 9.4% is the 2.2 kb shared element itself), the median 31-mer is on one
contig only, and 8.7% of its windows have no unique anchor. It is detected in every deep sample
(depth 80-115, breadth >= 0.99).

The predicted **recipients** (Myxococcota/Polyangia) are not: 83-99.6% of their 31-mers occur on
other contigs, each on a median of 13-124 of them, and 48-99.6% of their 150 bp windows contain
no unique 31-mer at all. A read from such a window cannot be placed on one contig rather than its
copies, so it is tied (MAPQ 0), dropped by the MAPQ filter in `count_features`, and the contig's
own depth and breadth stay near zero: `contig_state` is `not_detected` however abundant the
organism is. `875_PPQYX0519D_HS` (98.3% shared, median 60 contigs per 31-mer, 90.6% of windows
without an anchor) is the clearest case.

Donor and recipients come from the same samples, reads and run, so this is a controlled
comparison: non-detection here is mappability, not absence. Dereplication at the original kairos
settings (0.99, -c 0.6, --cov-mode 1) keeps all 28 apart, because they overlap each other
without being contained; k-mer containment between them reaches only 0.91.

The figure is `mpha_redundancy_figure.svg`, drawn by `tools/redundancy_figure.py`:

    python tools/redundancy_figure.py \
        --redundancy benchmarks/sbr_deep/brown2024/mpha_kmer_redundancy.tsv \
        --highlight 146_TBBIJ6883B_HS --highlight-label "predicted donor" \
        --label-others "predicted recipients" \
        --out benchmarks/sbr_deep/brown2024/mpha_redundancy_figure.svg

Panel B (depth with every read against depth at `assess.min_mapq`) appears once
`benchmarks/sbr_deep/mapq_depth.sh` has run; pass its output with `--depth`.

## Every carrier of the element, not only the reported pairs (`tools/element_carriers.py`)

`mpha_contigs.txt` is the 28 contigs of the published mphA pairs. The element itself -- the
2,194 bp the giver shares with them -- occurs far more widely:

    python tools/element_carriers.py --catalogue <catalogue> --anchor 146_TBBIJ6883B_HS \
        --partners benchmarks/sbr_deep/brown2024/mpha_contigs.txt --min-frac 0.25 \
        --out mpha_carriers.tsv

140 contigs hold at least a quarter of it, 117 at least half, 83 nearly all: 115 of them were
never in the pair list. Pair counts over a redundant catalogue count assembly copies choosing
each other, not transfers.

`mpha_carriers.tsv` adds, per carrier, `flank_bp` (sequence that is *not* the element) and the
unique-anchor profile from `tools/kmer_redundancy.py`. Both matter for naming a host:

- 15% of carriers have under 500 bp that is not the element, 60% under 2 kb, median 1,497 bp.
  17 are at least 80% element. A contig that is almost all element has no host side to read a
  host from, so a whole-contig taxonomy call on it describes the element.
- only 14 carriers combine 3 kb+ of host-side sequence with any useful unique anchor, and the
  giver `146_TBBIJ6883B_HS` is by far the clearest of them (8.7% of windows without an anchor,
  against 54% for the next best).

This is why most of these contigs classify only to domain: not because their hosts disagree,
but because the sequence being classified is mobile element rather than chromosome.
