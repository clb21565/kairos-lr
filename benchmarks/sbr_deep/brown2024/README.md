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
