# Features, counts and calls: what each file means

All coordinates are 0-based, half-open (BED style). A breakpoint at position *p* lies between
bases *p*-1 and *p*. `<name>` is the catalogue name.

## From regions to segments

kairos-dd finds ORFs that two catalogue contigs share, and regions-v2 merges nearby shared ORFs
into **regions** (`kairos_region_metadata.tsv`). Each region has a `region_type`:

- `_internal_`: the region lies inside the contig.
- `_start_edge_` / `_end_edge_`: the region lies within `edge_padding` bp of a contig end.

`kairos_region_overlaps.tsv` lists the pairs of regions that share ORFs.

`build_features.py` aligns the two regions of each pair (minimap2 asm5, ±`features.window` bp).
The **shared segment** then ends where the two contigs actually stop matching, not at ORF
boundaries. This is the *refinement*:

1. Each minimap2 hit is split at any insertion or deletion longer than `features.max_indel`
   (200 bp). asm5 aligns straight through a large insertion in one copy (e.g. an IS:
   `2996M1500I2006M`); as one hit its identity falls below `min_identity` and the pair would be
   lost. Each piece's identity is counted from the sequences.
2. Pieces below `features.min_identity` (0.95) are dropped.
3. The rest are **chained**: same strand, moving forward on both contigs, at most
   `features.max_gap` (1000) bp apart on either contig, and the two gaps differing by at most
   `max_indel`. This bridges a divergent stretch or a small indel inside the shared segment, where
   minimap2 returns two hits. A bigger insertion in one copy is a real structural difference,
   so the segment ends there.
4. The chain that covers most of both regions is kept. Its ends are the segment ends.

If no piece passes, the pair keeps its ORF-based coordinates and is marked `refined = False`.
Those ends are usually inside the shared sequence, so the call stage leaves these events out
by default (`call.unrefined: exclude`).

A segment end that sits on the edge of the alignment window (and not at the contig end) is
**capped**: the contigs may keep matching beyond it. `capped_1/2` flag it; raise
`features.window` if `summary.tsv` shows many. On each contig, a segment ending more than `features.min_flank` bp from the contig
end gets a **breakpoint** there, where shared sequence meets the contig's own sequence:

```
contig:  [ own flank ][======= shared segment =======][ own flank ]
                      ^ BP (side L)                   ^ BP (side R)
```

An internal region has two breakpoints. A region that reaches a contig end has one breakpoint
(or none).

## `results/detect/<name>.derep/` (only with `derep.enabled`)

- `rep_seq.fasta`: the dereplicated catalogue (cluster representatives), staged as `<name>.fa`.
- `clusters.tsv`: representative, member: every input contig and the contig it became.

## `results/detect/<name>.features/`

### `events.tsv`: one row per region pair

Every distinct region pair in `kairos_region_overlaps.tsv` becomes an event, whatever its
taxonomy. `get_hgt` (criteria 1 and 2) reads the same region files but its output is not used
downstream: taxonomy comes back only in the in situ lineage filter. Join the two on
`region_idx_1/2` (the `.hgt/` tables have one row per shared ORF pair, so compare distinct region
pairs, not rows).

| column | meaning |
|---|---|
| `event_id` | `EV…` |
| `region_idx_1/2`, `contig_1/2` | the two regions and their contigs |
| `shared_start_i`, `shared_end_i` | the refined shared segment on contig *i* |
| `bp_left_i`, `bp_right_i` | breakpoint IDs on contig *i* (empty at a contig end) |
| `empty_site_i` | empty-site ID on contig *i* (only if it has both breakpoints) |
| `strand` | relative orientation of the two copies (+1 / -1; 0 if not refined) |
| `identity` | matches / alignment length of the shared segment |
| `shared_len` | segment length on contig 1 |
| `refined` | `False`: no alignment passed `min_identity`, so ORF coordinates were kept |
| `n_hits` | alignment pieces chained into the segment (0 if not refined) |
| `max_gap` | largest gap bridged between two pieces (bp; negative = they overlap) |
| `capped_1/2` | segment end(s) on contig *i* that sit on the alignment window edge: `L`, `R`, `LR` or empty |
| `region_type_1/2` | region type from regions-v2 |

### `breakpoints.tsv`: one row per breakpoint

`bp_id`, `contig`, `pos` and `side` (L: the segment starts at `pos`; R: the segment ends at
`pos`).

- `window_start` / `window_end`: the junction window, ±`junction_flank` bp around `pos`.
- `flank_bp`: how much own flank is left after the other regions are removed.

If several events place a breakpoint within `features.snap` bp of the same spot, they share it.

### `flanks.bed`: contig, start, end, bp_id

This is the contig's own sequence next to each breakpoint (`flank_len` bp, with every other
region on the contig removed, because reads there may come from elsewhere).

Read depth here is the depth of the **host genome** at the junction. It sets the detection
limit: λ = flank depth × (L − 2a)/L spanning reads are expected if every host cell carries
the segment.

### `empty_sites.tsv`: one row per segment with both breakpoints

| column | meaning |
|---|---|
| `es_id` | `ES…` |
| `contig`, `shared_start`, `shared_end` | the segment that was cut out |
| `left_start`, `right_end` | the flanks joined in the empty-site sequence |
| `junction_pos` | position of the left/right join in that sequence |

An empty site is the contig as it would look **without** the segment. It is built from the
carrier contig. It does not need an "empty" sister contig in the catalogue.

### `junctions.fa`: sequences for the second-pass remapping

`junctions.fa` holds two kinds of sequence:

- **`BP…`**: the junction window of each breakpoint, copied straight from the catalogue. It is
  `junction_flank` bp of own flank plus `junction_flank` bp of shared segment (the *carrier*
  junction).
- **`ES…`**: the empty-site sequence, made by joining the left flank
  `[left_start, shared_start)` to the right flank `[shared_end, right_end)`. This is the
  *non-carrier* junction, a sequence that is in no assembly.

It is used only by `count_features.py --junctions`, for short reads when
`assess.second_pass: true`, because strobealign soft-clips reads instead of writing split
(SA) alignments. The second pass works like this:

1. Collect reads near each segment end that are soft-clipped by at least `overhang` bp, or
   are unmapped with their mate nearby.
2. Realign those reads (mappy, `sr` preset) to all BP and ES sequences at once.
3. Count a read under `empty_remap` only if its best hit is that segment's ES sequence and the
   alignment crosses `junction_pos` by at least `overhang` bp on each side.

The BP windows are competitive decoys. A clipped read that really belongs to the carrier
junction lands on its BP window and is not counted as empty. Long reads don't need this file,
because minimap2 reports the deletion or split alignment directly (`empty_split`).

### `summary.tsv`: metric, value, note

How well the refinement worked: `events`, `refined`, `unrefined`, `chained` (more than one piece),
`window_capped`, the median identity and shared length, and the numbers of breakpoints and empty
sites. The same lines are in `build_features.log`. Check this first on a new catalogue: many
unrefined events mean the regions are not really shared at `min_identity`; many capped events
mean `features.window` is too small.

### `contigs.bed`: contig, start, end

This is each event contig's **own sequence**: the whole contig minus all of its regions and
shared segments. Depth and breadth over it show whether the host contig itself is in a
sample, as opposed to only its mobile segment.

### `junction_classes.tsv` and `junction_loci.tsv` (with `assess.junction_classes`, default on)

A junction read only says "this junction sequence is in the sample". If the same sequence
occurs in several catalogue contigs, the aligner puts each read on one copy at random or ties
it (MAPQ 0), so the breakpoint's own count loses reads and an `absent` call can be wrong. The
original kairos assess avoided this by clustering its 150 bp windows at 99% before salmon.
`junction_classes.py` does the same on the catalogue: the window of ±`assess.junction_class_half` bp
around every breakpoint is aligned back to the whole catalogue (mappy, secondary hits kept), and every full-length hit with identity ≥ `assess.junction_class_identity` (0.99)
is a **locus** carrying the same junction. Breakpoints that share a locus form one **junction
class**. The window is the reads' scale: ±75 bp (sr preset) for short reads, ±1000 bp (asm5 preset)
when every sample is long-read, since a long read is placed uniquely wherever copies differ within
its reach and a 150 bp window would join copies it never confuses. Loci need not be breakpoints: a contig can carry the junction where detect placed no
breakpoint.

`junction_classes.tsv`, one row per breakpoint:

| column | meaning |
|---|---|
| `junction_class` | class ID (JC…) |
| `status` | `unique` (one locus: nothing changes), `shared` (≥ 2 loci), `repeat` (own locus not found, or more than `assess.junction_class_max_loci` hits: the list is incomplete; treated as shared) |
| `n_loci`, `n_contigs`, `n_bps` | loci, contigs and breakpoints in the class |

`junction_loci.tsv`, one row per locus of every class with ≥ 2 loci: `junction_class`,
`contig`, `pos`, `strand`, `bp_ids` (breakpoints at that locus, if any). Assess counts reads
at these.

## `results/assess/<sample>/`

`<sample>.breakpoint_counts.tsv` has one row per breakpoint:

| column | meaning |
|---|---|
| `span` | reads aligned across `pos` with at least `overhang` bp on each side |
| `bridge` | read pairs with one mate in the own flank and the other in the segment (paired-end only) |
| `window_reads` | reads with ≥ `assess.window_min_aligned` (100) bp aligned inside ±`assess.window_half` (75) bp of `pos`: the original kairos assess window (75 bp of context + 75 bp of shared sequence), measured on the same catalogue alignments instead of a window-only salmon index. For short reads this forces ≥ 25 bp on each side, so it normally equals `span`. Readout only |
| `window_reads_tied` | reads that pass the same window rule but have MAPQ < `assess.junction_min_mapq` (MAPQ 0 by default): the aligner found an equally good placement elsewhere, typically a sister contig identical across the junction. Only primary alignments count, so each tied read sits on one of its equal copies at random and the total is split between them. These are the reads the original 99% window clustering would have credited to the cluster. Metadata only |
| `flank_depth` | mean depth over `flanks.bed`, at MAPQ ≥ `assess.min_mapq` |
| `mean_read_len`, `overhang` | used for λ |

`<sample>.junction_class_counts.tsv` (with junction classes) has one row per class with ≥ 2
loci: `span`, reads spanning the junction at any of its loci with ≥ `overhang` bp each side,
**MAPQ 0 included** (the copies are identical over the window, so a tie can only be between
them); `loci_with_reads`. This adds one small BAM lookup per locus and no extra pass over the reads.

`<sample>.empty_site_counts.tsv` has one row per empty site:

| column | meaning |
|---|---|
| `empty_split` | a deletion over the segment, or a split alignment that jumps across it |
| `empty_pairs` | read pairs whose insert is the segment length too long |
| `empty_remap` | reads counted in the second pass |
| `empty` | distinct templates with any of the above |

`<sample>.contig_counts.tsv` has one row per event contig, computed over `contigs.bed` at
MAPQ ≥ `assess.min_mapq`:

| column | meaning |
|---|---|
| `own_bp` | length of the contig's own sequence |
| `reads` | reads starting in it |
| `depth` | mean depth over it |
| `breadth` | fraction of its bases covered by at least one read |

Junction evidence uses `assess.junction_min_mapq` (default 1). Reads that lie partly in shared
sequence get modest MAPQ even when they are placed correctly.

## `results/call/`

An **observation** is one (group, timepoint, compartment). `call.pool` sets how its samples
are used:

- `observation` (default): the samples are pooled. Junction reads, empty-site reads, λ and
  contig depth are summed over them, and contig breadth combines as 1 − ∏(1 − bᵢ). This
  gives the lowest detection limit, and short + long reads of one sample give one call.
- `sample`: every sample is called on its own (one `states.tsv` row per sample × segment)
  and nothing is summed across libraries. `insitu.py` then gives each observation the
  strongest state among its samples (present > partial > absent > undetermined) and that
  sample's values. A cell is present if any one library shows the full region and contig,
  and absent if no library has *k* junction reads and at least one is deep enough to rule
  the segment out.

The `samples` column of `states.tsv` lists the samples behind each row.

### `segments.tsv`

A segment is one contig's copy of a shared region. Its row gives `segment_id`, `contig`,
breakpoints, empty site, `shared_start` / `shared_end`, `region_type`, and `events` (the
events it belongs to). If one segment takes part in several events, it appears once.

### `states.tsv`: one row per observation (or sample) × segment

| column | meaning |
|---|---|
| `n` | junction reads (spanning + bridging) summed over the segment's breakpoints |
| `n_left`, `n_right` | the same, per breakpoint (empty where there is no breakpoint) |
| `boundaries` | breakpoints with ≥ *k* (`call.min_reads`) junction reads |
| `n_breakpoints` | breakpoints the segment has (2 = internal) |
| `contig_state` | `present` if the pooled breadth of the contig's own sequence is ≥ `call.contig_min_breadth` and ≥ `call.contig_breadth_ratio` × (1 − e^−depth); else `not_detected` |
| `contig_depth`, `contig_breadth` | pooled values with `call.pool: observation`. Depths add; breadths combine as 1 − ∏(1 − bᵢ) |
| `lam`, `p_miss` | expected spanning reads if all hosts carry the segment, and P(N < *k* \| λ·f) |
| `empty` | empty-site templates |
| `carrier_frac_depth` | n_span / λ (empty for segments with a shared junction) |
| `n_span_own` | spanning reads at the segment's own breakpoints, as before junction classes |
| `n_span_class` | spanning reads over every locus of the segment's junction classes (ties included). At a shared junction this is what the junction is worth in the sample as a whole, spread over `junction_loci` copies |
| `junction_loci` | most loci any of the segment's breakpoints has (1 = all unique) |
| `carrier_frac_empty` | n / (n + empty) |
| `n_window` | `window_reads` summed over the segment's breakpoints (and pooled samples) |
| `n_window_tied` | `window_reads_tied` summed the same way (metadata) |
| `contig_window_prop` | fraction of the contig's breakpoint windows (over all its segments) with ≥ 1 read |
| `contig_window_pass` | `contig_window_prop` > `call.window_min_prop` (0.9): the original kairos assess detection rule (`get_props.py`) |

The last three reproduce kairos assess for comparison with the paper. They are not used to call
`state`. Two differences remain: windows sit on the mappy-refined breakpoints, not on the raw
asm5 alignment ends, and windows are not clustered at 99%, so reads tied between identical
junctions (MAPQ 0) are not counted. They are reported separately as `n_window_tied`. (The
junction classes do count them, in `n_span_class`, and with `call.shared_junction: pool` in
`n` / `n_span` too.)

What a shared junction's class count may do is `call.shared_junction`:

| mode | effect |
|---|---|
| `block_absent` (default) | the class count only keeps the segment out of `absent` (`n_span_class` ≥ *k* with `junction_loci` > 1 → `undetermined`). `n`, `n_left`/`n_right` and `n_span` stay the segment's own reads, so `partial` and `present` still name a host |
| `pool` | the class count replaces the breakpoint's own count, so it also drives `partial` and `present`. Those then say the junction is in the sample, not which host carries it (see `ambiguous_host`); on the SBR deep catalogue 76% of breakpoints are shared over a median of 13 loci, and presence rises about fourfold |
| `ignore` | `n_span_class` and `junction_loci` are reported, nothing else changes |

`state` takes one of four values:

| state | rule |
|---|---|
| `present` | the segment has ≥ `call.min_boundaries` breakpoints, **every** breakpoint has ≥ *k* junction reads, **and** `contig_state` is present |
| `partial` | ≥ *k* junction reads in total, but not present: one boundary only, a contig-end segment, or the host contig not detected |
| `absent` | n < *k* and P(N < *k* \| λ·f) ≤ α. Not given at a shared junction whose class has ≥ *k* reads (`call.shared_junction`): the segment's own count is then not evidence of absence |
| `undetermined` | anything else (too shallow), or no breakpoints |

### `insitu_events.tsv`

- `order_by` says what put one observation before another, and so what the event claims.
  - `timepoint` (default): the usual in situ question. The recipient's segment was not
    present earlier and is present now, so something changed during the interval.
  - `compartment`: there is no time series, and the compartments themselves are the order
    (`call.compartment_order`, else the `prior` ones then the rest). `timepoint` in the
    output then holds the compartment the event was called in, and `prev_timepoint` the one
    it was compared against. Written for a paired influent/sludge design: the element is in
    the influent on one contig and in the sludge joined to another organism, and not in the
    influent joined to that organism. **This is a hypothesis about where an element came
    from, not evidence that it moved during an interval** -- the two communities were
    sampled once each, so the sludge host may have carried it before the water arrived, or
    acquired it from something the sampling missed. `prior` and `observed` must be disjoint
    here, or nothing is ever new.
- `prev_lam` and `prev_p_miss` say how well powered the upstream comparison was: the expected
  spanning reads at the recipient's junction in the prior compartment, and the probability of
  having seen none if it were carried. Under `order_by: compartment` these carry the weight of
  the whole claim -- an influent sample too shallow to see a rare organism reports `absent` for
  want of reads, not for want of the element. A tier A event with `prev_lam` below `call.min_reads`
  is an absence nobody could have detected. Both are reported rather than filtered on, because
  what counts as enough depends on the design.
- A recipient or donor must be `present` at the timepoints that define the event.
- `partial` never counts as seen before: a segment that was `partial` earlier can still be
  called new later (it only lowers the tier to B).
- A `partial` donor never gives a direction.
- Events with `refined = False` go to `insitu_excluded.tsv` (reason `unrefined`) unless
  `call.unrefined: keep`. Every event reports `refined`, and `recipient_capped` /
  `donor_capped` (the segment's `capped` flag on that contig).
- With taxonomy, events are filtered on `lineage_relation`, the relation between the
  recipient and donor contigs' lineages:
  - `discordant`: both are named at some rank and the names differ there (`discordant_rank`).
  - `same`: identical at every rank down to species. **Never reported.**
  - `unresolved`: identical as far as both are named, but at least one stops before species
    (this includes unclassified contigs).

  `shared_rank` is the deepest rank at which both lineages agree.

`call.lineage_filter` sets which relations are kept:

- `discordant` (default) keeps only discordant events.
- `not_same` also keeps unresolved events.
- `none` keeps every event.

With junction classes, every event reports `recipient_junction_contigs` /
`donor_junction_contigs` (other contigs carrying a junction of that side's segment),
`*_junction_repeat` and, with taxonomy, `*_junction_discordant` (those of them whose lineage is
discordant with the side's own contig). Shared only within one lineage (redundant assemblies of
the same host) is never at issue.

`call.ambiguous_host` decides what happens to an event whose recipient junction is carried by a
discordant lineage or is a repeat, where the reads cannot place the transfer in one contig:

| mode | what it does |
|------|--------------|
| `resolve` (default) | name the taxon the candidate hosts agree on, and keep the event when that reaches `call.host_min_rank` (default `p`). Contigs that disagree about which one often agree about what organism; on the SBR deep catalogue 61% of shared junctions agree at phylum or deeper, and only 0.2% of classes have fewer than two classified candidates, so the agreement is between independent contigs rather than a contig with itself |
| `exclude` | move the event to `insitu_excluded.tsv` with reason `ambiguous_host` |
| `keep` | call it unchanged |

Under `resolve` every event also carries `recipient_host_candidates` (contigs carrying this
junction, its own included), `recipient_host_assigned` (how many of those are classified),
`recipient_host_rank` and `recipient_host_taxon` (the deepest agreed rank and its name, so an
event resolved at phylum is a weaker claim rather than a failed one), and
`recipient_host_relation` (that consensus against the donor's lineage: `discordant` is a
transfer between taxa even when neither contig can be named). A domain-only consensus never
counts as placed -- almost every contig is Bacteria -- which is why `host_min_rank` starts at
`p`. Resolution is conditional on the catalogue holding every carrier of the junction;
`tools/kmer_redundancy.py --sample` measures how far that holds, and `tools/host_consensus.py`
reports the rank distribution without running a call.

Removed events are written to `insitu_excluded.tsv`, with a `reason` column (`unrefined`,
`lineage_same`, `lineage_unresolved`, `ambiguous_host`, …).

Other columns:

- `recipient_reads_left` / `_right` and `recipient_contig_breadth` show the evidence behind
  the recipient call.
- `recipient_samples` lists the samples behind the recipient call (with `call.pool: sample`,
  the single sample whose state was used). `samples_present` is the number of `states.tsv` rows
  that call the recipient present at t: always 1 when pooled, and the number of libraries
  that show it on their own with `call.pool: sample`.
- `persistence` can be `yes`, `partial`, `no`, `undetermined` or `NA`.
With `call.lineage_filter: sequence` or `call.sequence_gate: true`, every event also carries how
much of its two contigs is shared sequence rather than just the region they were called on:

| column | meaning |
|---|---|
| `pair_region_bp` | the regions this contig pair shares, summed over all its events |
| `pair_events` | how many events that pair carries |
| `excess_ratio` | shared canonical k-mers over `pair_region_bp`; near 1 means the pair shares its regions and nothing else, 3 means three times that |

An event whose `excess_ratio` is above `call.max_excess` goes to `insitu_excluded.tsv` with
reason `shares_genome`: its two contigs are one organism assembled twice, which looks exactly
like a transfer to any rule that only asks whether two contigs share a region. The lineage
filter catches that case when both contigs are classified; this catches it when they are not,
which on the SBR deep catalogue is 61% of what the filter rejects. Empty when a contig is
missing from the catalogue -- no measurement, so no exclusion.

