#!/usr/bin/env python3
"""
A small slice of a finished kairos run, for trials that take minutes instead of a 16 h count.

The slice keeps a chosen set of breakpoints with everything their calls depend on, and the
alignments exactly as the full run made them: the BAMs are cut, not remapped, so every read,
every MAPQ 0 tie and every secondary at the kept loci is the full run's. Counting, calling and
the tie audit then run on the slice as on the full run.

  make     choose breakpoints, close the set, cut the features, catalogue and BAMs
  count    count_features.py on each sample of the slice, with the run's config
  call     detect_state.py and insitu.py on the slice's counts, with the run's config
  verify   compare the slice's counts with the full run's, row by row: the slice is only
           trusted if they agree
  verify-calls  compare the slice's states and in situ events with the full run's, for the
           slice's events (segments matched by contig and breakpoints: their IDs are renumbered)

Choosing and closing the set. Seed breakpoints come from --bps (files with a bp_id column, such
as a tie audit's AAI9.breakpoints.tsv, or one ID per line), from --events (files with an
event_id column, such as the full run's insitu_events.tsv: all their breakpoints) and/or a random
sample of unique and shared breakpoints (--random-unique, --random-shared). The set is closed so calls stay whole:
every event with a seed breakpoint is kept with all its breakpoints and empty sites (the call
works per segment), and every locus of those breakpoints' junction classes is kept (class span is
counted over all of a class's loci).

What is cut. Features: breakpoints, flanks, empty sites, contigs.bed rows of kept event contigs,
events, junction classes and loci, junctions.fa entries. BAMs: whole event contigs (contig
coverage needs the whole contig) and +-pad bp around every other locus, all records overlapping
them (samtools view -M -L, through pysam). Catalogue: the kept contigs, whole, if the full run's
catalogue FASTA is found.

Calls. Counts are per breakpoint, so a slice's counts are the full run's. Two state columns are
not per segment: contig_window_prop / contig_window_pass (over every breakpoint on the contig) and
a segment's shared_start / shared_end (over every event sharing it). The slice keeps only some of
those, so verify-calls lists them apart; insitu reads them only with seen: window or the sequence
gate, and verify-calls fails when the config uses either.

What it cannot do. The alignment is fixed: aligner settings (-N, presets) need a remap, and a
remap to the slice's catalogue would change the ties. Classes are complete at the full run's
window and any larger one (a larger window only splits classes), not at a smaller one.

mean_read_len. count_features.py takes it from the first 100,000 reads it meets, which differ in
a slice, and it sets lambda. make records each sample's full-run value (when its counts exist)
and count writes it back into the slice's breakpoint counts, so lambda is the full run's.

Usage, from the full run directory:
  python tools/slice_run.py make --catalogue-name aalborg_w --samples benchmarks/wwtp_lr/samples.tsv \\
      --bps results/tie_audit/AAI9.breakpoints.tsv --random-unique 5000 --out slices/tie
  python tools/slice_run.py count  --slice slices/tie --configfile benchmarks/wwtp_lr/config.yaml
  python tools/slice_run.py verify --slice slices/tie
  python tools/slice_run.py call   --slice slices/tie --configfile benchmarks/wwtp_lr/config.yaml
  python tools/tie_audit.py --bam slices/tie/results/assess/AAI9/AAI9.bam \\
      --catalogue slices/tie/results/detect/aalborg_w.fa --features slices/tie/results/detect/aalborg_w.features \\
      --breakpoints slices/tie/seed_breakpoints.tsv --n-bps 0 --out-prefix slices/tie/tie_audit/AAI9
  (the seeds alone: with a tie audit's breakpoints as seeds, its summary must come back unchanged)
"""

import argparse
import json
import math
import os
import subprocess
import sys

import pandas as pd
import pysam

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SHORT_TYPES = {"short_pe", "short_se"}
BP_COLS = ["bp_left_1", "bp_right_1", "bp_left_2", "bp_right_2"]
ES_COLS = ["empty_site_1", "empty_site_2"]


# ---------------------------------------------------------------- choosing the set

def read_ids(path, col="bp_id"):
    """IDs from a table with a `col` column, or from a file with one ID per line."""
    with open(path) as f:
        lines = [l.rstrip("\n").split("\t") for l in f if l.strip()]
    if not lines:
        return set()
    if col in lines[0]:
        i = lines[0].index(col)
        return {r[i] for r in lines[1:] if len(r) > i and r[i]}
    return {r[0] for r in lines}


def choose(classes, seeds, n_unique, n_shared, seed):
    """Seed breakpoints: the given ones plus random unique / shared (shared includes repeat)."""
    chosen = set(seeds)
    st = classes.set_index("bp_id")["status"]
    for status, n in (("unique", n_unique), ("shared", n_shared)):
        if not n:
            continue
        pool = st.index[(st == "unique") if status == "unique" else (st != "unique")]
        pool = pool[~pool.isin(chosen)]
        chosen |= set(pd.Series(pool).sample(n=min(n, len(pool)), random_state=seed))
    return chosen


def close(seeds, events, classes, loci):
    """Events with a seed breakpoint, all their breakpoints and empty sites, and every locus of
    those breakpoints' classes. Returns (events, bp_ids, es_ids, class_ids, loci)."""
    seeds = set(seeds)
    ev = events[events[BP_COLS].isin(seeds).any(axis=1)]
    bps = set(ev[BP_COLS].stack().dropna()) - {""}
    bps |= seeds & set(classes["bp_id"])           # a seed in no event (none expected) is kept too
    es = set(ev[ES_COLS].stack().dropna()) - {""}
    cls = set(classes.loc[classes["bp_id"].isin(bps), "junction_class"])
    lo = loci[loci["junction_class"].isin(cls)]
    return ev, bps, es, cls, lo


# ---------------------------------------------------------------- make

def read_table(path, **kw):
    return pd.read_csv(path, sep="\t", dtype={"bp_id": str, "junction_class": str, "es_id": str}, **kw)


def filter_fasta(src, dst, keep):
    n, write = 0, False
    with open(src) as f, open(dst, "w") as out:
        for line in f:
            if line.startswith(">"):
                write = line[1:].split()[0] in keep
                n += write
            if write:
                out.write(line)
    return n


def merge(regions):
    out = []
    for c, s, e in sorted(regions):
        if out and out[-1][0] == c and s <= out[-1][2]:
            out[-1][2] = max(out[-1][2], e)
        else:
            out.append([c, s, e])
    return out


def full_mean_read_len(run, sample):
    p = os.path.join(run, "results", "assess", sample, f"{sample}.breakpoint_counts.tsv")
    if not os.path.exists(p):
        return None
    v = pd.read_csv(p, sep="\t", usecols=["mean_read_len"], nrows=1)["mean_read_len"]
    return float(v.iloc[0]) if len(v) and not math.isnan(v.iloc[0]) else None


def cmd_make(a):
    run = os.path.abspath(a.run_dir)
    feat = os.path.join(run, "results", "detect", f"{a.catalogue_name}.features")
    out_feat = os.path.join(a.out, "results", "detect", f"{a.catalogue_name}.features")
    os.makedirs(out_feat, exist_ok=True)

    classes = read_table(os.path.join(feat, "junction_classes.tsv"))
    events = pd.read_csv(os.path.join(feat, "events.tsv"), sep="\t", dtype=str, keep_default_na=False)
    seeds = set()
    for p in a.bps:
        seeds |= read_ids(p)
    seed_events = set()
    for p in a.events:
        seed_events |= read_ids(p, "event_id")
    if seed_events:
        hit = events[events["event_id"].isin(seed_events)]
        if len(hit) < len(seed_events):
            print(f"{len(seed_events) - len(hit)} seed events are not in events.tsv; dropped", file=sys.stderr)
        seeds |= set(hit[BP_COLS].stack()) - {""}
    unknown = seeds - set(classes["bp_id"])
    if unknown:
        print(f"{len(unknown)} seed breakpoints are not in junction_classes.tsv; dropped", file=sys.stderr)
        seeds -= unknown
    seeds = choose(classes, seeds, a.random_unique, a.random_shared, a.seed)

    # loci: read in chunks, keep only classes that can matter (the seeds' and their events')
    ev0 = events[events[BP_COLS].isin(seeds).any(axis=1)]
    bps0 = (set(ev0[BP_COLS].stack()) - {""}) | seeds
    want = set(classes.loc[classes["bp_id"].isin(bps0), "junction_class"])
    parts = [c[c["junction_class"].isin(want)] for c in
             pd.read_csv(os.path.join(feat, "junction_loci.tsv"), sep="\t",
                         dtype={"junction_class": str, "bp_ids": str}, chunksize=1_000_000)]
    loci = pd.concat(parts) if parts else pd.DataFrame(columns=["junction_class", "contig", "pos", "strand", "bp_ids"])

    ev, bps, es, cls, lo = close(seeds, events, classes, loci)

    bpt = read_table(os.path.join(feat, "breakpoints.tsv"))
    bpt = bpt[bpt["bp_id"].isin(bps)]
    # the seeds alone, for a tie audit of exactly them (tie_audit.py --breakpoints ... --n-bps 0)
    bpt[bpt["bp_id"].isin(seeds)].to_csv(os.path.join(a.out, "seed_breakpoints.tsv"), sep="\t", index=False)
    bpt.to_csv(os.path.join(out_feat, "breakpoints.tsv"), sep="\t", index=False)
    classes[classes["bp_id"].isin(bps)].to_csv(os.path.join(out_feat, "junction_classes.tsv"), sep="\t", index=False)
    lo.to_csv(os.path.join(out_feat, "junction_loci.tsv"), sep="\t", index=False)
    ev.to_csv(os.path.join(out_feat, "events.tsv"), sep="\t", index=False)
    est = read_table(os.path.join(feat, "empty_sites.tsv"))
    est[est["es_id"].isin(es)].to_csv(os.path.join(out_feat, "empty_sites.tsv"), sep="\t", index=False)
    fl = pd.read_csv(os.path.join(feat, "flanks.bed"), sep="\t", header=None, dtype={3: str})
    fl[fl[3].isin(bps)].to_csv(os.path.join(out_feat, "flanks.bed"), sep="\t", index=False, header=False)
    ev_contigs = set(ev["contig_1"]) | set(ev["contig_2"]) | set(bpt["contig"])
    cb = pd.read_csv(os.path.join(feat, "contigs.bed"), sep="\t", header=None)
    cb[cb[0].isin(ev_contigs)].to_csv(os.path.join(out_feat, "contigs.bed"), sep="\t", index=False, header=False)
    if os.path.exists(os.path.join(feat, "junctions.fa")):
        filter_fasta(os.path.join(feat, "junctions.fa"), os.path.join(out_feat, "junctions.fa"), bps | es)

    # samples
    sheet = pd.read_csv(a.samples, sep="\t", dtype=str)
    if a.sample:
        sheet = sheet[sheet["sample"].isin(a.sample)]
    sheet.to_csv(os.path.join(a.out, "samples.tsv"), sep="\t", index=False)

    # regions: whole event contigs, +-pad around other loci
    bams = {s: os.path.join(run, "results", "assess", s, f"{s}.bam") for s in sheet["sample"]}
    present = {s: p for s, p in bams.items() if os.path.exists(p)}
    if not present:
        sys.exit("no sample BAM found under results/assess")
    with pysam.AlignmentFile(next(iter(present.values()))) as b:
        clen = dict(zip(b.references, b.lengths))
    regions = [(c, 0, clen[c]) for c in ev_contigs]
    loci_contigs = set(lo["contig"]) - ev_contigs
    regions += [(c, max(0, int(p) - a.pad), min(clen[c], int(p) + a.pad))
                for c, p in zip(lo["contig"], lo["pos"]) if c in loci_contigs]
    regions = merge(regions)
    bed = os.path.join(a.out, "regions.bed")
    with open(bed, "w") as f:
        for c, s, e in regions:
            f.write(f"{c}\t{s}\t{e}\n")

    for s, p in present.items():
        d = os.path.join(a.out, "results", "assess", s)
        os.makedirs(d, exist_ok=True)
        o = os.path.join(d, f"{s}.bam")
        pysam.view("-b", "-M", "-L", bed, "-@", str(a.threads), "-o", o, p, catch_stdout=False)
        pysam.index(o)
        print(f"{s}: sliced to {os.path.getsize(o) / 1e6:.1f} MB", file=sys.stderr)

    cat = a.catalogue or os.path.join(run, "results", "detect", f"{a.catalogue_name}.fa")
    n_cat = 0
    if os.path.exists(cat):
        dst = os.path.join(a.out, "results", "detect", f"{a.catalogue_name}.fa")
        n_cat = filter_fasta(cat, dst, ev_contigs | set(lo["contig"]))
        pysam.faidx(dst)

    manifest = {
        "run_dir": run, "catalogue_name": a.catalogue_name,
        "samples": list(sheet["sample"]), "bams_sliced": list(present),
        "mean_read_len_full": {s: full_mean_read_len(run, s) for s in sheet["sample"]},
        "seed_events": len(seed_events), "seeds": len(seeds), "breakpoints": len(bps), "events": len(ev), "empty_sites": len(es),
        "classes": len(cls), "loci": len(lo), "event_contigs": len(ev_contigs),
        "contigs_in_catalogue": n_cat, "regions": len(regions),
        "region_bp": int(sum(e - s for _, s, e in regions)), "pad": a.pad,
        "args": {k: v for k, v in vars(a).items() if k != "func"},
    }
    with open(os.path.join(a.out, "slice.json"), "w") as f:
        json.dump(manifest, f, indent=1)
    print(json.dumps({k: v for k, v in manifest.items() if k != "args"}, indent=1), file=sys.stderr)


# ---------------------------------------------------------------- count / call

def deep_merge(base, over):
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(base.get(k), dict):
            deep_merge(base[k], v)
        else:
            base[k] = v
    return base


def load_config(files):
    import yaml
    cfg = {}
    for p in [os.path.join(REPO, "config", "config.yaml")] + list(files):
        with open(p) as f:
            deep_merge(cfg, yaml.safe_load(f))
    return cfg


def manifest(sl):
    with open(os.path.join(sl, "slice.json")) as f:
        return json.load(f)


def cmd_count(a):
    m = manifest(a.slice)
    cfg = load_config(a.configfile)
    A = cfg["assess"]
    feat = os.path.join(a.slice, "results", "detect", f"{m['catalogue_name']}.features")
    sheet = pd.read_csv(os.path.join(a.slice, "samples.tsv"), sep="\t", dtype=str).set_index("sample")
    for s in a.sample or m["bams_sliced"]:
        rt = sheet.loc[s, "read_type"]
        d = os.path.join(a.slice, "results", "assess", s)
        cmd = [a.python, os.path.join(REPO, "scripts", "count_features.py"),
               "--bam", os.path.join(d, f"{s}.bam"), "--sample", s, "--read-type", rt,
               "--threads", str(a.threads),
               "--breakpoints", os.path.join(feat, "breakpoints.tsv"),
               "--flanks", os.path.join(feat, "flanks.bed"),
               "--empty-sites", os.path.join(feat, "empty_sites.tsv"),
               "--contigs", os.path.join(feat, "contigs.bed"),
               "--overhang", str(A["overhang"]["short" if rt in SHORT_TYPES else "long"]),
               "--min-mapq", str(A["min_mapq"]), "--junction-min-mapq", str(A["junction_min_mapq"]),
               "--max-insert", str(A["max_insert"]), "--empty-tolerance", str(A["empty_tolerance"]),
               "--window-half", str(A.get("window_half", 75)),
               "--window-min-aligned", str(A.get("window_min_aligned", 100)),
               "--out-breakpoints", os.path.join(d, f"{s}.breakpoint_counts.tsv"),
               "--out-empty-sites", os.path.join(d, f"{s}.empty_site_counts.tsv"),
               "--out-contigs", os.path.join(d, f"{s}.contig_counts.tsv")]
        if A.get("second_pass"):
            cmd += ["--junctions", os.path.join(feat, "junctions.fa")]
        if A.get("junction_classes", True):
            cmd += ["--junction-loci", os.path.join(feat, "junction_loci.tsv"),
                    "--out-classes", os.path.join(d, f"{s}.junction_class_counts.tsv")]
        subprocess.run(cmd, check=True)
        full = full_mean_read_len(m["run_dir"], s)         # looked up now: the full count may have finished
        if full is not None:
            p = os.path.join(d, f"{s}.breakpoint_counts.tsv")
            b = pd.read_csv(p, sep="\t", dtype={"bp_id": str})
            print(f"{s}: mean_read_len {b['mean_read_len'].iloc[0] if len(b) else 'NA'} in the slice, "
                  f"{full} in the full run: the full run's is used", file=sys.stderr)
            b["mean_read_len"] = full
            b.to_csv(p, sep="\t", index=False, float_format="%.3f")
        else:
            print(f"{s}: no full-run counts, the slice's own mean_read_len stays (lambda may differ)",
                  file=sys.stderr)


def cmd_call(a):
    m = manifest(a.slice)
    cfg = load_config(a.configfile)
    C = cfg["call"]
    feat = os.path.join(a.slice, "results", "detect", f"{m['catalogue_name']}.features")
    out = os.path.join(a.slice, "results", "call")
    os.makedirs(out, exist_ok=True)
    samples = os.path.join(a.slice, "samples.tsv")
    sheet = pd.read_csv(samples, sep="\t", dtype=str)
    counted = [s for s in sheet["sample"] if os.path.exists(
        os.path.join(a.slice, "results", "assess", s, f"{s}.breakpoint_counts.tsv"))]
    if len(counted) < len(sheet):
        samples = os.path.join(out, "samples_counted.tsv")
        sheet[sheet["sample"].isin(counted)].to_csv(samples, sep="\t", index=False)
        print(f"calling on the counted samples only: {', '.join(counted)}", file=sys.stderr)
    cmd = [a.python, os.path.join(REPO, "scripts", "detect_state.py"),
           "--samples", samples, "--events", os.path.join(feat, "events.tsv"),
           "--counts-dir", os.path.join(a.slice, "results", "assess"),
           "--min-reads", str(C["min_reads"]), "--alpha", str(C["alpha"]),
           "--absent-fraction", str(C["absent_fraction"]), "--min-boundaries", str(C["min_boundaries"]),
           "--contig-min-breadth", str(C["contig_min_breadth"]),
           "--contig-breadth-ratio", str(C["contig_breadth_ratio"]),
           "--window-min-prop", str(C.get("window_min_prop", 0.9)), "--pool", C.get("pool", "observation"),
           "--shared-junction", C.get("shared_junction", "block_absent"),
           "--out-segments", os.path.join(out, "segments.tsv"),
           "--out-states", os.path.join(out, "states.tsv"),
           "--out-event-segments", os.path.join(out, "event_segments.tsv")]
    if cfg["assess"].get("junction_classes", True):
        cmd += ["--junction-classes", os.path.join(feat, "junction_classes.tsv")]
    subprocess.run(cmd, check=True)
    if not a.no_insitu:
        subprocess.run(insitu_cmd(a.python, m, cfg, a.slice, feat, out), check=True)


def insitu_cmd(python, m, cfg, sl, feat, out):
    """insitu.py as workflow/rules/call.smk runs it. Taxonomy is the full run's (contig lineages do
    not depend on the slice); the catalogue, for the sequence gate, is the slice's (whole contigs)."""
    C = cfg["call"]
    cmd = [python, os.path.join(REPO, "scripts", "insitu.py"),
           "--states", os.path.join(out, "states.tsv"), "--segments", os.path.join(out, "segments.tsv"),
           "--event-segments", os.path.join(out, "event_segments.tsv"),
           "--order-by", C.get("order_by", "timepoint"),
           "--observed", ",".join(C.get("observed_compartments") or []),
           "--prior", ",".join(C.get("prior_compartments") or []),
           "--lineage-filter", C["lineage_filter"], "--unrefined", C.get("unrefined", "exclude"),
           "--seen", C.get("seen", "present"),
           "--out", os.path.join(out, "insitu_events.tsv"), "--excluded", os.path.join(out, "insitu_excluded.tsv")]
    if C.get("compartment_order"):
        cmd += ["--compartment-order", ",".join(C["compartment_order"])]
    if C.get("use_taxonomy"):
        tax = os.path.join(m["run_dir"], "results", "detect", f"{m['catalogue_name']}.assignRes2.tsv")
        if not os.path.exists(tax):
            sys.exit(f"call.use_taxonomy is set but {tax} is not there")
        cmd += ["--contig-taxonomy", tax]
    if C.get("sequence_gate") or C["lineage_filter"] == "sequence":
        cmd += ["--catalogue", os.path.join(sl, "results", "detect", f"{m['catalogue_name']}.fa"),
                "--max-excess", str(C.get("max_excess", 2.0)), "--overlap-k", str(C.get("overlap_k", 31))]
    if cfg["assess"].get("junction_classes", True):
        cmd += ["--junction-classes", os.path.join(feat, "junction_classes.tsv"),
                "--junction-loci", os.path.join(feat, "junction_loci.tsv"),
                "--ambiguous-host", C.get("ambiguous_host", "resolve"),
                "--host-min-rank", C.get("host_min_rank", "p")]
    return cmd


# ---------------------------------------------------------------- verify

KEYS = {"breakpoint": "bp_id", "empty_site": "es_id", "contig": "contig", "junction_class": "junction_class"}


def compare(full, sl, key, tol):
    """Rows of the slice against the same rows of the full run: (n compared, n missing, diff rows)."""
    f = full.set_index(key)
    s = sl.set_index(key)
    missing = s.index.difference(f.index)
    s = s.loc[s.index.intersection(f.index)]
    f = f.loc[s.index, [c for c in s.columns if c in f.columns]]
    bad = pd.Series(False, index=s.index)
    for c in f.columns:
        a, b = f[c], s[c]
        if pd.api.types.is_numeric_dtype(a) and pd.api.types.is_numeric_dtype(b):
            d = ~(((a - b).abs() <= tol) | (a.isna() & b.isna()))
        else:
            d = a.astype(str) != b.astype(str)
        bad |= d
    diff = pd.concat([f[bad].add_suffix("_full"), s[bad].add_suffix("_slice")], axis=1)
    return len(s), len(missing), diff


def cmd_verify(a):
    m = manifest(a.slice)
    run = a.run_dir or m["run_dir"]
    ok = True
    for s in a.sample or m["bams_sliced"]:
        for kind, key in KEYS.items():
            name = f"{s}.{kind}_counts.tsv"
            pf = os.path.join(run, "results", "assess", s, name)
            ps = os.path.join(a.slice, "results", "assess", s, name)
            if not os.path.exists(ps):
                continue
            if not os.path.exists(pf):
                print(f"{s} {kind}: no full-run file, not verified")
                continue
            sl = pd.read_csv(ps, sep="\t", dtype={key: str})
            want = set(sl[key])
            parts = [c[c[key].isin(want)] for c in pd.read_csv(pf, sep="\t", dtype={key: str}, chunksize=1_000_000)]
            full = pd.concat(parts)
            n, miss, diff = compare(full, sl, key, a.tol)
            state = "identical" if not len(diff) and not miss else "DIFFERS"
            ok &= state == "identical"
            print(f"{s} {kind}: {n} rows compared, {miss} not in the full run, {len(diff)} differ: {state}")
            if len(diff):
                print(diff.head(a.show).to_string())
    if not ok:
        sys.exit(1)


# state columns that are not per segment (see the module docstring), and the segment columns that
# depend on which events share a segment
STATE_CONTEXT = ["contig_window_prop", "contig_window_pass"]
SEG_KEY = ["contig", "bp_left", "bp_right", "empty_site"]


def seg_keys(path):
    """segment_id -> 'contig|bp_left|bp_right|empty_site', the identity that survives renumbering."""
    seg = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    return dict(zip(seg["segment_id"], seg[SEG_KEY].agg("|".join, axis=1)))


def read_rows(path, col, want, chunk=1_000_000):
    """Rows of a (possibly huge) TSV whose `col` is in `want`, all as text."""
    parts = [c[c[col].isin(want)] for c in
             pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, chunksize=chunk)]
    return pd.concat(parts, ignore_index=True) if parts else pd.read_csv(path, sep="\t", dtype=str, nrows=0)


def rekey(df, cols, keys):
    df = df.copy()
    for c in cols:
        if c in df.columns:
            df[c] = df[c].map(lambda x: keys.get(x, x))
    return df


def row_diff(full, sl, drop=()):
    """Rows as text multisets: (n full, n slice, only in full, only in slice), ignoring `drop`."""
    cols = [c for c in sl.columns if c in full.columns and c not in drop]
    f = full[cols].astype(str).apply(tuple, axis=1).value_counts()
    s = sl[cols].astype(str).apply(tuple, axis=1).value_counts()
    only_f = (f - s.reindex(f.index, fill_value=0)).clip(lower=0)
    only_s = (s - f.reindex(s.index, fill_value=0)).clip(lower=0)
    return len(full), len(sl), only_f[only_f > 0], only_s[only_s > 0], cols


def cmd_verify_calls(a):
    m = manifest(a.slice)
    run = a.run_dir or m["run_dir"]
    fd, sd = os.path.join(run, "results", "call"), os.path.join(a.slice, "results", "call")
    if a.configfile:
        C = load_config(a.configfile)["call"]
        if C.get("seen", "present") == "window" or C.get("sequence_gate") or C.get("lineage_filter") == "sequence":
            sys.exit("seen: window or the sequence gate read columns a slice cannot reproduce "
                     "(contig_window_pass, shared_start/end): its calls cannot be verified")
    else:
        print("no --configfile: not checking that the config leaves out seen: window and the sequence gate")
    ok = True

    skeys, fkeys = seg_keys(os.path.join(sd, "segments.tsv")), seg_keys(os.path.join(fd, "segments.tsv"))
    missing = set(skeys.values()) - set(fkeys.values())
    print(f"segments: {len(skeys)} in the slice, {len(missing)} not in the full run")
    ok &= not missing
    want_f = {i for i, k in fkeys.items() if k in set(skeys.values())}

    # states: matched by observation + segment
    sl = rekey(pd.read_csv(os.path.join(sd, "states.tsv"), sep="\t", dtype=str, keep_default_na=False),
               ["segment_id"], skeys)
    full = rekey(read_rows(os.path.join(fd, "states.tsv"), "segment_id", want_f), ["segment_id"], fkeys)
    core = row_diff(full, sl, STATE_CONTEXT)
    ok &= report("states", core, a.show)
    ctx = [c for c in STATE_CONTEXT if c in sl.columns]
    if ctx:
        n_ctx = int(row_diff(full, sl)[2].sum() - core[2].sum())
        print(f"states, {', '.join(ctx)} (over the whole contig, not read by these calls): "
              f"{n_ctx} rows differ there only, expected")

    events = set(pd.read_csv(os.path.join(sd, "event_segments.tsv"), sep="\t", dtype=str)["event_id"])
    for name, segcols in (("event_segments", ["segment_1", "segment_2"]),
                          ("insitu_events", ["recipient_segment", "donor_segment"]),
                          ("insitu_excluded", ["recipient_segment", "donor_segment"])):
        ps, pf = os.path.join(sd, f"{name}.tsv"), os.path.join(fd, f"{name}.tsv")
        if not (os.path.exists(ps) and os.path.exists(pf)):
            print(f"{name}: {'slice' if not os.path.exists(ps) else 'full run'} file missing, not verified")
            ok &= name == "insitu_excluded" or not os.path.exists(pf)
            continue
        s = rekey(pd.read_csv(ps, sep="\t", dtype=str, keep_default_na=False), segcols, skeys)
        f = rekey(read_rows(pf, "event_id", events), segcols, fkeys)
        ok &= report(name, row_diff(f, s), a.show)
    if not ok:
        sys.exit(1)


def report(name, res, show):
    nf, ns, only_f, only_s, cols = res
    same = not len(only_f) and not len(only_s)
    print(f"{name}: {ns} rows in the slice, {nf} in the full run for its events; "
          f"{int(only_f.sum())} only in the full run, {int(only_s.sum())} only in the slice: "
          f"{'identical' if same else 'DIFFERS'}")
    for lab, d in (("full", only_f), ("slice", only_s)):
        for row in list(d.index)[:show]:
            print(f"  {lab}: " + "  ".join(f"{c}={v}" for c, v in zip(cols, row) if v != ""))
    return same


# ---------------------------------------------------------------- main

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    m = sub.add_parser("make", help="choose, close and cut")
    m.add_argument("--run-dir", default=".", help="the full run directory")
    m.add_argument("--catalogue-name", required=True)
    m.add_argument("--catalogue", default="", help="catalogue FASTA (default results/detect/<name>.fa)")
    m.add_argument("--samples", required=True, help="the run's sample sheet")
    m.add_argument("--sample", action="append", help="only these samples (repeat)")
    m.add_argument("--bps", action="append", default=[], help="seed breakpoints: bp_id table or ID list (repeat)")
    m.add_argument("--events", action="append", default=[],
                   help="seed events: event_id table (e.g. results/call/insitu_events.tsv) or ID list (repeat)")
    m.add_argument("--random-unique", type=int, default=0)
    m.add_argument("--random-shared", type=int, default=0)
    m.add_argument("--seed", type=int, default=1)
    m.add_argument("--pad", type=int, default=5000, help="bp kept around loci off the event contigs")
    m.add_argument("--threads", type=int, default=1)
    m.add_argument("--out", required=True)
    m.set_defaults(func=cmd_make)

    c = sub.add_parser("count", help="count_features.py on the slice")
    c.add_argument("--slice", required=True)
    c.add_argument("--configfile", action="append", default=[],
                   help="config overlays on config/config.yaml, in order (as given to snakemake)")
    c.add_argument("--sample", action="append")
    c.add_argument("--threads", type=int, default=1, help="count_features.py processes")
    c.add_argument("--python", default=sys.executable, help="interpreter for count_features.py (needs pysam, mappy)")
    c.set_defaults(func=cmd_count)

    k = sub.add_parser("call", help="detect_state.py and insitu.py on the slice")
    k.add_argument("--slice", required=True)
    k.add_argument("--configfile", action="append", default=[])
    k.add_argument("--python", default=sys.executable, help="interpreter for detect_state.py / insitu.py")
    k.add_argument("--no-insitu", action="store_true", help="states only")
    k.set_defaults(func=cmd_call)

    v = sub.add_parser("verify", help="slice counts against the full run's")
    v.add_argument("--slice", required=True)
    v.add_argument("--run-dir", default="", help="default: the one the slice was made from")
    v.add_argument("--sample", action="append")
    v.add_argument("--tol", type=float, default=1e-3, help="numeric tolerance (files are written to 3-4 decimals)")
    v.add_argument("--show", type=int, default=10)
    v.set_defaults(func=cmd_verify)

    w = sub.add_parser("verify-calls", help="slice states and in situ events against the full run's")
    w.add_argument("--slice", required=True)
    w.add_argument("--run-dir", default="")
    w.add_argument("--configfile", action="append", default=[],
                   help="the run's config overlays, to check the calls read no slice-dependent column")
    w.add_argument("--show", type=int, default=10)
    w.set_defaults(func=cmd_verify_calls)

    a = p.parse_args(argv)
    if a.cmd == "make" and not (a.bps or a.events or a.random_unique or a.random_shared):
        p.error("make needs --bps, --events and/or --random-unique / --random-shared")
    a.func(a)


if __name__ == "__main__":
    main()
