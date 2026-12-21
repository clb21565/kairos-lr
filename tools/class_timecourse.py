#!/usr/bin/env python3
"""
kairos class-timecourse | did a junction class appear during the series, in a named group?

The in situ question asked of a junction CLASS rather than a contig. A class is one junction
sequence found at several catalogue loci; `tools/host_consensus.py` says which taxon its
candidate hosts agree on. If such a class has no reads early in a series and reads later, that
is an element arriving in that group of organisms during the sampled interval -- the claim the
contig-level call cannot make, because the reads cannot choose between the loci.

Counting is aligner-free, by exact k-mers, for a measured reason: at shared junctions raw k-mer
counts run 13-36x above what the aligner credits, because a read matching several loci equally
gets MAPQ 0 and is dropped. A class is exactly a set of such loci, so the aligner is the wrong
instrument here and `grep -F` is the right one.

`tools/junction_kmers.py` drops a k-mer shared by two breakpoints, which is correct when the
breakpoint is the unit and fatal when the class is: a class's loci share their junction by
construction. Here a k-mer is kept when every breakpoint carrying it belongs to ONE class, and
dropped when it spans classes, where a read could not say which arrived.

Three kinds of k-mer are counted per sample, and the controls carry the argument:

  junction  spans the junction with at least --min-side bp each side: the element joined to
            this host. The signal.
  flank     --flank-offset bp away from the junction, inside the host's own sequence, per
            locus: was a candidate host in the sample at all? A class whose junction and flank
            both appear only late is a host arriving, not an element moving into one.
  element   optional (--element-fasta): sequence of the element itself, anywhere. Was the
            element in the system before the junction appeared? If not, the class appearing is
            immigration of the whole thing.

    make     classes + loci + breakpoints -> patterns.tsv + kmers.txt
    count    matched read lines -> one counts file per sample
    report   counts + a sample sheet with timepoints -> the time course, and what it supports

Reads are searched once per sample:

    zcat R1.fq.gz R2.fq.gz | awk 'NR%4==2' | grep -F -f ct/kmers.txt \\
        | python tools/class_timecourse.py count --patterns ct/patterns.tsv --out ct/S1.tsv

See benchmarks/sbr_deep/class_timecourse.sh, which runs that over a whole series.
"""

import argparse
import collections
import os
import sys

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def rc(s):
    return s.translate(COMP)[::-1]


def read_fasta_subset(path, names):
    """Sequences of the named contigs (streaming; the catalogue need not be indexed)."""
    out, name, buf = {}, None, []
    opener = open
    if path.endswith(".gz"):
        import gzip
        opener = lambda p: gzip.open(p, "rt")       # noqa: E731
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in names:
                    out[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif name in names:
                buf.append(line.strip())
    if name in names:
        out[name] = "".join(buf).upper()
    return out


def kmers_at(seq, pos, k, min_side):
    """k-mers covering `pos` with at least min_side bp on each side."""
    return [seq[i:i + k] for i in range(pos - k + min_side, pos - min_side + 1)
            if i >= 0 and i + k <= len(seq)]


def kmers_window(seq, centre, n, k):
    """n k-mers centred on `centre`, for a control away from the junction."""
    return [seq[i:i + k] for i in range(centre - n // 2, centre - n // 2 + n)
            if i >= 0 and i + k <= len(seq)]


def select_classes(a):
    """The classes to follow: an explicit list, or everything host_consensus placed in --taxon."""
    import pandas as pd
    if a.ids:
        return {l.split()[0] for l in open(a.ids) if l.strip()}
    if not a.class_hosts:
        sys.exit("give --ids or --class-hosts (with --taxon)")
    ch = pd.read_csv(a.class_hosts, sep="\t", dtype=str, keep_default_na=False)
    # host_consensus writes full rank names, insitu.py and taxon_movement.py write letters:
    # take either, rather than silently selecting nothing
    rank = {"d": "domain", "p": "phylum", "c": "class", "o": "order",
            "f": "family", "g": "genus", "s": "species"}.get(a.rank, a.rank)
    rank_col = ("consensus_rank_informative" if a.rank_column == "informative" and
                "consensus_rank_informative" in ch.columns else "consensus_rank")
    taxon_col = rank_col.replace("rank", "taxon")
    if taxon_col not in ch.columns:
        sys.exit(f"{a.class_hosts} has no {taxon_col} column")
    sel = ch[ch[rank_col] == rank]
    if a.taxon:
        want = {t.strip() for t in a.taxon.split(",") if t.strip()}
        # "Myxococcota" selects "Myxococcota A" too unless --exact: a GTDB split is still the
        # group the comparison is about (tools/host_consensus.py --merge-gtdb-suffixes)
        if a.exact:
            sel = sel[sel[taxon_col].isin(want)]
        else:
            sel = sel[sel[taxon_col].apply(
                lambda v: any(v == w or v.startswith(w + " ") for w in want))]
    if a.min_assigned:
        sel = sel[pd.to_numeric(sel.get("n_assigned", 0), errors="coerce").fillna(0)
                  >= a.min_assigned]
    ids = set(sel["junction_class"])
    sys.stderr.write(f"{len(ids)} classes selected from {a.class_hosts} "
                     f"({rank_col} == {rank}"
                     + (f", taxon {a.taxon}" if a.taxon else "")
                     + (f", n_assigned >= {a.min_assigned}" if a.min_assigned else "") + ")\n")
    if not ids:
        sys.exit("no classes selected")
    return ids


def cmd_make(a):
    import pandas as pd
    want = select_classes(a)
    cls = pd.read_csv(a.classes, sep="\t", dtype=str, keep_default_na=False)
    cls = cls[cls["junction_class"].isin(want)]
    if cls.empty:
        sys.exit("none of the selected classes are in --classes")
    bp = pd.read_csv(a.breakpoints, sep="\t", dtype=str,
                     keep_default_na=False).set_index("bp_id")
    bp_class = dict(zip(cls["bp_id"], cls["junction_class"]))
    contigs = {bp.loc[b, "contig"] for b in bp_class if b in bp.index}
    seqs = read_fasta_subset(a.fasta, contigs)
    missing = contigs - set(seqs)
    if missing:
        sys.stderr.write(f"{len(missing)} of {len(contigs)} contigs not in --fasta, skipped: "
                         f"{', '.join(sorted(missing)[:3])}\n")

    k, m = a.k, a.min_side
    rows, owners = [], collections.defaultdict(set)
    for b, cid in bp_class.items():
        if b not in bp.index:
            continue
        contig = bp.loc[b, "contig"]
        s = seqs.get(contig)
        if s is None:
            continue
        pos, side = int(bp.loc[b, "pos"]), bp.loc[b, "side"]
        # the host's own sequence lies outside the shared segment: left breakpoints have it
        # before the junction, right breakpoints after
        away = -a.flank_offset if side == "L" else a.flank_offset
        pairs = [("junction", kmers_at(s, pos, k, m)),
                 ("flank", kmers_window(s, pos + away, k - 2 * m + 1, k))]
        for kind, kms in pairs:
            for km in kms:
                if len(km) != k or "N" in km:
                    continue
                for x in (km, rc(km)):
                    rows.append((x, cid, kind, contig))
                    owners[x].add((cid, kind))

    if a.element_fasta:
        for name, s in _all_fasta(a.element_fasta).items():
            for i in range(0, max(0, len(s) - k + 1), a.element_step):
                km = s[i:i + k]
                if len(km) != k or "N" in km:
                    continue
                for x in (km, rc(km)):
                    rows.append((x, "ELEMENT", "element", name))
                    owners[x].add(("ELEMENT", "element"))

    # a k-mer whose breakpoints all belong to one class is what a class is made of; one that
    # spans classes could not say which class a read came from
    keep = [r for r in rows if len(owners[r[0]]) == 1]
    dropped = len({r[0] for r in rows}) - len({r[0] for r in keep})
    os.makedirs(a.out, exist_ok=True)
    seen = set()
    with open(os.path.join(a.out, "patterns.tsv"), "w") as fh, \
            open(os.path.join(a.out, "kmers.txt"), "w") as kf:
        fh.write("kmer\tjunction_class\tkind\tcontig\n")
        for km, cid, kind, contig in keep:
            fh.write(f"{km}\t{cid}\t{kind}\t{contig}\n")
            if km not in seen:
                seen.add(km)
                kf.write(km + "\n")
    nj = len({c for _, c, k2, _ in keep if k2 == "junction"})
    sys.stderr.write(f"class_timecourse: {cls['junction_class'].nunique()} classes, "
                     f"{len(cls)} breakpoints, {nj} classes with junction k-mers, "
                     f"{len(seen)} distinct k-mers (k={k}, >= {m} bp each side; "
                     f"{dropped} k-mers dropped for spanning classes)\n")


def _all_fasta(path):
    out, name, buf = {}, None, []
    opener = open
    if path.endswith(".gz"):
        import gzip
        opener = lambda p: gzip.open(p, "rt")       # noqa: E731
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = "".join(buf).upper()
                name, buf = line[1:].split()[0], []
            elif name:
                buf.append(line.strip())
    if name:
        out[name] = "".join(buf).upper()
    return out


def load_patterns(path):
    """kmer -> (junction_class, kind); and the contigs each (class, kind) came from."""
    pat, k = {}, None
    with open(path) as fh:
        next(fh)
        for line in fh:
            km, cid, kind, _contig = line.rstrip("\n").split("\t")
            pat[km] = (cid, kind)
            k = len(km)
    return pat, k


def cmd_count(a):
    pat, k = load_patterns(a.patterns)
    reads = collections.Counter()
    src = open(a.input) if a.input != "-" else sys.stdin
    n_lines = 0
    for line in src:
        seq = line.rstrip("\n").rpartition("\t")[2].upper()
        n_lines += 1
        # one read counts once per (class, kind), however many of its k-mers matched
        for h in {pat[seq[i:i + k]] for i in range(len(seq) - k + 1) if seq[i:i + k] in pat}:
            reads[h] += 1
    with open(a.out, "w") as fh:
        fh.write("junction_class\tkind\treads\n")
        for (cid, kind), n in sorted(reads.items()):
            fh.write(f"{cid}\t{kind}\t{n}\n")
    sys.stderr.write(f"{a.out}: {n_lines} matched lines, {len(reads)} (class, kind) cells\n")


def cmd_report(a):
    import pandas as pd
    samples = pd.read_csv(a.samples, sep="\t", dtype=str, keep_default_na=False)
    if "sample" not in samples or "timepoint" not in samples:
        sys.exit("--samples needs at least sample and timepoint columns")
    totals = {}
    if a.totals:
        for line in open(a.totals):
            f = line.split()
            if len(f) >= 2:
                totals[f[0]] = float(f[1])

    frames = []
    for path in a.counts:
        name = os.path.basename(path).rsplit(".", 1)[0]
        d = pd.read_csv(path, sep="\t", dtype={"junction_class": str})
        d["sample"] = name
        frames.append(d)
    if not frames:
        sys.exit("no --counts files")
    d = pd.concat(frames, ignore_index=True)
    miss = set(d["sample"]) - set(samples["sample"])
    if miss:
        sys.exit(f"counts for samples not in --samples: {', '.join(sorted(miss)[:5])}\n"
                 "(a counts file is named for its sample; if these are names like 'patterns' "
                 "or 'samples', the --counts glob has swept up other files in the directory)")

    wide = d.pivot_table(index=["junction_class", "sample"], columns="kind", values="reads",
                         aggfunc="sum", fill_value=0).reset_index()
    for kind in ("junction", "flank", "element"):
        if kind not in wide.columns:
            wide[kind] = 0
    # A sample where a class had no matching read writes no row for it, and a class absent
    # early is exactly what this tool looks for -- so the grid is built from the sample sheet
    # and filled with zeros. Without this, "early" would be measured over whichever timepoints
    # happened to carry reads, which is the opposite of the question.
    # the classes followed are the ones k-mers were built for. A class with no read in ANY
    # sample writes no counts row anywhere and would otherwise drop out of the report
    # entirely -- and "never seen in this series" is one of the answers being counted.
    universe = sorted(set(wide["junction_class"]))
    if a.patterns:
        pat = pd.read_csv(a.patterns, sep="\t", dtype=str)
        universe = sorted(set(pat.loc[pat["kind"] == "junction", "junction_class"])
                          | set(universe))
    grid = pd.MultiIndex.from_product(
        [universe, list(samples["sample"])],
        names=["junction_class", "sample"]).to_frame(index=False)
    wide = grid.merge(wide, on=["junction_class", "sample"], how="left")
    for kind in ("junction", "flank", "element"):
        wide[kind] = wide[kind].fillna(0).astype(int)
    wide = wide.merge(samples, on="sample", how="left")
    if totals:
        wide["reads_searched"] = wide["sample"].map(totals)
        wide["junction_per_10M"] = (wide["junction"] / wide["reads_searched"] * 1e7).round(2)
    # the order of the series comes from the sample sheet, not from which samples had reads
    order = sorted(set(samples["timepoint"]))
    wide["t_index"] = wide["timepoint"].map({t: i for i, t in enumerate(order)})
    wide = wide.sort_values(["junction_class", "t_index", "sample"])
    wide.to_csv(a.out + ".tsv", sep="\t", index=False)

    comp = [c.strip() for c in a.compartment.split(",") if c.strip()]
    text = summarise(wide, order, comp, a)
    with open(a.out + ".txt", "w") as fh:
        fh.write(text + "\n")
    print(text)
    sys.stderr.write(f"\nwrote {a.out}.tsv and {a.out}.txt\n")


def summarise(wide, order, comp, a):
    import pandas as pd
    L = []
    w = wide[wide["compartment"].isin(comp)] if comp and "compartment" in wide else wide
    n_cls = w["junction_class"].nunique()
    L.append(f"{n_cls} junction classes over {len(order)} timepoints"
             + (f" in {','.join(comp)}" if comp else ""))
    L.append(f"timepoints: {', '.join(order)}")
    L.append("")
    if not n_cls:
        return "\n".join(L + ["nothing to report"])

    early_n = a.early
    rows = []
    for cid, g in w.groupby("junction_class"):
        g = g.sort_values("t_index")
        early = g[g["t_index"] < early_n]
        late = g[g["t_index"] >= early_n]
        rows.append({
            "junction_class": cid,
            "early_junction": int(early["junction"].sum()),
            "late_junction": int(late["junction"].sum()),
            "early_flank": int(early["flank"].sum()),
            "late_flank": int(late["flank"].sum()),
            "first_t": (g.loc[g["junction"] > 0, "timepoint"].iloc[0]
                        if (g["junction"] > 0).any() else ""),
            "samples_with_junction": int((g["junction"] > 0).sum()),
            "n_samples": len(g),
        })
    r = pd.DataFrame(rows)
    # the signature: the junction is absent early and present late, while the host was there
    # all along. Without the flank condition this is just a host arriving.
    arrived = r[(r["early_junction"] == 0) & (r["late_junction"] >= a.min_reads)
                & (r["early_flank"] >= a.min_flank)]
    host_too = r[(r["early_junction"] == 0) & (r["late_junction"] >= a.min_reads)
                 & (r["early_flank"] < a.min_flank)]
    always = r[(r["early_junction"] > 0) & (r["late_junction"] > 0)]
    never = r[(r["early_junction"] == 0) & (r["late_junction"] == 0)]
    early_only = r[(r["early_junction"] > 0) & (r["late_junction"] == 0)]
    faint = r[(r["early_junction"] == 0) & (r["late_junction"] > 0)
              & (r["late_junction"] < a.min_reads)]

    n_late = len(order) - early_n
    if n_late <= 0:
        L.append(f"WARNING: --early {early_n} leaves no timepoints after the early window "
                 f"({len(order)} in the series), so nothing can arrive and the counts below "
                 f"say only what was there at the start.")
        L.append("")

    L.append(f"Never seen at all: {len(never)} of {len(r)} classes "
             f"(no junction read in any sample of this series)")
    L.append(f"Present early and late: {len(always)} -- the element was already joined to this "
             f"host when the series began,")
    L.append(f"    so nothing about these weeks is established for them.")
    L.append(f"Appear after timepoint {early_n} with the host already present: "
             f"**{len(arrived)}**")
    L.append(f"    (no junction read in the first {early_n} timepoints, >= {a.min_reads} later, "
             f"and >= {a.min_flank} host-flank reads early)")
    L.append(f"Appear after timepoint {early_n} but the host does not appear until then either: "
             f"{len(host_too)}")
    L.append(f"    -- a host arriving carrying the element, not an element moving into a "
             f"resident host.")
    L.append(f"Seen early but not later: {len(early_only)} -- the junction left the series, or "
             f"fell below detection.")
    L.append(f"Seen only later but under {a.min_reads} reads: {len(faint)} -- too few to call "
             f"either way.")
    total = (len(never) + len(always) + len(arrived) + len(host_too)
             + len(early_only) + len(faint))
    L.append(f"    ({total} of {len(r)} classes accounted for)")
    L.append("")
    if len(arrived):
        L.append("The classes that arrived, with the host present beforehand:")
        for e in arrived.sort_values("late_junction", ascending=False).itertuples(index=False):
            L.append(f"    {e.junction_class}: first seen {e.first_t}; "
                     f"{e.late_junction} junction reads later vs 0 early; "
                     f"host flank {e.early_flank} early / {e.late_flank} late; "
                     f"in {e.samples_with_junction} of {e.n_samples} samples")
        L.append("")
        L.append("Each of these is one element joined to one group of organisms, appearing "
                 "during the series.")
        L.append("It is still not a named contig, and a class with few reads either side of "
                 "the boundary is")
        L.append("a coin toss: read the counts, not the count of classes.")
    else:
        L.append("No class in this set arrived during the series with its host already present.")
        L.append("That is a real answer: on these samples, the element was either already "
                 "joined to these hosts")
        L.append("at the first timepoint, or never seen. It is not evidence that no transfer "
                 "happened -- only that")
        L.append("none is visible in this series at this depth.")
    return "\n".join(L)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[1],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    m = sub.add_parser("make", help="build the k-mer patterns")
    m.add_argument("--classes", required=True, help="junction_classes.tsv")
    m.add_argument("--breakpoints", required=True, help="<name>.features/breakpoints.tsv")
    m.add_argument("--fasta", required=True, help="the catalogue the classes were built on")
    m.add_argument("--ids", default="", help="file of junction_class ids, one per line")
    m.add_argument("--class-hosts", default="", help="class_hosts.tsv from tools/host_consensus.py")
    m.add_argument("--rank", default="phylum", help="with --class-hosts: the consensus rank to take")
    m.add_argument("--taxon", default="", help="with --class-hosts: comma-separated taxa to keep")
    m.add_argument("--exact", action="store_true",
                   help="do not let 'Myxococcota' also select 'Myxococcota A'")
    m.add_argument("--rank-column", choices=["informative", "strict"], default="informative",
                   help="informative (default): consensus_rank_informative, which sets aside a "
                        "candidate classified no deeper than the rank asked for, so one "
                        "domain-only phage contig cannot veto twenty agreeing hosts. strict: "
                        "consensus_rank, where it can")
    m.add_argument("--min-assigned", type=int, default=2,
                   help="skip a class with fewer classified candidates: it agrees with itself")
    m.add_argument("--k", type=int, default=31)
    m.add_argument("--min-side", type=int, default=12,
                   help="bp a junction k-mer must have on each side of the junction")
    m.add_argument("--flank-offset", type=int, default=300,
                   help="host-flank control: bp from the junction, into the host's own sequence")
    m.add_argument("--element-fasta", default="",
                   help="optional: the element's sequence, counted as a third control")
    m.add_argument("--element-step", type=int, default=50,
                   help="with --element-fasta: take a k-mer every this many bp")
    m.add_argument("--out", required=True, help="output directory")

    c = sub.add_parser("count", help="count matched read lines for one sample")
    c.add_argument("--patterns", required=True)
    c.add_argument("--input", default="-")
    c.add_argument("--out", required=True)

    r = sub.add_parser("report", help="the time course and what it supports")
    r.add_argument("--counts", nargs="+", required=True, help="one counts file per sample")
    r.add_argument("--samples", required=True,
                   help="TSV with sample, timepoint and (optionally) compartment")
    r.add_argument("--patterns", default="",
                   help="patterns.tsv from `make`: the classes followed, so one never seen in "
                        "any sample is still counted rather than silently dropped")
    r.add_argument("--totals", default="",
                   help="optional 'sample<space>reads_searched' per line, for normalisation")
    r.add_argument("--compartment", default="",
                   help="only these compartments count, e.g. ML")
    r.add_argument("--early", type=int, default=2,
                   help="how many of the first timepoints must have no junction read")
    r.add_argument("--min-reads", type=int, default=2,
                   help="junction reads needed later to call it arrived")
    r.add_argument("--min-flank", type=int, default=2,
                   help="host-flank reads needed early, to show the host was already there")
    r.add_argument("--out", required=True, help="prefix for .tsv and .txt")
    return p.parse_args(argv)


def main(argv=None):
    a = parse_args(argv)
    {"make": cmd_make, "count": cmd_count, "report": cmd_report}[a.cmd](a)


if __name__ == "__main__":
    main()
