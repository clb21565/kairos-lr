# DESCRIPTION: Snakemake workflow for detecting HGT regions in a dereplicated contig catalogue
#              (detect) and scoring them in sequenced samples (assess)
# AUTHOR: connor brown
# LICENSE: GNU General Public License v3.0 (see LICENSE)

import os
import sys

import pandas as pd
from snakemake.utils import min_version, validate
from snakemake.exceptions import WorkflowError

min_version("9.9.0")

configfile: "config/config.yaml"
validate(config, "workflow/schemas/config.schema.yaml")

wf_v = config.get("wf_version", "0.2.0-dev")

# ── General parameters ──────────────────────────────────────────────────────
THREADS = config["threads"]

# ── Catalogue (one dereplicated FASTA, built by the user) ───────────────────
# Everything from detect is written under results/detect/<catalogue_name>.*
CATALOGUE = config["catalogue"]
CAT = config["catalogue_name"]
DET = f"results/detect/{CAT}"
# call outputs; set call_dir to keep a second call run (other samples, same catalogue) apart
CALLDIR = config.get("call_dir") or "results/call"

# ── Samples (only needed for assess / call) ─────────────────────────────────
SAMPLES = None
if config.get("samples"):
    SAMPLES = pd.read_csv(config["samples"], sep="\t", dtype=str, comment="#").fillna("")
    validate(SAMPLES, "workflow/schemas/samples.schema.yaml")
    if SAMPLES["sample"].duplicated().any():
        dups = SAMPLES.loc[SAMPLES["sample"].duplicated(), "sample"].unique()
        sys.exit(f"Duplicate sample IDs in {config['samples']}: {', '.join(dups)}")
    SAMPLES = SAMPLES.set_index("sample", drop=False)
    for rt in set(SAMPLES["read_type"]) - {"short_pe", "short_se"}:
        if rt not in config["assess"]["long_read_presets"]:
            sys.exit(f"No minimap2 preset for read_type '{rt}' (config: assess.long_read_presets)")
    n_reads = SAMPLES["reads"].str.split(",").str.len()
    bad = SAMPLES[(SAMPLES["read_type"] == "short_pe") != (n_reads == 2)]
    if len(bad):
        sys.exit("short_pe samples need two comma-separated read files (and only they): "
                 + ", ".join(bad["sample"]))

# ── Parameters for identifying HGT (mmseqs ORF clustering, derep-detect) ────
MINSEQID      = config["min_seq_id"]
MINQUERYCOVER = config["min_cov"]
MINLEN        = config["minlen"]
MIN_CONTIG_ORFS = config["min_contig_orfs"]
MAX_OVERLAP     = config.get("max_overlap", 1.0)
MIN_UNSHARED    = config.get("min_unshared_orfs", 0)

# ── Region detection parameters ─────────────────────────────────────────────
# merge_distance: candidate HGT ORFs closer than this (bp) are merged into one region
# edge_padding:   regions within this distance (bp) of a contig end are classed as edge regions
# slop:           extra bp either side of a region when extracting its sequence (taxonomy)
MERGE_DISTANCE = config["merge_distance"]
EDGE_PADDING   = config["edge_padding"]
SLOP           = config["slop"]

# ── Annotation parameters ───────────────────────────────────────────────────
# Each database is optional: leave its path empty to skip that annotation.
ANNOTATION_DBS = {
    name: {"db": config[name], **config["annotation"][name]}
    for name in ("ripdb", "mobileog", "card")
    if config.get(name)
}
# gtdb_db empty: no taxonomy (no assignRes2, no get_hgt). Detect still finds regions and builds
# the features, and assess / call run; in situ events are then reported without the lineage
# filter. Meant for toy data and tests; real runs need GTDB.
GTDB_DB = config.get("gtdb_db") or ""
USE_GTDB = bool(GTDB_DB)

# ── Feature parameters (build_features.py) ──────────────────────────────────
FEATURES = config["features"]

# ── Assess parameters (read mapping, count_features.py) ─────────────────────
ASSESS = config["assess"]
# shared junction classes (junction_classes.py): on unless assess.junction_classes is false
JCLASS = bool(ASSESS.get("junction_classes", True))
# Junction classes are built once per catalogue, at the scale of the run's reads: a +-75 bp window
# for short reads, a wider one for long reads, which see kilobases past the junction and so do not
# confuse copies that differ within that reach. A run mixing both is classed at the short scale,
# the only one at which short reads' ties are pooled (long reads are then over-pooled, never lost).
_JC_HALF = ASSESS.get("junction_class_half") or {}
_RTYPES = set(SAMPLES["read_type"]) if SAMPLES is not None else set()
JCLASS_SCALE = "long" if _RTYPES and not _RTYPES & {"short_pe", "short_se"} else "short"
JCLASS_HALF = int(_JC_HALF.get(JCLASS_SCALE) or ASSESS.get("window_half", 75))
if JCLASS and _RTYPES & {"short_pe", "short_se"} and _RTYPES - {"short_pe", "short_se"}:
    print(f"junction classes: short and long reads on one catalogue, classed at the short-read scale "
          f"(+-{JCLASS_HALF} bp); long-read counts are pooled more than they need be", file=sys.stderr)

# ── Call parameters (detect_state.py, insitu.py) ────────────────────────────
CALL = config["call"]
if CALL["use_taxonomy"] and not USE_GTDB:
    raise WorkflowError("call.use_taxonomy needs gtdb_db (or set call.use_taxonomy: false and "
                        "call.lineage_filter: none for a run without taxonomy)")
if CALL["lineage_filter"] != "none" and not CALL["use_taxonomy"]:
    raise WorkflowError("call.lineage_filter needs call.use_taxonomy: true (or set lineage_filter: none)")

# ── Script paths ────────────────────────────────────────────────────────────
SCRIPTS_DIR = config.get("scripts_dir") or os.path.join(workflow.basedir, "scripts")
# Helper scripts in tools/ are invoked by rules too, so they need the same treatment as
# scripts/: a bare "python tools/x.py" is resolved against the RUN directory (snakemake -d),
# not against the repo, and fails for every run started outside the repo root -- which is the
# invocation docs/quickstart.md gives. tests/test_workflow_paths.py guards this.
TOOLS_DIR = config.get("tools_dir") or os.path.join(workflow.basedir, "tools")

kairos_dd = os.path.join(SCRIPTS_DIR, "kairos-dd-v2.py")
regions   = os.path.join(SCRIPTS_DIR, "regions-v2.py")
get_HGT   = os.path.join(SCRIPTS_DIR, "get_hgt-v2.py")
build_features = os.path.join(SCRIPTS_DIR, "build_features.py")
count_features = os.path.join(SCRIPTS_DIR, "count_features.py")
junction_classes = os.path.join(SCRIPTS_DIR, "junction_classes.py")
detect_state   = os.path.join(SCRIPTS_DIR, "detect_state.py")
insitu         = os.path.join(SCRIPTS_DIR, "insitu.py")

subset_taxonomy = os.path.join(TOOLS_DIR, "subset_taxonomy.py")
kmer_derep      = os.path.join(TOOLS_DIR, "kmer_derep.py")


# ── Startup checks ───────────────────────────────────────────────────────────
onstart:
    required_paths = [
        (CATALOGUE, "catalogue FASTA (config: catalogue)"),
        *([(GTDB_DB, "GTDB taxonomy database (config: gtdb_db)")] if USE_GTDB else []),
        *[(v["db"], f"{k} database (config: {k})") for k, v in ANNOTATION_DBS.items()],
    ]
    for path, name in required_paths:
        if not os.path.exists(path):
            sys.exit(f"{name} not found: {path}")


onsuccess:
    from datetime import datetime
    now = datetime.now()
    print(f"kairos-lr {wf_v} completed at {now.strftime('%Y/%m/%d %H:%M:%S')}")
    print("Thank you for using kairos-lr")


# ── Final targets ────────────────────────────────────────────────────────────
def detect_targets():
    return [
        *([f"{DET}.assignRes2.tsv",
           f"{DET}.potential_hgt_regions.taxonomy.tsv",
           f"{DET}.hgt/"] if USE_GTDB else []),
        f"{DET}.features/events.tsv",
        f"{DET}.features/summary.tsv",
        *[f"{DET}-{name}.tsv" for name in ANNOTATION_DBS],
    ]

def assess_targets():
    if SAMPLES is None:
        return []
    return expand([
        "results/assess/{sample}/{sample}.breakpoint_counts.tsv",
        "results/assess/{sample}/{sample}.empty_site_counts.tsv",
        "results/assess/{sample}/{sample}.coverage.tsv",
    ], sample=SAMPLES.index)

def call_targets():
    if SAMPLES is None:
        return []
    targets = [f"{CALLDIR}/states.tsv"]
    # in situ calls need every sample placed in time
    if "timepoint" in SAMPLES and (SAMPLES["timepoint"] != "").all():
        targets.append(f"{CALLDIR}/insitu_events.tsv")
    return targets

rule all:
    input:
        detect_targets(),
        assess_targets(),
        call_targets()

rule detect:
    input:
        detect_targets()

# assess only needs the features, not taxonomy or annotation
rule assess:
    input:
        assess_targets()

rule call:
    input:
        call_targets()


# ── Rule modules ─────────────────────────────────────────────────────────────
include: "workflow/rules/orf_calling.smk"
include: "workflow/rules/clustering.smk"
include: "workflow/rules/hgt_detection.smk"
include: "workflow/rules/taxonomy.smk"
include: "workflow/rules/hgt_classification.smk"
include: "workflow/rules/annotation.smk"
include: "workflow/rules/features.smk"
include: "workflow/rules/assess.smk"
include: "workflow/rules/call.smk"
