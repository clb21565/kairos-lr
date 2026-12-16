# ─────────────────────────────────────────────────────────────────────────────
# call.smk
# Call every shared segment present / partial / absent / undetermined per observation
# (call.pool: observation, samples pooled) or per sample (call.pool: sample) (detect_state.py), then call in situ HGT events over time (insitu.py).
#
# Expects the following to already be defined by the top-level Snakefile:
#   DET, CALLDIR, SAMPLES, CALL, detect_state, insitu
# ─────────────────────────────────────────────────────────────────────────────

rule detect_state:
    input:
        samples=config["samples"],
        events=f"{DET}.features/events.tsv",
        counts=expand("results/assess/{sample}/{sample}.{kind}_counts.tsv",
                      sample=SAMPLES.index if SAMPLES is not None else [],
                      kind=["breakpoint", "empty_site", "contig"] + (["junction_class"] if JCLASS else [])),
        classes=[f"{DET}.features/junction_classes.tsv"] if JCLASS else []
    output:
        segments=f"{CALLDIR}/segments.tsv",
        states=f"{CALLDIR}/states.tsv",
        event_segments=f"{CALLDIR}/event_segments.tsv"
    params:
        pool=CALL.get("pool", "observation"),
        window_min_prop=CALL.get("window_min_prop", 0.9),
        classes=lambda wc, input: f"--junction-classes {input.classes[0]}" if input.classes else "",
        shared_junction=CALL.get("shared_junction", "block_absent")
    conda:
        "../envs/python.yaml"
    shell:
        "python {detect_state}"
        " --samples {input.samples}"
        " --events {input.events}"
        " --counts-dir results/assess"
        " --min-reads {CALL[min_reads]}"
        " --alpha {CALL[alpha]}"
        " --absent-fraction {CALL[absent_fraction]}"
        " --min-boundaries {CALL[min_boundaries]}"
        " --contig-min-breadth {CALL[contig_min_breadth]}"
        " --contig-breadth-ratio {CALL[contig_breadth_ratio]}"
        " --window-min-prop {params.window_min_prop}"
        " --pool {params.pool}"
        " {params.classes}"
        " --shared-junction {params.shared_junction}"
        " --out-segments {output.segments}"
        " --out-states {output.states}"
        " --out-event-segments {output.event_segments}"


rule insitu:
    input:
        states=f"{CALLDIR}/states.tsv",
        segments=f"{CALLDIR}/segments.tsv",
        event_segments=f"{CALLDIR}/event_segments.tsv",
        taxonomy=[f"{DET}.assignRes2.tsv"] if CALL["use_taxonomy"] else [],
        junctions=([f"{DET}.features/junction_classes.tsv", f"{DET}.features/junction_loci.tsv"]
                   if JCLASS else []),
        # the sequence gate reads the catalogue the events were called on, which is detect's
        # own FASTA (the dereplicated one when derep is enabled), not the raw input
        catalogue=([f"{DET}.fa"]
                   if (CALL.get("sequence_gate") or CALL["lineage_filter"] == "sequence") else [])
    output:
        events=f"{CALLDIR}/insitu_events.tsv",
        excluded=f"{CALLDIR}/insitu_excluded.tsv"
    params:
        observed=",".join(CALL["observed_compartments"]),
        prior=",".join(CALL["prior_compartments"]),
        order_by=CALL.get("order_by", "timepoint"),
        comp_order=(f"--compartment-order {','.join(CALL['compartment_order'])}"
                    if CALL.get("compartment_order") else ""),
        unrefined=CALL.get("unrefined", "exclude"),
        sequence=lambda wc, input: (f"--catalogue {input.catalogue[0]}"
                                    f" --max-excess {CALL.get('max_excess', 2.0)}"
                                    f" --overlap-k {CALL.get('overlap_k', 31)}"
                                    if input.catalogue else ""),
        seen=CALL.get("seen", "present"),
        taxonomy=lambda wc, input: f"--contig-taxonomy {input.taxonomy[0]}" if input.taxonomy else "",
        junctions=lambda wc, input: (f"--junction-classes {input.junctions[0]} --junction-loci {input.junctions[1]}"
                                     f" --ambiguous-host {CALL.get('ambiguous_host', 'resolve')}"
                                     f" --host-min-rank {CALL.get('host_min_rank', 'p')}"
                                     if input.junctions else "")
    conda:
        "../envs/python.yaml"
    shell:
        "python {insitu}"
        " --states {input.states}"
        " --segments {input.segments}"
        " --event-segments {input.event_segments}"
        " --order-by {params.order_by}"
        " {params.comp_order}"
        " --observed '{params.observed}'"
        " --prior '{params.prior}'"
        " {params.taxonomy}"
        " --lineage-filter {CALL[lineage_filter]}"
        " {params.sequence}"
        " --unrefined {params.unrefined}"
        " --seen {params.seen}"
        " {params.junctions}"
        " --out {output.events}"
        " --excluded {output.excluded}"
