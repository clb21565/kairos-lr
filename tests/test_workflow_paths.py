"""Rules must not invoke repo scripts by a path relative to the run directory.

snakemake runs every shell command with the working directory set by -d (the RUN directory),
not the repo. A rule written as "python tools/x.py" therefore looks for the script inside the
user's run directory and fails with FileNotFoundError -- for every run started outside the
repo root, which is exactly the invocation docs/quickstart.md documents:

    snakemake -s $KLR/Snakefile -d $RUN ...

This bit `reuse_contig_taxonomy` (contig_taxonomy reuse) and `derep_catalogue_kmer`
(derep.tool: kmer); both work only when the run happens to be started from the repo root.
The Snakefile anchors scripts to workflow.basedir via SCRIPTS_DIR / TOOLS_DIR and passes them
into the shell block as {name}; this test keeps it that way.
"""

import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

# "python scripts/foo.py" or "python tools/foo.py", with or without an interpreter flag
RELATIVE_CALL = re.compile(r"python[0-9.]*\s+(?:-\S+\s+)*((?:scripts|tools|workflow)/\S+\.py)")


def rule_files():
    rules = os.path.join(REPO, "workflow", "rules")
    files = [os.path.join(rules, f) for f in sorted(os.listdir(rules)) if f.endswith(".smk")]
    return files + [os.path.join(REPO, "Snakefile")]


def test_no_rule_calls_a_script_by_a_run_directory_relative_path():
    offenders = []
    for path in rule_files():
        with open(path) as fh:
            for n, line in enumerate(fh, 1):
                if line.lstrip().startswith("#"):
                    continue
                for hit in RELATIVE_CALL.findall(line):
                    offenders.append(f"{os.path.relpath(path, REPO)}:{n}: {hit}")
    assert not offenders, (
        "these rules resolve a script against the run directory instead of the repo; "
        "add it to SCRIPTS_DIR / TOOLS_DIR in the Snakefile and call it as {name}:\n  "
        + "\n  ".join(offenders))


def test_the_scripts_the_snakefile_points_at_exist():
    """A typo in SCRIPTS_DIR / TOOLS_DIR only shows up when the rule runs, often hours in."""
    missing = []
    for sub, names in (("scripts", ["kairos-dd-v2.py", "regions-v2.py", "get_hgt-v2.py",
                                    "build_features.py", "count_features.py",
                                    "junction_classes.py", "detect_state.py", "insitu.py"]),
                       ("tools", ["subset_taxonomy.py", "kmer_derep.py"])):
        for name in names:
            if not os.path.exists(os.path.join(REPO, sub, name)):
                missing.append(f"{sub}/{name}")
    assert not missing, f"referenced by the Snakefile but not in the repo: {missing}"
