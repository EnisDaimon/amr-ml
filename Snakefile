# amr-ml — end-to-end AMR prediction workflow.
#
#   snakemake --profile workflow/profiles/test    # simulated data, no network
#   snakemake --cores 16                          # the real thing
#
# The pipeline configuration is a separate file from Snakemake's own settings:
# `--config config_path=<file>` selects it, so a profile can switch the whole
# run to simulated data without touching any rule.

import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(workflow.basedir) / "src"))

# Who launched this run, for `report.environment_record()`. Set here rather
# than per-rule: Snakemake hands the parent environment to every job, so one
# assignment covers all of them. `setdefault`, so that an outer runner that
# already identified itself is not overwritten.
try:
    import snakemake as _snakemake  # aliased: a bare name could shadow an injected one

    _engine = f"snakemake {_snakemake.__version__}"
except Exception:  # pragma: no cover - the engine importing itself should not fail
    _engine = "snakemake"
os.environ.setdefault("AMRML_RUNNER", _engine)

from amrml.config import load_config

CONFIG_PATH = config.get("config_path", "config.yaml")
CFG = load_config(CONFIG_PATH)

PY = sys.executable
WORK = Path(CFG.get("project.workdir", "work"))
FETCH = WORK / "01_fetch"
ANNOTATE = WORK / "02_annotate"
FEATURES = WORK / "03_features"
MODEL = WORK / "04_model"
INTERPRET = WORK / "05_interpret"
REPORT = WORK / "06_report"

SIMULATED = CFG.get("data.source", "bvbrc") == "simulated"
FEATURE_TYPES = set(CFG.get("features.types", ["gene_pa", "kmer"]))
THREADS = int(CFG.get("annotate.threads", 4))

# Co-resistance ablation, when the profile declares one. It is optional
# because it is only meaningful where an off-target drug class is actually
# represented in the matrix: on the simulated test collection there is no such
# class to remove, and a profile that names none should not grow a failing rule.
ABLATION = CFG.get("interpret.ablation") or {}
ABLATION_LABEL = ABLATION.get("label", "off_target")

# The prediction stratum: genomes with no label, carried through annotation and
# scored at the end. Off by default — it costs a download and an annotation per
# genome, and on a collection where almost nothing conflicts there is nothing to
# put in it.
STRATUM = bool(CFG.get("data.conflicted_stratum", False))


def passing_genomes(wildcards):
    """Genome ids that cleared QC.

    QC is a checkpoint because the genome list is not known until it has run —
    downloads fail and assemblies get rejected — and the per-genome annotation
    rules have to fan out over whatever survived.
    """
    pass_list = checkpoints.qc.get(**wildcards).output.pass_list
    with open(pass_list, encoding="utf-8") as handle:
        return [line.strip() for line in handle if line.strip()]


def annotated_genomes(wildcards):
    """Every genome stage 02 runs on: the labelled collection plus the stratum.

    Annotation is the one step the two sets must share. The stratum is scored
    by a model trained on features derived from these hit tables, so a second
    code path producing them would be a second chance for the two to differ —
    a different tool version, a different database, a different threshold — and
    any such difference would show up as a difference in the predictions.

    Everything downstream splits them again by pass list.
    """
    genomes = passing_genomes(wildcards)
    if not STRATUM:
        return genomes
    stratum_list = checkpoints.qc.get(**wildcards).output.stratum_list
    with open(stratum_list, encoding="utf-8") as handle:
        extra = [line.strip() for line in handle if line.strip()]
    seen = set(genomes)
    return genomes + [gid for gid in extra if gid not in seen]


rule all:
    input:
        REPORT / "report.done",
        # Measuring how much of the score rests on co-resistance is part of
        # reporting a run now rather than a post-hoc script someone remembers
        # to invoke. See docs/pseudomonas.md for why that changed.
        *([INTERPRET / f"ablation_{ABLATION_LABEL}.json"] if ABLATION else []),
        # What the model says about the genomes that carry no label. Requested
        # here rather than wired into the report's inputs, so that a run with no
        # stratum does not grow a failing rule.
        *([MODEL / "stratum_predictions.tsv"] if STRATUM else []),


include: "workflow/rules/fetch.smk"
include: "workflow/rules/annotate.smk"
include: "workflow/rules/features.smk"
include: "workflow/rules/model.smk"
include: "workflow/rules/interpret.smk"
include: "workflow/rules/report.smk"
