# Stage 03 — feature matrices and lineage clusters.
#
# Which upstream tools are needed depends on the configuration: a simulated run
# derives the accessory genome and k-mers directly from the sequences, while a
# real run needs Panaroo and unitig-counter first.


def feature_inputs(wildcards):
    inputs = [str(ANNOTATE / "amr_hits.tsv"), str(FETCH / "genomes_pass.txt")]
    if not SIMULATED:
        if "gene_pa" in FEATURE_TYPES:
            inputs.append(str(ANNOTATE / "pangenome" / "gene_presence_absence.csv"))
        if "kmer" in FEATURE_TYPES and CFG.get("features.kmer.tool") == "unitig-counter":
            inputs.append(str(ANNOTATE / "unitigs" / "unitigs.txt"))
    return inputs


rule build_matrices:
    input:
        feature_inputs,
    output:
        features=FEATURES / "features.npz",
        amr=FEATURES / "amr_matrix.npz",
        summary=FEATURES / "feature_summary.tsv",
    params:
        py=PY,
        cfg=CONFIG_PATH,
    log:
        FEATURES / "logs" / "build_matrices.log",
    shell:
        "{params.py} 03_features/build_matrices.py --config {params.cfg} > {log} 2>&1"


rule cluster_population:
    input:
        pass_list=FETCH / "genomes_pass.txt",
        labels=FETCH / "labels.tsv",
        # Only when the groups come from the lineage call; the mash route needs
        # nothing from stage 02 and must not wait for it.
        **(
            {"lineage": str(ANNOTATE / "lineage.tsv")}
            if CFG.get("population.cluster_source", "mash") == "lineage"
            else {}
        ),
    output:
        clusters=FEATURES / "clusters.tsv",
        summary=FEATURES / "cluster_summary.tsv",
    params:
        py=PY,
        cfg=CONFIG_PATH,
    log:
        FEATURES / "logs" / "cluster_population.log",
    shell:
        "{params.py} 03_features/cluster_population.py --config {params.cfg} > {log} 2>&1"


rule project_stratum:
    """The unlabelled genomes, re-expressed in the trained matrix's columns.

    Depends on `features.npz` rather than building beside it: the columns are
    chosen by the labelled collection and this rule only selects among them.
    """
    input:
        features=FEATURES / "features.npz",
        hits=ANNOTATE / "amr_hits.tsv",
        stratum_list=FETCH / "conflicted_pass.txt",
    output:
        features=FEATURES / "stratum_features.npz",
        summary=FEATURES / "stratum_feature_summary.tsv",
    params:
        py=PY,
        cfg=CONFIG_PATH,
    log:
        FEATURES / "logs" / "project_stratum.log",
    shell:
        "{params.py} 03_features/project_stratum.py --config {params.cfg} > {log} 2>&1"
