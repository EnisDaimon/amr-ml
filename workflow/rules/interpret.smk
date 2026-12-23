# Stage 05 — feature attribution and mapping back to known mechanisms.


rule explain:
    input:
        summary=MODEL / "summary.csv",
        params=MODEL / "best_params.json",
        features=FEATURES / "features.npz",
        clusters=FEATURES / "clusters.tsv",
        labels=FETCH / "labels.tsv",
    output:
        importance=INTERPRET / "importance.tsv",
        top=INTERPRET / "top_features.tsv",
        concordance=INTERPRET / "concordance.json",
    params:
        py=PY,
        cfg=CONFIG_PATH,
    threads: THREADS
    log:
        INTERPRET / "logs" / "explain.log",
    shell:
        "{params.py} 05_interpret/explain.py --config {params.cfg} > {log} 2>&1"


# The ablation reuses the project's own nested_cv on three feature subsets, so
# it is a sibling of `explain` rather than a step after it: it reads the matrix
# and the clusters, not the importance table. It is listed after `explain` only
# because that is the order the report discusses them in.
rule ablation:
    input:
        features=FEATURES / "features.npz",
        clusters=FEATURES / "clusters.tsv",
        labels=FETCH / "labels.tsv",
    output:
        json=INTERPRET / f"ablation_{ABLATION_LABEL}.json",
        table=INTERPRET / f"ablation_{ABLATION_LABEL}.tsv",
    params:
        py=PY,
        cfg=CONFIG_PATH,
        outdir=INTERPRET,
    log:
        INTERPRET / "logs" / f"ablation_{ABLATION_LABEL}.log",
    shell:
        "{params.py} scripts/coresistance_ablation.py --config {params.cfg} "
        "--outdir {params.outdir} > {log} 2>&1"
