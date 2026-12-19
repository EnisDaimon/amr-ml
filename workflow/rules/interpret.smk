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
