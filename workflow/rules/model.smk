# Stage 04 — nested cross-validation under every configured CV scheme.


rule train:
    input:
        features=FEATURES / "features.npz",
        amr=FEATURES / "amr_matrix.npz",
        clusters=FEATURES / "clusters.tsv",
        labels=FETCH / "labels.tsv",
    output:
        summary=MODEL / "summary.csv",
        optimism=MODEL / "optimism.csv",
        predictions=MODEL / "predictions.tsv",
        folds=MODEL / "fold_metrics.tsv",
        leakage=MODEL / "leakage.tsv",
        baselines=MODEL / "baselines.tsv",
        params=MODEL / "best_params.json",
        dataset=MODEL / "dataset.json",
    params:
        py=PY,
        cfg=CONFIG_PATH,
    threads: THREADS
    log:
        MODEL / "logs" / "train.log",
    shell:
        "{params.py} 04_model/train.py --config {params.cfg} > {log} 2>&1"
