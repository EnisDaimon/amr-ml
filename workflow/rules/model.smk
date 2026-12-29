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


rule predict_stratum:
    """One model fitted on every labelled genome, applied to the unlabelled ones.

    Takes `summary.csv` as an input it does not read, so that the stratum's
    predictions can never be the only thing a run produced: the measured
    numbers come first, and the predictions are read against them.
    """
    input:
        features=FEATURES / "features.npz",
        stratum=FEATURES / "stratum_features.npz",
        clusters=FEATURES / "clusters.tsv",
        labels=FETCH / "labels.tsv",
        summary=MODEL / "summary.csv",
    output:
        predictions=MODEL / "stratum_predictions.tsv",
        summary=MODEL / "stratum_summary.json",
    params:
        py=PY,
        cfg=CONFIG_PATH,
    threads: THREADS
    log:
        MODEL / "logs" / "predict_stratum.log",
    shell:
        "{params.py} 04_model/predict_stratum.py --config {params.cfg} > {log} 2>&1"
