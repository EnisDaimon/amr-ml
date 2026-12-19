# Stage 06 — figures and the versioned report.
#
# The report directory is named after the run's timestamp, so its path is not
# known when the DAG is built; the rule's declared output is a marker file that
# records where the report actually landed.


rule report:
    input:
        summary=MODEL / "summary.csv",
        predictions=MODEL / "predictions.tsv",
        top=INTERPRET / "top_features.tsv",
        clusters=FEATURES / "clusters.tsv",
        qc=FETCH / "qc_failures.tsv",
    output:
        done=REPORT / "report.done",
    params:
        py=PY,
        cfg=CONFIG_PATH,
    log:
        REPORT / "logs" / "report.log",
    shell:
        "{params.py} 06_report/build_report.py --config {params.cfg} "
        "> {log} 2>&1 && tail -n 1 {log} > {output.done}"
