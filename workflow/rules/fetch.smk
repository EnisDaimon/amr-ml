# Stage 01 — metadata, assemblies, quality control.


rule fetch_metadata:
    output:
        labels=FETCH / "labels.tsv",
        phenotypes=FETCH / "phenotypes.tsv",
        conflicted=FETCH / "conflicted.tsv",
    params:
        py=PY,
        cfg=CONFIG_PATH,
    log:
        FETCH / "logs" / "fetch_metadata.log",
    shell:
        "{params.py} 01_fetch/fetch_metadata.py --config {params.cfg} > {log} 2>&1"


rule download_genomes:
    input:
        labels=FETCH / "labels.tsv",
    output:
        FETCH / "downloaded.txt",
    params:
        py=PY,
        cfg=CONFIG_PATH,
    log:
        FETCH / "logs" / "download_genomes.log",
    shell:
        "{params.py} 01_fetch/download_genomes.py --config {params.cfg} > {log} 2>&1"


checkpoint qc:
    input:
        FETCH / "downloaded.txt",
    output:
        pass_list=FETCH / "genomes_pass.txt",
        table=FETCH / "qc.tsv",
        failures=FETCH / "qc_failures.tsv",
    params:
        py=PY,
        cfg=CONFIG_PATH,
    log:
        FETCH / "logs" / "qc.log",
    shell:
        "{params.py} 01_fetch/run_qc.py --config {params.cfg} > {log} 2>&1"
