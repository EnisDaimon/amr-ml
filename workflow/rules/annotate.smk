# Stage 02 — structural annotation, pan-genome, curated AMR determinants.
#
# AMR detection is one rule per genome so that Snakemake can fan it across
# cores and resume after a failure partway through the collection.
#
# `rule amr_genes_one` deliberately has no `conda:` directive. AMRFinderPlus is
# expected on PATH, because its database lives in the base prefix
# (`<conda base>/share/amrfinderplus/data/<version>`) and `conda activate`
# moves CONDA_PREFIX, at which point the tool reports no database at all. The
# working invocation is to prepend the env's bin instead:
#
#   PATH="$(conda info --base)/envs/amr-ml/bin:$PATH" snakemake ...
#
# `workflow/envs/amr.yaml` used to sit next to this file declaring
# `ncbi-amrfinderplus>=3.12` and `rgi>=6.0` as though that were how annotation
# got its tools. Nothing referenced it, its lower bound contradicted the
# `=4.2.22` pin in `environment.yml`, and reading it gave the opposite
# impression of how this rule actually works, so it was removed. Only the
# pangenome and unitig rules below use managed conda environments.


rule amr_genes_one:
    input:
        pass_list=FETCH / "genomes_pass.txt",
    output:
        hits=ANNOTATE / "hits" / "{genome}.tsv",
        # Written for every genome, empty unless the configured tool reports a
        # lineage (only TB-Profiler does), so the output is unconditional and
        # Snakemake needs no branch here.
        lineage=ANNOTATE / "lineage" / "{genome}.tsv",
    params:
        py=PY,
        cfg=CONFIG_PATH,
    threads: 1 if SIMULATED else THREADS
    log:
        ANNOTATE / "logs" / "amr_{genome}.log",
    shell:
        "{params.py} 02_annotate/find_amr_genes.py --config {params.cfg} "
        "--genome {wildcards.genome} --out {output.hits} "
        "--lineage-out {output.lineage} > {log} 2>&1"


def amr_hit_tables(wildcards):
    genomes = annotated_genomes(wildcards)
    return expand(str(ANNOTATE / "hits" / "{genome}.tsv"), genome=genomes) + expand(
        str(ANNOTATE / "lineage" / "{genome}.tsv"), genome=genomes
    )


rule collect_amr_hits:
    input:
        amr_hit_tables,
    output:
        hits=ANNOTATE / "amr_hits.tsv",
        prevalence=ANNOTATE / "gene_prevalence.tsv",
        lineage=ANNOTATE / "lineage.tsv",
    params:
        py=PY,
        cfg=CONFIG_PATH,
        hits_dir=lambda wildcards, output: str(Path(output.hits).parent / "hits"),
        lineage_dir=lambda wildcards, output: str(Path(output.hits).parent / "lineage"),
    log:
        ANNOTATE / "logs" / "collect_amr_hits.log",
    shell:
        "{params.py} 02_annotate/collect_amr_hits.py --config {params.cfg} "
        "--hits-dir {params.hits_dir} --lineage-dir {params.lineage_dir} > {log} 2>&1"


rule annotate_structural:
    """Bakta/Prokka over every passing genome; a no-op in simulated mode."""
    input:
        pass_list=FETCH / "genomes_pass.txt",
    output:
        touch(ANNOTATE / "gff" / ".annotated"),
    params:
        py=PY,
        cfg=CONFIG_PATH,
    threads: THREADS
    log:
        ANNOTATE / "logs" / "annotate_structural.log",
    shell:
        "{params.py} 02_annotate/annotate_genomes.py --config {params.cfg} > {log} 2>&1"


rule pangenome:
    """Panaroo over the annotated GFFs — the gene presence/absence matrix."""
    input:
        ANNOTATE / "gff" / ".annotated",
    output:
        ANNOTATE / "pangenome" / "gene_presence_absence.csv",
    params:
        gff_dir=lambda wildcards: str(ANNOTATE / "gff"),
        outdir=lambda wildcards, output: str(Path(output[0]).parent),
        threshold=CFG.get("features.pangenome.core_threshold", 0.99),
    threads: THREADS
    conda:
        "../envs/pangenome.yaml"
    log:
        ANNOTATE / "logs" / "pangenome.log",
    shell:
        "panaroo --input {params.gff_dir}/*/*.gff3 --out_dir {params.outdir} "
        "--clean-mode strict --core_threshold {params.threshold} "
        "--threads {threads} > {log} 2>&1"


rule unitigs:
    """unitig-counter over the passing assemblies — the k-mer feature set."""
    input:
        pass_list=FETCH / "genomes_pass.txt",
    output:
        ANNOTATE / "unitigs" / "unitigs.txt",
    params:
        strains=lambda wildcards, output: str(Path(output[0]).parent / "strains.txt"),
        outdir=lambda wildcards, output: str(Path(output[0]).parent / "out"),
        genome_dir=lambda wildcards: str(FETCH / "genomes"),
    threads: THREADS
    conda:
        "../envs/unitigs.yaml"
    log:
        ANNOTATE / "logs" / "unitigs.log",
    shell:
        "mkdir -p $(dirname {params.strains}) && "
        "awk '{{print $1\"\\t{params.genome_dir}/\"$1\".fna\"}}' {input.pass_list} "
        "> {params.strains} && "
        "unitig-counter -strains {params.strains} -output {params.outdir} "
        "-nb-cores {threads} > {log} 2>&1 && "
        "cp {params.outdir}/unitigs.txt {output}"
