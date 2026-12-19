# Architecture

```mermaid
flowchart TD
    subgraph S1["01_fetch"]
        A1[BV-BRC metadata API] --> A2[labels.tsv]
        A1 --> A3[genomes/*.fna]
        A3 --> A4{{"checkpoint: QC"}}
        A4 --> A5[genomes_pass.txt]
    end

    subgraph S2["02_annotate"]
        A5 --> B1["AMRFinderPlus / RGI<br/>(one rule per genome)"]
        B1 --> B2[amr_hits.tsv]
        A5 --> B3[Bakta / Prokka]
        B3 --> B4[Panaroo]
    end

    subgraph S3["03_features"]
        B2 --> C1[amr_matrix.npz]
        B4 --> C2[gene_matrix.npz]
        A5 --> C3["unitig-counter<br/>or k-mer counter"]
        C3 --> C4[kmer_matrix.npz]
        C1 & C2 & C4 --> C5[features.npz]
        A5 --> C6["MinHash → Mash distance<br/>→ hierarchical clustering"]
        C6 --> C7[clusters.tsv]
    end

    subgraph S4["04_model"]
        C5 --> D1[nested CV]
        C7 -->|groups| D1
        A2 -->|labels| D1
        D1 --> D2["summary.csv<br/>optimism.csv<br/>leakage.tsv"]
    end

    subgraph S5["05_interpret"]
        D2 --> E1["SHAP / coefficients"]
        C5 --> E1
        E1 --> E2["top_features.tsv<br/>concordance.json"]
    end

    subgraph S6["06_report"]
        D2 --> F1[report.md]
        E2 --> F1
        C7 --> F1
        F1 --> F2["results/&lt;timestamp&gt;_&lt;antibiotic&gt;/"]
    end
```

## Why QC is a Snakemake checkpoint

The set of genomes the pipeline will actually analyse is not known when the DAG
is built: downloads fail, assemblies get rejected. A checkpoint lets Snakemake
re-evaluate the DAG once `genomes_pass.txt` exists, which is what allows one
annotation rule per surviving genome.

## Where the labels enter

Only in stage 04, and only inside the cross-validation loop. Stages 01–03 use
phenotypes for nothing except writing `labels.tsv` and reporting per-cluster
resistance rates. That separation is what makes it safe to run frequency
filtering over the whole collection.

## Two configuration files

`config.yaml` holds pipeline parameters; `workflow/profiles/test/config.yaml`
holds Snakemake's own settings and points the pipeline at `config.test.yaml`
through `--config config_path=…`. Keeping them apart is what lets a profile
switch the entire run to simulated data without touching a single rule.
