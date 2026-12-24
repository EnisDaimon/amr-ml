import glob
import os

import pandas as pd

PHENO = {"resistant":1,"susceptible":0,"intermediate":None,"non-susceptible":None,
         "not defined":None,"":None}

rows = []
for path in sorted(glob.glob("*.tsv")):
    drug = os.path.basename(path)[:-4]
    raw = pd.read_csv(path, sep="\t", dtype={"genome_id": str}, low_memory=False)
    if "resistant_phenotype" not in raw.columns:
        # genome_meta.tsv sits in the same directory and is not a phenotype table.
        print(f"skipping {path}: no resistant_phenotype column")
        continue
    df = raw.copy()
    df["label"] = df["resistant_phenotype"].fillna("").str.strip().str.lower().map(PHENO)
    df = df.dropna(subset=["label"])
    df["label"] = df["label"].astype(int)
    g = df.groupby("genome_id")["label"]
    nuniq, nrows = g.nunique(), g.size()
    labelled = df["genome_id"].nunique()
    conf = int(nuniq.gt(1).sum())
    clean = df[~df["genome_id"].isin(set(nuniq[nuniq > 1].index))]
    clean_r = clean.groupby("genome_id")["label"].first().mean()
    # R rate if every conflicted genome were resolved by majority vote
    maj = df.groupby("genome_id")["label"].mean()
    maj_resolved = (maj > 0.5).astype(int)
    tied = int((maj == 0.5).sum())
    rows.append({
        "drug": drug, "raw_rows": len(raw), "labelled_rows": len(df), "unlabelled_rows": len(raw)-len(df),
        "genomes_labelled": labelled, "rows_per_genome": round(nrows.mean(), 2),
        "max_rows": int(nrows.max()), "single_row_genomes": int((nrows == 1).sum()),
        "conflicted": conf, "conflict_pct": round(100*conf/labelled, 2),
        "surviving": labelled-conf, "clean_R_rate": round(clean_r, 4),
        "all_R_rate_majority": round(maj_resolved.mean(), 4), "tied_genomes": tied,
    })

out = pd.DataFrame(rows).set_index("drug")
pd.set_option("display.width", 250)
print(out.to_string())
