import glob
import os

import pandas as pd

PHENO = {"resistant":1,"susceptible":0,"intermediate":None,"non-susceptible":None,
         "not defined":None,"":None}
KEY = ["laboratory_typing_method","testing_standard","measurement",
       "measurement_sign","measurement_value"]
pd.set_option("display.width", 260)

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
    conflicted = set(nuniq[nuniq > 1].index)
    multi = int((nrows >= 2).sum())
    sub = df[df["genome_id"].isin(conflicted)].copy()
    for c in KEY:
        sub[c] = sub[c].fillna("<NA>").astype(str)
    if len(sub):
        ident = sub.groupby("genome_id").apply(
            lambda x: x[KEY].nunique().sum() == len(KEY), include_groups=False)
        ident_n = int(ident.sum())
    else:
        ident_n = 0
    shape = sub.groupby("genome_id")["label"].agg(["size","sum"]) if len(sub) else pd.DataFrame(columns=["size","sum"])
    ties = int((shape["sum"] * 2 == shape["size"]).sum()) if len(shape) else 0
    res = shape[(shape["sum"] * 2 != shape["size"])] if len(shape) else shape
    res_r = round((res["sum"] > res["size"]/2).mean(), 4) if len(res) else float("nan")
    clean = df[~df["genome_id"].isin(conflicted)].groupby("genome_id")["label"].first()
    rows.append({
        "drug": drug,
        "labelled": df["genome_id"].nunique(),
        "single_row": int((nrows == 1).sum()),
        "multi_row": multi,
        "conflicted": len(conflicted),
        "conflict_of_multi_pct": round(100*len(conflicted)/multi, 2) if multi else float("nan"),
        "identical_metadata": ident_n,
        "ident_pct_of_conflicts": round(100*ident_n/len(conflicted), 1) if conflicted else float("nan"),
        "ties": ties,
        "surviving": df["genome_id"].nunique()-len(conflicted),
        "clean_R": round(clean.mean(), 4),
        "dropped_resolvable_R": res_r,
    })
out = pd.DataFrame(rows).set_index("drug").sort_values("conflict_of_multi_pct")
print(out.to_string())
