import sys

import pandas as pd

PHENO = {"resistant":1,"susceptible":0,"intermediate":None,"non-susceptible":None,
         "not defined":None,"":None}

path, drug = sys.argv[1], sys.argv[2]
raw = pd.read_csv(path, sep="\t", dtype={"genome_id": str})
print(f"=== {drug} ===")
print(f"raw rows                : {len(raw)}")
print(f"distinct genomes (raw)  : {raw['genome_id'].nunique()}")
print()
print("resistant_phenotype vocabulary:")
print(raw["resistant_phenotype"].fillna("<NA>").value_counts().to_string())
print()

df = raw.copy()
df["label"] = df["resistant_phenotype"].fillna("").str.strip().str.lower().map(PHENO)
df = df.dropna(subset=["label"])
df["label"] = df["label"].astype(int)
print(f"rows with a binary label: {len(df)}")
print(f"genomes with a label    : {df['genome_id'].nunique()}")

g = df.groupby("genome_id")["label"]
nuniq = g.nunique()
nrows = g.size()
conflicted = set(nuniq[nuniq > 1].index)
labelled = df["genome_id"].nunique()
print(f"conflicted genomes      : {len(conflicted)}  ({100*len(conflicted)/labelled:.2f}%)")
print(f"surviving genomes       : {labelled - len(conflicted)}")
print(f"rows per labelled genome: mean {nrows.mean():.2f}  median {nrows.median():.0f}  max {nrows.max()}")
print()

# --- conflict rate conditioned on measurement depth -------------------------
depth = pd.DataFrame({"rows": nrows, "conflict": nuniq.gt(1).astype(int)})
tab = depth.groupby("rows")["conflict"].agg(["size","sum"])
tab["rate_%"] = 100 * tab["sum"] / tab["size"]
print("conflict rate by number of labelled rows for that genome:")
print(tab.head(15).to_string())
print(f"  (genomes with exactly 1 row: {int(tab.loc[1,'size']) if 1 in tab.index else 0})")
print()

# --- who contributes the conflicting rows -----------------------------------
for col in ("laboratory_typing_method","testing_standard"):
    print(f"--- {col} ---")
    v = df[col].fillna("<NA>")
    overall = v.value_counts()
    inconf = v[df["genome_id"].isin(conflicted)].value_counts()
    t = pd.DataFrame({"rows": overall, "rows_in_conflicted_genomes": inconf}).fillna(0).astype(int)
    t["share_%"] = (100 * t["rows_in_conflicted_genomes"] / t["rows"]).round(1)
    print(t.to_string())
    print()

# --- does the method decide the label, among clean genomes? ----------------
clean = df[~df["genome_id"].isin(conflicted)]
print("--- label by method, CLEAN genomes only (one row per genome-method) ---")
cm = clean.drop_duplicates(["genome_id","laboratory_typing_method"])
t = cm.groupby(cm["laboratory_typing_method"].fillna("<NA>"))["label"].agg(["size","mean"])
t.columns = ["genomes","R_rate"]
t["R_rate"] = t["R_rate"].round(4)
print(t.sort_values("genomes", ascending=False).to_string())
print()

# --- within conflicted genomes: which method says R? ------------------------
conf = df[df["genome_id"].isin(conflicted)]
print("--- within CONFLICTED genomes: R rate per method ---")
t = conf.groupby(conf["laboratory_typing_method"].fillna("<NA>"))["label"].agg(["size","mean"])
t.columns = ["rows","R_rate"]
t["R_rate"] = t["R_rate"].round(4)
print(t.sort_values("rows", ascending=False).to_string())
