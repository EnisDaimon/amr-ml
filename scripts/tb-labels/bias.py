import sys

import pandas as pd

PHENO = {"resistant":1,"susceptible":0,"intermediate":None,"non-susceptible":None,
         "not defined":None,"":None}
pd.set_option("display.width", 250)

drug = sys.argv[1]
raw = pd.read_csv(f"{drug}.tsv", sep="\t", dtype={"genome_id": str}, low_memory=False)
df = raw.copy()
df["label"] = df["resistant_phenotype"].fillna("").str.strip().str.lower().map(PHENO)
df = df.dropna(subset=["label"])
df["label"] = df["label"].astype(int)
g = df.groupby("genome_id")["label"]
nuniq, nrows = g.nunique(), g.size()
conflicted = set(nuniq[nuniq > 1].index)

print(f"=== {drug}: conflict structure ===")
sub = df[df["genome_id"].isin(conflicted)]
shape = sub.groupby("genome_id")["label"].agg(["size","sum"])
print(shape.groupby(["size","sum"]).size().rename("genomes").to_string())
print("  (size = labelled rows, sum = how many said R)")
print()

print("--- conflict rate among genomes with >=2 labelled rows ---")
multi = nrows[nrows >= 2].index
print(f"genomes with >=2 rows : {len(multi)}")
print(f"of those, conflicted  : {len(conflicted)}  ({100*len(conflicted)/len(multi):.2f}%)")
print()

print("--- R rate: clean set vs resolvable conflicts (3+ rows, no tie) ---")
clean_lab = df[~df["genome_id"].isin(conflicted)].groupby("genome_id")["label"].first()
print(f"clean genomes         : {len(clean_lab):>6}   R rate {clean_lab.mean():.4f}")
res = shape[(shape["size"] >= 3) & (shape["sum"] != shape["size"] / 2)]
if len(res):
    rmaj = (res["sum"] > res["size"] / 2).astype(int)
    print(f"resolvable conflicts  : {len(res):>6}   R rate {rmaj.mean():.4f} (majority vote)")
ties = shape[shape["sum"] * 2 == shape["size"]]
print(f"exact ties (unlabelable): {len(ties):>4}")
print()

print("--- duplicate rows: are the conflicting rows distinct measurements? ---")
key = ["genome_id","laboratory_typing_method","testing_standard","measurement",
       "measurement_sign","measurement_value"]
d = sub.copy()
for c in key[1:]:
    d[c] = d[c].fillna("<NA>").astype(str)
dupes = d.duplicated(subset=key, keep=False).sum()
print(f"rows in conflicted genomes            : {len(sub)}")
print(f"of those, non-unique on metadata key  : {dupes}")
ident = d.groupby("genome_id").apply(
    lambda x: x[key[1:]].nunique().sum() == len(key[1:]), include_groups=False)
print(f"conflicted genomes where every row carries identical metadata: {int(ident.sum())} / {len(ident)}")
print("  -> same stated method/standard/measurement, opposite phenotype")
