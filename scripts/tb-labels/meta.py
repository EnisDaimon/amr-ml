import sys

import pandas as pd

PHENO = {"resistant":1,"susceptible":0,"intermediate":None,"non-susceptible":None,
         "not defined":None,"":None}
pd.set_option("display.width", 260)
drug = sys.argv[1]

raw = pd.read_csv(f"{drug}.tsv", sep="\t", dtype={"genome_id": str}, low_memory=False)
df = raw.copy()
df["label"] = df["resistant_phenotype"].fillna("").str.strip().str.lower().map(PHENO)
df = df.dropna(subset=["label"])
df["label"] = df["label"].astype(int)
g = df.groupby("genome_id")["label"]
nuniq, nrows = g.nunique(), g.size()
conflicted = set(nuniq[nuniq > 1].index)

meta = pd.read_csv("genome_meta.tsv", sep="\t", dtype={"genome_id": str}, low_memory=False)
status = pd.DataFrame({
    "genome_id": nrows.index,
    "group": ["conflicted" if i in conflicted else "clean" for i in nrows.index],
    "rows": nrows.values,
})
m = status.merge(meta, on="genome_id", how="left")
print(f"=== {drug}: metadata of conflicted vs clean ===")
print(f"labelled genomes matched to metadata: {m['genome_name'].notna().sum()} / {len(m)}")
print()

for col in ("isolation_country","collection_year","genome_status","host_name"):
    t = pd.crosstab(m[col].fillna("<NA>"), m["group"])
    if "conflicted" not in t:
        continue
    t["total"] = t.sum(axis=1)
    t["conflict_%"] = (100*t["conflicted"]/t["total"]).round(1)
    t = t[t["total"] >= 200].sort_values("total", ascending=False)
    print(f"--- {col} (groups with >=200 genomes) ---")
    print(t.head(14).to_string())
    print()

num = ["contigs","genome_length","contig_n50","checkm_completeness","checkm_contamination"]
print("--- assembly quality, median by group ---")
print(m.groupby("group")[num].median().to_string())
print()
print("--- genomes with >=2 labelled rows only, conflict share by country ---")
mm = m[m["rows"] >= 2]
t = pd.crosstab(mm["isolation_country"].fillna("<NA>"), mm["group"])
t["total"] = t.sum(axis=1)
t["conflict_%"] = (100*t["conflicted"]/t["total"]).round(1)
print(t[t["total"] >= 200].sort_values("total", ascending=False).head(14).to_string())
