"""What is actually in the taxon-1773 collection.

Two things the fetch cannot tell you and the `species` column actively hides:
how much of the collection is *M. tuberculosis sensu stricto* rather than
another MTBC member, and how many genomes are filed under a strain-level taxon
rather than the species node.

Reads ``genome_meta.tsv`` (from ``fetchmeta.py``) in the working directory and
resolves every distinct ``taxon_id`` against BV-BRC's own ``taxonomy`` core. The
membership call is read off each taxon's recorded lineage -- the child of 1773
it descends through -- so nothing here pattern-matches on names or relies on a
hand-kept list of MTBC taxon ids. Throwaway, like the rest of this directory.
"""
import io
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch import ROOT, _get  # noqa: E402

TAX_FIELDS = ("taxon_id", "taxon_name", "taxon_rank", "lineage_ids", "lineage_names")
MTB = 1773


def resolve(taxon_ids, chunk=150):
    """taxonomy rows for these ids, in chunks short enough for the URL."""
    ids = sorted({int(t) for t in taxon_ids})
    frames = []
    for i in range(0, len(ids), chunk):
        part = ids[i:i + chunk]
        rql = "in(taxon_id,({}))".format(",".join(str(t) for t in part))
        url = (f"{ROOT}/taxonomy/?{rql}&select({','.join(TAX_FIELDS)})"
               f"&limit({len(part)})&http_accept=text/tsv")
        payload = _get(url)
        if payload.strip():
            frames.append(pd.read_csv(io.BytesIO(payload), sep="\t"))
        sys.stderr.write(f"  taxonomy: {i + len(part)}/{len(ids)}\n")
        time.sleep(0.34)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def _split(value):
    """BV-BRC joins lineages with ';' -- measured, not assumed; see the README."""
    return [p for p in str(value).split(";") if p.strip()] if isinstance(value, str) else []


def child_of_mtb(row):
    """The name of the taxon directly below 1773 that this taxon descends from.

    Empty when the taxon *is* 1773, so a genome filed at the species node is
    distinguishable from one filed under a subspecies or a strain.
    """
    ids, names = _split(row.lineage_ids), _split(row.lineage_names)
    if len(ids) != len(names):
        return "<lineage mismatch>"
    try:
        i = ids.index(str(MTB))
    except ValueError:
        return "<outside 1773>"
    return names[i + 1] if i + 1 < len(names) else ""


def main():
    meta = pd.read_csv("genome_meta.tsv", sep="\t", dtype={"genome_id": str},
                       low_memory=False)
    dupes = len(meta) - meta.genome_id.nunique()
    meta = meta.drop_duplicates("genome_id")
    print(f"genomes: {len(meta)} ({dupes} duplicated rows dropped)")
    print(f"distinct taxon_id: {meta.taxon_id.nunique()}")
    print(f"'species' field distinct values: {sorted(meta.species.dropna().unique())}")
    print()

    tax = resolve(meta.taxon_id.dropna().unique())
    tax["child"] = tax.apply(child_of_mtb, axis=1)
    missing = set(meta.taxon_id.dropna().astype(int)) - set(tax.taxon_id)
    if missing:
        print(f"!! {len(missing)} taxon ids absent from the taxonomy core: "
              f"{sorted(missing)[:10]}")
        print()

    # Rank the children themselves, so a subspecies ("variant bovis") can be told
    # apart from a strain ("H37Rv") without reading the names.
    kids = sorted({c for c in tax.child if c and not c.startswith("<")})
    kid_ids = {}
    for _, r in tax.iterrows():
        ids, names = _split(r.lineage_ids), _split(r.lineage_names)
        if len(ids) == len(names) and str(MTB) in ids:
            i = ids.index(str(MTB))
            if i + 1 < len(ids):
                kid_ids[names[i + 1]] = int(ids[i + 1])
    kid_rank = {}
    if kid_ids:
        by_id = resolve(kid_ids.values())
        rank_of = dict(zip(by_id.taxon_id, by_id.taxon_rank, strict=False))
        kid_rank = {name: rank_of.get(tid, "?") for name, tid in kid_ids.items()}

    m = meta.merge(tax[["taxon_id", "taxon_name", "taxon_rank", "child"]],
                   on="taxon_id", how="left")
    m["child"] = m.child.fillna("<unresolved>")
    m["kind"] = [
        "at the species node" if c == ""
        else ("under a strain of M. tuberculosis" if kid_rank.get(c) == "strain"
              else f"{kid_rank.get(c, 'unknown rank')}: {c}")
        for c in m.child
    ]

    print("--- what the genome's taxon descends through, below M. tuberculosis ---")
    t = m.kind.value_counts().rename("genomes").to_frame()
    t["%"] = (100 * t.genomes / len(m)).round(2)
    print(t.head(20).to_string())
    print()

    print("--- the genome's own taxon rank ---")
    t = m.taxon_rank.fillna("<NA>").value_counts().rename("genomes").to_frame()
    t["%"] = (100 * t.genomes / len(m)).round(2)
    print(t.to_string())
    print()

    print("--- every non-strain child of 1773 present, with its genome count ---")
    for c in sorted(kids):
        if kid_rank.get(c) == "strain":
            continue
        print(f"  {kid_rank.get(c, '?'):<12} {c:<52} {int((m.child == c).sum())}")
    print()

    print("--- assembly quality (median), species node vs the rest ---")
    num = ["contigs", "genome_length", "contig_n50", "checkm_completeness",
           "checkm_contamination"]
    grp = m.child.map(lambda c: "species node" if c == "" else "below the species")
    print(m.groupby(grp)[num].median().round(2).to_string())


if __name__ == "__main__":
    main()
