"""Fetch genome_amr rows from BV-BRC for one taxon/antibiotic. Throwaway."""
import io
import re
import sys
import time
import urllib.parse
import urllib.request

import pandas as pd

ROOT = "https://p3.theseed.org/services/data_api"
UA = "amr-ml/0.1 (genomics pipeline; +https://github.com/)"
FIELDS = ("genome_id","antibiotic","resistant_phenotype","measurement",
          "measurement_sign","measurement_value","laboratory_typing_method",
          "testing_standard")

def _get(url, retries=4, accept="text/tsv", timeout=180):
    last = None
    for i in range(retries):
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": accept})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            last = e
            sys.stderr.write(f"retry {i}: {e}\n")
            time.sleep(2.0 ** i)
    raise RuntimeError(f"giving up on {url}") from last

def count(core, rql):
    url = f"{ROOT}/{core}/?{rql}&select(genome_id)&limit(1)"
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        h = r.headers.get("Content-Range", "")
    m = re.search(r"/(\d+)\s*$", h)
    return int(m.group(1)) if m else None

def fetch(core, rql, fields, limit):
    frames, offset, page = [], 0, 25_000
    while offset < limit:
        take = min(page, limit - offset)
        url = (f"{ROOT}/{core}/?{rql}&select({','.join(fields)})"
               f"&limit({take},{offset})&http_accept=text/tsv")
        payload = _get(url)
        if not payload.strip():
            break
        f = pd.read_csv(io.BytesIO(payload), sep="\t", dtype={"genome_id": str})
        if f.empty:
            break
        frames.append(f)
        sys.stderr.write(f"  {core}: +{len(f)} rows (offset {offset})\n")
        if len(f) < take:
            break
        offset += take
        time.sleep(0.34)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=list(fields))

if __name__ == "__main__":
    taxon, drug, out = sys.argv[1], sys.argv[2], sys.argv[3]
    rql = f"and(eq(taxon_id,{taxon}),eq(antibiotic,{urllib.parse.quote(drug)}))"
    n = count("genome_amr", rql)
    sys.stderr.write(f"{drug}: {n} rows match\n")
    df = fetch("genome_amr", rql, FIELDS, limit=(n or 0) + 1000)
    df.to_csv(out, sep="\t", index=False)
    sys.stderr.write(f"wrote {len(df)} rows -> {out}\n")
