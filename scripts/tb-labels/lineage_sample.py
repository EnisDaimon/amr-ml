"""Run TB-Profiler on a seeded random sample of labelled genomes and record what
the lineage call comes back as.

Answers two questions that 24 genomes could not: how often the call is empty,
and how often it disagrees with BV-BRC's species metadata. Writes
``lineage_sample.tsv`` after every genome, so an interrupted run resumes.

Needs TB-Profiler on PATH -- it lives in its own conda env, so point ``--tb-bin``
at that env's ``bin``; see the README on why it must not go into ``amrml-bio``.
Throwaway, like the rest of this directory.
"""
import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from amrml.bvbrc import download_genome  # noqa: E402

#: Only these two map to a binary label; everything else is dropped upstream too.
PHENO = {"resistant": 1, "susceptible": 0}
COLUMNS = ("genome_id", "main_lineage", "n_lineage", "calls", "dr_variants", "error")


def sample_ids(labels_tsv, n, seed):
    raw = pd.read_csv(labels_tsv, sep="\t", dtype={"genome_id": str}, low_memory=False)
    raw["label"] = raw.resistant_phenotype.fillna("").str.strip().str.lower().map(PHENO)
    ids = pd.Series(sorted(raw.dropna(subset=["label"]).genome_id.unique()))
    sys.stderr.write(f"{len(ids)} labelled genomes in {labels_tsv}; sampling {n}\n")
    return list(ids.sample(n=min(n, len(ids)), random_state=seed))


def profile(gid, fasta_dir, out_dir, tb_bin, threads):
    """One genome -> its result row. Returns the parsed JSON, or raises."""
    res = out_dir / "results" / f"{gid}.results.json"
    if not res.exists():
        fna = download_genome(gid, fasta_dir)
        subprocess.run(
            [f"{tb_bin}/tb-profiler", "profile", "--fasta", str(fna),
             "--prefix", gid, "--dir", str(out_dir), "--threads", str(threads)],
            check=True, capture_output=True,
            env={"PATH": f"{tb_bin}:/usr/bin:/bin", "HOME": str(Path.home())},
        )
    return json.loads(res.read_text())


def row_for(gid, payload):
    lineage = payload.get("lineage") or []
    return {
        "genome_id": gid,
        "main_lineage": payload.get("main_lineage") or "",
        "n_lineage": len(lineage),
        "calls": "|".join(x.get("lineage", "") for x in lineage),
        "dr_variants": len(payload.get("dr_variants") or []),
        "error": "",
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("labels_tsv", help="e.g. rifampin.tsv, from fetch.py")
    ap.add_argument("-n", type=int, default=300)
    ap.add_argument("--seed", type=int, default=20261226)
    ap.add_argument("--workdir", default="lineage_run")
    ap.add_argument("--tb-bin", default="/opt/anaconda3/envs/amrml-tb/bin")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--retry-failures", action="store_true",
                    help="re-run only the rows that errored last time")
    args = ap.parse_args(argv)

    work = Path(args.workdir)
    fasta_dir, out_dir = work / "fasta", work / "tbp"
    for d in (fasta_dir, out_dir):
        d.mkdir(parents=True, exist_ok=True)
    table = work / "lineage_sample.tsv"

    if args.retry_failures:
        if not table.exists():
            raise SystemExit(f"{table} does not exist; run without --retry-failures first")
        frame = pd.read_csv(table, sep="\t", dtype={"genome_id": str})
        todo = frame[frame.error.fillna("") != ""].genome_id.tolist()
        sys.stderr.write(f"retrying {len(todo)} failures\n")
    else:
        todo = sample_ids(args.labels_tsv, args.n, args.seed)
        frame = pd.DataFrame(columns=list(COLUMNS))

    for k, gid in enumerate(todo, 1):
        started = time.time()
        try:
            row = row_for(gid, profile(gid, fasta_dir, out_dir, args.tb_bin, args.threads))
        except Exception as exc:  # noqa: BLE001 - a throwaway measurement
            row = {"genome_id": gid, "main_lineage": "", "n_lineage": 0,
                   "calls": "", "dr_variants": 0, "error": str(exc)[:200]}
        frame = pd.concat([frame[frame.genome_id != gid], pd.DataFrame([row])],
                          ignore_index=True)
        frame.to_csv(table, sep="\t", index=False)
        sys.stderr.write(f"[{k}/{len(todo)}] {gid} {row['main_lineage']!r} "
                         f"{'FAILED ' if row['error'] else ''}{time.time() - started:.1f}s\n")
        if args.retry_failures:
            time.sleep(1.0)

    bad = int((frame.error.fillna("") != "").sum())
    sys.stderr.write(f"done: {len(frame)} rows, {bad} still failing -> {table}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
