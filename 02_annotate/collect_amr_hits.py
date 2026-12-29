#!/usr/bin/env python3
"""Stage 02 — merge per-genome hit tables into ``amr_hits.tsv``.

Also writes ``gene_prevalence.tsv``, which is worth reading before any
modelling: if a determinant is present in 99% of the collection it cannot
separate resistant from susceptible, however important it is biologically.

And ``lineage.tsv``, when the per-genome lineage rows exist — only TB-Profiler
produces them. It is written either way, empty if there is nothing to collect,
so stage 03 has one path to read and the workflow one output to declare.
"""

from __future__ import annotations

import argparse
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.annotate import HIT_COLUMNS, LINEAGE_COLUMNS, combine_hits, combine_lineages
from amrml.config import load_config

LOGGER = logging.getLogger("02_annotate")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None)
    parser.add_argument("--hits-dir", required=True)
    parser.add_argument(
        "--lineage-dir",
        default=None,
        help="per-genome lineage rows; defaults to a 'lineage' directory beside --hits-dir",
    )
    parser.add_argument("--fetch-dir", default=None)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    fetch_dir = pathlib.Path(args.fetch_dir) if args.fetch_dir else config.stage_dir("01_fetch")
    outdir = pathlib.Path(args.outdir) if args.outdir else config.stage_dir("02_annotate")
    outdir.mkdir(parents=True, exist_ok=True)

    genome_ids = (fetch_dir / "genomes_pass.txt").read_text(encoding="utf-8").split()
    frames = []
    for path in sorted(pathlib.Path(args.hits_dir).glob("*.tsv")):
        frame = pd.read_csv(path, sep="\t", dtype={"genome_id": str})
        if not frame.empty:
            frames.append(frame)

    hits = combine_hits(frames) if frames else pd.DataFrame(columns=HIT_COLUMNS)
    hits.to_csv(outdir / "amr_hits.tsv", sep="\t", index=False)

    # Prevalence is a property of the labelled collection, so both halves of the
    # fraction have to come from it. `amr_hits.tsv` can also carry the
    # prediction stratum — those genomes are annotated by the same rule — and
    # counting them in the numerator while dividing by the labelled count alone
    # reported prevalences above 1.
    labelled_hits = hits[hits["genome_id"].isin(genome_ids)] if not hits.empty else hits
    if labelled_hits.empty:
        prevalence = pd.DataFrame(columns=["gene_symbol", "genomes", "prevalence"])
    else:
        prevalence = (
            labelled_hits.groupby("gene_symbol", as_index=False)
            .agg(genomes=("genome_id", "nunique"))
            .sort_values("genomes", ascending=False)
        )
        prevalence["prevalence"] = (prevalence["genomes"] / max(len(genome_ids), 1)).round(4)
    prevalence.to_csv(outdir / "gene_prevalence.tsv", sep="\t", index=False)

    lineage_dir = (
        pathlib.Path(args.lineage_dir)
        if args.lineage_dir
        else pathlib.Path(args.hits_dir).parent / "lineage"
    )
    lineage_frames = []
    if lineage_dir.is_dir():
        for path in sorted(lineage_dir.glob("*.tsv")):
            frame = pd.read_csv(path, sep="\t", dtype={"genome_id": str})
            if not frame.empty:
                lineage_frames.append(frame)
    lineage = (
        combine_lineages(lineage_frames)
        if lineage_frames
        else pd.DataFrame(columns=LINEAGE_COLUMNS)
    )
    lineage.to_csv(outdir / "lineage.tsv", sep="\t", index=False)
    if not lineage.empty:
        called = int((lineage["sub_lineage"].fillna("") != "").sum())
        LOGGER.info(
            "lineage: %d/%d genomes carry a call, %d distinct",
            called,
            len(lineage),
            lineage.loc[lineage["sub_lineage"].fillna("") != "", "sub_lineage"].nunique(),
        )

    LOGGER.info(
        "%d hits over %d genomes, %d distinct determinants",
        len(hits),
        hits["genome_id"].nunique() if not hits.empty else 0,
        len(prevalence),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
