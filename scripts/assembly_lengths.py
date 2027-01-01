#!/usr/bin/env python3
"""Measure a collection's assembly-length distribution, from the run's own QC table.

`tests/test_tuberculosis_config.py` checks that a profile's
`qc.min_genome_length`/`qc.max_genome_length` window does not reject the species
the profile names. That check needs a median, and the number has to come from
the labelled collection rather than from a reference genome: a reference is one
assembly of one isolate, while the window has to admit the draft assemblies
BV-BRC actually serves, which are longer and more variable.

The median alone would be a thin check, so the summary also carries the range
and the quartiles of the genomes that *passed* QC. Those are what say whether a
window is merely wide enough or wide enough with room to spare.

Usage:
    python scripts/assembly_lengths.py --config config.pseudomonas.yaml \
        --out docs/pseudomonas-figures/assembly_length.summary.json
"""

from __future__ import annotations

import argparse
import json
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.config import load_config

LOGGER = logging.getLogger("lengths")


def slug(species: str) -> str:
    """`Pseudomonas aeruginosa` -> `pseudomonas_aeruginosa`, as the other summaries key."""
    return species.strip().lower().replace(" ", "_")


def summarise(
    qc: pd.DataFrame, species: str, window: tuple[int, int], stratum: bool = False
) -> dict:
    """Length statistics over all sampled genomes and over those that passed QC.

    Both are reported because they answer different questions. The window is
    applied *to* the sampled set, so its own median is the one that says whether
    the window sits over the species at all; the passed set's range is what says
    how much of the window the species actually occupies.
    """
    passed = qc[qc["qc_pass"].astype(bool)]
    lengths = passed["genome_length"]
    low, high = window
    entry = {
        "species": species,
        "sampled_genomes": int(len(qc)),
        "passed_qc_genomes": int(len(passed)),
        "qc_window": {"min": int(low), "max": int(high)},
        "sampled_median": int(qc["genome_length"].median()),
        "passed_median": int(lengths.median()),
        "passed_min": int(lengths.min()),
        "passed_max": int(lengths.max()),
        "passed_p25": int(lengths.quantile(0.25)),
        "passed_p75": int(lengths.quantile(0.75)),
        # How much of the configured window the passing assemblies occupy. A
        # value near 1.0 means the window is doing no work; near 0 means it is
        # far wider than the species needs, which is its own kind of silence.
        "window_occupancy": round(
            (int(lengths.max()) - int(lengths.min())) / (int(high) - int(low)), 4
        ),
    }
    if stratum:
        # Otherwise `passed_qc_genomes` reads as the size of the run's labelled
        # set, which it is not: stage 01 puts the conflicted stratum through the
        # same QC and the same table. Both strata are the same species, so they
        # belong in a length distribution; the count just has to say so.
        entry["counts_include_conflicted_stratum"] = True
    return entry


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--out", required=True, help="summary JSON to write or update")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")

    config = load_config(args.config)
    qc_path = config.stage_dir("01_fetch") / "qc.tsv"
    if not qc_path.exists():
        LOGGER.error("no QC table at %s; the run's working directory is gone", qc_path)
        return 1

    qc = pd.read_csv(qc_path, sep="\t", dtype={"genome_id": str})
    species = config.get("data.species")
    window = (config.get("qc.min_genome_length"), config.get("qc.max_genome_length"))
    if None in window:
        LOGGER.error("%s sets no explicit QC length window", args.config)
        return 1

    out = pathlib.Path(args.out)
    # Merged rather than overwritten, so one file can hold several species the
    # way `mash_distances.summary.json` does.
    existing = json.loads(out.read_text(encoding="utf-8")) if out.exists() else {}
    existing[slug(species)] = summarise(
        qc, species, window, stratum=bool(config.get("data.conflicted_stratum"))
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        json.dumps(existing, indent=4, sort_keys=True) + "\n", encoding="utf-8"
    )

    entry = existing[slug(species)]
    LOGGER.info(
        "%s: %d passed QC, median %d, range %d-%d, window %d-%d",
        species,
        entry["passed_qc_genomes"],
        entry["passed_median"],
        entry["passed_min"],
        entry["passed_max"],
        window[0],
        window[1],
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
