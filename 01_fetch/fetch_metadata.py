#!/usr/bin/env python3
"""Stage 01 — collect genome metadata and AMR phenotypes.

Writes ``genomes.tsv``, ``phenotypes.tsv``, ``labels.tsv``, ``conflicted.tsv``
and ``conflicted_sample.txt`` into the stage directory. The last two are the
genomes that carry no label: the record of all of them, and the sample carried
through the rest of the run when ``data.conflicted_stratum`` is on.  With ``data.source: simulated`` the whole collection — assemblies
included — is generated locally, which is what makes ``--profile test`` run
offline in seconds.
"""

from __future__ import annotations

import argparse
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.bvbrc import (
    conflicted_genomes,
    fetch_amr_phenotypes,
    fetch_metadata_for_genomes,
    harmonise_phenotypes,
)
from amrml.config import load_config
from amrml.drugs import canonical_drug, resolve_synonyms
from amrml.simulate import SimulationSpec, simulate_collection

LOGGER = logging.getLogger("01_fetch")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None, help="path to config.yaml")
    parser.add_argument("--outdir", default=None, help="override the stage directory")
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    config = load_config(args.config)
    outdir = pathlib.Path(args.outdir) if args.outdir else config.stage_dir("01_fetch")
    outdir.mkdir(parents=True, exist_ok=True)
    antibiotic = config.antibiotic
    synonyms = resolve_synonyms(config.get("data.drug_synonyms", None))

    source = config.get("data.source", "bvbrc")
    if source == "simulated":
        spec = SimulationSpec(
            n_genomes=int(config.get("data.simulate.n_genomes", 60)),
            n_lineages=int(config.get("data.simulate.n_lineages", 6)),
            genome_length=int(config.get("data.simulate.genome_length", 24_000)),
            n_contigs=int(config.get("data.simulate.n_contigs", 3)),
            n_accessory_genes=int(config.get("data.simulate.n_accessory_genes", 40)),
            confounded_lineage_effect=float(
                config.get("data.simulate.confounded_lineage_effect", 3.2)
            ),
            conflicted_fraction=float(
                config.get("data.simulate.conflicted_fraction", 0.0)
            ),
            seed=config.seed,
            antibiotic=antibiotic,
        )
        LOGGER.info("simulating %d genomes in %d lineages", spec.n_genomes, spec.n_lineages)
        simulate_collection(spec, outdir)
        phenotypes = pd.read_csv(outdir / "phenotypes.tsv", sep="\t", dtype={"genome_id": str})
    else:
        taxon_id = int(config.require("data.taxon_id"))
        # One visible place where the vocabularies meet. The annotation tools
        # and the phenotype database do not spell every drug the same way —
        # TB-Profiler says `rifampicin` where BV-BRC stores `rifampin`, which
        # matches 0 rows against 151,630 — so the name is canonicalised once,
        # here, and said out loud rather than reconciled quietly further down.
        canonical = canonical_drug(antibiotic, synonyms)
        if canonical != antibiotic.lower():
            LOGGER.info(
                "drug name %r is recorded in BV-BRC as %r; querying and "
                "labelling under the latter",
                antibiotic,
                canonical,
            )
        antibiotic = canonical
        LOGGER.info("querying BV-BRC for taxon %d", taxon_id)
        # Phenotypes first: they define which genomes are worth having at all.
        # The limit has to clear the species' full phenotype count or the
        # collection is sampled from a truncated slice; fetch_amr_phenotypes
        # warns when it does not. E. coli carries ~240k ciprofloxacin rows
        # against K. pneumoniae's ~1.6k, so this is species-dependent.
        phenotypes = fetch_amr_phenotypes(
            taxon_id,
            antibiotic=antibiotic,
            limit=int(config.get("data.phenotype_limit", 1_000_000)),
        )
        phenotypes.to_csv(outdir / "phenotypes.tsv", sep="\t", index=False)

    labels = harmonise_phenotypes(phenotypes, antibiotic, synonyms)

    # The genomes harmonise_phenotypes refuses to label, written before the
    # sample is drawn so the table covers the whole collection and not just the
    # working set. Written unconditionally, header and all, so that a run which
    # produced no conflicts is distinguishable from a run of a version that did
    # not look: an absent file would mean the second, and a downstream stage
    # asking for the stratum would silently get nothing.
    conflicted = conflicted_genomes(phenotypes, antibiotic, synonyms)
    conflicted.to_csv(outdir / "conflicted.tsv", sep="\t", index=False)
    LOGGER.info(
        "%d genome(s) contradict themselves on %s and carry no label; wrote %s",
        len(conflicted),
        antibiotic,
        outdir / "conflicted.tsv",
    )
    if not conflicted.empty:
        # An even split is the case a majority vote would have decided by the
        # rounding rule rather than by evidence, so it is worth naming.
        even = int((conflicted["n_resistant"] == conflicted["n_susceptible"]).sum())
        LOGGER.info(
            "of those, %d are split evenly between resistant and susceptible", even
        )
        overlap = set(conflicted["genome_id"]) & set(labels["genome_id"])
        if overlap:  # pragma: no cover - would mean the two views disagree
            raise SystemExit(
                f"{len(overlap)} genome(s) appear in both labels.tsv and "
                "conflicted.tsv; the two tables are derived from the same rows "
                "and must not intersect"
            )

    # The prediction stratum, when the profile asks for one: a seeded sample of
    # the genomes that carry no label, written as a plain id list because that
    # is what the download and QC steps consume. Written even when the stratum
    # is off, empty, so that every run has the same stage-01 outputs and the
    # workflow needs no branch — the same reason `conflicted.tsv` is
    # unconditional.
    stratum: list[str] = []
    if bool(config.get("data.conflicted_stratum", False)) and not conflicted.empty:
        want = int(config.get("data.conflicted_max", 500))
        pool = conflicted.sort_values("genome_id")
        stratum = (
            pool.sample(min(len(pool), want), random_state=config.seed)["genome_id"]
            .sort_values()
            .tolist()
        )
        LOGGER.info(
            "prediction stratum: carrying %d of %d unlabellable genomes (seed %d)",
            len(stratum),
            len(conflicted),
            config.seed,
        )
    (outdir / "conflicted_sample.txt").write_text(
        "\n".join(stratum) + ("\n" if stratum else ""), encoding="utf-8"
    )

    minimum = int(config.get("data.min_per_class", 0))
    counts = labels["label"].value_counts().to_dict()
    LOGGER.info("labels for %s: %s", antibiotic, counts)
    if minimum and min(counts.get(0, 0), counts.get(1, 0)) < minimum:
        raise SystemExit(
            f"too few genomes per class for {antibiotic}: {counts} "
            f"(data.min_per_class={minimum}). Pick another antibiotic or lower the threshold."
        )

    if source != "simulated":
        # Draw the working set from the labelled genomes, balanced across
        # classes, then fetch metadata for exactly those. Over-sample so that
        # genomes failing QC later do not starve the target size.
        target = int(config.get("data.max_genomes", 5_000))
        surplus = float(config.get("data.sample_surplus", 1.5))
        wanted = min(len(labels), int(round(target * surplus)))
        per_class = max(1, wanted // 2)
        rng = config.seed
        sampled = (
            labels.groupby("label", group_keys=False)
            .apply(lambda part: part.sample(min(len(part), per_class), random_state=rng))
            .reset_index(drop=True)
        )
        # Shuffle: the groupby above emits one class then the other, and any
        # later head-N over this file would silently skew the class balance.
        sampled = sampled.sample(frac=1.0, random_state=rng).reset_index(drop=True)
        LOGGER.info(
            "sampled %d of %d labelled genomes (target %d, surplus %.1fx)",
            len(sampled),
            len(labels),
            target,
            surplus,
        )
        # Metadata for the stratum too, in the same query: `run_qc` reads its
        # CheckM columns from this table, and a genome with no row there passes
        # the contamination filter by default. Scoring a stratum held to a
        # weaker QC bar than the training set would make any difference between
        # them unreadable.
        genomes = fetch_metadata_for_genomes(sampled["genome_id"].tolist() + stratum)
        order = {gid: i for i, gid in enumerate(sampled["genome_id"])}
        if stratum:
            returned = set(genomes["genome_id"])
            dropped = [gid for gid in stratum if gid not in returned]
            if dropped:
                LOGGER.warning(
                    "%d stratum genome(s) have no metadata and are dropped from it",
                    len(dropped),
                )
                stratum = [gid for gid in stratum if gid in returned]
                (outdir / "conflicted_sample.txt").write_text(
                    "\n".join(stratum) + ("\n" if stratum else ""), encoding="utf-8"
                )
        labels = labels[labels["genome_id"].isin(genomes["genome_id"])].copy()
        labels = labels.sort_values(by="genome_id", key=lambda c: c.map(order)).reset_index(
            drop=True
        )
        LOGGER.info(
            "metadata returned for %d genomes; %s",
            len(genomes),
            labels["label"].value_counts().to_dict(),
        )
        genomes.to_csv(outdir / "genomes.tsv", sep="\t", index=False)

    labels.to_csv(outdir / "labels.tsv", sep="\t", index=False)
    LOGGER.info("wrote %s", outdir / "labels.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
