#!/usr/bin/env python3
"""Re-label an existing collection for a second antibiotic.

AMRFinderPlus output does not depend on which drug you are predicting, and
neither do the assemblies, the QC verdicts or the Mash sketches. Annotating 708
real genomes costs about six hours; re-using that work to model a second drug
costs minutes.

What this script does: take a workdir that has already been fetched, downloaded,
QC'd and annotated, fetch phenotypes for a *different* antibiotic, keep the
genomes that carry a usable label for it, and lay out a new workdir whose
assemblies and AMR hits are symlinks back to the original. Snakemake then sees
stages 01 and 02 as satisfied and starts at the feature matrix.

What this buys and what it costs. The genome set is inherited, so the two runs
are directly comparable — a difference between them cannot be a difference in
sampling. But the set was sampled to be class-balanced for the *first* drug, so
the second drug's class balance is whatever it happens to be, and the collection
is conditioned on having a phenotype for the first drug. That is a real
selection effect and belongs in any write-up of the second run.

    python scripts/reuse_collection.py --from config.pilot.yaml --to config.pilot.levo.yaml
"""

from __future__ import annotations

import argparse
import logging
import os
import pathlib
import shutil
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))

import pandas as pd

from amrml.bvbrc import conflicted_genomes, fetch_amr_phenotypes, harmonise_phenotypes
from amrml.config import load_config

LOGGER = logging.getLogger("reuse_collection")

# Stage 01 outputs, in the order Snakemake builds them. Snakemake re-runs a job
# whose input is newer than its output, so these have to end up older than the
# inherited AMR hits — otherwise it would re-annotate all 708 genomes, which is
# the six hours this script exists to avoid.
DEPENDENCY_ORDER = [
    "01_fetch/labels.tsv",
    "01_fetch/phenotypes.tsv",
    "01_fetch/conflicted.tsv",
    "01_fetch/conflicted_sample.txt",
    "01_fetch/downloaded.txt",
    "01_fetch/genomes_pass.txt",
    "01_fetch/conflicted_pass.txt",
    "01_fetch/qc.tsv",
    "01_fetch/qc_failures.tsv",
]


def _link(source: pathlib.Path, target: pathlib.Path) -> None:
    """Point *target* at *source* without copying gigabytes of assemblies."""
    if target.is_symlink() or target.is_file():
        target.unlink()
    elif target.is_dir():
        shutil.rmtree(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    relative = os.path.relpath(source.resolve(), target.parent.resolve())
    target.symlink_to(relative, target_is_directory=source.is_dir())


def _age_before_annotations(target_work: pathlib.Path, hits: pathlib.Path) -> None:
    """Backdate the stage-01 files so the inherited annotations look current.

    The hits themselves are left alone: they are symlinks into the source
    workdir, and touching them would make that run look stale too.
    """
    stamps = [path.stat().st_mtime for path in hits.glob("*.tsv")]
    if not stamps:
        raise SystemExit(f"no annotation hits found in {hits}")
    oldest = min(stamps)
    for offset, relative in enumerate(reversed(DEPENDENCY_ORDER), start=1):
        path = target_work / relative
        if path.exists():
            when = oldest - 60 * offset
            os.utime(path, (when, when))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from", dest="source_config", required=True)
    parser.add_argument("--to", dest="target_config", required=True)
    args = parser.parse_args(argv)

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    source = load_config(args.source_config)
    target = load_config(args.target_config)

    source_work = pathlib.Path(source.get("project.workdir", "work"))
    target_work = pathlib.Path(target.get("project.workdir", "work"))
    if source_work.resolve() == target_work.resolve():
        raise SystemExit("--from and --to must use different workdirs")

    pass_list = source_work / "01_fetch" / "genomes_pass.txt"
    if not pass_list.exists():
        raise SystemExit(f"{pass_list} does not exist — run the source pipeline first")
    inherited = [line.strip() for line in pass_list.read_text().splitlines() if line.strip()]
    LOGGER.info("inheriting %d QC-passed genomes from %s", len(inherited), source_work)

    antibiotic = target.antibiotic
    raw = fetch_amr_phenotypes(int(target.get("data.taxon_id", 573)), antibiotic)
    labels = harmonise_phenotypes(raw, antibiotic)
    kept = labels[labels["genome_id"].isin(inherited)].reset_index(drop=True)
    counts = kept["label"].value_counts().to_dict()
    LOGGER.info(
        "%s: %d of %d inherited genomes carry a label (%s)",
        antibiotic,
        len(kept),
        len(inherited),
        counts,
    )
    minimum = int(target.get("data.min_per_class", 50))
    smallest = min(counts.values(), default=0)
    if smallest < minimum:
        raise SystemExit(
            f"only {smallest} genome(s) in the smaller class, below data.min_per_class={minimum}"
        )

    keep = set(kept["genome_id"])
    (target_work / "01_fetch").mkdir(parents=True, exist_ok=True)
    (target_work / "02_annotate").mkdir(parents=True, exist_ok=True)

    kept.to_csv(target_work / "01_fetch" / "labels.tsv", sep="\t", index=False)
    # Stage 01 declares this file as an output, so leaving it out would make
    # snakemake re-run the fetch it is the point of this script to skip. Scoped
    # to the inherited genomes, like the labels beside it.
    conflicted = conflicted_genomes(raw, antibiotic)
    conflicted = conflicted[conflicted["genome_id"].isin(inherited)]
    conflicted.to_csv(target_work / "01_fetch" / "conflicted.tsv", sep="\t", index=False)
    LOGGER.info(
        "%d inherited genome(s) contradict themselves on %s", len(conflicted), antibiotic
    )
    raw[raw["genome_id"].isin(keep)].to_csv(
        target_work / "01_fetch" / "phenotypes.tsv", sep="\t", index=False
    )

    for name in ("qc.tsv", "qc_failures.tsv"):
        frame = pd.read_csv(source_work / "01_fetch" / name, sep="\t", dtype={"genome_id": str})
        if name == "qc.tsv":
            frame = frame[frame["genome_id"].isin(keep | set(inherited))]
        frame.to_csv(target_work / "01_fetch" / name, sep="\t", index=False)

    # A reused collection carries no prediction stratum. What it inherits is the
    # *source* run's QC-passed genomes, which were that run's labelled set; the
    # genomes that contradict themselves on this drug were never downloaded.
    # Both files are written empty rather than left out, because stage 01
    # declares them and a missing declared output re-runs the fetch this script
    # exists to skip.
    for name in ("conflicted_sample.txt", "conflicted_pass.txt"):
        (target_work / "01_fetch" / name).write_text("", encoding="utf-8")
    if bool(target.get("data.conflicted_stratum", False)):
        LOGGER.warning(
            "%s asks for a prediction stratum, but a reused collection has no "
            "assemblies for one; run the pipeline from stage 01 to get it",
            args.target_config,
        )

    ordered = [genome for genome in inherited if genome in keep]
    (target_work / "01_fetch" / "genomes_pass.txt").write_text("\n".join(ordered) + "\n")
    (target_work / "01_fetch" / "downloaded.txt").write_text("\n".join(ordered) + "\n")

    _link(source_work / "01_fetch" / "genomes", target_work / "01_fetch" / "genomes")
    _link(source_work / "02_annotate" / "hits", target_work / "02_annotate" / "hits")

    # Mash distances depend only on the assemblies and the sketch parameters,
    # so they carry over as well. `cluster_population.py --distances` subsets
    # the matrix to whichever genomes survive the new label.
    distances = source_work / "03_features" / "mash_distances.tsv"
    if distances.exists():
        _link(distances, target_work / "03_features" / "mash_distances.tsv")
        LOGGER.info("re-using the Mash distance matrix; clustering will not re-sketch")

    _age_before_annotations(target_work, source_work / "02_annotate" / "hits")

    LOGGER.info(
        "prepared %s with %d genomes; stages 01 and 02 are satisfied", target_work, len(ordered)
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
