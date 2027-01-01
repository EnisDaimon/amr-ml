#!/usr/bin/env python3
"""Do BV-BRC's three fluoroquinolone phenotypes agree, and where they do not, why?

Written to settle one open question and answering a different one. The question
was whether the `ofloxacin` gap matters: BV-BRC carries 82,312 ofloxacin
phenotype rows for taxon 1773 and TB-Profiler names no such drug, so a run on
ofloxacin could not be annotated. Measuring it showed the gap is narrow --
ofloxacin and moxifloxacin labels agree on 99.5% of the genomes both call
cleanly, so an ofloxacin run would repeat a moxifloxacin one.

What the same measurement found instead is that `levofloxacin` disagrees with
both of the others on roughly a quarter of the genomes, almost entirely in one
direction: resistant to levofloxacin, susceptible to ofloxacin and moxifloxacin.
Resistance to all three runs through the same gyrA QRDR substitutions -- on the
1,085 genomes of the rifampin run TB-Profiler reported identical variant sets
under `levofloxacin` and `moxifloxacin` for every genome carrying any, without
one exception -- so a rate that differs five-fold between them is a property of
the labels and not of the isolates.

The evidence for which label is wrong is in BV-BRC's own measurement column, so
this script reports it: among rows labelled resistant, the discordant ones sit
at an MIC the WHO critical concentration calls susceptible, and the concordant
ones sit well above it. That evidence covers only the minority of rows carrying
an MIC at all, which the output states rather than hides.

Nothing here fixes anything. It is a reason not to start a TB fluoroquinolone
run on the levofloxacin labels as they stand.

Usage, after `fetch.py` has written the three tables:

    python scripts/tb-labels/fetch.py 1773 ofloxacin ofloxacin.tsv
    python scripts/tb-labels/fetch.py 1773 levofloxacin levofloxacin.tsv
    python scripts/tb-labels/fetch.py 1773 moxifloxacin moxifloxacin.tsv
    python scripts/tb-labels/fluoroquinolones.py . --out fluoroquinolone_labels.summary.json
"""

from __future__ import annotations

import argparse
import json
import logging
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "src"))

import pandas as pd

from amrml.bvbrc import conflicted_genomes, harmonise_phenotypes

LOGGER = logging.getLogger("fluoroquinolones")

DRUGS = ("ofloxacin", "levofloxacin", "moxifloxacin")

#: WHO critical concentration for levofloxacin in *M. tuberculosis*, MGIT,
#: in ug/mL. Used only to classify the MICs this script reports; nothing
#: downstream reads it, and no label is rewritten against it.
LEVOFLOXACIN_CRITICAL_CONCENTRATION = 1.0


def _labels(table: pathlib.Path, drug: str) -> tuple[pd.Series, pd.DataFrame, int]:
    """One binary label per genome, via the pipeline's own harmonisation.

    Deliberately not a private reimplementation: if `harmonise_phenotypes`
    changes, this measurement has to change with it or it stops describing the
    labels a run would actually train on.
    """
    raw = pd.read_csv(table, sep="\t", dtype={"genome_id": str}, low_memory=False)
    clean = harmonise_phenotypes(raw, drug)
    conflicted = conflicted_genomes(raw, drug)
    return clean.set_index("genome_id")["label"], raw, len(conflicted)


def _mic_evidence(raw: pd.DataFrame, genome_ids: set[str]) -> dict:
    """The MIC distribution of the *resistant* rows among these genomes.

    Reported with its own denominator: most BV-BRC rows here carry no
    measurement and no testing standard, so the MIC argument rests on a
    minority and the summary has to say how small it is.
    """
    resistant = raw[
        raw["resistant_phenotype"].astype(str).str.lower().str.startswith("resist")
    ]
    subset = resistant[resistant["genome_id"].isin(genome_ids)]
    mic = pd.to_numeric(subset["measurement_value"], errors="coerce").dropna()
    if mic.empty:
        return {"resistant_rows": int(len(subset)), "rows_with_mic": 0}
    cc = LEVOFLOXACIN_CRITICAL_CONCENTRATION
    return {
        "resistant_rows": int(len(subset)),
        "rows_with_mic": int(len(mic)),
        "mic_median": float(mic.median()),
        "mic_p25": float(mic.quantile(0.25)),
        "mic_p75": float(mic.quantile(0.75)),
        "fraction_at_or_below_critical_concentration": round(float((mic <= cc).mean()), 4),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", help="where fetch.py wrote <drug>.tsv")
    parser.add_argument("--out", required=True, help="summary JSON to write")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")

    directory = pathlib.Path(args.directory)
    labels: dict[str, pd.Series] = {}
    per_drug: dict[str, dict] = {}
    raws: dict[str, pd.DataFrame] = {}
    for drug in DRUGS:
        table = directory / f"{drug}.tsv"
        if not table.exists():
            LOGGER.error("no table at %s; run fetch.py first", table)
            return 1
        label, raw, conflicted = _labels(table, drug)
        labels[drug], raws[drug] = label, raw
        per_drug[drug] = {
            "rows": int(len(raw)),
            "genomes": int(raw["genome_id"].nunique()),
            "clean_genomes": int(len(label)),
            "conflicted_genomes": conflicted,
            "resistance_rate": round(float(label.mean()), 4),
        }
        LOGGER.info("%s: %s", drug, per_drug[drug])

    joined = pd.concat(labels, axis=1).dropna()
    agreement = {
        f"{a}_vs_{b}": round(float((joined[a] == joined[b]).mean()), 4)
        for a, b in (
            ("ofloxacin", "levofloxacin"),
            ("ofloxacin", "moxifloxacin"),
            ("levofloxacin", "moxifloxacin"),
        )
    }

    # The asymmetry is the finding, so both directions are counted rather than
    # one disagreement total: a symmetric disagreement would be noise in all
    # three labels, and this one is not symmetric.
    levo_only_resistant = joined[
        (joined.levofloxacin == 1) & (joined.ofloxacin == 0) & (joined.moxifloxacin == 0)
    ]
    levo_only_susceptible = joined[
        (joined.levofloxacin == 0) & (joined.ofloxacin == 1) & (joined.moxifloxacin == 1)
    ]
    concordant_resistant = joined[(joined.levofloxacin == 1) & (joined.ofloxacin == 1)]

    summary = {
        "taxon_id": 1773,
        "per_drug": per_drug,
        "genomes_clean_for_all_three": int(len(joined)),
        "agreement": agreement,
        "resistance_rate_on_shared_set": {
            drug: round(float(joined[drug].mean()), 4) for drug in DRUGS
        },
        "levofloxacin_discordance": {
            "resistant_only_to_levofloxacin": int(len(levo_only_resistant)),
            "susceptible_only_to_levofloxacin": int(len(levo_only_susceptible)),
            "concordant_resistant": int(len(concordant_resistant)),
        },
        "levofloxacin_critical_concentration": LEVOFLOXACIN_CRITICAL_CONCENTRATION,
        "mic_evidence": {
            "discordant": _mic_evidence(
                raws["levofloxacin"], set(levo_only_resistant.index)
            ),
            "concordant": _mic_evidence(
                raws["levofloxacin"], set(concordant_resistant.index)
            ),
        },
    }

    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(summary, indent=4, sort_keys=True) + "\n", encoding="utf-8")
    LOGGER.info(
        "levofloxacin-only resistant: %d, reverse: %d; discordant MIC median %s "
        "against concordant %s",
        summary["levofloxacin_discordance"]["resistant_only_to_levofloxacin"],
        summary["levofloxacin_discordance"]["susceptible_only_to_levofloxacin"],
        summary["mic_evidence"]["discordant"].get("mic_median"),
        summary["mic_evidence"]["concordant"].get("mic_median"),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
