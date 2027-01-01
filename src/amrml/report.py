"""Figures and the versioned Markdown report.

Charting conventions used throughout:

* Model identity is carried by colour **and** line style, so the figures survive
  colour-vision deficiency, greyscale printing and photocopied supplements.
* The cross-validation scheme is a separate panel rather than a separate
  colour — the comparison the reader must make is within a panel, not across a
  legend.
* Every figure has a table counterpart in ``report.md``; no number exists only
  as a pixel.
"""

from __future__ import annotations

import json
import logging
import os
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402 - must follow the backend selection
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import MaxNLocator  # noqa: E402
from sklearn.metrics import (  # noqa: E402
    average_precision_score,
    precision_recall_curve,
    roc_auc_score,
    roc_curve,
)

LOGGER = logging.getLogger(__name__)

#: Categorical slots 1-3 of the reference palette, validated for all pairs.
SERIES_COLORS = {
    "logistic_regression": "#257de0",
    "gradient_boosting": "#f47230",
    "known_genes": "#00b894",
    "majority": "#666666",
}
SERIES_STYLES = {
    "logistic_regression": "-",
    "gradient_boosting": "--",
    "known_genes": "-.",
    "majority": ":",
}
TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
GRID = "#e6e6e6"
SURFACE = "#ffffff"

SCHEME_TITLES = {
    "random": "Random K-fold (leaky)",
    "phylogeny_aware": "Phylogeny-aware (grouped by lineage)",
    "leave_one_cluster_out": "Leave-one-lineage-out",
}


def apply_style() -> None:
    """Recessive axes, readable text, white surface."""
    plt.rcParams.update(
        {
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "axes.edgecolor": GRID,
            "axes.labelcolor": TEXT_PRIMARY,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "axes.linewidth": 0.8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "grid.color": GRID,
            "grid.linewidth": 0.8,
            "text.color": TEXT_PRIMARY,
            "xtick.color": TEXT_SECONDARY,
            "ytick.color": TEXT_SECONDARY,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.frameon": False,
            "legend.fontsize": 9,
            "font.size": 10,
            "figure.dpi": 150,
            "savefig.bbox": "tight",
        }
    )


def _legend(ax, loc: str):
    """Legend with a surface-coloured backing, so it stays readable over marks."""
    return ax.legend(
        loc=loc,
        frameon=True,
        facecolor=SURFACE,
        edgecolor="none",
        framealpha=0.85,
    )


def _series_style(model: str) -> dict:
    return {
        "color": SERIES_COLORS.get(model, "#6a4ce2"),
        "linestyle": SERIES_STYLES.get(model, "-"),
        "linewidth": 2.0,
    }


def _panels(schemes: list[str], width_each: float = 4.6, height: float = 4.2):
    fig, axes = plt.subplots(
        1, len(schemes), figsize=(width_each * len(schemes), height), squeeze=False
    )
    return fig, list(axes[0])


def plot_roc(predictions: pd.DataFrame, path: str | Path) -> Path:
    """ROC curve per model, one panel per cross-validation scheme."""
    apply_style()
    schemes = list(dict.fromkeys(predictions["scheme"]))
    fig, axes = _panels(schemes)

    for ax, scheme in zip(axes, schemes):
        panel = predictions[predictions["scheme"] == scheme]
        for model in dict.fromkeys(panel["model"]):
            subset = panel[panel["model"] == model]
            if subset["y_true"].nunique() < 2:
                continue
            fpr, tpr, _ = roc_curve(subset["y_true"], subset["y_score"])
            auc = roc_auc_score(subset["y_true"], subset["y_score"])
            ax.plot(
                fpr,
                tpr,
                label=f"{model.replace('_', ' ')} — AUC {auc:.3f}",
                **_series_style(model),
            )
        ax.plot([0, 1], [0, 1], color=GRID, linewidth=1.2, linestyle=(0, (4, 4)), zorder=0)
        ax.set_title(SCHEME_TITLES.get(scheme, scheme))
        ax.set_xlabel("False positive rate")
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        ax.grid(True, alpha=0.6)
        _legend(ax, "lower right")
    axes[0].set_ylabel("True positive rate (sensitivity)")

    fig.suptitle("Out-of-fold ROC by cross-validation scheme", fontsize=12, y=1.06)
    # The curve pools every out-of-fold prediction, while the tables average
    # per-fold AUROCs. The two differ, sometimes a lot, and saying so here stops
    # a reader concluding that one of the numbers is wrong.
    fig.text(
        0.5,
        0.99,
        "curves pool all out-of-fold predictions; tables report the mean over folds",
        ha="center",
        fontsize=8.5,
        color=TEXT_SECONDARY,
    )
    return _save(fig, path)


def plot_pr(predictions: pd.DataFrame, path: str | Path) -> Path:
    """Precision-recall curve per model, one panel per scheme.

    PR is the more honest view when resistance is rare, since it ignores the
    true negatives that inflate ROC on imbalanced collections.
    """
    apply_style()
    schemes = list(dict.fromkeys(predictions["scheme"]))
    fig, axes = _panels(schemes)

    for ax, scheme in zip(axes, schemes):
        panel = predictions[predictions["scheme"] == scheme]
        for model in dict.fromkeys(panel["model"]):
            subset = panel[panel["model"] == model]
            if subset["y_true"].nunique() < 2:
                continue
            precision, recall, _ = precision_recall_curve(subset["y_true"], subset["y_score"])
            ap = average_precision_score(subset["y_true"], subset["y_score"])
            ax.plot(
                recall,
                precision,
                label=f"{model.replace('_', ' ')} — AP {ap:.3f}",
                **_series_style(model),
            )
        prevalence = float(panel["y_true"].mean()) if len(panel) else 0.0
        ax.axhline(prevalence, color=GRID, linewidth=1.2, linestyle=(0, (4, 4)), zorder=0)
        ax.annotate(
            f"prevalence {prevalence:.2f}",
            xy=(0.02, prevalence),
            xytext=(0.02, prevalence + 0.03),
            color=TEXT_SECONDARY,
            fontsize=8,
        )
        ax.set_title(SCHEME_TITLES.get(scheme, scheme))
        ax.set_xlabel("Recall")
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        ax.grid(True, alpha=0.6)
        _legend(ax, "lower left")
    axes[0].set_ylabel("Precision")

    fig.suptitle("Out-of-fold precision-recall by scheme", fontsize=12, y=1.06)
    fig.text(
        0.5,
        0.99,
        "curves pool all out-of-fold predictions; tables report the mean over folds",
        ha="center",
        fontsize=8.5,
        color=TEXT_SECONDARY,
    )
    return _save(fig, path)


def plot_optimism(gap: pd.DataFrame, path: str | Path, metric: str = "AUROC") -> Path:
    """Paired dot plot of random vs phylogeny-aware scores, one row per model.

    The length of the connector *is* the optimism, which is the number the
    project is making a claim about.
    """
    apply_style()
    if gap.empty:
        return _save(plt.figure(figsize=(6, 2)), path)

    fig, ax = plt.subplots(figsize=(7.4, 0.85 * len(gap) + 2.2))
    y_positions = np.arange(len(gap))

    for y, row in zip(y_positions, gap.itertuples(index=False)):
        ax.plot(
            [row.phylogeny_aware, row.random],
            [y, y],
            color=GRID,
            linewidth=2.0,
            solid_capstyle="round",
            zorder=1,
        )
        ax.scatter(
            row.random, y, s=90, color="#f47230", zorder=2, marker="o", edgecolor=SURFACE, linewidth=1.5
        )
        ax.scatter(
            row.phylogeny_aware, y, s=90, color="#257de0", zorder=2, marker="D", edgecolor=SURFACE, linewidth=1.5
        )
        ax.annotate(
            f"−{row.optimism:.3f}",
            xy=((row.random + row.phylogeny_aware) / 2, y),
            xytext=(0, 11),
            textcoords="offset points",
            ha="center",
            fontsize=9,
            color=TEXT_PRIMARY,
        )

    ax.scatter([], [], s=90, color="#f47230", marker="o", label="Random K-fold")
    ax.scatter([], [], s=90, color="#257de0", marker="D", label="Phylogeny-aware")

    ax.set_yticks(y_positions)
    ax.set_yticklabels([model.replace("_", " ") for model in gap["model"]])
    # Padding keeps the rows off the axes, and inverting puts the largest
    # optimism at the top, where a reader starts.
    ax.set_ylim(len(gap) - 0.5, -0.5)
    ax.set_xlabel(f"{metric} (mean over outer folds)")
    ax.set_xlim(0.4, 1.02)
    ax.axvline(0.5, color=GRID, linewidth=1.2, linestyle=(0, (4, 4)), zorder=0)
    ax.annotate(
        "chance",
        xy=(0.5, 1.0),
        xycoords=("data", "axes fraction"),
        xytext=(0, 4),
        textcoords="offset points",
        color=TEXT_SECONDARY,
        fontsize=8,
        ha="center",
    )
    ax.grid(True, axis="x", alpha=0.6)
    ax.set_axisbelow(True)
    # Outside the data area: the rows reach the left edge, so an inset legend
    # would sit on top of them.
    ax.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.09),
        ncols=2,
        frameon=False,
    )
    fig.suptitle(f"How much {metric} was population structure", fontsize=12, y=1.10)
    return _save(fig, path)


def plot_cluster_sizes(clusters: pd.DataFrame, path: str | Path) -> Path:
    """Distribution of lineage cluster sizes.

    A long tail of singletons with one or two very large clusters is the
    signature of a database full of outbreak isolates — and the reason grouped
    folds are needed in the first place.
    """
    apply_style()
    sizes = clusters.groupby("cluster").size().sort_values(ascending=False)
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    ax.bar(
        np.arange(len(sizes)),
        sizes.to_numpy(),
        color="#257de0",
        width=0.72,
    )
    ax.set_xlabel(f"Lineage cluster (n={len(sizes)}, ordered by size)")
    ax.set_ylabel("Genomes")
    ax.set_xlim(-0.7, len(sizes) - 0.3)
    # Cluster positions are integers; let matplotlib's locator pick a readable
    # subset of them rather than inventing fractional ticks past the last bar.
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.grid(True, axis="y", alpha=0.6)
    ax.set_axisbelow(True)
    if len(sizes):
        ax.annotate(
            f"largest cluster: {int(sizes.iloc[0])} genomes "
            f"({sizes.iloc[0] / sizes.sum():.0%} of the collection)",
            xy=(0, sizes.iloc[0]),
            xytext=(10, -6),
            textcoords="offset points",
            fontsize=9,
            color=TEXT_PRIMARY,
            va="top",
            ha="left",
        )
    ax.set_title("Population structure of the collection", pad=10)
    return _save(fig, path)


def _save(fig, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)
    LOGGER.info("wrote %s", path)
    return path


# --------------------------------------------------------------------------- #
# Report assembly
# --------------------------------------------------------------------------- #

def git_revision() -> str:
    """Short commit hash of the working tree, or ``"unknown"``."""
    try:
        return subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):  # pragma: no cover
        return "unknown"


def make_results_dir(root: str | Path, antibiotic: str) -> Path:
    """Create ``results/<utc-timestamp>_<antibiotic>/`` and refresh ``latest``.

    Results are never overwritten in place: every run is its own directory, and
    ``results/latest`` points at the most recent one.
    """
    root = Path(root)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    target = root / f"{stamp}_{antibiotic}"
    target.mkdir(parents=True, exist_ok=True)

    latest = root / "latest"
    if latest.is_symlink() or latest.exists():
        try:
            latest.unlink()
        except OSError:  # pragma: no cover - e.g. a real directory on Windows
            return target
    try:
        latest.symlink_to(target.name)
    except OSError:  # pragma: no cover - filesystems without symlinks
        LOGGER.warning("could not create results/latest symlink")
    return target


def environment_record() -> dict[str, str]:
    """Provenance stamped into every report.

    The analysis versions were recorded from the start; the engine was not, and
    that omission cost real work. The project's first four runs record
    ``python: 3.13.9``, and reconstructing which Snakemake produced them had to
    be done by elimination — ``snakemake=8.30.0`` caps Python below 3.13, so it
    cannot have been the one, which leaves 9.x or a direct
    ``scripts/run_pipeline.py`` invocation and no way to tell which. Since
    ``Snakefile`` sets ``PY = sys.executable``, the engine's interpreter is the
    one that runs every stage script, so the engine is part of the result and
    belongs in the record.
    """
    versions = {}
    for module in ("numpy", "pandas", "sklearn", "scipy", "matplotlib"):
        try:
            versions[module] = __import__(module).__version__
        except Exception:  # pragma: no cover - defensive
            versions[module] = "unavailable"

    # Imported rather than asked of the runner, so that it describes the
    # interpreter this stage actually ran under. "absent" is a finding, not a
    # failure: it means the stage ran in an interpreter with no Snakemake in
    # it, which is what a direct `scripts/run_pipeline.py` run looks like.
    try:
        import snakemake  # noqa: PLC0415 - optional, and only needed here

        versions["snakemake"] = snakemake.__version__
    except Exception:
        versions["snakemake"] = "absent"

    return {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "git_revision": git_revision(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        # Set by whichever entry point launched the run — `Snakefile` or
        # `scripts/run_pipeline.py` — and inherited by every stage subprocess.
        # "unknown" means a stage script was invoked by hand.
        "runner": os.environ.get("AMRML_RUNNER", "unknown"),
        **{f"version_{k}": v for k, v in versions.items()},
    }


def _tidy(frame: pd.DataFrame) -> pd.DataFrame:
    """Render whole numbers as whole numbers.

    Counts arrive as floats after a groupby or a JSON round-trip, and a table
    reading ``120.0000 genomes`` makes every other figure on the page look less
    trustworthy than it is.
    """
    out = frame.copy()
    for column in out.columns:
        values = out[column]
        if values.dtype.kind == "f" and values.notna().all() and (values % 1 == 0).all():
            out[column] = values.astype("int64")
    return out



def _unexplained_preamble(concordance: dict) -> str:
    """Introduce `unexplained_top_features` without overstating the test.

    "Map to nothing known" is only true where features were mapped.  Without a
    reference the list is everything whose *name* does not contain a curated
    symbol, which is a far weaker filter: a k-mer or a gene the curated list
    simply does not name lands in it, and calling that unexplained invites the
    reader to hunt for novelty that was never ruled out.
    """
    tail = (
        "These are the rows worth a second look — occasionally a novel "
        "association, far more often a lineage marker that survived grouping:"
    )
    if concordance.get("reference_mapped"):
        return "High-importance features that map to nothing known are listed below. " + tail
    return (
        "The high-importance features whose names carry no curated gene symbol "
        "are listed below. With no reference FASTA configured nothing was "
        "aligned, so this is a name test and not a mapping: a feature here is "
        "one the curated list does not name, which is weaker than one shown to "
        "match nothing known. " + tail
    )


def _recovered_determinants_line(concordance: dict) -> str:
    """Report recovered determinants without implying the model found nothing.

    ``recovered_genes`` comes from the ``maps_to`` column, which is filled by
    aligning features against a reference FASTA.  Configure no reference and
    the column is empty for every row, so the list is empty too — and the line
    this replaces printed ``Recovered determinants: `none` `` directly beneath a
    nonzero count of features matching a known mechanism.  Every run in this
    project so far configures no reference, so every report has carried that
    contradiction.

    Three states, said apart: the reference was aligned against and something
    matched, it was aligned against and nothing did, or it was never there.
    """
    recovered = [gene for gene in concordance.get("recovered_genes", []) if gene]
    if recovered:
        return f"Recovered determinants: `{', '.join(recovered)}`"

    mapped = concordance.get("reference_mapped")
    if mapped is None:
        return (
            "Recovered determinants: none listed. This run predates the field "
            "that records whether features were aligned against a reference at "
            "all, so an empty list here cannot be read either way."
        )
    if mapped:
        return (
            "Recovered determinants: none. Features were aligned against the "
            "configured reference and no top feature matched a curated gene."
        )

    by_name = [gene for gene in concordance.get("matched_genes_by_name", []) if gene]
    line = (
        "Recovered determinants: not measured. No reference FASTA is "
        "configured, so features were never aligned against one and there is "
        "nothing for this list to be built from — it is empty because the "
        "question was not asked, not because nothing was found."
    )
    if by_name:
        line += (
            " The curated genes matched by feature name are "
            f"`{', '.join(by_name)}`, which is a weaker claim: the symbol is in "
            "the feature's name, not the sequence in the gene."
        )
    return line


def _concordance_caveat(concordance: dict) -> str:
    """One sentence reconciling the curated count with the rank and the share.

    Written because the two disagree often enough to be the normal case rather
    than the exception.  The count is taken over a fixed window; when most of
    that window has importance exactly zero, the count falls however well the
    model did.  Rather than drop the count or quietly redefine it, the report
    says which of the numbers is load-bearing, using the run's own figures.
    """
    rank = concordance.get("known_mechanism_best_rank")
    share = concordance.get("known_mechanism_importance_share")
    scored = concordance.get("scored_features")
    signal = concordance.get("signal_features")
    top_n = concordance.get("top_n")

    if rank is None or share is None:
        return (
            "No curated feature carries any importance in this run: the share "
            "is 0 and there is no rank to report, which is undefined rather "
            "than last. Either the curated list does not cover this drug's "
            "mechanism, or the model found none of it."
        )

    sentence = (
        f"The highest-ranked curated feature is rank {rank} of {scored} scored "
        f"features, and curated features carry {share:.1%} of the model's "
        f"positive importance mass."
    )
    if isinstance(signal, int) and isinstance(top_n, int) and signal < top_n:
        sentence += (
            f" Only {signal} features carry any importance at all, so the "
            f"curated fraction above is taken over a window of {top_n} rows of "
            f"which at least {top_n - signal} are importance 0.0; it measures "
            "the size of that window, not the model."
        )
    return sentence


def _importance_columns(importance: pd.DataFrame) -> pd.DataFrame:
    """Pick the importance columns worth printing.

    ``maps_to`` is only populated when a reference FASTA is configured; left in
    without one it renders as a column of ``nan``, which reads like a failure
    rather than a feature that was never switched on.
    """
    columns = ["feature", "importance", "direction"]
    if "maps_to" in importance.columns:
        # An all-missing column is float64, so it cannot be filled with "".
        values = importance["maps_to"].dropna().astype(str).str.strip()
        if values.ne("").any():
            columns.append("maps_to")
    missing = [column for column in columns if column not in importance.columns]
    return importance if missing else importance[columns]

def _table(frame: pd.DataFrame, max_rows: int = 40, transpose: bool = False) -> str:
    if frame is None or frame.empty:
        return "_no rows_\n"
    if transpose:
        tidy = _tidy(frame.head(1)).T.reset_index()
        tidy.columns = ["field", "value"]
        return tidy.to_markdown(index=False) + "\n"

    shown = _tidy(frame.head(max_rows))
    # tabulate applies a scalar floatfmt to integer columns too, so a cluster
    # id renders as `71.0000`. Give it one format per column instead.
    floatfmt = ["g" if dtype.kind in "iub" else ".4f" for dtype in shown.dtypes]
    # A string column is left to tabulate verbatim. It numparses anything that
    # looks like a number and then applies that column's float format, which
    # turned the genome ids `1773.41410` and `1773.4141` into one printed
    # `1773.4141` — two genomes, one unresolvable accession. A BV-BRC id is a
    # name that happens to contain a dot, not a quantity.
    text_columns = [
        position for position, dtype in enumerate(shown.dtypes) if dtype.kind == "O"
    ]
    # And a blank cell in such a column prints as `nan`, which in a column of
    # laboratory methods reads as a method that failed rather than one that was
    # never recorded. `dropna(axis=1)` upstream only removes a column that is
    # empty the whole way down.
    for column in shown.columns[text_columns]:
        shown[column] = shown[column].fillna("")
    body = shown.to_markdown(
        index=False, floatfmt=floatfmt, disable_numparse=text_columns
    )
    if len(frame) > max_rows:
        body += f"\n\n_{len(frame) - max_rows} further row(s) omitted._"
    return body + "\n"


#: The columns worth reading inline; the rest stay in ``summary.csv``.
SUMMARY_COLUMNS = [
    "model",
    "scheme",
    "auroc_mean",
    "auroc_std",
    "auprc_mean",
    "balanced_accuracy_mean",
    "sensitivity_mean",
    "specificity_mean",
    "very_major_error_mean",
    "major_error_mean",
    "folds",
    "inner_scheme",
]


def _narrow(frame: pd.DataFrame, columns: list[str]) -> pd.DataFrame:
    """Keep *columns* that are actually present, in the order given."""
    if frame is None or frame.empty:
        return frame
    present = [column for column in columns if column in frame.columns]
    return frame[present] if present else frame


def _stratum_section(
    stratum: pd.DataFrame | None, summary: dict | None
) -> list[str]:
    """The report's one section of predictions rather than measurements.

    Written to be unmissable about which it is. Everything above it in the
    report is an out-of-fold score against a known answer; every number here is
    a model's opinion about a genome whose answer does not exist. A reader who
    skims this section and quotes a figure from it should still be quoting a
    figure that says so.
    """
    if stratum is None or summary is None or stratum.empty:
        return []

    total = max(int(summary.get("genomes", len(stratum))), 1)
    low, high = summary.get("uncertain_band", [0.1, 0.9])
    uncertain = int(summary.get("uncertain", 0))
    # None where the run's clusters come from Mash: placing a new genome in a
    # distance-cut cluster means sketching it against the labelled set, which
    # the prediction stage deliberately does not do. Saying nothing beats
    # printing a zero that reads as a finding.
    raw_in_training = summary.get("in_a_training_cluster")
    in_training = int(raw_in_training) if raw_in_training is not None else None

    shape = (
        "The probabilities sit mostly in the undecided band, which is what "
        "genuinely borderline isolates look like."
        if uncertain > total / 2
        else "The model splits most of them confidently, which points at the "
        "laboratory disagreement being curation noise rather than biology."
    )

    lines = [
        "## Prediction stratum — genomes with no label",
        "",
        "**Everything in this section is a prediction, not a measurement.** "
        "These genomes were measured more than once for this drug and the "
        "measurements contradicted each other, so they carry no label: there "
        "is nothing here to score the model against, and no cross-validation "
        "scheme can change that. They were excluded from training, from the "
        "feature selection that chose the matrix's columns, and from every "
        "number reported above.",
        "",
        _table(pd.DataFrame([{k: v for k, v in summary.items() if k != "best_params"}]), transpose=True),
        "",
        f"{shape} A probability inside [{low}, {high}] is counted as undecided; "
        "the band was fixed before any stratum probability was looked at.",
        "",
        f"`known_gene_call` is the curated determinant rule applied to the same "
        f"genome, and the model agrees with it for "
        f"**{summary.get('agreement_with_determinant', 0):.1%}** of them. Where "
        "the two disagree, one of them is wrong about a genome whose truth is "
        "unavailable — which is the honest summary of this whole table.",
        "",
    ]

    if in_training is None:
        lines += [
            "This run groups folds by Mash distance, so no claim is made about "
            "whether these genomes sit in a lineage the model trained on: "
            "placing them would mean sketching them against the labelled "
            "collection, which this stage does not do. The `lineage` cluster "
            "source fills `cluster_in_training` in per genome.",
            "",
        ]
    elif in_training:
        lines += [
            f"**{in_training} of {total} sit in a lineage cluster the model "
            "trained on.** Their probabilities carry the optimism this project "
            "exists to measure: the model has seen their relatives. The "
            "`cluster_in_training` column marks them per genome, and a reader "
            "comparing the two halves of this table is comparing a familiar "
            "lineage against an unfamiliar one, not two random samples.",
            "",
        ]

    lines += [
        "The most and least confident genomes:",
        "",
        # Columns the run could not fill are dropped rather than printed as a
        # column of `nan`, which reads as a failure rather than as "this run
        # does not place genomes in clusters".
        _table(
            pd.concat([stratum.head(10), stratum.tail(10)])
            .drop_duplicates("genome_id")
            .dropna(axis=1, how="all")
        ),
        "",
        "Every row is in `stratum_predictions.tsv`.",
        "",
    ]
    return lines


def write_report(
    outdir: str | Path,
    config: dict,
    dataset: dict,
    summary: pd.DataFrame,
    gap: pd.DataFrame,
    baselines: pd.DataFrame,
    leakage: pd.DataFrame,
    cluster_summary: pd.DataFrame,
    importance: pd.DataFrame,
    concordance: dict,
    qc_summary: pd.DataFrame | None = None,
    figures: dict[str, str] | None = None,
    stratum: pd.DataFrame | None = None,
    stratum_summary: dict | None = None,
) -> Path:
    """Write ``report.md`` plus the machine-readable ``metrics.json``."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    figures = figures or {}
    environment = environment_record()
    antibiotic = config.get("data", {}).get("antibiotic", "unknown")

    unexplained_lines = [
        f"- `{feature}`" for feature in concordance.get("unexplained_top_features", [])
    ] or ["- _none_"]

    headline = ""
    if not gap.empty:
        worst = gap.iloc[0]
        headline = (
            f"Random K-fold reports **AUROC {worst['random']:.3f}** for "
            f"`{worst['model']}`; grouping folds by lineage brings the same model "
            f"to **{worst['phylogeny_aware']:.3f}** — an optimism of "
            f"**{worst['optimism']:.3f} AUROC**. The smaller number is the one "
            f"that describes performance on a lineage the model has not seen."
        )

    lines: list[str] = [
        f"# AMR prediction report — {antibiotic}",
        "",
        f"Generated {environment['generated_utc']} · revision `{environment['git_revision']}`",
        "",
        "## Headline",
        "",
        headline or "_Not enough folds to compare cross-validation schemes._",
        "",
        "## Dataset",
        "",
        _table(pd.DataFrame([dataset]), transpose=True),
        "",
    ]

    if qc_summary is not None and not qc_summary.empty:
        lines += ["### Genomes removed by QC", "", _table(qc_summary), ""]

    lines += [
        "### Population structure",
        "",
        _table(cluster_summary, max_rows=15),
        "",
    ]
    if "cluster_sizes" in figures:
        lines += [f"![Cluster size distribution]({figures['cluster_sizes']})", ""]

    lines += [
        "## Model performance",
        "",
        "Nested cross-validation: hyperparameters tuned in an inner loop that "
        "uses the same splitting scheme as the outer loop.",
        "",
        "The tables below average AUROC over the outer folds. The ROC and "
        "precision-recall figures instead pool every out-of-fold prediction "
        "into one curve, so their AUC will not match the table exactly — "
        "a pooled curve weights large folds more heavily and is sensitive to "
        "scores being incomparable between folds.",
        "",
        _table(_narrow(summary, SUMMARY_COLUMNS)),
        "",
        "Every metric, including standard deviations, is in `summary.csv`.",
        "",
        "### Optimism from population structure",
        "",
        _table(gap),
        "",
    ]
    if "optimism" in figures:
        lines += [f"![Optimism]({figures['optimism']})", ""]
    if "roc" in figures:
        lines += [f"![ROC curves]({figures['roc']})", ""]
    if "pr" in figures:
        lines += [f"![Precision-recall curves]({figures['pr']})", ""]

    lines += [
        "### Baselines",
        "",
        "`majority` is the floor. `known_genes` calls an isolate resistant when "
        "any curated determinant for this drug is present — the rule a clinical "
        "laboratory would apply without any model, and the bar a learned model "
        "has to clear to be worth deploying.",
        "",
        _table(
            baselines.groupby(["model", "scheme"], as_index=False)[
                ["auroc", "balanced_accuracy", "sensitivity", "specificity", "very_major_error"]
            ].mean()
            if not baselines.empty
            else baselines
        ),
        "",
        "### Fold audit",
        "",
        "`shared_clusters` must be 0 for every fold of a grouped scheme.",
        "",
        _table(leakage, max_rows=20),
        "",
        "## Interpretation",
        "",
        _table(_importance_columns(importance), max_rows=25),
        "",
        "### Concordance with known mechanisms",
        "",
        "Where the curated mechanism sits in the ranking, and how much of the "
        "model's signal it carries. These two numbers do not depend on a "
        "window; the count below them does, and is kept only because runs were "
        "pre-registered against it:",
        "",
        _table(
            pd.DataFrame(
                [
                    {
                        "best rank of a curated feature": concordance.get(
                            "known_mechanism_best_rank"
                        ),
                        "scored features": concordance.get("scored_features"),
                        "features carrying any signal": concordance.get(
                            "signal_features"
                        ),
                        "curated share of importance mass": concordance.get(
                            "known_mechanism_importance_share"
                        ),
                    }
                ]
            )
        ),
        "",
        _table(
            pd.DataFrame(
                [
                    {
                        "top_n": concordance.get("top_n"),
                        "features matching a known mechanism": concordance.get(
                            "known_mechanism_features"
                        ),
                        "fraction": concordance.get("known_mechanism_fraction"),
                    }
                ]
            )
        ),
        "",
        _concordance_caveat(concordance),
        "",
        _recovered_determinants_line(concordance),
        "",
        _unexplained_preamble(concordance),
        "",
        *unexplained_lines,
        "",
        *_stratum_section(stratum, stratum_summary),
        "## Reproducing this run",
        "",
        "```bash",
        "snakemake --profile workflow/profiles/test   # the run in this report, if test profile",
        "```",
        "",
        "### Environment",
        "",
        _table(pd.DataFrame([environment]).T.reset_index().rename(columns={"index": "key", 0: "value"})),
    ]

    report_path = outdir / "report.md"
    report_path.write_text("\n".join(lines), encoding="utf-8")

    (outdir / "metrics.json").write_text(
        json.dumps(
            {
                "antibiotic": antibiotic,
                "dataset": dataset,
                "summary": summary.to_dict(orient="records"),
                "optimism": gap.to_dict(orient="records"),
                "concordance": concordance,
                "stratum": stratum_summary,
                "environment": environment,
                "config": config,
            },
            indent=1,
            default=str,
        ),
        encoding="utf-8",
    )
    LOGGER.info("wrote %s", report_path)
    return report_path
