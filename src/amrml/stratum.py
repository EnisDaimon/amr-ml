"""The prediction stratum: genomes carried through the pipeline without a label.

Some genomes have no label and never will. A genome measured resistant once
and susceptible once cannot be labelled — a majority vote over it is a coin
toss wearing a label's clothes — so :func:`amrml.bvbrc.harmonise_phenotypes`
drops it. For *M. tuberculosis* and rifampin that is 11,263 genomes against
33,179 kept, a quarter of the collection.

Dropping them from the *training* set is right. Dropping them from the *run* is
a waste: the model's probability for a self-contradicting genome is a
measurement of something, and which thing it is depends on the answer. If the
model puts them near 0.5 they are genuinely borderline isolates, which is what
low-level `rpoB` variants such as I491F look like in the laboratory. If it
splits them confidently the disagreement is curation noise and some of those
genomes are recoverable.

So they are carried through annotation with everything else, kept out of every
step that touches labels, and scored at the end by a model fitted on the
labelled genomes alone. This module builds their feature matrix.

Two rules hold the separation up, and both are enforced rather than documented:

* **Nothing the stratum carries may reach the training matrix.** Not through
  the labels — that part is automatic, they have none — but through the
  feature *space*. Frequency filtering, collapsing and the feature cap all read
  the whole matrix, so letting these genomes into ``features.npz`` would let
  them choose which columns exist. The training matrix would then differ from
  the one a labelled-only run produces, and the four completed runs would no
  longer be comparable. They are projected onto the trained columns instead.
* **The projection is by name, never by position.** A matrix built from a
  different set of genomes has its own vocabulary of genes and k-mers, in its
  own order.
"""

from __future__ import annotations

import logging
from pathlib import Path

import pandas as pd

from .features import (
    hits_to_matrix,
    marker_presence_matrix,
    mutation_burden_matrix,
    parse_pangenome_matrix,
)
from .kmers import kmer_presence_matrix, parse_unitig_matrix
from .matrices import FeatureMatrix, concat_features

LOGGER = logging.getLogger(__name__)


def feature_kinds(feature_names: list[str]) -> set[str]:
    """The ``kind`` prefixes :func:`amrml.matrices.concat_features` wrote.

    A combined matrix names its columns ``<kind>:<feature>``, so the trained
    matrix states which feature sets it was built from. Read from the names
    rather than from the config, because the config says what was *requested*
    and a feature set can be skipped — ``mutation_burden`` is dropped when no
    point substitution was called at all.
    """
    return {name.split(":", 1)[0] for name in feature_names if ":" in name}


def build_stratum_components(
    genome_ids: list[str],
    hits: pd.DataFrame,
    fasta_paths: dict[str, Path],
    *,
    requested: set[str],
    simulated: bool,
    annotate_dir: Path,
    reference_fasta: Path | None = None,
    kmer_k: int = 31,
    burden_max_count: int = 4,
    burden_groups: dict[str, list[str]] | None = None,
) -> list[FeatureMatrix]:
    """Feature sets for the stratum, built exactly as stage 03 builds them.

    With one deliberate difference: **nothing here is filtered, collapsed or
    capped**. Those steps choose which columns exist, and the columns were
    already chosen — by the labelled collection, which is the only set allowed
    to choose them. Filtering here on the stratum's own frequencies would drop
    a column the model has a coefficient for, and
    :meth:`FeatureMatrix.project_onto` would then silently read it as absence.

    A feature set produced by a joint analysis over the labelled genomes —
    Panaroo's pan-genome, unitig-counter's unitigs — cannot be rebuilt for a
    genome that analysis never saw. Where such a source exists it is read and
    the stratum genomes must be in it; where one is required and they are not,
    this raises rather than filling zeros, because absence from an analysis is
    not absence of a gene.
    """
    components: list[FeatureMatrix] = []

    if "gene_pa" in requested:
        pangenome_csv = annotate_dir / "pangenome" / "gene_presence_absence.csv"
        if pangenome_csv.exists():
            genes = parse_pangenome_matrix(pangenome_csv)
            missing = [gid for gid in genome_ids if gid not in set(genes.genome_ids)]
            if missing:
                raise SystemExit(
                    f"{len(missing)} stratum genome(s) are absent from {pangenome_csv} "
                    f"(first: {', '.join(missing[:5])}). Absence from a pan-genome "
                    "analysis is not absence of a gene, so these cannot be scored on "
                    "gene_pa features. Either include them in the Panaroo run or drop "
                    "the stratum."
                )
            components.append(genes.subset_genomes(genome_ids))
        elif simulated and reference_fasta is not None:
            components.append(
                marker_presence_matrix(fasta_paths, reference_fasta, kind="gene")
            )
        else:
            raise SystemExit(
                f"{pangenome_csv} not found and no marker reference to scan; the "
                "stratum cannot be given gene_pa features"
            )

    if "kmer" in requested:
        unitig_file = annotate_dir / "unitigs" / "unitigs.txt"
        if unitig_file.exists():
            unitigs = parse_unitig_matrix(unitig_file)
            missing = [gid for gid in genome_ids if gid not in set(unitigs.genome_ids)]
            if missing:
                raise SystemExit(
                    f"{len(missing)} stratum genome(s) are absent from {unitig_file} "
                    f"(first: {', '.join(missing[:5])}); unitig-counter ran over the "
                    "passing labelled genomes only"
                )
            components.append(unitigs.subset_genomes(genome_ids))
        else:
            # Unfiltered on purpose: the surviving columns were chosen by the
            # labelled collection and the projection selects among them.
            components.append(
                kmer_presence_matrix(
                    fasta_paths, k=kmer_k, min_frequency=0.0, max_frequency=1.0
                )
            )

    if "amr_gene" in requested:
        components.append(hits_to_matrix(hits, genome_ids, kind="amr_gene"))

    if "mutation_burden" in requested:
        burden = mutation_burden_matrix(
            hits,
            genome_ids,
            max_count=burden_max_count,
            groups=burden_groups or {},
        )
        if burden.shape[1]:
            components.append(burden)

    return components


def project_stratum(
    components: list[FeatureMatrix],
    reference: FeatureMatrix,
    genome_ids: list[str],
) -> tuple[FeatureMatrix, pd.DataFrame]:
    """Express the stratum in the trained matrix's columns, and say what that cost.

    The returned table is the honest part. ``carried`` counts training features
    the stratum could supply at all; ``empty`` counts columns that came out zero
    for every stratum genome, which is a correct reading for a rare k-mer and a
    sign of a broken projection when it is most of them. ``kind`` splits both
    per feature set, because one feature set failing to build is invisible in
    the total.
    """
    if not components:
        raise SystemExit("no feature sets could be built for the stratum")

    built = concat_features([c.subset_genomes(genome_ids) for c in components])

    wanted = feature_kinds(reference.feature_names)
    have = feature_kinds(built.feature_names)
    if wanted - have:
        raise SystemExit(
            f"the trained matrix has {sorted(wanted - have)} features that the "
            "stratum build produced none of; those columns would be filled with "
            "zeros, which would read as absence rather than as 'not measured'"
        )

    projected = built.project_onto(reference.feature_names)
    available = set(built.feature_names)
    present_counts = projected.matrix.getnnz(axis=0)

    rows = []
    for kind in sorted(wanted):
        prefix = f"{kind}:"
        index = [i for i, n in enumerate(reference.feature_names) if n.startswith(prefix)]
        rows.append(
            {
                "kind": kind,
                "trained_features": len(index),
                "carried": sum(1 for i in index if reference.feature_names[i] in available),
                "empty": sum(1 for i in index if present_counts[i] == 0),
            }
        )
    summary = pd.DataFrame(rows)
    LOGGER.info(
        "stratum projected onto %d trained features; %d carried, %d empty for every genome",
        projected.shape[1],
        int(summary["carried"].sum()),
        int(summary["empty"].sum()),
    )
    return projected, summary
