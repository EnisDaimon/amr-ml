"""Feature construction: pan-genome, curated AMR genes, and dataset assembly."""

from __future__ import annotations

import logging
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from .annotate import scan_markers
from .drugs import canonical_drug
from .matrices import FeatureMatrix

LOGGER = logging.getLogger(__name__)

#: Metadata columns emitted by Roary and Panaroo before the genome columns.
_PANGENOME_METADATA = {
    "gene",
    "non-unique gene name",
    "annotation",
    "no. isolates",
    "no. sequences",
    "avg sequences per isolate",
    "genome fragment",
    "order within fragment",
    "accessory fragment",
    "accessory order with fragment",
    "qc",
    "min group size nuc",
    "max group size nuc",
    "avg group size nuc",
}


def parse_pangenome_matrix(path: str | Path) -> FeatureMatrix:
    """Read a Roary/Panaroo ``gene_presence_absence.csv`` into a binary matrix.

    Both tools put gene clusters in rows and genomes in columns, with a
    tool-dependent number of leading metadata columns; a cell is non-empty when
    the gene is present.
    """
    frame = pd.read_csv(path, dtype=str, low_memory=False)
    gene_column = frame.columns[0]
    genome_columns = [
        column for column in frame.columns if column.strip().lower() not in _PANGENOME_METADATA
    ]
    if not genome_columns:
        raise ValueError(f"no genome columns found in {path}")

    present = frame[genome_columns].notna() & (frame[genome_columns] != "")
    matrix = sparse.csr_matrix(present.to_numpy(dtype=np.int8).T)
    return FeatureMatrix(
        matrix=matrix,
        genome_ids=[column.strip() for column in genome_columns],
        feature_names=frame[gene_column].astype(str).tolist(),
        kind="gene",
    )


def marker_presence_matrix(
    fasta_paths: dict[str, Path | str], reference_fasta: str | Path, kind: str = "gene"
) -> FeatureMatrix:
    """Build a presence matrix by scanning assemblies for reference markers.

    The test-profile stand-in for a pan-genome run.
    """
    hits = pd.concat(
        [
            scan_markers(path, reference_fasta, genome_id, tool="marker-scan")
            for genome_id, path in fasta_paths.items()
        ],
        ignore_index=True,
    )
    return hits_to_matrix(hits, genome_ids=list(fasta_paths), kind=kind)


def hits_to_matrix(
    hits: pd.DataFrame, genome_ids: list[str], kind: str = "amr_gene"
) -> FeatureMatrix:
    """Pivot a long gene-hit table into a genome x gene presence matrix.

    *genome_ids* is passed explicitly so that genomes with no hits at all still
    get an all-zero row instead of vanishing from the dataset.
    """
    genes = sorted(set(hits["gene_symbol"].astype(str))) if not hits.empty else []
    row_of = {genome_id: i for i, genome_id in enumerate(genome_ids)}
    col_of = {gene: j for j, gene in enumerate(genes)}

    rows, cols = [], []
    for genome_id, gene in zip(hits.get("genome_id", []), hits.get("gene_symbol", [])):
        i, j = row_of.get(str(genome_id)), col_of.get(str(gene))
        if i is not None and j is not None:
            rows.append(i)
            cols.append(j)

    matrix = sparse.coo_matrix(
        (np.ones(len(rows), dtype=np.int8), (rows, cols)),
        shape=(len(genome_ids), len(genes)),
        dtype=np.int8,
    ).tocsr()
    matrix.data[:] = 1  # duplicate hits collapse to presence
    return FeatureMatrix(
        matrix=matrix, genome_ids=list(genome_ids), feature_names=genes, kind=kind
    )


#: A point substitution as AMRFinderPlus writes it: the gene, an underscore,
#: then a change that starts with a residue and a position — ``gyrA_S83I``,
#: ``ompK36_A16QfsTer16``, ``ramR_Y59_M133del``. Nucleotide-level calls such as
#: ``blaSHV_C-112A`` do not match, which is deliberate: they are a different
#: kind of evidence and counting them alongside protein substitutions would
#: make the burden mean two things at once.
_POINT_MUTATION = re.compile(r"^(?P<gene>[^_]+)_(?P<change>[A-Z]\d.*)$")


def split_point_mutation(symbol: str) -> tuple[str, str] | None:
    """Return ``(gene, change)`` if *symbol* names a point mutation, else None."""
    match = _POINT_MUTATION.match(str(symbol))
    if match is None:
        return None
    return match.group("gene"), match.group("change")


def mutation_burden_matrix(
    hits: pd.DataFrame,
    genome_ids: list[str],
    max_count: int = 4,
    groups: dict[str, list[str]] | None = None,
    kind: str = "mut_burden",
) -> FeatureMatrix:
    """Count point substitutions per gene, as ordinal threshold indicators.

    Presence/absence of individual substitutions cannot express "this isolate
    carries three of them", and for fluoroquinolones that is most of the signal:
    one QRDR substitution lifts the MIC over the ciprofloxacin breakpoint far
    more often than over the levofloxacin one, and two lift it over both. A
    model given 505 independent columns has to rediscover the arithmetic from
    the data, separately for every combination.

    The count is encoded as a *thermometer* — ``gyrA>=1``, ``gyrA>=2``,
    ``gyrA>=3`` — rather than as an integer column. Three reasons, in order of
    how much they matter here: the rest of the pipeline assumes a binary matrix
    (the frequency filter reads column sums as prevalence, the chi-squared
    screen wants counts, :meth:`FeatureMatrix.collapse_identical` compares
    presence patterns), a penalised linear model would otherwise see one feature
    on a 0-4 scale next to 500 on a 0-1 scale and shrink it differently for no
    good reason, and thresholds let a linear model express a dose-response that
    is not a straight line — which, measured on real data, it is not.

    *groups* adds a burden over several genes at once, for example
    ``{"qrdr": ["gyrA", "parC", "parE"]}``. Genes a group names but the data
    never shows are not an error: a collection can simply contain no *parE*
    substitution.
    """
    if max_count < 1:
        raise ValueError(f"max_count must be at least 1, got {max_count}")

    row_of = {genome_id: i for i, genome_id in enumerate(genome_ids)}
    counts: dict[str, np.ndarray] = {}

    def _bucket(name: str) -> np.ndarray:
        return counts.setdefault(name, np.zeros(len(genome_ids), dtype=np.int32))

    members: dict[str, set[str]] = {
        name: {gene.lower() for gene in genes} for name, genes in (groups or {}).items()
    }

    seen: set[tuple[int, str]] = set()
    for genome_id, symbol in zip(
        hits.get("genome_id", []), hits.get("gene_symbol", []), strict=False
    ):
        row = row_of.get(str(genome_id))
        if row is None:
            continue
        parsed = split_point_mutation(symbol)
        if parsed is None:
            continue
        gene, _change = parsed
        # One genome reported twice for the same substitution is one
        # substitution; AMRFinderPlus can emit a hit per contig copy.
        key = (row, str(symbol))
        if key in seen:
            continue
        seen.add(key)
        _bucket(gene)[row] += 1
        for name, genes in members.items():
            if gene.lower() in genes:
                _bucket(name)[row] += 1

    names: list[str] = []
    columns: list[np.ndarray] = []
    seen_patterns: dict[bytes, str] = {}
    dropped: list[tuple[str, str]] = []
    # Per-gene thresholds first, so a group column is the one dropped when the
    # two coincide.
    for name in sorted(counts, key=lambda key: (key in members, key)):
        vector = counts[name]
        highest = min(int(vector.max()), max_count)
        for threshold in range(1, highest + 1):
            column = (vector >= threshold).astype(np.int8)
            label = f"{name}>={threshold}"
            # A group is derived from the genes it names, so it can reproduce
            # one of them exactly — every isolate with a QRDR substitution may
            # have it in gyrA. Two identical columns are not free: a penalised
            # linear model splits one coefficient between them, so a real effect
            # ranks at half its size, twice. Per-gene thresholds that coincide
            # are kept, because they are separate facts that happen to agree on
            # this collection and will not on the next one.
            pattern = column.tobytes()
            if name in members and pattern in seen_patterns:
                dropped.append((label, seen_patterns[pattern]))
                continue
            seen_patterns.setdefault(pattern, label)
            names.append(label)
            columns.append(column)

    for label, duplicate_of in dropped:
        LOGGER.info("mutation burden: %s duplicates %s exactly; dropped", label, duplicate_of)

    matrix = (
        sparse.csr_matrix(np.column_stack(columns))
        if columns
        else sparse.csr_matrix((len(genome_ids), 0), dtype=np.int8)
    )
    LOGGER.info(
        "mutation burden: %d gene(s) with point substitutions, %d threshold feature(s)",
        len(counts),
        len(names),
    )
    return FeatureMatrix(
        matrix=matrix, genome_ids=list(genome_ids), feature_names=names, kind=kind
    )


def load_labels(path: str | Path, antibiotic: str | None = None) -> pd.Series:
    """Read a label table into a ``genome_id -> {0,1}`` series."""
    frame = pd.read_csv(path, sep="\t", dtype={"genome_id": str})
    if antibiotic is not None and "antibiotic" in frame.columns:
        # Canonical, not literal: `labels.tsv` is written with the canonical
        # spelling by `harmonise_phenotypes`, so a config naming a synonym
        # would otherwise filter every row away and hand the model an empty
        # label set.
        wanted = canonical_drug(antibiotic)
        frame = frame[
            frame["antibiotic"].fillna("").map(lambda n: canonical_drug(n) == wanted)
        ]
    if "label" not in frame.columns:
        raise ValueError(f"{path} has no 'label' column")
    return frame.set_index("genome_id")["label"].astype(int)


def align_dataset(
    features: FeatureMatrix,
    labels: pd.Series,
    clusters: pd.DataFrame | None = None,
) -> tuple[FeatureMatrix, np.ndarray, np.ndarray]:
    """Restrict features, labels and clusters to their common genomes.

    Returns ``(features, y, groups)`` in a single consistent genome order.  When
    no clusters are supplied each genome becomes its own group, which makes a
    grouped split degenerate to an ordinary one.
    """
    available = [gid for gid in features.genome_ids if gid in labels.index]
    if clusters is not None:
        cluster_of = clusters.set_index("genome_id")["cluster"].to_dict()
        available = [gid for gid in available if gid in cluster_of]
    else:
        cluster_of = {}

    if not available:
        raise ValueError("features and labels share no genomes")
    dropped = len(features.genome_ids) - len(available)
    if dropped:
        LOGGER.info("dropping %d genome(s) without a label or cluster", dropped)

    aligned = features.subset_genomes(available)
    y = labels.loc[available].to_numpy(dtype=int)
    groups = (
        np.array([cluster_of[gid] for gid in available])
        if cluster_of
        else np.arange(len(available))
    )
    return aligned, y, groups


def describe_dataset(
    features: FeatureMatrix, y: np.ndarray, groups: np.ndarray
) -> dict[str, float | int]:
    """Summary numbers that belong at the top of any report."""
    _, counts = np.unique(groups, return_counts=True)
    return {
        "genomes": int(features.shape[0]),
        "features": int(features.shape[1]),
        "resistant": int(y.sum()),
        "susceptible": int(len(y) - y.sum()),
        "resistance_rate": round(float(y.mean()), 4) if len(y) else 0.0,
        "clusters": int(len(counts)),
        "largest_cluster": int(counts.max()) if counts.size else 0,
        "singleton_clusters": int((counts == 1).sum()),
        "feature_density": round(
            float(features.matrix.nnz) / max(features.shape[0] * features.shape[1], 1), 5
        ),
    }
