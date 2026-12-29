"""Shared container for genome x feature matrices.

Gene presence/absence and k-mer/unitig matrices differ in size by three orders
of magnitude but behave identically downstream, so both stages emit the same
on-disk format: a sparse ``.npz`` matrix plus plain-text row and column labels.
"""

from __future__ import annotations

import json
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
from scipy import sparse

if TYPE_CHECKING:  # pragma: no cover
    import pandas as pd

LOGGER = logging.getLogger(__name__)


@dataclass
class FeatureMatrix:
    """Binary genome x feature matrix with labelled rows and columns."""

    matrix: sparse.csr_matrix
    genome_ids: list[str]
    feature_names: list[str]
    kind: str = "unknown"

    def __post_init__(self) -> None:
        rows, cols = self.matrix.shape
        if rows != len(self.genome_ids):
            raise ValueError(
                f"matrix has {rows} rows but {len(self.genome_ids)} genome ids"
            )
        if cols != len(self.feature_names):
            raise ValueError(
                f"matrix has {cols} columns but {len(self.feature_names)} feature names"
            )

    @property
    def shape(self) -> tuple[int, int]:
        return self.matrix.shape

    def subset_genomes(self, genome_ids: list[str]) -> FeatureMatrix:
        """Return the rows for *genome_ids*, in the order given."""
        index = {gid: i for i, gid in enumerate(self.genome_ids)}
        missing = [gid for gid in genome_ids if gid not in index]
        if missing:
            raise KeyError(f"{len(missing)} genome(s) absent from matrix: {missing[:5]}")
        rows = [index[gid] for gid in genome_ids]
        return FeatureMatrix(
            matrix=self.matrix[rows, :].tocsr(),
            genome_ids=list(genome_ids),
            feature_names=list(self.feature_names),
            kind=self.kind,
        )

    def project_onto(self, feature_names: list[str]) -> FeatureMatrix:
        """Re-express these genomes in *feature_names*, in that order.

        For scoring genomes the model never trained on. A matrix built from a
        different set of genomes has its own column vocabulary — its own
        accessory genes, its own k-mers — and an estimator fitted on the
        training matrix can only be handed columns in the exact order it saw.

        A training feature this matrix does not carry becomes an all-zero
        column, which is the right reading: the column exists because some
        training genome had that gene or k-mer, and its absence here means
        these genomes do not. A feature this matrix carries and the training
        matrix does not is dropped, which is the only option — the model has no
        coefficient for it.

        The caller should say how many columns came out empty. A stratum that
        carries almost none of the training features is not being scored, it is
        being compared against a zero vector, and the number is the only way to
        notice.
        """
        own = {name: i for i, name in enumerate(self.feature_names)}
        pairs = [
            (own[name], target)
            for target, name in enumerate(feature_names)
            if name in own
        ]
        # A selection matrix rather than column-by-column assembly: each target
        # column draws from at most one source column, so the product stays
        # binary and scipy does the work.
        selection = sparse.csr_matrix(
            (
                np.ones(len(pairs), dtype=np.int8),
                ([source for source, _ in pairs], [target for _, target in pairs]),
            ),
            shape=(len(self.feature_names), len(feature_names)),
            dtype=np.int8,
        )
        return FeatureMatrix(
            matrix=(self.matrix @ selection).tocsr(),
            genome_ids=list(self.genome_ids),
            feature_names=list(feature_names),
            kind=self.kind,
        )

    def filter_by_frequency(
        self, min_frequency: float, max_frequency: float
    ) -> FeatureMatrix:
        """Drop features present in too few or too many genomes.

        Near-constant features carry no signal but dominate memory in k-mer
        matrices, so this runs before anything is handed to scikit-learn.
        """
        n_genomes = self.matrix.shape[0]
        counts = np.asarray(self.matrix.sum(axis=0)).ravel()
        frequency = counts / max(n_genomes, 1)
        keep = np.where((frequency >= min_frequency) & (frequency <= max_frequency))[0]
        return FeatureMatrix(
            matrix=self.matrix[:, keep].tocsr(),
            genome_ids=list(self.genome_ids),
            feature_names=[self.feature_names[i] for i in keep],
            kind=self.kind,
        )

    def collapse_identical(self) -> tuple[FeatureMatrix, pd.DataFrame]:
        """Merge columns whose presence pattern across genomes is identical.

        Every k-mer of a 300 bp acquired gene is present in exactly the genomes
        that carry the gene, so a k-mer matrix contains hundreds of perfectly
        collinear copies of each real signal.  They cost memory, they split a
        linear model's coefficient hundreds of ways, and they make the
        importance ranking unreadable.  Collapsing them is, in effect, what
        unitig callers do by walking the de Bruijn graph.

        Returns the reduced matrix and a table of how many features each
        surviving column represents — the group sizes are worth keeping, since
        a pattern backed by 280 k-mers is a gene-sized signal and one backed by
        a single k-mer is probably a SNP or an artefact.
        """
        import pandas as pd  # local import keeps the module's import cost down

        csc = self.matrix.tocsc()
        buckets: dict[bytes, list[int]] = {}
        for column in range(csc.shape[1]):
            rows = csc.indices[csc.indptr[column] : csc.indptr[column + 1]]
            key = np.sort(rows).astype(np.int64).tobytes()
            buckets.setdefault(key, []).append(column)

        keep: list[int] = []
        groups: list[dict] = []
        for columns in buckets.values():
            names = [self.feature_names[column] for column in columns]
            representative = min(names)
            keep.append(columns[names.index(representative)])
            groups.append(
                {"feature": representative, "members": len(columns), "kind": self.kind}
            )

        order = np.argsort(keep)
        keep = [keep[i] for i in order]
        groups = [groups[i] for i in order]

        reduced = FeatureMatrix(
            matrix=self.matrix[:, keep].tocsr(),
            genome_ids=list(self.genome_ids),
            feature_names=[self.feature_names[column] for column in keep],
            kind=self.kind,
        )
        return reduced, pd.DataFrame(groups)

    def cap_features(self, max_features: int, seed: int = 42) -> FeatureMatrix:
        """Keep the *max_features* most variable columns, as a last resort.

        **This filter is biased and should rarely bind.**  Ranking by Bernoulli
        variance favours features present in about half the collection, which
        systematically discards uncommon ones — and acquired resistance genes
        are often uncommon.  On simulated data, capping a 72,000-feature k-mer
        matrix to 20,000 removed every k-mer of both causal determinants while
        keeping all of the decoys, because the decoys happened to be more
        evenly distributed.

        Prefer, in order: unitigs instead of raw k-mers,
        :meth:`collapse_identical`, then a higher ``min_frequency``.  Reach for
        this only when the matrix will not fit in memory, and read the warning
        it logs.
        """
        n_features = self.matrix.shape[1]
        if max_features <= 0 or n_features <= max_features:
            return self

        counts = np.asarray(self.matrix.sum(axis=0)).ravel()
        n_genomes = self.matrix.shape[0]
        frequency = counts / max(n_genomes, 1)
        variance = frequency * (1.0 - frequency)
        jitter = np.random.default_rng(seed).random(n_features) * 1e-9
        keep = np.argsort(-(variance + jitter))[:max_features]
        keep.sort()

        dropped = frequency[np.setdiff1d(np.arange(n_features), keep)]
        LOGGER.warning(
            "feature cap discarded %d of %d %s features (frequency below ~%.3f); "
            "rare determinants may have been removed",
            n_features - max_features,
            n_features,
            self.kind,
            float(dropped.max()) if dropped.size else 0.0,
        )
        return FeatureMatrix(
            matrix=self.matrix[:, keep].tocsr(),
            genome_ids=list(self.genome_ids),
            feature_names=[self.feature_names[i] for i in keep],
            kind=self.kind,
        )

    def save(self, path: str | Path) -> Path:
        """Write the matrix and its labels next to *path*."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        sparse.save_npz(path, self.matrix.tocsr())
        sidecar = path.with_suffix(".labels.json")
        sidecar.write_text(
            json.dumps(
                {
                    "genome_ids": self.genome_ids,
                    "feature_names": self.feature_names,
                    "kind": self.kind,
                },
                indent=1,
            ),
            encoding="utf-8",
        )
        return path

    @classmethod
    def load(cls, path: str | Path) -> FeatureMatrix:
        path = Path(path)
        matrix = sparse.load_npz(path).tocsr()
        labels = json.loads(path.with_suffix(".labels.json").read_text(encoding="utf-8"))
        return cls(
            matrix=matrix,
            genome_ids=list(labels["genome_ids"]),
            feature_names=list(labels["feature_names"]),
            kind=labels.get("kind", "unknown"),
        )


def concat_features(matrices: list[FeatureMatrix]) -> FeatureMatrix:
    """Horizontally stack matrices that share the same genomes.

    Feature names are prefixed with the matrix kind so that a unitig and a gene
    can never collide in the interpretation stage.
    """
    if not matrices:
        raise ValueError("nothing to concatenate")
    reference = matrices[0].genome_ids
    aligned = [m.subset_genomes(reference) for m in matrices]
    names: list[str] = []
    for m in aligned:
        names.extend(f"{m.kind}:{name}" for name in m.feature_names)
    return FeatureMatrix(
        matrix=sparse.hstack([m.matrix for m in aligned], format="csr"),
        genome_ids=list(reference),
        feature_names=names,
        kind="combined",
    )
