"""Synthetic genome collection used by the test profile and the unit tests.

The simulator exists for one reason beyond speed: it is the only setting in
which the *true* causal features are known, so the claims this project makes
about cross-validation can actually be checked rather than asserted.

Three signals are deliberately layered into the labels:

1. a causal acquired gene (``qnrS1``-like marker) with a genuine effect,
2. a causal point mutation (``gyrA`` S83L-like marker), and
3. a **confounded lineage effect** — one lineage is mostly resistant for no
   mechanistic reason at all.

Signal (3) is what random cross-validation happily learns and reports as skill.
Grouping folds by lineage removes it, which is why the two schemes disagree.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from .seqio import write_fasta

BASES = ("A", "C", "G", "T")

#: Markers whose presence genuinely changes the phenotype.  The effects are
#: large on the logit scale so that the mechanism, not label noise, dominates:
#: the point of the simulation is to show what cross-validation does to a
#: signal that is genuinely there.
CAUSAL_MARKERS: dict[str, float] = {
    "qnrS1": 6.5,
    "gyrA_S83L": 6.5,
}
#: Markers that look like resistance genes but do not affect this antibiotic.
DECOY_MARKERS: tuple[str, ...] = ("blaTEM-1", "sul1", "tet(A)", "aph(3'')-Ib")


@dataclass
class SimulationSpec:
    """Parameters of a synthetic collection."""

    n_genomes: int = 60
    n_lineages: int = 6
    genome_length: int = 24_000
    n_contigs: int = 3
    marker_length: int = 300
    n_accessory_genes: int = 40
    lineage_divergence: float = 0.02
    within_lineage_divergence: float = 0.002
    #: Resistance conferred on the largest lineage by nothing but its ancestry.
    confounded_lineage_effect: float = 7.0
    #: Carriage of the causal markers *within* that lineage.  Keeping it near
    #: zero is what makes it resistant without a mechanism — and therefore
    #: unpredictable once the lineage is held out whole.
    confounded_carriage: float = 0.05
    #: Lineage sizes follow ``(i+1) ** -exponent``: one clonal expansion and a
    #: tail of singletons, which is what a public genome database looks like.
    lineage_size_exponent: float = 1.0
    baseline_logit: float = -4.0
    #: Fraction of genomes given a second, contradicting measurement, so that
    #: the simulated collection contains an unlabellable stratum. Zero keeps the
    #: old behaviour exactly: one row per genome, every genome labelled.
    #:
    #: It exists because the prediction stratum is otherwise untestable offline.
    #: Real collections produce these genomes in quantity — 11,263 of 44,442 for
    #: *M. tuberculosis* and rifampin — and a code path that only ever runs
    #: against the network is a code path that breaks without anyone noticing.
    conflicted_fraction: float = 0.0
    seed: int = 42
    countries: tuple[str, ...] = ("Turkey", "Germany", "India", "Brazil", "USA")
    years: tuple[int, int] = (2012, 2023)
    antibiotic: str = "ciprofloxacin"
    truth: dict = field(default_factory=dict)


def _random_sequence(rng: np.random.Generator, length: int) -> str:
    return "".join(rng.choice(BASES, size=length))


def _mutate(rng: np.random.Generator, sequence: str, rate: float) -> str:
    seq = np.array(list(sequence))
    n_mutations = rng.binomial(len(seq), rate)
    if n_mutations:
        positions = rng.choice(len(seq), size=n_mutations, replace=False)
        seq[positions] = rng.choice(BASES, size=n_mutations)
    return "".join(seq)


def _marker_sequences(spec: SimulationSpec) -> dict[str, str]:
    """Deterministic marker sequences, keyed by gene name.

    Derived from a fixed seed so that the simulated "reference database" is
    reproducible across runs and across stages of the pipeline.
    """
    rng = np.random.default_rng(1_000 + spec.seed)
    names = list(CAUSAL_MARKERS) + list(DECOY_MARKERS)
    return {name: _random_sequence(rng, spec.marker_length) for name in names}


def _accessory_sequences(spec: SimulationSpec) -> dict[str, str]:
    rng = np.random.default_rng(2_000 + spec.seed)
    return {
        f"group_{i:03d}": _random_sequence(rng, spec.marker_length)
        for i in range(spec.n_accessory_genes)
    }


def _splice_in(
    rng: np.random.Generator, backbone: str, markers: list[str]
) -> tuple[str, list[tuple[int, int]]]:
    """Insert *markers* at random positions, returning the sequence and spans.

    Markers are scattered through the backbone rather than appended, so that
    k-mers spanning a marker/backbone junction differ between genomes.  The
    returned spans are the markers' coordinates in the finished sequence, which
    :func:`_split_into_contigs` needs in order not to cut one in half.
    """
    if not markers:
        return backbone, []

    positions = sorted(rng.choice(len(backbone), size=len(markers), replace=False))
    pieces: list[str] = []
    spans: list[tuple[int, int]] = []
    previous = 0
    cursor = 0
    for position, marker in zip(positions, markers):
        pieces.append(backbone[previous:position])
        cursor += position - previous
        spans.append((cursor, cursor + len(marker)))
        pieces.append(marker)
        cursor += len(marker)
        previous = position
    pieces.append(backbone[previous:])
    return "".join(pieces), spans


def _split_into_contigs(
    rng: np.random.Generator,
    sequence: str,
    n_contigs: int,
    protected: list[tuple[int, int]] | None = None,
    margin: int = 200,
) -> list[str]:
    """Break a sequence into contigs without cutting through a marker.

    A real assembly does sometimes split a gene across contigs, and the gene is
    then missed — but that is assembly behaviour this project does not study,
    and allowing it here would quietly erode the ground truth the simulation
    exists to provide.
    """
    if n_contigs <= 1 or len(sequence) < 2 * margin:
        return [sequence]

    forbidden = protected or []
    candidates = [
        position
        for position in range(margin, len(sequence) - margin)
        if not any(start <= position <= end for start, end in forbidden)
    ]
    if len(candidates) < n_contigs - 1:
        return [sequence]

    cuts = sorted(rng.choice(candidates, size=n_contigs - 1, replace=False))
    bounds = [0, *cuts, len(sequence)]
    return [sequence[a:b] for a, b in zip(bounds, bounds[1:])]


def simulate_collection(spec: SimulationSpec, outdir: str | Path) -> dict:
    """Write a synthetic genome collection and return its ground truth.

    Produces, under *outdir*: ``genomes/*.fna``, ``genomes.tsv``,
    ``phenotypes.tsv``, ``reference/amr_markers.fasta``,
    ``reference/accessory_markers.fasta`` and ``truth.json``.
    """
    outdir = Path(outdir)
    (outdir / "genomes").mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(spec.seed)

    # A stream of its own for the contradictory records. Drawing them from
    # `rng` would consume numbers the genomes are built from, so turning the
    # stratum on would silently change every sequence after the first
    # contradiction — and then the stratum and the labelled set would differ in
    # their biology, not just in their paperwork.
    conflict_rng = np.random.default_rng(spec.seed + 977)

    amr_markers = _marker_sequences(spec)
    accessory_markers = _accessory_sequences(spec)

    # --- population structure -------------------------------------------------
    ancestor = _random_sequence(rng, spec.genome_length)
    lineage_backbones = [
        _mutate(rng, ancestor, spec.lineage_divergence) for _ in range(spec.n_lineages)
    ]
    # Per-lineage carriage probabilities give the accessory genome its own
    # population structure, exactly the nuisance correlation that inflates
    # naive cross-validation.
    accessory_freq = rng.beta(0.6, 0.6, size=(spec.n_lineages, spec.n_accessory_genes))
    # Carriage is deliberately uncommon: with two strong determinants, frequent
    # carriage would make nearly every genome resistant and leave nothing to
    # separate.
    causal_freq = {name: rng.beta(0.8, 2.0, size=spec.n_lineages) for name in CAUSAL_MARKERS}
    decoy_freq = {name: rng.beta(1.0, 1.0, size=spec.n_lineages) for name in DECOY_MARKERS}

    # Lineage 0 is both the largest and the confounded one: a clonal expansion
    # that is resistant through ancestry rather than through any determinant.
    lineage_weights = np.power(
        np.arange(1, spec.n_lineages + 1, dtype=float), -spec.lineage_size_exponent
    )
    lineage_weights /= lineage_weights.sum()
    confounded_lineage = 0
    for name in CAUSAL_MARKERS:
        causal_freq[name][confounded_lineage] = spec.confounded_carriage

    genome_rows: list[dict] = []
    phenotype_rows: list[dict] = []
    carriage_rows: list[dict] = []

    for i in range(spec.n_genomes):
        lineage = int(rng.choice(spec.n_lineages, p=lineage_weights))
        genome_id = f"SIM{i:05d}.1"
        sequence = _mutate(rng, lineage_backbones[lineage], spec.within_lineage_divergence)

        present: list[str] = []
        insertions: list[str] = []
        for name, freq in causal_freq.items():
            if rng.random() < freq[lineage]:
                present.append(name)
                insertions.append(amr_markers[name])
        for name, freq in decoy_freq.items():
            if rng.random() < freq[lineage]:
                present.append(name)
                insertions.append(amr_markers[name])
        for j, name in enumerate(accessory_markers):
            if rng.random() < accessory_freq[lineage, j]:
                present.append(name)
                insertions.append(accessory_markers[name])

        sequence, marker_spans = _splice_in(rng, sequence, insertions)

        logit = spec.baseline_logit
        for name, effect in CAUSAL_MARKERS.items():
            if name in present:
                logit += effect
        if lineage == confounded_lineage:
            logit += spec.confounded_lineage_effect
        resistant = bool(rng.random() < 1.0 / (1.0 + np.exp(-logit)))

        contigs = _split_into_contigs(rng, sequence, spec.n_contigs, protected=marker_spans)
        write_fasta(
            outdir / "genomes" / f"{genome_id}.fna",
            [
                (f"{genome_id}_contig{k + 1} [simulated lineage={lineage}]", contig)
                for k, contig in enumerate(contigs)
            ],
        )

        genome_rows.append(
            {
                "genome_id": genome_id,
                "genome_name": f"Klebsiella pneumoniae strain SIM{i:05d}",
                "species": "Klebsiella pneumoniae",
                "country": str(rng.choice(spec.countries)),
                "collection_year": int(rng.integers(spec.years[0], spec.years[1] + 1)),
                "assembly_level": "Contigs",
                "true_lineage": lineage,
            }
        )
        phenotype_rows.append(
            {
                "genome_id": genome_id,
                "antibiotic": spec.antibiotic,
                "resistant_phenotype": "Resistant" if resistant else "Susceptible",
                "measurement": "",
                "laboratory_typing_method": "Simulated",
            }
        )
        if spec.conflicted_fraction and conflict_rng.random() < spec.conflicted_fraction:
            # A second measurement that contradicts the first. Drawn after the
            # first so that the genome's true state still decided its sequence:
            # these genomes are not noise, they are genomes whose *record* is
            # contradictory, which is the thing being simulated.
            phenotype_rows.append(
                {
                    "genome_id": genome_id,
                    "antibiotic": spec.antibiotic,
                    "resistant_phenotype": "Susceptible" if resistant else "Resistant",
                    "measurement": "",
                    "laboratory_typing_method": "Simulated, second laboratory",
                }
            )
        carriage_rows.append({"genome_id": genome_id, "markers": sorted(present)})

    pd.DataFrame(genome_rows).to_csv(outdir / "genomes.tsv", sep="\t", index=False)
    pd.DataFrame(phenotype_rows).to_csv(outdir / "phenotypes.tsv", sep="\t", index=False)

    write_fasta(
        outdir / "reference" / "amr_markers.fasta",
        list(amr_markers.items()),
    )
    write_fasta(
        outdir / "reference" / "accessory_markers.fasta",
        list(accessory_markers.items()),
    )

    truth = {
        "causal_markers": CAUSAL_MARKERS,
        "decoy_markers": list(DECOY_MARKERS),
        "confounded_lineage": confounded_lineage,
        "n_genomes": spec.n_genomes,
        "n_lineages": spec.n_lineages,
        "antibiotic": spec.antibiotic,
        "seed": spec.seed,
        "carriage": carriage_rows,
    }
    (outdir / "truth.json").write_text(json.dumps(truth, indent=1), encoding="utf-8")
    return truth
