"""The one place where two drug vocabularies are allowed to meet.

This project reads phenotypes from BV-BRC and resistance annotations from
AMRFinderPlus or TB-Profiler, and the three do not spell drugs the same way.
On *M. tuberculosis* the difference is not cosmetic: TB-Profiler reports
``rifampicin`` where BV-BRC's phenotypes say ``rifampin``, and the drug being
modelled is the single largest one in the database.

Measured against the live API on 2026-12-26, for ``taxon_id 1773``, by asking
BV-BRC how many phenotype rows each of TB-Profiler's own 21 drug names matches:

======================================  ====================================
TB-Profiler's name                      BV-BRC phenotype rows
======================================  ====================================
``rifampicin``                          **0** — BV-BRC calls it ``rifampin``
                                        (151,630 rows)
``para-aminosalicylic_acid``            0 by that spelling; 91,318 rows under
                                        ``para-aminosalicylic acid``
``rifapentine``                         0 — not phenotyped here at all
``terizidone``                          0 — not phenotyped here at all
the other 17                            44,982 to 152,150, names matching
======================================  ====================================

Two of those four are spelling, two are genuine absence, and telling them apart
is the entire job of this module. The remedy is deliberately dull: a mechanical
normalisation that only touches formatting, plus an explicit table of names for
the *same molecule*. There is no fuzzy matching and there must never be one,
because the vocabularies are full of near-misses that are different drugs:

* ``rifampin`` (151,630 rows), ``rifabutin`` (100,782) and ``rifapentine`` are
  three different molecules. Any ``rifam*``-style rule merges two of them.
* ``ofloxacin`` (82,312), ``levofloxacin`` (99,520), ``moxifloxacin`` (101,169)
  and ``ciprofloxacin`` (44,651) are four different molecules, and a TB run on
  one of them must not silently train on another's labels.

A wrong merge here would not raise anything. It would relabel genomes, and the
only symptom would be an AUROC that looks a little off — which is the failure
this project exists to make hard.
"""

from __future__ import annotations

import logging
import re
from collections.abc import Iterable, Mapping

LOGGER = logging.getLogger(__name__)

#: Spellings of the *same molecule*, canonical name first.
#:
#: Entries are added only with evidence that the two names denote one drug —
#: an INN/USAN pair, or a punctuation difference seen in real output. A drug
#: that is merely related, or merely similar-looking, does not belong here;
#: see :data:`DISTINCT_DRUGS`.
#:
#: The canonical form is BV-BRC's, because that is the vocabulary the labels
#: arrive in and the labels are what a run is scored against.
DRUG_SYNONYMS: dict[str, tuple[str, ...]] = {
    # INN vs USAN. Measured: `rifampicin` matches 0 BV-BRC rows for taxon 1773,
    # `rifampin` matches 151,630.
    "rifampin": ("rifampicin",),
    # INN vs USAN, the same pattern one letter apart.
    "prothionamide": ("protionamide",),
}

#: Pairs that look like synonyms and are not. Kept as data so the distinction
#: is testable rather than a comment someone can talk themselves out of.
DISTINCT_DRUGS: tuple[tuple[str, str], ...] = (
    ("rifampin", "rifabutin"),
    ("rifampin", "rifapentine"),
    ("rifabutin", "rifapentine"),
    ("ofloxacin", "levofloxacin"),
    ("ofloxacin", "moxifloxacin"),
    ("ofloxacin", "ciprofloxacin"),
    ("levofloxacin", "moxifloxacin"),
    ("levofloxacin", "ciprofloxacin"),
    ("moxifloxacin", "ciprofloxacin"),
    ("isoniazid", "ethionamide"),
    ("cycloserine", "terizidone"),
)

_WHITESPACE = re.compile(r"\s+")


def normalise_drug_name(name: str) -> str:
    """Formatting only: case, underscores and runs of whitespace.

    ``para-aminosalicylic_acid`` and ``para-aminosalicylic acid`` are the same
    string written two ways, and TB-Profiler writes the first where BV-BRC
    stores the second. Nothing here changes which molecule is named — hyphens
    are left exactly as they are, since ``para-amino`` versus ``paraamino``
    would be a spelling claim, not a formatting one, and belongs in
    :data:`DRUG_SYNONYMS` with evidence behind it.
    """
    collapsed = _WHITESPACE.sub(" ", str(name).replace("_", " ").strip())
    return collapsed.casefold()


def _synonym_index(
    synonyms: Mapping[str, Iterable[str]] | None = None,
) -> dict[str, str]:
    """Build ``normalised alternate -> canonical`` from a synonym table."""
    table = DRUG_SYNONYMS if synonyms is None else synonyms
    index: dict[str, str] = {}
    for canonical, alternates in table.items():
        canonical_norm = normalise_drug_name(canonical)
        index[canonical_norm] = canonical_norm
        for alternate in alternates:
            alternate_norm = normalise_drug_name(alternate)
            if alternate_norm in index and index[alternate_norm] != canonical_norm:
                raise ValueError(
                    f"{alternate!r} is listed as a synonym of both "
                    f"{index[alternate_norm]!r} and {canonical_norm!r}; one drug "
                    "cannot be two drugs"
                )
            index[alternate_norm] = canonical_norm
    return index


def canonical_drug(
    name: str, synonyms: Mapping[str, Iterable[str]] | None = None
) -> str:
    """The name this project stores a drug under, in BV-BRC's vocabulary.

    An unknown name is normalised and returned as-is rather than guessed at.
    Most drugs are spelled identically by every source, and inventing a
    canonical form for a name nobody has mapped would be the fuzzy matching
    this module refuses.
    """
    return _synonym_index(synonyms).get(
        normalise_drug_name(name), normalise_drug_name(name)
    )


def same_drug(
    left: str, right: str, synonyms: Mapping[str, Iterable[str]] | None = None
) -> bool:
    """Whether two names denote one molecule, by the table and nothing else."""
    return canonical_drug(left, synonyms) == canonical_drug(right, synonyms)


def compare_vocabularies(
    left: Iterable[str],
    right: Iterable[str],
    synonyms: Mapping[str, Iterable[str]] | None = None,
) -> dict[str, list[str]]:
    """Reconcile two drug vocabularies and say what did not reconcile.

    Returns ``matched``, ``left_only`` and ``right_only``, each sorted. The
    point is the last two: a name in ``left_only`` is either a spelling this
    project has not mapped or a drug the other source does not cover, and those
    need opposite responses. Nothing here decides which — it reports the
    difference so a person can.
    """
    left_map = {canonical_drug(name, synonyms): str(name) for name in left}
    right_map = {canonical_drug(name, synonyms): str(name) for name in right}
    shared = set(left_map) & set(right_map)
    return {
        "matched": sorted(shared),
        "left_only": sorted(left_map[key] for key in set(left_map) - shared),
        "right_only": sorted(right_map[key] for key in set(right_map) - shared),
    }


def resolve_synonyms(
    configured: Mapping[str, Iterable[str]] | None,
) -> dict[str, tuple[str, ...]]:
    """Merge a run's ``data.drug_synonyms`` over the built-in table.

    A run declares its own additions in its config so that the mapping it used
    is recorded beside its results instead of living only in this file's
    history. A configured entry replaces the built-in one for that drug rather
    than adding to it, so a run can also narrow the table.
    """
    merged = {key: tuple(value) for key, value in DRUG_SYNONYMS.items()}
    for canonical, alternates in (configured or {}).items():
        merged[str(canonical)] = tuple(str(name) for name in alternates)
    _synonym_index(merged)  # raises if the result maps one name to two drugs
    return merged
