"""Minimal FASTA reading and writing.

Biopython is used elsewhere when it is available, but the pipeline must be able
to run its test profile in a bare environment, so FASTA I/O is implemented here
with no third-party dependency.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from pathlib import Path

VALID_BASES = frozenset("ACGTN")


def read_fasta(path: str | Path) -> Iterator[tuple[str, str]]:
    """Yield ``(header, sequence)`` pairs; sequences are upper-cased."""
    header: str | None = None
    chunks: list[str] = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line[1:].strip()
                chunks = []
            else:
                chunks.append(line.upper())
    if header is not None:
        yield header, "".join(chunks)


def write_fasta(
    path: str | Path, records: Iterable[tuple[str, str]], line_width: int = 70
) -> Path:
    """Write *records* as wrapped FASTA, creating parent directories."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")
            for start in range(0, len(sequence), line_width):
                handle.write(sequence[start : start + line_width] + "\n")
    return path


def concat_sequence(path: str | Path, separator: str = "N") -> str:
    """Return every contig of a FASTA joined by *separator*.

    Joining with ``N`` keeps k-mers from spanning a contig boundary, since any
    k-mer containing ``N`` is discarded by the counter.
    """
    return separator.join(seq for _, seq in read_fasta(path))


def assembly_stats(path: str | Path) -> dict[str, float]:
    """Compute the handful of assembly statistics the QC stage filters on."""
    lengths = sorted((len(seq) for _, seq in read_fasta(path)), reverse=True)
    total = sum(lengths)
    if not lengths:
        return {"contigs": 0, "genome_length": 0, "n50": 0, "gc_content": 0.0}

    half = total / 2
    running = 0
    n50 = lengths[-1]
    for length in lengths:
        running += length
        if running >= half:
            n50 = length
            break

    gc = at = 0
    for _, seq in read_fasta(path):
        gc += seq.count("G") + seq.count("C")
        at += seq.count("A") + seq.count("T")
    gc_content = 100.0 * gc / (gc + at) if (gc + at) else 0.0

    return {
        "contigs": len(lengths),
        "genome_length": total,
        "n50": n50,
        "gc_content": round(gc_content, 3),
    }
