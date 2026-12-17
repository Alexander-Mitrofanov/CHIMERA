"""Reproduce the origin experiment from versioned, packaged reference windows."""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import tempfile
from collections import Counter, defaultdict
from collections.abc import Iterator
from dataclasses import asdict, dataclass
from pathlib import Path
from statistics import fmean

from .config import BenchmarkConfig, MissingMetadataPolicy, SplitKind
from .errors import IntegrityError
from .fasta import iter_fasta
from .models import reverse_complement
from .output import ensure_output_directory, write_checksums, write_text
from .pipeline import generate_benchmark

_DATA = Path(__file__).parent / "data" / "origin-panel"
_LENGTHS = (150, 250, 500)
_PER_LENGTH = 100
_CANDIDATES = 110


@dataclass(frozen=True, slots=True)
class _Truth:
    sequence_id: str
    label: str
    source_genome_id: str
    origin: str
    length: int
    gc_fraction: float
    partition: str
    genus: str
    species: str
    accession_version: str
    start: int
    end: int
    strand: str


def _order(read: _Truth) -> bytes:
    return hashlib.sha256(f"export:42:{read.sequence_id}".encode()).digest()


def _candidates(bundle: Path) -> Iterator[tuple[_Truth, str]]:
    """Use the verified bundle's truth, translating offsets to original records."""
    with (_DATA / "metadata.tsv").open(encoding="utf-8", newline="") as stream:
        index = {r["sequence_id"]: r for r in csv.DictReader(stream, delimiter="\t")}
    for part in ("train", "test"):
        path = bundle / "genome_holdout"
        reads = {r.sequence_id: r.sequence for r in iter_fasta(path / f"{part}.fasta.gz")}
        with gzip.open(path / f"{part}.truth.tsv.gz", "rt", encoding="utf-8", newline="") as truth:
            for row in csv.DictReader(truth, delimiter="\t"):
                sid = row["sequence_id"]
                seq = reads[sid]
                window = index[row["source_sequence_id"]]
                offset = int(window["window_start"])
                host = row["label"] == "host"
                yield (
                    _Truth(
                        sid,
                        "cellular" if host else "viral",
                        row["source_genome_id"],
                        window["phylum" if host else "family"],
                        len(seq),
                        round((seq.count("C") + seq.count("G")) / len(seq), 8),
                        part,
                        window["genus"],
                        window["species"],
                        row["source_accession_version"],
                        offset + int(row["source_start"]),
                        offset + int(row["source_end"]),
                        row["strand"],
                    ),
                    seq,
                )


def _composition(records: list[_Truth]) -> dict[str, object]:
    per_genome: dict[str, list[float]] = defaultdict(list)
    for row in records:
        per_genome[row.source_genome_id].append(row.gc_fraction)
    means = [fmean(values) for values in per_genome.values()]
    return {
        "genomes": len(means),
        "genera": len({r.genus for r in records}),
        "reads": len(records),
        "test_reads": sum(r.partition == "test" for r in records),
        "reverse_reads": sum(r.strand == "-" for r in records),
        "mean_gc": round(fmean(means), 5),
        "min_genome_gc": round(min(means), 5),
        "max_genome_gc": round(max(means), 5),
    }


def _write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def _export(root: Path) -> int:
    """Keep distinct reads per genome and length without dropping conserved sequences."""
    cells: dict[tuple[str, int], list[_Truth]] = defaultdict(list)
    sequences: dict[str, str] = {}
    for row, seq in _candidates(root / "bundle"):
        sequences[row.sequence_id] = seq
        cells[row.source_genome_id, row.length].append(row)

    kept: dict[int, list[_Truth]] = defaultdict(list)
    by_sequence: dict[str, list[_Truth]] = defaultdict(list)
    repeats: Counter[int] = Counter()
    groups: dict[tuple[int, str, str], list[_Truth]] = defaultdict(list)
    for (genome, length), rows in sorted(cells.items()):
        unique: dict[str, _Truth] = {}
        for row in sorted(rows, key=_order):
            seq = sequences[row.sequence_id]
            unique.setdefault(min(seq, reverse_complement(seq)), row)
        if len(rows) != _CANDIDATES or len(unique) < _PER_LENGTH:
            raise IntegrityError(f"Unexpected read count for {genome} at {length} nt")
        repeats[length] += len(rows) - len(unique)
        for canonical, row in list(unique.items())[:_PER_LENGTH]:
            kept[length].append(row)
            by_sequence[canonical].append(row)
            groups[length, row.label, row.origin].append(row)

    shared = [matches for matches in by_sequence.values() if len(matches) > 1]
    if any(len({r.label for r in matches}) > 1 for matches in shared):
        raise IntegrityError("Exported sequence has conflicting labels")
    count = sum(map(len, kept.values()))
    audit = {
        "candidates": len(sequences),
        "within_genome_repeated_draws": repeats,
        "retained": count,
        "distinct_sequences": len(by_sequence),
        "shared_between_genomes": len(shared),
        "shared_between_partitions": sum(
            len({r.partition for r in matches}) > 1 for matches in shared
        ),
        "shared_between_classes": 0,
    }
    write_text(root / "audit.json", json.dumps(audit, indent=2))
    stats = [
        {"length": length, "label": label, "origin": origin, **_composition(records)}
        for (length, label, origin), records in sorted(groups.items())
    ]
    _write_csv(root / "composition_qc.csv", stats)
    for folder in ("reads", "truth"):
        ensure_output_directory(root / folder)
    for length in _LENGTHS:
        records = sorted(kept[length], key=_order)
        with (root / "reads" / f"{length}.fasta").open("x", encoding="ascii", newline="\n") as out:
            for row in records:
                out.write(f">{row.sequence_id}\n{sequences[row.sequence_id]}\n")
        _write_csv(root / "truth" / f"{length}.csv", [asdict(r) for r in records])
    return count


def generate_origin_panel(
    target: Path,
    *,
    host_origins: tuple[str, ...],
    virus_origins: tuple[str, ...],
    missing_metadata: MissingMetadataPolicy,
) -> int:
    """Publish a validated candidate bundle together with the frozen-model evaluation files."""
    target = target.absolute()
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"Choose a new panel directory: {target}")
    ensure_output_directory(target.parent)
    with tempfile.TemporaryDirectory(dir=target.parent, prefix=".chimera-panel-") as work:
        root = Path(work) / "panel"
        config = BenchmarkConfig(
            host_paths=(_DATA / "hosts.fna.gz",),
            virus_paths=(_DATA / "viruses.fna.gz",),
            metadata_path=_DATA / "metadata.tsv",
            host_origins=host_origins,
            virus_origins=virus_origins,
            missing_metadata=missing_metadata,
            output_dir=root / "bundle",
            splits=(SplitKind.GENOME,),
            test_fraction=0.5,
            seed=201,
            fragment_lengths=_LENGTHS,
            fragments_per_genome=_CANDIDATES * len(_LENGTHS),
            max_ambiguous_fraction=0.0,
        )
        generate_benchmark(config)
        count = _export(root)
        write_checksums(root)
        if target.exists() or target.is_symlink():
            raise FileExistsError(f"Choose a new panel directory: {target}")
        root.rename(target)
    return count
