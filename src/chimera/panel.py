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

from .config import BenchmarkConfig, DuplicatePolicy, MissingMetadataPolicy, SplitKind
from .errors import ConfigurationError, InputError, IntegrityError
from .fasta import iter_fasta
from .fragments import StrandMode
from .models import reverse_complement
from .output import ensure_output_directory, write_checksums, write_json, write_text
from .pipeline import generate_benchmark

_DATA = Path(__file__).parent / "data" / "origin-panel"
_DEFAULT_LENGTHS = (150, 250, 500)
_WINDOW_LENGTH = 2000
_WINDOWS_PER_GENOME = 20
_MAX_RETRIES = 4


class _CandidateShortfallError(InputError):
    """Only a shortage of distinct sampled sequences warrants another draw."""


def _read_total(lengths: tuple[int, ...], requested: int | None) -> int:
    if not lengths or any(type(length) is not int or length < 1 for length in lengths):
        raise ConfigurationError("--fragment-length must be a positive integer")
    if len(set(lengths)) != len(lengths):
        raise ConfigurationError("--fragment-length values must be distinct")
    longest = max(lengths)
    if longest > _WINDOW_LENGTH:
        raise ConfigurationError(
            f"--fragment-length {longest} exceeds the {_WINDOW_LENGTH} nt panel windows"
        )
    total = 100 * len(lengths) if requested is None else requested
    if type(total) is not int or total < len(lengths):
        raise ConfigurationError(
            "--fragments-per-genome must provide at least one read per requested length"
        )
    # Even reverse strands cannot contribute more distinct reads than available starts.
    starts = _WINDOWS_PER_GENOME * (_WINDOW_LENGTH - longest + 1)
    if total // len(lengths) > starts:
        raise ConfigurationError(
            f"At {longest} nt the panel has at most {starts} distinct starts per genome. "
            "Reduce --fragments-per-genome or request shorter reads."
        )
    return total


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


def _export(root: Path, config: BenchmarkConfig, total: int, padding: int) -> int:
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
    retained: Counter[str] = Counter()
    for (genome, length), rows in sorted(cells.items()):
        # The sampler shares the total across lengths using a seeded remainder.
        # An equal surplus per length leaves that remainder assignment unchanged.
        quota = len(rows) - padding
        if quota < 1:
            raise IntegrityError(f"Missing candidates for {genome} at {length} nt")
        unique: dict[str, _Truth] = {}
        for row in sorted(rows, key=_order):
            seq = sequences[row.sequence_id]
            unique.setdefault(min(seq, reverse_complement(seq)), row)
        if len(unique) < quota:
            raise _CandidateShortfallError(
                f"Sampled {len(unique)} distinct reads of {quota} requested for "
                f"{genome} at {length} nt after {len(rows)} draws. "
                "Reduce --fragments-per-genome or request shorter reads."
            )
        retained[genome] += quota
        repeats[length] += len(rows) - len(unique)
        for canonical, row in list(unique.items())[:quota]:
            kept[length].append(row)
            by_sequence[canonical].append(row)
            groups[length, row.label, row.origin].append(row)

    if set(retained.values()) != {total} or set(kept) != set(config.fragment_lengths):
        raise IntegrityError("Exported read counts or lengths differ from the requested panel")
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
    for length in config.fragment_lengths:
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
    duplicate_policy: DuplicatePolicy = DuplicatePolicy.ERROR,
    fragment_lengths: tuple[int, ...] | None = None,
    fragments_per_genome: int | None = None,
    seed: int = 201,
    test_fraction: float = 0.5,
    strand_mode: StrandMode = "both",
    max_ambiguous_fraction: float = 0.0,
) -> int:
    """Publish a validated candidate bundle and exactly the requested retained reads."""
    target = target.absolute()
    if target.exists() or target.is_symlink():
        raise FileExistsError(f"Choose a new panel directory: {target}")
    lengths = _DEFAULT_LENGTHS if fragment_lengths is None else fragment_lengths
    total = _read_total(lengths, fragments_per_genome)
    # Start with 10% extra draws per length, rounded up. This reproduces the
    # original 110 candidates per 100 retained reads and supports one-read panels.
    padding = 1 + (total - 1) // (10 * len(lengths))
    ensure_output_directory(target.parent)
    retries = 0
    while True:
        with tempfile.TemporaryDirectory(dir=target.parent, prefix=".chimera-panel-") as work:
            root = Path(work) / "panel"
            config = BenchmarkConfig(
                host_paths=(_DATA / "hosts.fna.gz",),
                virus_paths=(_DATA / "viruses.fna.gz",),
                metadata_path=_DATA / "metadata.tsv",
                host_origins=host_origins,
                virus_origins=virus_origins,
                missing_metadata=missing_metadata,
                duplicate_policy=duplicate_policy,
                output_dir=root / "bundle",
                splits=(SplitKind.GENOME,),
                test_fraction=test_fraction,
                seed=seed,
                fragment_lengths=lengths,
                fragments_per_genome=total + padding * len(lengths),
                strand_mode=strand_mode,
                max_ambiguous_fraction=max_ambiguous_fraction,
            )
            result = generate_benchmark(config)
            try:
                count = _export(root, config, total, padding)
            except _CandidateShortfallError:
                if retries == _MAX_RETRIES:
                    raise
                # Preserve the same seeded coordinate streams and extend their prefixes.
                padding *= 4
                retries += 1
                continue
            genomes = result.summary["genomes"]
            if not isinstance(genomes, int) or count != total * genomes:
                raise IntegrityError("Exported read total differs from the selected genome count")
            write_json(
                root / "panel-config.json",
                {
                    "fragment_lengths": config.fragment_lengths,
                    "fragments_per_genome": total,
                    "candidate_fragments_per_genome": config.fragments_per_genome,
                    "extra_draws_per_length": padding,
                    "seed": config.seed,
                    "split": config.splits[0].value,
                    "test_fraction": config.test_fraction,
                    "strand_mode": config.strand_mode,
                    "max_ambiguous_fraction": config.max_ambiguous_fraction,
                    "duplicate_policy": config.duplicate_policy.value,
                    "missing_metadata": config.missing_metadata.value,
                    "host_origins": config.host_origins,
                    "virus_origins": config.virus_origins,
                },
            )
            write_checksums(root)
            if target.exists() or target.is_symlink():
                raise FileExistsError(f"Choose a new panel directory: {target}")
            root.rename(target)
            return count
