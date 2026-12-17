"""Validated configuration for reproducible benchmark generation.

The command line and TOML configuration file both resolve into the same immutable
``BenchmarkConfig``.  Keeping scientific defaults here prevents the CLI and library
API from silently diverging.
"""

from __future__ import annotations

import math
import tomllib
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass, field
from datetime import date
from enum import StrEnum
from pathlib import Path
from typing import Any, Literal, Self

from .errors import ConfigurationError
from .models import Label
from .origin import parse_origins
from .taxonomy import LINEAGE_FIELDS

CONFIG_SCHEMA_VERSION = 1


class SplitKind(StrEnum):
    """Supported evaluation protocols, named after the study design."""

    RANDOM = "random"
    GENOME = "genome"
    SIMILARITY = "similarity"
    TEMPORAL = "temporal"
    TAXONOMY = "taxonomy"

    @property
    def directory_name(self) -> str:
        """Return the stable, human-sortable output directory name."""

        names = {
            SplitKind.RANDOM: "random_fragment",
            SplitKind.GENOME: "genome_holdout",
            SplitKind.SIMILARITY: "similarity_filtered",
            SplitKind.TEMPORAL: "temporal_holdout",
            SplitKind.TAXONOMY: "taxonomic_holdout",
        }
        return names[self]

    @classmethod
    def parse(cls, value: str) -> Self:
        """Parse friendly names and protocol identifiers."""

        normalized = value.strip().lower().replace("_", "-")
        aliases = {
            "random": cls.RANDOM,
            "random-fragment": cls.RANDOM,
            "genome": cls.GENOME,
            "genome-level": cls.GENOME,
            "similarity": cls.SIMILARITY,
            "similarity-filtered": cls.SIMILARITY,
            "temporal": cls.TEMPORAL,
            "taxonomy": cls.TAXONOMY,
            "taxonomic": cls.TAXONOMY,
            "taxonomic-holdout": cls.TAXONOMY,
        }
        try:
            return aliases[normalized]
        except KeyError as exc:
            choices = ", ".join(kind.value for kind in cls)
            raise ConfigurationError(
                f"Unknown split {value!r}; choose from: {choices}, all"
            ) from exc


class DuplicatePolicy(StrEnum):
    """Policy for duplicate genomes within one class."""

    ERROR = "error"
    DROP = "drop"


class MissingMetadataPolicy(StrEnum):
    """Policy for missing dates or taxonomy needed by selection or a split."""

    ERROR = "error"
    EXCLUDE = "exclude"


@dataclass(frozen=True, slots=True)
class SimilarityBands:
    """Novelty bands expressed as estimated nucleotide similarity in [0, 1]."""

    high: float = 0.90
    moderate: float = 0.70
    low: float = 0.30

    def __post_init__(self) -> None:
        values = (self.high, self.moderate, self.low)
        for name in ("high", "moderate", "low"):
            _require_number(getattr(self, name), f"similarity_bands.{name}")
        if any(not math.isfinite(value) for value in values):
            raise ConfigurationError("Similarity band thresholds must be finite")
        if not 1.0 >= self.high > self.moderate > self.low >= 0.0:
            raise ConfigurationError(
                "Similarity bands must satisfy 1 >= high > moderate > low >= 0"
            )

    def classify(self, similarity: float | None) -> str:
        """Map a maximum train similarity to one mutually exclusive similarity bin."""

        if similarity is None:
            return "no_detectable_match"
        if similarity < self.low:
            return "distant_detectable"
        if similarity < self.moderate:
            return "low_similarity"
        if similarity < self.high:
            return "moderate_similarity"
        return "high_similarity"


def _require_integer(value: object, field_name: str) -> int:
    """Reject lossy coercions and booleans in integer configuration fields."""

    if isinstance(value, bool) or not isinstance(value, int):
        raise ConfigurationError(f"{field_name} must be an integer")
    return value


def _require_number(value: object, field_name: str) -> None:
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ConfigurationError(f"{field_name} must be a number")


def _parse_date(value: object, field_name: str) -> date | None:
    if value is None or value == "":
        return None
    if type(value) is date:
        return value
    try:
        if not isinstance(value, str):
            raise ValueError("not a calendar date")
        parsed = date.fromisoformat(value)
        if parsed.isoformat() != value:
            raise ValueError("not YYYY-MM-DD")
        return parsed
    except ValueError as exc:
        raise ConfigurationError(f"{field_name} must be an ISO date (YYYY-MM-DD)") from exc


def _normalize_keys(values: Mapping[str, Any]) -> dict[str, Any]:
    """Resolve aliases before applying overrides, rejecting ambiguous settings."""

    normalized: dict[str, Any] = {}
    for key, value in values.items():
        name = str(key).replace("-", "_")
        if name in normalized:
            raise ConfigurationError(f"Duplicate configuration field {name!r} after normalization")
        normalized[name] = value
    return normalized


def load_toml_mapping(path: Path) -> tuple[dict[str, Any], Path]:
    """Return normalized settings and the directory of the actual TOML file."""

    path = resolve_config_path(path, base_dir=Path.cwd(), field_name="config")
    try:
        with path.open("rb") as handle:
            document = tomllib.load(handle)
    except (OSError, UnicodeError, tomllib.TOMLDecodeError) as exc:
        raise ConfigurationError(f"Cannot read TOML configuration {path}: {exc}") from exc
    if "benchmark" not in document:
        return _normalize_keys(document), path.parent
    if not isinstance(document["benchmark"], dict):
        raise ConfigurationError("TOML [benchmark] must be a table")
    extra = sorted(set(document) - {"benchmark"})
    if extra:
        raise ConfigurationError(
            "Put all settings at the TOML root or inside [benchmark]. "
            f"Unexpected root field(s): {', '.join(extra)}"
        )
    return _normalize_keys(document["benchmark"]), path.parent


def resolve_config_path(path: Path, *, base_dir: Path, field_name: str) -> Path:
    """Resolve a configuration path without dereferencing an output symlink."""

    try:
        absolute = base_dir / path.expanduser()
        if field_name == "output_dir" and absolute.is_symlink():
            raise ConfigurationError(f"output_dir must not be a symbolic link: {absolute}")
        return absolute.resolve()
    except (RuntimeError, ValueError, OSError) as exc:
        raise ConfigurationError(f"Cannot resolve {field_name} path {path}: {exc}") from exc


def _as_paths(value: object, *, base_dir: Path, field_name: str) -> tuple[Path, ...]:
    if value is None:
        return ()
    if isinstance(value, (str, Path)):
        values = [value]
    elif isinstance(value, Iterable) and not isinstance(value, Mapping):
        values = list(value)
    else:
        raise ConfigurationError(f"{field_name} must be a path or a list of paths")
    paths: list[Path] = []
    for item in values:
        if not isinstance(item, (str, Path)) or (isinstance(item, str) and not item.strip()):
            raise ConfigurationError(f"{field_name} must contain non-empty paths")
        paths.append(resolve_config_path(Path(item), base_dir=base_dir, field_name=field_name))
    if len(set(paths)) != len(paths):
        raise ConfigurationError(f"{field_name} contains the same path more than once")
    return tuple(paths)


def _as_output_path(value: object, *, base_dir: Path) -> Path:
    """Parse exactly one non-empty output directory path."""

    if isinstance(value, (str, Path)):
        items = (value,)
    elif isinstance(value, Iterable) and not isinstance(value, (bytes, Mapping)):
        items = tuple(value)
    else:
        raise ConfigurationError("output_dir must be exactly one non-empty path")
    if len(items) != 1:
        raise ConfigurationError("output_dir must be exactly one non-empty path")
    item = items[0]
    if (
        not isinstance(item, (str, Path))
        or (isinstance(item, str) and not item.strip())
        or Path(item) == Path()
    ):
        raise ConfigurationError("output_dir must be exactly one non-empty path")
    return resolve_config_path(Path(item), base_dir=base_dir, field_name="output_dir")


def _parse_fragment_lengths(value: object) -> tuple[int, ...]:
    """Parse one fragment length or an iterable of fragment lengths."""

    if isinstance(value, int) and not isinstance(value, bool):
        values = (value,)
    elif isinstance(value, Iterable) and not isinstance(value, (str, bytes, Mapping)):
        values = tuple(value)
    else:
        raise ConfigurationError("fragment_lengths must be an integer or a list of integers")
    return tuple(_require_integer(item, "fragment_lengths") for item in values)


def _parse_holdout_taxa(value: object) -> tuple[str, ...]:
    """Parse, trim, and deduplicate requested taxon names."""

    if isinstance(value, str):
        values = (value,)
    elif isinstance(value, Iterable) and not isinstance(value, (bytes, Mapping)):
        values = tuple(value)
    else:
        raise ConfigurationError("holdout_taxa must be a name or a list of names")
    if any(not isinstance(item, str) or not item.strip() for item in values):
        raise ConfigurationError("holdout_taxa must contain non-empty names")
    return tuple(dict.fromkeys(item.strip() for item in values))


def parse_taxonomy_rank(value: object) -> str:
    """Keep host origins and lineage lists out of the viral rank holdout."""

    if not isinstance(value, str) or not value or any(char.isspace() for char in value):
        raise ConfigurationError("taxonomy_rank must be one non-empty field name")
    rank = value.lower()
    if rank == "domain" or rank in LINEAGE_FIELDS:
        raise ConfigurationError(
            f"taxonomy_rank {rank!r} is not a viral holdout rank. "
            "Use --virus-origin for viral lineage selection or --host-origin for hosts."
        )
    return rank


def _parse_similarity_bands(value: object) -> SimilarityBands:
    """Parse the optional similarity-band table without leaking ``TypeError``."""

    if value is None:
        return SimilarityBands()
    if not isinstance(value, Mapping):
        raise ConfigurationError(
            "similarity_bands must be a table containing numeric high, moderate, and low values"
        )
    allowed = {"high", "moderate", "low"}
    if not set(value) <= allowed:
        raise ConfigurationError(
            "similarity_bands may contain only high, moderate, and low thresholds"
        )
    return SimilarityBands(**dict(value))


def parse_splits(value: object) -> tuple[SplitKind, ...]:
    """Parse a split list while preserving canonical protocol order."""

    if value is None or value == "all" or value == ["all"]:
        return tuple(SplitKind)
    if isinstance(value, str):
        raw = [value]
    elif isinstance(value, Iterable) and not isinstance(value, Mapping):
        raw = list(value)
    else:
        raise ConfigurationError("splits must be a name or a list of names")
    parsed: set[SplitKind] = set()
    for item in raw:
        for token in str(item).split(","):
            if token.strip():
                parsed.add(SplitKind.parse(token))
    if not parsed:
        raise ConfigurationError("At least one split must be selected")
    return tuple(kind for kind in SplitKind if kind in parsed)


@dataclass(frozen=True, slots=True)
class BenchmarkConfig:
    """Complete, validated parameters for one benchmark bundle."""

    virus_paths: tuple[Path, ...]
    host_paths: tuple[Path, ...]
    output_dir: Path
    metadata_path: Path | None = None
    splits: tuple[SplitKind, ...] = field(default_factory=lambda: tuple(SplitKind))
    seed: int = 42
    test_fraction: float = 0.20
    fragment_lengths: tuple[int, ...] = (500,)
    fragments_per_genome: int = 100
    strand_mode: Literal["both", "forward"] = "both"
    max_ambiguous_fraction: float = 0.05
    duplicate_policy: DuplicatePolicy = DuplicatePolicy.ERROR
    missing_metadata: MissingMetadataPolicy = MissingMetadataPolicy.ERROR
    temporal_cutoff: date | None = None
    taxonomy_rank: str = "family"
    holdout_taxa: tuple[str, ...] = ()
    auto_holdout_count: int = 1
    similarity_k: int = 21
    sketch_size: int = 2_000
    max_train_similarity: float = 0.95
    min_similarity_coverage: float = 0.85
    similarity_bands: SimilarityBands = field(default_factory=SimilarityBands)
    similarity_table: Path | None = None
    overwrite: bool = False
    host_origins: tuple[str, ...] = ()
    virus_origins: tuple[str, ...] = ()

    def origins_for(self, label: Label) -> tuple[str, ...]:
        """Return the selection applied to this reference channel before splitting."""

        return self.virus_origins if label is Label.VIRUS else self.host_origins

    def __post_init__(self) -> None:
        for name in (
            "seed",
            "fragments_per_genome",
            "auto_holdout_count",
            "similarity_k",
            "sketch_size",
        ):
            _require_integer(getattr(self, name), name)
        for name in (
            "test_fraction",
            "max_ambiguous_fraction",
            "max_train_similarity",
            "min_similarity_coverage",
        ):
            _require_number(getattr(self, name), name)
        if not isinstance(self.overwrite, bool):
            raise ConfigurationError("overwrite must be a boolean")
        object.__setattr__(self, "taxonomy_rank", parse_taxonomy_rank(self.taxonomy_rank))
        if not isinstance(self.similarity_bands, SimilarityBands):
            raise ConfigurationError("similarity_bands must be a SimilarityBands object")
        try:
            object.__setattr__(self, "duplicate_policy", DuplicatePolicy(self.duplicate_policy))
        except (TypeError, ValueError) as exc:
            raise ConfigurationError("duplicate_policy must be 'error' or 'drop'") from exc
        try:
            object.__setattr__(
                self, "missing_metadata", MissingMetadataPolicy(self.missing_metadata)
            )
        except (TypeError, ValueError) as exc:
            raise ConfigurationError("missing_metadata must be 'error' or 'exclude'") from exc
        object.__setattr__(self, "fragment_lengths", _parse_fragment_lengths(self.fragment_lengths))
        object.__setattr__(self, "holdout_taxa", _parse_holdout_taxa(self.holdout_taxa))
        for label in Label:
            criteria = parse_origins(self.origins_for(label), label)
            field_name = f"{label.value}_origins"
            object.__setattr__(self, field_name, criteria)
            if criteria and self.metadata_path is None:
                raise ConfigurationError(
                    f"{field_name} (--{label.value}-origin) requires metadata_path (--metadata)"
                )
        object.__setattr__(
            self, "temporal_cutoff", _parse_date(self.temporal_cutoff, "temporal_cutoff")
        )
        if not self.virus_paths:
            raise ConfigurationError("At least one --virus FASTA file or directory is required")
        if not self.host_paths:
            raise ConfigurationError("At least one --host FASTA file or directory is required")
        if not self.splits:
            raise ConfigurationError("At least one evaluation split is required")
        object.__setattr__(self, "splits", parse_splits(self.splits))
        if not 0.0 < self.test_fraction < 1.0:
            raise ConfigurationError("test_fraction must be greater than 0 and less than 1")
        if not self.fragment_lengths or any(length < 1 for length in self.fragment_lengths):
            raise ConfigurationError("fragment_lengths must contain positive integers")
        if len(set(self.fragment_lengths)) != len(self.fragment_lengths):
            raise ConfigurationError("fragment_lengths must not contain duplicates")
        minimum_fragments = 2 * len(self.fragment_lengths)
        if self.fragments_per_genome < minimum_fragments:
            raise ConfigurationError(
                f"fragments_per_genome must be at least {minimum_fragments} so every "
                "genome contributes train and test records at every requested length"
            )
        if self.strand_mode not in ("both", "forward"):
            raise ConfigurationError("strand_mode must be 'both' or 'forward'")
        if not 0.0 <= self.max_ambiguous_fraction <= 1.0:
            raise ConfigurationError("max_ambiguous_fraction must be between 0 and 1")
        if self.auto_holdout_count < 1:
            raise ConfigurationError("auto_holdout_count must be at least 1")
        if not 5 <= self.similarity_k <= 63 or self.similarity_k % 2 == 0:
            raise ConfigurationError("similarity_k must be an odd integer between 5 and 63")
        if self.sketch_size < 100:
            raise ConfigurationError("sketch_size must be at least 100")
        if not 0.0 <= self.max_train_similarity <= 1.0:
            raise ConfigurationError("max_train_similarity must be between 0 and 1")
        if not 0.0 <= self.min_similarity_coverage <= 1.0:
            raise ConfigurationError("min_similarity_coverage must be between 0 and 1")
        if self.max_train_similarity < self.similarity_bands.high:
            raise ConfigurationError(
                "max_train_similarity must be at least the high similarity-band threshold"
            )
        object.__setattr__(self, "fragment_lengths", tuple(sorted(self.fragment_lengths)))

    @classmethod
    def from_mapping(cls, values: Mapping[str, Any], *, base_dir: Path | None = None) -> Self:
        """Construct a config from TOML/JSON-like values.

        Hyphenated CLI-style keys are accepted and converted to underscores.
        Relative paths are resolved from the configuration file's directory.
        """

        raw = _normalize_keys(values)
        known = {field_.name for field_ in cls.__dataclass_fields__.values()}
        unknown = sorted(set(raw) - known - {"schema_version"})
        if unknown:
            raise ConfigurationError(f"Unknown configuration field(s): {', '.join(unknown)}")
        schema_version = _require_integer(
            raw.pop("schema_version", CONFIG_SCHEMA_VERSION), "schema_version"
        )
        if schema_version != CONFIG_SCHEMA_VERSION:
            raise ConfigurationError(
                f"Unsupported config schema_version {schema_version}; expected {CONFIG_SCHEMA_VERSION}"
            )
        path_base = (base_dir or Path.cwd()).resolve()
        virus_paths = _as_paths(
            raw.pop("virus_paths", ()), base_dir=path_base, field_name="virus_paths"
        )
        host_paths = _as_paths(
            raw.pop("host_paths", ()), base_dir=path_base, field_name="host_paths"
        )
        output_raw = raw.pop("output_dir", "benchmark-output")
        output_dir = _as_output_path(output_raw, base_dir=path_base)
        metadata_values = _as_paths(
            raw.pop("metadata_path", None), base_dir=path_base, field_name="metadata_path"
        )
        similarity_values = _as_paths(
            raw.pop("similarity_table", None), base_dir=path_base, field_name="similarity_table"
        )
        if len(metadata_values) > 1:
            raise ConfigurationError("metadata_path must be exactly one path")
        if len(similarity_values) > 1:
            raise ConfigurationError("similarity_table must be exactly one path")
        return cls(
            virus_paths=virus_paths,
            host_paths=host_paths,
            output_dir=output_dir,
            metadata_path=metadata_values[0] if metadata_values else None,
            splits=parse_splits(raw.pop("splits", None)),
            similarity_bands=_parse_similarity_bands(raw.pop("similarity_bands", None)),
            similarity_table=similarity_values[0] if similarity_values else None,
            **raw,
        )

    @classmethod
    def from_toml(cls, path: Path) -> Self:
        """Load ``[benchmark]`` from a TOML file with relative path support."""

        values, base_dir = load_toml_mapping(path)
        return cls.from_mapping(values, base_dir=base_dir)

    def as_manifest_dict(self) -> dict[str, Any]:
        """Return a stable JSON-compatible representation for provenance."""

        result = asdict(self)
        result["schema_version"] = CONFIG_SCHEMA_VERSION
        for key in ("virus_paths", "host_paths"):
            result[key] = [str(path) for path in result[key]]
        for key in ("output_dir", "metadata_path", "similarity_table"):
            if result[key] is not None:
                result[key] = str(result[key])
        result["splits"] = [kind.value for kind in self.splits]
        result["temporal_cutoff"] = (
            self.temporal_cutoff.isoformat() if self.temporal_cutoff else None
        )
        result["duplicate_policy"] = self.duplicate_policy.value
        result["missing_metadata"] = self.missing_metadata.value
        return result
