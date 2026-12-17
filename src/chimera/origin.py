"""Independent host and virus selection by supplied rank names, clade names and NCBI taxonomy IDs."""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from functools import lru_cache

from .errors import ConfigurationError
from .models import Label
from .taxonomy import HOST_RANKS, VIRUS_RANKS, validate_taxid

_FIELDS = {
    Label.HOST: (*HOST_RANKS, "clade", "taxid"),
    Label.VIRUS: (*VIRUS_RANKS, "clade", "taxid"),
}


def parse_origins(value: object, label: Label) -> tuple[str, ...]:
    """Canonicalize selectors so case, repetition and order do not affect a run."""

    option = f"{label.value}_origins"
    fields = _FIELDS[label]
    if isinstance(value, str):
        values: Iterable[object] = (value,)
    elif isinstance(value, Iterable) and not isinstance(value, (bytes, bytearray, Mapping)):
        values = value
    else:
        raise ConfigurationError(f"{option} must be a FIELD=VALUE or a list of selectors")
    selectors: set[str] = set()
    for item in values:
        if not isinstance(item, str) or not item.isprintable() or item.count("=") != 1:
            raise ConfigurationError(f"{option} must contain printable FIELD=VALUE selectors")
        field, name = (part.strip().casefold() for part in item.split("="))
        if field not in fields:
            raise ConfigurationError(
                f"Unknown {option} field {field!r}. Choose from {', '.join(fields)}"
            )
        if not name:
            raise ConfigurationError(f"{option} requires a non-empty value for {field}")
        if field in {"realm", "domain"} and name == "viruses":
            raise ConfigurationError(
                f"Invalid {option} value. Viruses is the acellular root. Use --virus-origin taxid=10239."
            )
        if field == "clade" and ";" in name:
            raise ConfigurationError(f"Specify each clade separately in {option}")
        if field == "taxid":
            try:
                validate_taxid(name)
            except ValueError as exc:
                raise ConfigurationError(f"Invalid {option} taxid: {exc}") from exc
        selectors.add(f"{field}={name}")
    return tuple(sorted(selectors))


@lru_cache(maxsize=32)
def _by_field(origins: tuple[str, ...]) -> dict[str, set[str]]:
    """Group alternatives once for all genomes in a catalog."""

    grouped: dict[str, set[str]] = {}
    for selector in origins:
        field, name = selector.split("=", 1)
        grouped.setdefault(field, set()).add(name)
    return grouped


def origin_reason(
    taxonomy: Mapping[str, str], origins: tuple[str, ...], label: Label
) -> str | None:
    """Match normalized selectors, accepting any value per field and requiring every field.

    A known mismatch settles an exclusion even if another field is unknown.
    A nonmatching source TaxID alone cannot rule out membership via an ancestor.
    """

    missing = False
    for field, choices in _by_field(origins).items():
        value = taxonomy.get(field)
        if not value:
            missing = True
            continue
        if field == "taxid":
            if value in choices:
                continue
            lineage = taxonomy.get("lineage_taxids")
            if not lineage:
                missing = True
                continue
            if choices.isdisjoint(lineage.split(";")):
                return f"{label.value}_origin_mismatch"
        elif field == "clade":
            if choices.isdisjoint(value.casefold().split(";")):
                return f"{label.value}_origin_mismatch"
        elif value.casefold() not in choices:
            return f"{label.value}_origin_mismatch"
    return f"missing_{label.value}_origin" if missing else None
