"""Normalize declared source taxonomy without querying a live taxonomy database."""

from __future__ import annotations

import re
from collections.abc import Mapping

from .models import Label

_SHARED_RANKS = ("kingdom", "phylum", "class", "order", "family", "genus", "species")
HOST_RANKS = ("domain", *_SHARED_RANKS)
VIRUS_RANKS = ("realm", *_SHARED_RANKS)
TAXONOMY_RANKS = ("realm", *HOST_RANKS)
LINEAGE_FIELDS = ("clade", "taxid", "lineage_taxids")
CELLULAR_DOMAINS = frozenset({"bacteria", "archaea", "eukaryota"})


def validate_taxid(value: str) -> str:
    """Require the canonical positive decimal form of an NCBI TaxID."""

    if not isinstance(value, str) or not re.fullmatch(r"[1-9][0-9]*", value):
        raise ValueError(
            f"taxid must be a positive decimal integer without leading zeros: {value!r}"
        )
    return value


def _normalize_list(field: str, value: str, taxid: str | None) -> str:
    members = [item.strip() for item in value.split(";")]
    if not all(members) or len({item.casefold() for item in members}) != len(members):
        raise ValueError(f"{field} must contain unique non-empty semicolon-separated values")
    if field == "clade":
        return ";".join(sorted(members, key=str.casefold))

    if taxid is None:
        raise ValueError("lineage_taxids requires the source taxid")
    for member in members:
        validate_taxid(member)
    # Accept both orientations when an endpoint identifies the direction.
    # Store only ancestors, from the root towards the immediate parent.
    if members[-1] == "1" or members[0] == taxid:
        members.reverse()
    if members[-1] == taxid:
        members.pop()
    if taxid in members or "1" in members[1:] or (taxid == "1" and members):
        raise ValueError("lineage_taxids must place root and source taxid at opposite ends")
    return ";".join(members)


def normalize_taxonomy(row: Mapping[str, str]) -> dict[str, str]:
    """Read trimmed metadata fields, resolving aliases and preserving name spelling."""

    taxonomy: dict[str, str] = {}
    for field in (*TAXONOMY_RANKS, *LINEAGE_FIELDS, "superkingdom"):
        for key in (field, f"tax_{field}"):
            value = row.get(key, "")
            if not value:
                continue
            if value != value.strip() or any(char in value for char in "\x00\r\n"):
                raise ValueError(f"{key} must be a trimmed single line without NUL bytes")
            if field == "taxid":
                validate_taxid(value)
            elif field in {"clade", "lineage_taxids"}:
                value = _normalize_list(field, value, taxonomy.get("taxid"))
            if taxonomy.setdefault(field, value).casefold() != value.casefold():
                raise ValueError(f"conflicting values for {field} and tax_{field}")

    # Historical superkingdom=Viruses is neither a domain nor a viral realm.
    legacy = taxonomy.pop("superkingdom", "")
    if legacy and legacy.casefold() != taxonomy.get("domain", legacy).casefold():
        raise ValueError("conflicting values for domain and superkingdom")
    if legacy.casefold() in CELLULAR_DOMAINS:
        taxonomy.setdefault("domain", legacy)
    if taxonomy.get("domain", "").casefold() == "viruses":
        raise ValueError("Viruses is not a cellular domain")
    if taxonomy.get("realm", "").casefold() == "viruses":
        raise ValueError("Viruses is the acellular root. Supply the viral realm or leave it blank")
    if not taxonomy.get("lineage_taxids"):
        taxonomy.pop("lineage_taxids", None)
    return taxonomy


def check_source_label(
    label: Label, taxonomy: Mapping[str, str], extra: Mapping[str, str] | None = None
) -> None:
    """Keep isolation-host annotations separate from source-organism taxonomy."""

    if label is Label.VIRUS and "domain" in taxonomy:
        raise ValueError(
            "A viral source cannot have a cellular domain. Use realm for the virus "
            "and isolation_host_domain for its host."
        )
    if label is Label.HOST:
        if "realm" in taxonomy:
            raise ValueError("A host reference cannot have a viral realm. Use domain.")
        if extra and any(
            extra.get(key, "").casefold() == "viruses"
            for key in ("superkingdom", "tax_superkingdom")
        ):
            raise ValueError("A host reference cannot have superkingdom=Viruses")


def validate_taxonomy(taxonomy: Mapping[str, str]) -> None:
    """Reject malformed or noncanonical taxonomy in a serialized inventory."""

    if normalize_taxonomy(taxonomy) != taxonomy:
        raise ValueError("taxonomy contains unknown fields or noncanonical values")
