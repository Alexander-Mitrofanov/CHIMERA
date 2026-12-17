"""Versioned JSON Schema discovery and offline instance validation.

Schemas are loaded from package data in an installed wheel.  Editable source
checkouts fall back to the repository's top-level ``schemas`` directory, so the
same public API works in both development and publication environments.
"""

from __future__ import annotations

import json
import math
from enum import StrEnum
from functools import cache
from importlib import resources
from importlib.resources.abc import Traversable
from pathlib import Path
from typing import Final, TypeAlias, TypeGuard, cast

from jsonschema import Draft202012Validator, FormatChecker
from jsonschema.exceptions import SchemaError
from referencing import Registry, Resource
from referencing.exceptions import Unresolvable
from referencing.jsonschema import DRAFT202012, SchemaRegistry

from .errors import ConfigurationError, IntegrityError

JsonScalar: TypeAlias = str | int | float | bool | None
JsonValue: TypeAlias = JsonScalar | list["JsonValue"] | dict[str, "JsonValue"]
JsonObject: TypeAlias = dict[str, JsonValue]


class SchemaName(StrEnum):
    """Stable public names for CHIMERA's versioned JSON Schemas."""

    BUNDLE = "bundle"
    SPLIT = "split"
    METADATA_ROW = "metadata-row"
    TRUTH_ROW = "truth-row"
    REFERENCE_ROW = "reference-row"
    SEQUENCE_ROW = "sequence-row"
    ASSIGNMENT_ROW = "assignment-row"
    EXCLUSION_ROW = "exclusion-row"
    RESOLVED_CONFIG = "resolved-config"


_SCHEMA_FILES: Final[dict[SchemaName, str]] = {
    SchemaName.BUNDLE: "benchmark-bundle.schema.json",
    SchemaName.SPLIT: "split-manifest.schema.json",
    SchemaName.METADATA_ROW: "reference-metadata-row.schema.json",
    SchemaName.TRUTH_ROW: "truth-row.schema.json",
    SchemaName.REFERENCE_ROW: "reference-row.schema.json",
    SchemaName.SEQUENCE_ROW: "sequence-row.schema.json",
    SchemaName.ASSIGNMENT_ROW: "assignment-row.schema.json",
    SchemaName.EXCLUSION_ROW: "exclusion-row.schema.json",
    SchemaName.RESOLVED_CONFIG: "resolved-config.schema.json",
}

JSON_SCHEMA_NAMES: Final[tuple[str, ...]] = tuple(name.value for name in SchemaName)
"""Canonical names accepted by ``chimera schema`` and :func:`load_schema`."""


class SchemaValidationError(IntegrityError):
    """A JSON-compatible instance violates a published CHIMERA schema."""


def _coerce_schema_name(name: SchemaName | str) -> SchemaName:
    if isinstance(name, SchemaName):
        return name
    try:
        return SchemaName(name)
    except (TypeError, ValueError) as error:
        choices = ", ".join(JSON_SCHEMA_NAMES)
        raise ConfigurationError(f"Unknown JSON Schema {name!r}; choose from: {choices}") from error


def _schema_candidates(filename: str) -> tuple[Traversable, ...]:
    packaged = resources.files("chimera").joinpath("schemas", filename)
    source_checkout = Path(__file__).resolve().parents[2] / "schemas" / filename
    return packaged, source_checkout


def _read_schema_text(name: SchemaName) -> str:
    filename = _SCHEMA_FILES[name]
    failures: list[str] = []
    for candidate in _schema_candidates(filename):
        try:
            if candidate.is_file():
                return candidate.read_text(encoding="utf-8")
        except (OSError, UnicodeError) as error:
            failures.append(f"{candidate}: {error}")
    detail = f" ({'; '.join(failures)})" if failures else ""
    raise ConfigurationError(f"Packaged JSON Schema resource {filename!r} is unavailable{detail}")


def _is_json_value(value: object) -> TypeGuard[JsonValue]:
    if isinstance(value, float):
        return math.isfinite(value)
    if value is None or isinstance(value, (str, int, bool)):
        return True
    if isinstance(value, list):
        return all(_is_json_value(item) for item in value)
    if isinstance(value, dict):
        return all(isinstance(key, str) and _is_json_value(item) for key, item in value.items())
    return False


def load_schema(name: SchemaName | str) -> JsonObject:
    """Load one schema as a fresh JSON object.

    Returning a fresh object prevents mutations by one caller from corrupting
    subsequent validation or CLI output.
    """

    schema_name = _coerce_schema_name(name)
    try:
        decoded: object = json.loads(_read_schema_text(schema_name))
    except (ValueError, RecursionError) as error:
        raise ConfigurationError(
            f"Packaged JSON Schema {_SCHEMA_FILES[schema_name]!r} is malformed: {error}"
        ) from error
    if not isinstance(decoded, dict) or not _is_json_value(decoded):
        raise ConfigurationError(
            f"Packaged JSON Schema {_SCHEMA_FILES[schema_name]!r} is not a JSON object"
        )
    return cast(JsonObject, decoded)


def schema_filename(name: SchemaName | str) -> str:
    """Return the canonical package filename for a public schema name."""

    return _SCHEMA_FILES[_coerce_schema_name(name)]


def _offline_registry() -> SchemaRegistry:
    registry: SchemaRegistry = Registry()
    for name in SchemaName:
        document = load_schema(name)
        identifier = document.get("$id")
        if not isinstance(identifier, str) or not identifier:
            raise ConfigurationError(f"JSON Schema {name.value!r} has no nonempty $id")
        if identifier in registry:
            raise ConfigurationError(f"Duplicate packaged JSON Schema $id {identifier!r}")
        registry = registry.with_resource(
            identifier,
            Resource.from_contents(document, default_specification=DRAFT202012),
        )
    return registry


@cache
def _compiled_validator(schema_name: SchemaName) -> Draft202012Validator:
    """Compile each installed contract once, keeping the cached document private."""

    document = load_schema(schema_name)
    try:
        Draft202012Validator.check_schema(document)
    except SchemaError as error:
        raise ConfigurationError(
            f"Packaged JSON Schema {schema_name.value!r} is invalid: {error.message}"
        ) from error
    return Draft202012Validator(
        document,
        registry=_offline_registry(),
        format_checker=FormatChecker(),
    )


def validate_instance(instance: object, schema: SchemaName | str) -> None:
    """Validate *instance* against one packaged schema without network access.

    Raises:
        ConfigurationError: If a packaged schema is missing or invalid.
        SchemaValidationError: If *instance* violates the selected contract.
    """

    schema_name = _coerce_schema_name(schema)
    validator = _compiled_validator(schema_name)
    try:
        is_json = _is_json_value(instance)
    except RecursionError as error:
        raise SchemaValidationError(
            f"{schema_name.value} instance exceeds JSON nesting limit"
        ) from error
    if not is_json:
        raise SchemaValidationError(f"{schema_name.value} instance must be finite JSON data")
    errors = sorted(
        validator.iter_errors(instance),
        key=lambda error: tuple(str(part) for part in error.absolute_path),
    )
    if errors:
        validation_error = errors[0]
        location = "/".join(str(part) for part in validation_error.absolute_path) or "$"
        raise SchemaValidationError(
            f"{schema_name.value} schema violation at {location}: {validation_error.message}"
        )


def validate_packaged_schemas() -> None:
    """Check every packaged schema and all in-package references."""

    registry = _offline_registry()
    for identifier, resource in registry.items():
        try:
            Draft202012Validator.check_schema(resource.contents)
        except SchemaError as error:
            raise ConfigurationError(
                f"Packaged JSON Schema {identifier!r} is invalid: {error.message}"
            ) from error
        # Validator construction is lazy. Walk every subschema, including unused
        # branches, without following references recursively through cycles.
        pending = [(resource, registry.resolver(base_uri=identifier))]
        while pending:
            current, resolver = pending.pop()
            if isinstance(current.contents, bool):
                continue
            ref = current.contents.get("$ref")
            if isinstance(ref, str):
                try:
                    resolver.lookup(ref)
                except Unresolvable as error:
                    raise ConfigurationError(
                        f"Packaged JSON Schema {identifier!r} has an unresolved $ref {ref!r}"
                    ) from error
            pending.extend(
                (child, resolver.in_subresource(child)) for child in current.subresources()
            )


__all__ = [
    "JSON_SCHEMA_NAMES",
    "JsonObject",
    "JsonValue",
    "SchemaName",
    "SchemaValidationError",
    "load_schema",
    "schema_filename",
    "validate_instance",
    "validate_packaged_schemas",
]
