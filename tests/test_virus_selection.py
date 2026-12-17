"""Viral origin selection is independent of host selection and viral holdout."""

from __future__ import annotations

import csv
import json
from dataclasses import replace
from pathlib import Path

import pytest

from chimera.config import BenchmarkConfig, MissingMetadataPolicy, SplitKind
from chimera.errors import ConfigurationError, InputError, IntegrityError
from chimera.output import sha256_file, write_checksums, write_json, write_tsv
from chimera.pipeline import generate_benchmark
from chimera.references import read_metadata
from chimera.validation import validate_bundle

TINY = Path(__file__).resolve().parents[1] / "examples" / "tiny"


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


@pytest.fixture
def viral_selection(tmp_path: Path) -> BenchmarkConfig:
    config = BenchmarkConfig.from_toml(TINY / "chimera.toml")
    other = tmp_path / "other-viruses.fna"
    other.write_text(">v_other\nACCT\n>v_unknown\nCAGA\n", encoding="utf-8")
    # Segment membership follows the genome's classification, even across files.
    segments = tmp_path / "segments.fna"
    segments.write_text(">alpha_part\nCCGAT\n>other_part\nTTACG\n", encoding="utf-8")
    host = tmp_path / "other-host.fna"
    host.write_text(">h_other\n" + "CGTT" * 30 + "\n", encoding="utf-8")
    rows = _rows(TINY / "metadata.tsv")
    rows.extend(
        [
            {"sequence_id": "v_other", "realm": "Otherviria", "clade": "Example viruses"},
            {"sequence_id": "v_unknown", "realm": "Exampleviria"},
            {"sequence_id": "alpha_part", "genome_id": "v_alpha", "release_date": "2018-05-11"},
            {"sequence_id": "other_part", "genome_id": "v_other"},
            {"sequence_id": "h_other", "domain": "Archaea"},
        ]
    )
    metadata = write_tsv(tmp_path / "metadata.tsv", rows, tuple(rows[0]))
    return replace(
        config,
        virus_paths=(*config.virus_paths, other, segments),
        host_paths=(*config.host_paths, host),
        metadata_path=metadata,
        output_dir=tmp_path / "bundle",
        virus_origins=("realm=Exampleviria", "clade=Example viruses"),
        missing_metadata=MissingMetadataPolicy.EXCLUDE,
    )


def test_mixed_origin_selection_precedes_all_splits_and_preserves_viral_holdout(viral_selection):
    config = replace(viral_selection, host_origins=("domain=Bacteria",))
    root = generate_benchmark(config).output_dir
    assert {"virus_origin_selection", "host_origin_selection"} <= set(validate_bundle(root).checks)
    excluded = {row["genome_id"]: row for row in _rows(root / "excluded.tsv")}
    assert {key: row["reason"] for key, row in excluded.items()} == {
        "v_other": "virus_origin_mismatch",
        "v_unknown": "missing_virus_origin",
        "h_other": "host_origin_mismatch",
    }
    assert set(json.loads(excluded["v_other"]["source_input_ids"])) == {
        f"sha256:{sha256_file(path)}" for path in config.virus_paths[1:]
    }
    retained = {"v_alpha", "v_beta", "h_old", "h_new"}
    assert {row["sequence_id"] for row in _rows(root / "sequences.tsv")} == retained | {
        "alpha_part"
    }
    for kind in SplitKind:
        assignments = _rows(root / kind.directory_name / "assignments.tsv")
        assert {row["genome_id"] for row in assignments} == retained
        if kind is SplitKind.TAXONOMY:
            assert {
                row["genome_id"]: row["partition"] for row in assignments if row["label"] == "virus"
            } == {"v_alpha": "train", "v_beta": "test"}


def test_virus_only_selection_keeps_all_host_taxonomy(viral_selection):
    config = replace(viral_selection, splits=(SplitKind.GENOME,))
    root = generate_benchmark(config).output_dir
    assert "host_origin_selection" not in validate_bundle(root).checks
    hosts = {
        row["genome_id"]: json.loads(row["taxonomy"])
        for row in _rows(root / "references.tsv")
        if row["label"] == "host"
    }
    assert config.metadata_path is not None
    metadata = read_metadata(config.metadata_path)
    assert hosts == {key: dict(metadata[key].taxonomy) for key in ("h_new", "h_old", "h_other")}


def test_viral_selection_checks_missing_evidence_and_post_selection_viability(viral_selection):
    with pytest.raises(InputError, match="v_unknown"):
        generate_benchmark(replace(viral_selection, missing_metadata="error"), dry_run=True)
    with pytest.raises(ConfigurationError, match="found 1"):
        generate_benchmark(
            replace(viral_selection, virus_origins=("clade=Alpha lineage",)), dry_run=True
        )
    with pytest.raises(ConfigurationError, match="at least two represented viral taxa"):
        generate_benchmark(
            replace(
                viral_selection,
                splits=(SplitKind.TAXONOMY,),
                taxonomy_rank="realm",
                holdout_taxa=(),
            ),
            dry_run=True,
        )


@pytest.mark.parametrize("change", ["narrow_selector", "matching_virus", "wrong_input_label"])
def test_replay_checks_viral_selectors_and_excluded_evidence(viral_selection, change):
    config = replace(viral_selection, splits=(SplitKind.GENOME,))
    root = generate_benchmark(config).output_dir
    if change == "matching_virus":
        path = root / "excluded.tsv"
        rows = _rows(path)
        other = next(row for row in rows if row["genome_id"] == "v_other")
        other["source_taxonomy"] = '{"realm":"Exampleviria","clade":"Example viruses"}'
        write_tsv(path, rows, tuple(rows[0]))
    else:
        path = root / "resolved-config.json"
        values = json.loads(path.read_text())
        if change == "narrow_selector":
            values["virus_origins"] = ["clade=alpha lineage", "realm=exampleviria"]
        else:
            # This input contains only filtered viruses, so retained sequences
            # alone cannot tell which input channel supplied the file.
            receipt = f"sha256:{sha256_file(config.virus_paths[1])}"
            values["virus_paths"].remove(receipt)
            values["host_paths"] = sorted([*values["host_paths"], receipt])
        write_json(path, values)
    write_checksums(root)
    with pytest.raises(IntegrityError):
        validate_bundle(root)
