"""Whole-genome host selection, preflight evidence and validation replay."""

from __future__ import annotations

import csv
import json
from dataclasses import replace
from pathlib import Path

import pytest

from chimera.config import BenchmarkConfig, DuplicatePolicy, MissingMetadataPolicy, SplitKind
from chimera.errors import ConfigurationError, InputError, IntegrityError
from chimera.fasta import read_fasta
from chimera.output import write_checksums, write_json, write_tsv
from chimera.pipeline import generate_benchmark
from chimera.validation import validate_bundle

TINY = Path(__file__).resolve().parents[1] / "examples" / "tiny"


def _rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


@pytest.fixture
def selection(tmp_path: Path) -> BenchmarkConfig:
    config = BenchmarkConfig.from_toml(TINY / "chimera.toml")
    other = tmp_path / "other.fna"
    # The extra hosts are too short to sample and share a file with no retained
    # sequences. Their receipt and the evidence for each exclusion must survive.
    other.write_text(">other\nACCT\n>copy\nACCT\n>unknown\nCAGA\n", encoding="utf-8")
    contig = tmp_path / "segment.fna"
    contig.write_text(">segment\nCCGAT\n", encoding="utf-8")
    rows = _rows(TINY / "metadata.tsv")
    columns = (*rows[0], "taxid", "lineage_taxids")
    for row in rows:
        # Invented IDs for a synthetic tree, with both a self and an ancestor match.
        if row["sequence_id"] == "h_old":
            row.update(taxid="990001", lineage_taxids="1;2")
        if row["sequence_id"] == "h_new":
            row.update(taxid="990002", lineage_taxids="1;2;990001")
    rows.append({"sequence_id": "segment", "genome_id": "h_new", "release_date": "2023-09-14"})
    for name in ("other", "copy"):
        rows.append({"sequence_id": name, "domain": "Archaea"})
    rows.append({"sequence_id": "unknown", "domain": "Bacteria"})
    metadata = write_tsv(tmp_path / "metadata.tsv", rows, columns)
    return replace(
        config,
        host_paths=(*config.host_paths, other, contig),
        metadata_path=metadata,
        output_dir=tmp_path / "bundle",
        host_origins=("domain=Bacteria", "clade=Example group", "taxid=990001"),
        missing_metadata=MissingMetadataPolicy.EXCLUDE,
        duplicate_policy=DuplicatePolicy.DROP,
    )


def test_whole_host_selection_precedes_every_split(selection):
    root = selection.output_dir
    preview = generate_benchmark(selection, dry_run=True)
    assert not root.exists()
    assert preview.summary["preflight_exclusions"] == {
        "host_origin_mismatch": 2,
        "missing_host_origin": 1,
    }
    result = generate_benchmark(selection)
    assert result.summary["host_genomes"] == result.summary["virus_genomes"] == 2
    assert "host_origin_selection" in validate_bundle(root).checks
    config = json.loads((root / "resolved-config.json").read_text())
    assert config["host_origins"] == list(selection.host_origins)
    assert len(config["host_paths"]) == 3
    references = {row["genome_id"]: row for row in _rows(root / "references.tsv")}
    assert set(references) == {"h_old", "h_new", "v_alpha", "v_beta"}
    assert json.loads(references["h_new"]["taxonomy"])["lineage_taxids"] == "1;2;990001"
    assert json.loads(references["h_old"]["metadata_extra"])["taxonomy_source"] == "synthetic"
    assert {contig.sequence_id for contig in read_fasta(root / "source-sequences.fasta.gz")} == {
        *references,
        "segment",
    }
    excluded = {row["genome_id"]: row for row in _rows(root / "excluded.tsv")}
    assert set(excluded) == {"copy", "other", "unknown"}
    assert excluded["unknown"]["reason"] == "missing_host_origin"
    for name in ("copy", "other"):
        assert not excluded[name]["duplicate_of"]
        assert excluded[name]["reason"] == "host_origin_mismatch"
        assert json.loads(excluded[name]["source_taxonomy"]) == {"domain": "Archaea"}
    assert "taxid=990001" in (root / "REPORT.md").read_text()
    for kind in SplitKind:
        assignments = _rows(root / kind.directory_name / "assignments.tsv")
        assert {row["genome_id"] for row in assignments} == set(references)
        if kind is SplitKind.TAXONOMY:
            held = {
                row["genome_id"] for row in assignments if row["reason"] == "selected_taxon_holdout"
            }
            assert held == {"v_beta"}


def test_missing_origin_needs_explicit_exclusion_and_viable_selection(selection):
    with pytest.raises(InputError, match=r"unknown.*--missing-metadata exclude"):
        generate_benchmark(replace(selection, missing_metadata="error"))
    with pytest.raises(ConfigurationError, match=r"found 1.*host selection"):
        generate_benchmark(replace(selection, host_origins=("phylum=Alphaexampleota",)))
    assert not selection.output_dir.exists()


def test_selection_cannot_hide_cross_class_conflicts(selection):
    host = selection.host_paths[1]
    virus = read_fasta(selection.virus_paths[0])[0]
    host.write_text(host.read_text().replace("ACCT", virus.sequence))
    with pytest.raises(InputError, match="Cross-class content conflict"):
        generate_benchmark(selection, dry_run=True)


@pytest.mark.parametrize(
    ("change", "message"),
    [
        ("nonmatching_selection", "Retained host"),
        ("noncanonical_selection", "sorted, unique, case-folded"),
        ("wrong_policy", "host origin exclusion"),
        ("matches_selection", "host origin exclusion"),
        ("bad_lineage", "invalid source taxonomy"),
        ("retained_digest", "duplicates a retained genome"),
        ("duplicate", "invalid duplicate filtered host"),
    ],
)
def test_validate_replays_selection_with_fresh_checksums(selection, change, message):
    config = replace(selection, splits=(SplitKind.GENOME,))
    root = generate_benchmark(config).output_dir
    if change in {"nonmatching_selection", "noncanonical_selection", "wrong_policy", "duplicate"}:
        path = root / "resolved-config.json"
        values = json.loads(path.read_text())
        if change == "nonmatching_selection":
            values["host_origins"] = ["domain=bacteria", "phylum=alphaexampleota"]
        elif change == "noncanonical_selection":
            values["host_origins"].append("domain=BACTERIA")
        elif change == "wrong_policy":
            values["missing_metadata"] = "error"
        else:
            values["duplicate_policy"] = "error"
        write_json(path, values)
    else:
        path = root / "excluded.tsv"
        rows = _rows(path)
        if change == "matches_selection":
            rows[0]["source_taxonomy"] = next(
                row["taxonomy"]
                for row in _rows(root / "references.tsv")
                if row["genome_id"] == "h_old"
            )
        elif change == "bad_lineage":
            rows[0]["source_taxonomy"] = '{"domain":"Archaea","taxid":"0"}'
        else:
            rows[0]["source_sha256"] = _rows(root / "references.tsv")[0]["sha256"]
        write_tsv(path, rows, tuple(rows[0]))
    write_checksums(root)
    with pytest.raises(IntegrityError, match=message):
        validate_bundle(root)
