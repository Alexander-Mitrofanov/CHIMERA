from __future__ import annotations

import argparse
import json
import logging
import runpy
from pathlib import Path

import pytest

import chimera.cli as cli_module
from chimera.cli import _config_from_namespace, build_parser, legacy_main, main
from chimera.config import BenchmarkConfig, SplitKind
from chimera.errors import ConfigurationError, IntegrityError
from chimera.pipeline import BenchmarkResult


def write_inputs(tmp_path: Path) -> tuple[Path, Path]:
    virus = tmp_path / "virus.fna"
    host = tmp_path / "host.fna"
    virus.write_text(">v1\n" + "ACGT" * 30 + "\n", encoding="utf-8")
    host.write_text(">h1\n" + "GATTACA" * 20 + "\n", encoding="utf-8")
    return virus, host


@pytest.mark.parametrize(
    ("setting", "field_name"),
    [
        ("fragment_lengths = [31.9]", "fragment_lengths"),
        ("schema_version = 1.9", "schema_version"),
        ('test_fraction = "0.2"', "test_fraction"),
        ('overwrite = "false"', "overwrite"),
        ('metadata_path = ["a.tsv", "b.tsv"]', "metadata_path"),
    ],
)
def test_malformed_toml_returns_an_input_error_before_opening_references(
    tmp_path, caplog, setting, field_name
):
    path = tmp_path / "invalid.toml"
    path.write_text(
        '[benchmark]\nvirus_paths = ["v.fna"]\nhost_paths = ["h.fna"]\n' + setting + "\n",
        encoding="utf-8",
    )

    assert main(["generate", "--config", str(path)]) == 2
    assert field_name in caplog.text
    assert "does not exist" not in caplog.text


def test_root_help_exposes_recommended_one_click_command(capsys):
    with pytest.raises(SystemExit) as raised:
        build_parser().parse_args(["--help"])
    assert raised.value.code == 0
    output = capsys.readouterr().out
    assert "suite" in output
    assert "all five benchmark protocols" in output
    assert "validate" in output


def test_suite_help_uses_plain_scientific_names(capsys):
    with pytest.raises(SystemExit) as raised:
        build_parser().parse_args(["suite", "--help"])
    assert raised.value.code == 0
    output = capsys.readouterr().out
    assert "--release-date-cutoff" in output
    assert "--holdout-taxon" in output
    assert "--max-train-similarity" in output
    assert "--split" not in output
    assert "deposition" not in output.lower()

    with pytest.raises(SystemExit) as raised:
        build_parser().parse_args(["generate", "--help"])
    assert raised.value.code == 0
    assert "--split" in capsys.readouterr().out


def test_cli_flags_override_config_and_resolve_from_cwd(tmp_path, monkeypatch):
    config_dir = tmp_path / "config"
    config_dir.mkdir()
    config_path = config_dir / "suite.toml"
    config_path.write_text(
        """
[benchmark]
virus_paths = ["old-virus.fna"]
host_paths = ["old-host.fna"]
output_dir = "old-output"
test_fraction = 0.1
""".strip(),
        encoding="utf-8",
    )
    invocation = tmp_path / "invocation"
    invocation.mkdir()
    monkeypatch.chdir(invocation)
    args = build_parser().parse_args(
        [
            "generate",
            "--config",
            str(config_path),
            "--virus",
            "new-virus.fna",
            "--test-fraction",
            "0.3",
            "--split",
            "genome,temporal",
        ]
    )

    config = _config_from_namespace(args)

    assert config.virus_paths == ((invocation / "new-virus.fna").resolve(),)
    assert config.host_paths == ((config_dir / "old-host.fna").resolve(),)
    assert config.test_fraction == 0.3
    assert config.splits == (SplitKind.GENOME, SplitKind.TEMPORAL)


def test_suite_rejects_a_selected_protocol_subset_from_toml(tmp_path):
    config_path = tmp_path / "subset.toml"
    config_path.write_text(
        '[benchmark]\nvirus_paths = ["v.fna"]\nhost_paths = ["h.fna"]\nsplits = ["genome"]\n',
        encoding="utf-8",
    )
    args = build_parser().parse_args(["suite", "--config", str(config_path)])

    with pytest.raises(ConfigurationError, match="suite always generates all five protocols"):
        _config_from_namespace(args)


@pytest.mark.parametrize("command", ["generate", "suite"])
def test_cli_host_origins_replace_toml_selection(command, tmp_path):
    config = tmp_path / "origins.toml"
    config.write_text(
        '[benchmark]\nvirus_paths = ["v.fna"]\nhost_paths = ["h.fna"]\n'
        'metadata_path = "metadata.tsv"\nhost_origins = ["domain=Archaea"]\n',
        encoding="utf-8",
    )
    args = [command, "--config", str(config)]
    assert _config_from_namespace(build_parser().parse_args(args)).host_origins == (
        "domain=archaea",
    )
    args.extend(["--host-origin", "domain=Bacteria", "--host-origin", "clade=Example"])
    assert _config_from_namespace(build_parser().parse_args(args)).host_origins == (
        "clade=example",
        "domain=bacteria",
    )


def test_suite_parser_rejects_generate_only_split_flag(capsys):
    with pytest.raises(SystemExit) as raised:
        build_parser().parse_args(["suite", "--split", "genome"])
    assert raised.value.code == 2
    assert "unrecognized arguments" in capsys.readouterr().err


def test_schema_command_is_machine_readable(capsys):
    assert main(["schema", "metadata"]) == 0
    header = capsys.readouterr().out.strip().split("\t")
    assert header[:2] == ["sequence_id", "genome_id"]
    assert "release_date" in header
    assert {"domain", "realm", "taxid", "lineage_taxids", "clade"} <= set(header)


@pytest.mark.parametrize("command", ["generate", "suite"])
def test_virus_cli_overrides_only_its_own_channel(command, tmp_path):
    config = tmp_path / "origins.toml"
    config.write_text(
        '[benchmark]\nvirus_paths = ["v.fna"]\nhost_paths = ["h.fna"]\n'
        'metadata_path = "metadata.tsv"\nhost_origins = ["domain=Bacteria"]\n'
        'virus_origins = ["realm=Other"]\n',
        encoding="utf-8",
    )
    args = [command, "--config", str(config)]
    parser = build_parser()
    assert _config_from_namespace(parser.parse_args(args)).virus_origins == ("realm=other",)
    args.extend(["--virus-origin", "family=Alpha", "--virus-origin", "family=Beta"])
    resolved = _config_from_namespace(parser.parse_args(args))
    assert resolved.host_origins == ("domain=bacteria",)
    assert resolved.virus_origins == ("family=alpha", "family=beta")


def test_inspect_viral_taxid_ignores_isolation_host_and_all_host_rows(tmp_path, capsys):
    virus, host = write_inputs(tmp_path)
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "sequence_id\ttaxid\tlineage_taxids\tisolation_host_taxid\n"
        "v1\t99001\t1;10239;99000\t99002\n"
        "h1\t\t\t\n",
        encoding="utf-8",
    )
    args = [
        "inspect",
        "--virus",
        str(virus),
        "--host",
        str(host),
        "--metadata",
        str(metadata),
        "--json",
        "--virus-origin",
    ]
    assert main([*args, "taxid=99000"]) == 0
    output = json.loads(capsys.readouterr().out)
    assert output["virus_origins"] == ["taxid=99000"]
    assert {row["genome_id"] for row in output["references"]} == {"h1", "v1"}
    assert main([*args, "taxid=99002"]) == 0
    output = json.loads(capsys.readouterr().out)
    assert [row["genome_id"] for row in output["references"]] == ["h1"]
    assert output["exclusions"] == [{"genome_id": "v1", "reason": "virus_origin_mismatch"}]


def test_inspect_outputs_normalized_catalog(tmp_path, capsys):
    virus, host = write_inputs(tmp_path)
    result = main(
        [
            "inspect",
            "--virus",
            str(virus),
            "--host",
            str(host),
            "--json",
        ]
    )

    assert result == 0
    output = capsys.readouterr().out
    assert '"genome_id": "v1"' in output
    assert '"label": "host"' in output


def test_inspect_plain_text_contract(tmp_path, capsys):
    virus, host = write_inputs(tmp_path)

    assert main(["inspect", "--virus", str(virus), "--host", str(host)]) == 0

    lines = capsys.readouterr().out.splitlines()
    assert lines[0] == "genome_id\tlabel\tlength_nt\tcontigs\trelease_date\tsha256"
    assert len(lines) == 3


def test_inspect_previews_host_selection_and_exclusion_reasons(tmp_path, capsys):
    virus, host = write_inputs(tmp_path)
    with host.open("a", encoding="utf-8") as handle:
        handle.write(">h2\nATGGAG\n>h3\nAGGGCA\n")
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "sequence_id\tdomain\nv1\t\nh1\tBacteria\nh2\tArchaea\nh3\t\n", encoding="utf-8"
    )
    args = [
        "inspect",
        "--virus",
        str(virus),
        "--host",
        str(host),
        "--host-origin",
        "domain=Bacteria",
    ]
    assert main(args) == 2
    args.extend(["--metadata", str(metadata)])
    assert main(args) == 2
    args.extend(["--missing-metadata", "exclude"])
    assert main([*args, "--json"]) == 0
    inventory = json.loads(capsys.readouterr().out)
    assert inventory["host_origins"] == ["domain=bacteria"]
    assert {row["genome_id"] for row in inventory["references"]} == {"h1", "v1"}
    assert inventory["exclusions"] == [
        {"genome_id": "h2", "reason": "host_origin_mismatch"},
        {"genome_id": "h3", "reason": "missing_host_origin"},
    ]
    assert main(args) == 0
    header, *rows = capsys.readouterr().out.splitlines()
    assert header.endswith("\ttaxonomy")
    host_row = next(row for row in rows if row.startswith("h1\t"))
    assert json.loads(host_row.split("\t")[-1]) == {"domain": "Bacteria"}


@pytest.mark.parametrize(
    ("flag", "value", "message"),
    [
        ("--test-fraction", "not-a-number", "must be a number"),
        ("--test-fraction", "-0.1", "must be a number"),
        ("--test-fraction", "1.1", "must be a number"),
        ("--fragment-length", "not-an-integer", "must be a positive integer"),
        ("--fragment-length", "0", "must be a positive integer"),
    ],
)
def test_numeric_flag_type_errors_are_actionable(flag, value, message, capsys):
    with pytest.raises(SystemExit) as raised:
        build_parser().parse_args(["generate", flag, value])
    assert raised.value.code == 2
    assert message in capsys.readouterr().err


@pytest.mark.parametrize(
    "payload",
    [
        "[benchmark\n",
        "benchmark = []\n",
    ],
)
def test_invalid_toml_document_is_wrapped_as_configuration_error(tmp_path, payload):
    config_path = tmp_path / "invalid.toml"
    config_path.write_text(payload, encoding="utf-8")
    args = build_parser().parse_args(["generate", "--config", str(config_path)])

    with pytest.raises(ConfigurationError):
        _config_from_namespace(args)


def test_toml_symlink_keeps_relative_inputs_at_the_file_location(tmp_path):
    source = tmp_path / "source"
    source.mkdir()
    virus, host = write_inputs(source)
    write_inputs(tmp_path)
    config = source / "pipeline.toml"
    config.write_text('virus_paths = ["virus.fna"]\nhost_paths = ["host.fna"]\n')
    link = tmp_path / "link.toml"
    link.symlink_to(config)
    cli_config = _config_from_namespace(build_parser().parse_args(["suite", "--config", str(link)]))
    assert cli_config == BenchmarkConfig.from_toml(link)
    assert cli_config.virus_paths == (virus,)
    assert cli_config.host_paths == (host,)
    assert cli_config.output_dir.parent == source


def test_missing_toml_file_is_wrapped_as_configuration_error(tmp_path):
    args = build_parser().parse_args(["generate", "--config", str(tmp_path / "missing.toml")])
    with pytest.raises(ConfigurationError, match="Cannot read TOML"):
        _config_from_namespace(args)


def test_similarity_band_flags_merge_and_reject_non_table_config(tmp_path):
    config_path = tmp_path / "bands.toml"
    config_path.write_text(
        '[benchmark]\nvirus_paths = ["v.fna"]\nhost_paths = ["h.fna"]\n'
        "similarity_bands = { high = 0.9, moderate = 0.7, low = 0.3 }\n",
        encoding="utf-8",
    )
    args = build_parser().parse_args(
        ["generate", "--config", str(config_path), "--similarity-low", "0.2"]
    )
    assert _config_from_namespace(args).similarity_bands.low == 0.2

    config_path.write_text(
        '[benchmark]\nvirus_paths = ["v.fna"]\nhost_paths = ["h.fna"]\n'
        "similarity_bands = [0.9, 0.7, 0.3]\n",
        encoding="utf-8",
    )
    args = build_parser().parse_args(
        ["generate", "--config", str(config_path), "--similarity-low", "0.2"]
    )
    with pytest.raises(ConfigurationError, match="must be a table"):
        _config_from_namespace(args)


def test_cli_preserves_unmodified_hyphenated_thresholds_and_overrides_one_field(tmp_path):
    config_path = tmp_path / "aliases.toml"
    config_path.write_text(
        '[benchmark]\nvirus-paths = ["v.fna"]\nhost-paths = ["h.fna"]\n'
        "test-fraction = 0.1\nsimilarity-bands = { high = 0.85, moderate = 0.6 }\n",
        encoding="utf-8",
    )
    args = build_parser().parse_args(
        [
            "generate",
            "--config",
            str(config_path),
            "--similarity-low",
            "0.1",
            "--test-fraction",
            "0.4",
        ]
    )
    config = _config_from_namespace(args)
    assert config.test_fraction == 0.4
    assert config.similarity_bands.high == 0.85
    assert config.similarity_bands.moderate == 0.6
    assert config.similarity_bands.low == 0.1


def test_cli_rejects_output_link_before_force_or_reference_reads(tmp_path, monkeypatch, caplog):
    monkeypatch.chdir(tmp_path)
    original = tmp_path / "original"
    original.mkdir()
    Path("link").symlink_to(original, target_is_directory=True)
    result = main(["generate", "--virus", "v.fa", "--host", "h.fa", "--outdir", "link", "--force"])
    assert result == 2
    assert "symbolic link" in caplog.text
    assert Path("link").is_symlink()
    assert not list(original.iterdir())


class _FakeValidationReport:
    def as_dict(self):
        return {"status": "pass", "checksums_verified": 3}

    def summary(self):
        return "validated fake bundle"


@pytest.mark.parametrize("json_output", [False, True])
def test_validate_cli_renders_human_and_json_reports(tmp_path, monkeypatch, capsys, json_output):
    monkeypatch.setattr("chimera.validation.validate_bundle", lambda _path: _FakeValidationReport())
    argv = ["validate", str(tmp_path)]
    if json_output:
        argv.append("--json")

    assert main(argv) == 0
    output = capsys.readouterr().out
    if json_output:
        assert json.loads(output)["checksums_verified"] == 3
    else:
        assert output.strip() == "PASS: validated fake bundle"


def test_validate_cli_maps_integrity_failure_to_exit_three(tmp_path, monkeypatch, caplog):
    def fail(_path):
        raise IntegrityError("tampered")

    monkeypatch.setattr("chimera.validation.validate_bundle", fail)
    with caplog.at_level(logging.ERROR, logger="chimera"):
        assert main(["validate", str(tmp_path)]) == 3
    assert "Integrity validation failed: tampered" in caplog.text


@pytest.mark.parametrize("dry_run", [False, True])
def test_generation_progress_branches_are_stable(tmp_path, monkeypatch, caplog, dry_run):
    result = BenchmarkResult(
        output_dir=tmp_path / "bundle",
        summary={"genomes": 4},
        dry_run=dry_run,
    )
    monkeypatch.setattr("chimera.pipeline.generate_benchmark", lambda *_args, **_kwargs: result)
    argv = [
        "generate",
        "--virus",
        str(tmp_path / "v.fna"),
        "--host",
        str(tmp_path / "h.fna"),
    ]
    if dry_run:
        argv.append("--dry-run")
    with caplog.at_level(logging.INFO, logger="chimera"):
        assert main(argv) == 0
    assert ("Preflight passed" if dry_run else "Benchmark bundle ready") in caplog.text


def test_main_maps_oserror_to_exit_two(monkeypatch, caplog):
    def fail(_args):
        raise OSError("unavailable")

    monkeypatch.setattr(cli_module, "_run_schema", fail)
    with caplog.at_level(logging.ERROR, logger="chimera"):
        assert main(["schema"]) == 2
    assert "unavailable" in caplog.text


def test_main_defensively_rejects_unknown_dispatched_command(monkeypatch):
    class FakeParser:
        def parse_args(self, _argv):
            return argparse.Namespace(command="unknown", quiet=False, log_level="INFO")

        def error(self, message):
            raise RuntimeError(message)

    monkeypatch.setattr(cli_module, "build_parser", lambda: FakeParser())
    with pytest.raises(RuntimeError, match="unsupported command"):
        main([])


def test_python_module_entry_point_delegates_to_cli(monkeypatch):
    monkeypatch.setattr(cli_module, "main", lambda: 23)
    imported = runpy.run_module("chimera.__main__", run_name="chimera.__main__.imported")

    with pytest.raises(SystemExit) as raised:
        runpy.run_module("chimera.__main__", run_name="__main__")

    assert imported["main"] is cli_module.main
    assert raised.value.code == 23


def test_legacy_entry_point_warns_and_delegates(monkeypatch, capsys):
    monkeypatch.setattr(cli_module, "main", lambda: 17)
    assert legacy_main() == 17
    assert "deprecated" in capsys.readouterr().err


def test_missing_required_sources_returns_documented_user_error(tmp_path):
    result = main(["suite", "--outdir", str(tmp_path / "out"), "--dry-run"])
    assert result == 2


@pytest.mark.parametrize("command", ["inspect", "generate", "suite"])
@pytest.mark.parametrize("option", ["--virus", "--host"])
def test_empty_reference_argument_cannot_scan_working_directory(capsys, command, option):
    with pytest.raises(SystemExit) as exc:
        build_parser().parse_args([command, option, ""])
    assert exc.value.code == 2
    assert "non-empty FASTA" in capsys.readouterr().err


def test_empty_outdir_flag_returns_exit_two_without_traceback(tmp_path, caplog, capsys):
    virus, host = write_inputs(tmp_path)

    with caplog.at_level(logging.ERROR, logger="chimera"):
        result = main(
            [
                "suite",
                "--virus",
                str(virus),
                "--host",
                str(host),
                "--outdir",
                "",
                "--dry-run",
            ]
        )

    captured = capsys.readouterr()
    assert result == 2
    assert "broad/protected directory" in caplog.text
    assert "Traceback" not in captured.err


@pytest.mark.parametrize(
    ("malformed_setting", "field_name"),
    [
        ("similarity_bands = [0.9, 0.7, 0.3]", "similarity_bands"),
        ("fragment_lengths = 31.5", "fragment_lengths"),
        ("holdout_taxa = 7", "holdout_taxa"),
        ('output_dir = ""', "output_dir"),
    ],
)
def test_malformed_toml_returns_exit_two_without_traceback(
    tmp_path, caplog, capsys, malformed_setting, field_name
):
    config_path = tmp_path / "malformed.toml"
    config_path.write_text(
        "\n".join(
            (
                "[benchmark]",
                'virus_paths = ["virus.fna"]',
                'host_paths = ["host.fna"]',
                malformed_setting,
            )
        ),
        encoding="utf-8",
    )

    with caplog.at_level(logging.ERROR, logger="chimera"):
        result = main(["suite", "--config", str(config_path), "--dry-run"])

    captured = capsys.readouterr()
    assert result == 2
    assert field_name in caplog.text
    assert "Traceback" not in captured.err
