"""CLI contract for the small, filtered export of the bundled origin panel."""

import csv
import json
from collections import Counter, defaultdict
from types import SimpleNamespace

import pytest

from chimera import panel
from chimera.cli import main
from chimera.fasta import read_fasta

TRUTH_COLUMNS = (
    "sequence_id",
    "label",
    "source_genome_id",
    "origin",
    "length",
    "gc_fraction",
    "partition",
    "genus",
    "species",
    "accession_version",
    "start",
    "end",
    "strand",
)
FILTERS = [
    "--host-origin",
    "phylum=Bacillota",
    "--host-origin",
    "genus=Lactiplantibacillus",
    "--virus-origin",
    "family=Casidaviridae",
    "--virus-origin",
    "genus=Baileybluvirus",
]


def test_origin_panel_exports_matching_reads_and_truth(tmp_path):
    out = tmp_path / "panel"
    assert main(["origin-panel", *FILTERS, "--outdir", str(out)]) == 0
    settings = json.loads((out / "panel-config.json").read_text(encoding="utf-8"))
    assert settings["fragments_per_genome"] == 300
    assert settings["candidate_fragments_per_genome"] == 330
    assert settings["fragment_lengths"] == [150, 250, 500]
    assert settings["seed"] == 201
    assert settings["extra_draws_per_length"] == 10

    # Two distinct source genomes per genus in the fixed reference panel.
    expected = {
        "GCF_050858995.1": ("cellular", "Bacillota", "Lactiplantibacillus"),
        "GCF_002868775.1": ("cellular", "Bacillota", "Lactiplantibacillus"),
        "OL455900.1": ("viral", "Casidaviridae", "Baileybluvirus"),
        "OR553891.1": ("viral", "Casidaviridae", "Baileybluvirus"),
    }
    ids = set()
    partitions = {}
    for length in (150, 250, 500):
        reads = read_fasta(out / "reads" / f"{length}.fasta")
        with (out / "truth" / f"{length}.csv").open(encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream)
            assert tuple(reader.fieldnames) == TRUTH_COLUMNS
            rows = list(reader)
        assert Counter(row["source_genome_id"] for row in rows) == dict.fromkeys(expected, 100)
        for read, row in zip(reads, rows, strict=True):
            assert read.sequence_id == row["sequence_id"] and not read.description
            assert read.sequence_id not in ids
            ids.add(read.sequence_id)
            genome = row["source_genome_id"]
            assert (row["label"], row["origin"], row["genus"]) == expected[genome]
            assert partitions.setdefault(genome, row["partition"]) == row["partition"]
            assert row["partition"] in {"train", "test"}
            assert row["strand"] in {"+", "-"}
            assert (
                int(row["end"]) - int(row["start"]) == int(row["length"]) == read.length == length
            )
            gc = read.sequence.count("G") + read.sequence.count("C")
            assert float(row["gc_fraction"]) == pytest.approx(gc / length, abs=1e-8)

    # Selecting one length with no count keeps its 100 reads per genome.
    single = tmp_path / "single"
    assert (
        main(["origin-panel", *FILTERS, "--fragment-length", "250", "--outdir", str(single)]) == 0
    )
    for path in ("reads/250.fasta", "truth/250.csv"):
        assert (single / path).read_bytes() == (out / path).read_bytes()


@pytest.mark.parametrize(
    ("flag", "value"),
    [("--host-origin", "phylum=Absentota"), ("--virus-origin", "family=Absentviridae")],
)
def test_origin_panel_unknown_origin_leaves_no_output(tmp_path, flag, value):
    out = tmp_path / "panel"
    assert main(["origin-panel", flag, value, "--outdir", str(out)]) == 2
    assert not out.exists()


def test_origin_panel_refuses_existing_directory(tmp_path):
    out = tmp_path / "panel"
    out.mkdir()
    marker = out / "keep.txt"
    marker.write_text("unchanged", encoding="utf-8")
    assert main(["origin-panel", *FILTERS, "--outdir", str(out)]) == 2
    assert list(out.iterdir()) == [marker]
    assert marker.read_text(encoding="utf-8") == "unchanged"


def test_origin_panel_exact_total_and_length_order_independence(tmp_path):
    args = [
        "origin-panel",
        *FILTERS,
        "--split",
        "genome",
        "--fragments-per-genome",
        "5",
        "--seed",
        "17",
        "--strand",
        "forward",
        "--test-fraction",
        "0.25",
        "--max-ambiguous-fraction",
        "0.03",
    ]
    first, second = tmp_path / "first", tmp_path / "second"
    for out, lengths in ((first, (150, 250)), (second, (250, 150))):
        length_args = [arg for n in lengths for arg in ("--fragment-length", str(n))]
        assert main([*args, *length_args, "--outdir", str(out)]) == 0
        config = json.loads((out / "bundle/resolved-config.json").read_text(encoding="utf-8"))
        settings = json.loads((out / "panel-config.json").read_text(encoding="utf-8"))
        assert settings["fragments_per_genome"] == 5
        assert config["fragments_per_genome"] == settings["candidate_fragments_per_genome"]
        assert config["fragments_per_genome"] == 5 + 2 * settings["extra_draws_per_length"]
        assert config["fragment_lengths"] == [150, 250]
        assert config["seed"] == 17
        assert config["test_fraction"] == 0.25
        assert config["strand_mode"] == "forward"
        assert config["max_ambiguous_fraction"] == 0.03
        assert config["splits"] == ["genome"]
        for folder, suffix in (("reads", "fasta"), ("truth", "csv")):
            assert {p.name for p in (out / folder).iterdir()} == {f"{n}.{suffix}" for n in lengths}

    counts = defaultdict(Counter)
    partitions, ids = {}, set()
    for length in (150, 250):
        fasta, truth = f"reads/{length}.fasta", f"truth/{length}.csv"
        for relative in (fasta, truth):
            assert (first / relative).read_bytes() == (second / relative).read_bytes()
        with (first / truth).open(encoding="utf-8", newline="") as stream:
            for record, row in zip(read_fasta(first / fasta), csv.DictReader(stream), strict=True):
                assert record.sequence_id == row["sequence_id"]
                assert record.sequence_id not in ids
                ids.add(record.sequence_id)
                assert record.length == int(row["length"]) == length
                assert row["strand"] == "+"
                genome = row["source_genome_id"]
                counts[genome][length] += 1
                assert partitions.setdefault(genome, row["partition"]) == row["partition"]
    # Each class needs a genome on both sides, even with a 25% target.
    assert Counter(partitions.values()) == {"train": 2, "test": 2}
    # The bundle contains extra candidates. The requested total applies to retained reads.
    assert len(ids) == 20
    assert all(sorted(by_length.values()) == [2, 3] for by_length in counts.values())


def test_origin_panel_one_read_per_genome_with_custom_seed(tmp_path):
    args = ["origin-panel", *FILTERS, "--fragment-length", "250", "--fragments-per-genome", "1"]
    ids = set()
    for seed in ("0", "11"):
        out = tmp_path / seed
        assert main([*args, "--seed", seed, "--outdir", str(out)]) == 0
        with (out / "truth/250.csv").open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == len({row["source_genome_id"] for row in rows}) == 4
        current = {row["sequence_id"] for row in rows}
        reads = read_fasta(out / "reads/250.fasta")
        assert len(current) == len(reads) == 4
        assert current == {read.sequence_id for read in reads}
        assert ids.isdisjoint(current)
        ids.update(current)


@pytest.mark.parametrize(
    "options",
    [
        ["--fragment-length", "150", "--fragment-length", "250", "--fragments-per-genome", "1"],
        ["--fragment-length", "250", "--fragment-length", "250"],
        ["--fragment-length", "2001"],
        ["--fragment-length", "2000", "--fragments-per-genome", "21"],
        ["--test-fraction", "0"],
        ["--test-fraction", "1"],
    ],
)
def test_origin_panel_rejects_infeasible_options_before_publication(tmp_path, options):
    out = tmp_path / "invalid"
    assert main(["origin-panel", *FILTERS, *options, "--outdir", str(out)]) == 2
    assert not out.exists()


@pytest.mark.parametrize(
    ("flag", "value"),
    [
        ("--fragment-length", "0"),
        ("--fragments-per-genome", "-1"),
        ("--max-ambiguous-fraction", "1.1"),
        ("--split", "random"),
        ("--strand", "reverse"),
    ],
)
def test_origin_panel_rejects_invalid_arguments(tmp_path, flag, value):
    out = tmp_path / "invalid"
    with pytest.raises(SystemExit) as exc:
        main(["origin-panel", *FILTERS, flag, value, "--outdir", str(out)])
    assert exc.value.code == 2
    assert not out.exists()


@pytest.mark.parametrize("fill_quota", [False, True])
def test_origin_panel_extends_repeated_draws_or_fails_cleanly(
    tmp_path, monkeypatch, caplog, fill_quota
):
    """Force an exact reverse-complement collision without relying on chance."""
    attempts = []

    def generate(config):
        attempts.append((config.seed, config.fragments_per_genome))
        config.output_dir.mkdir(parents=True)
        return SimpleNamespace(summary={"genomes": 1})

    def candidates(bundle):
        for i in range(attempts[-1][1]):
            seq = "ACGA" if i % 2 == 0 else "TCGT"
            if fill_quota and i >= 3:
                seq = "AGTA"
            yield (
                panel._Truth(
                    f"id{i}",
                    "viral",
                    "g",
                    "family",
                    4,
                    0.5,
                    "test",
                    "genus",
                    "species",
                    "accession",
                    0,
                    4,
                    "+",
                ),
                seq,
            )

    monkeypatch.setattr(panel, "generate_benchmark", generate)
    monkeypatch.setattr(panel, "_candidates", candidates)
    out = tmp_path / "trial"
    code = main(
        [
            "origin-panel",
            "--fragment-length",
            "4",
            "--fragments-per-genome",
            "2",
            "--seed",
            "31",
            "--outdir",
            str(out),
        ]
    )
    assert not list(tmp_path.glob(".chimera-panel-*"))
    assert attempts[:2] == [(31, 3), (31, 6)]
    if fill_quota:
        assert code == 0
        assert len(attempts) == 2
        assert json.loads((out / "panel-config.json").read_text())["extra_draws_per_length"] == 4
        reads = read_fasta(out / "reads/4.fasta")
        assert len(reads) == 2
        assert "AGTA" in {r.sequence for r in reads}
    else:
        assert code == 2
        assert len(attempts) == 5
        assert "Reduce --fragments-per-genome" in caplog.text
        assert not out.exists()
