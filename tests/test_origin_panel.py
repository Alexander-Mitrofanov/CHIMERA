"""CLI contract for the small, filtered export of the bundled origin panel."""

import csv
from collections import Counter

import pytest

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
