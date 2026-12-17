from __future__ import annotations

import pytest

from chimera.errors import ConfigurationError
from chimera.models import Label
from chimera.origin import origin_reason, parse_origins
from chimera.taxonomy import HOST_RANKS, VIRUS_RANKS


@pytest.mark.parametrize(
    "value",
    [
        None,
        42,
        {"domain": "Bacteria"},
        ["domain=Bacteria", 42],
        b"domain=Bacteria",
        "",
        "=Empty",
        "species=  ",
        "domain",
        "domain==Bacteria",
        "genus=Alpha\n",
        "phylum=Alpha\x00",
        "clade=A;B",
        "realm=Viruses",
        "taxid=0",
        "taxid=01",
        "taxid=1.5",
        "taxid=-8",
    ],
)
@pytest.mark.parametrize("label", list(Label))
def test_invalid_origin_selectors_fail_early(value, label):
    with pytest.raises(ConfigurationError, match=f"{label}_origins"):
        parse_origins(value, label)


@pytest.mark.parametrize(
    ("label", "rank"),
    [(Label.HOST, rank) for rank in HOST_RANKS] + [(Label.VIRUS, rank) for rank in VIRUS_RANKS],
)
def test_rank_names_are_exact_and_case_insensitive(label, rank):
    selectors = parse_origins(f" {rank.upper()} = Synthetic group ", label)
    assert origin_reason({rank: "SYNTHETIC GROUP"}, selectors, label) is None
    assert (
        origin_reason({rank: "Synthetic group B"}, selectors, label) == f"{label}_origin_mismatch"
    )
    assert origin_reason({}, selectors, label) == f"missing_{label}_origin"


@pytest.mark.parametrize(
    ("label", "selector"), [(Label.VIRUS, "domain=Bacteria"), (Label.HOST, "realm=Alpha")]
)
def test_source_specific_ranks(label, selector):
    with pytest.raises(ConfigurationError, match=f"Unknown {label}_origins"):
        parse_origins(selector, label)


@pytest.mark.parametrize("label", list(Label))
def test_multiple_clades_and_taxids_match_complete_tokens_only(label):
    taxonomy = {"clade": "Outer;Subgroup", "taxid": "456", "lineage_taxids": "1;23;1234"}
    for selector in ("taxid=456", "taxid=23", "clade=Subgroup", "clade=OUTER"):
        assert origin_reason(taxonomy, parse_origins(selector, label), label) is None
    for selector in ("taxid=123", "taxid=56", "clade=Group"):
        assert (
            origin_reason(taxonomy, parse_origins(selector, label), label)
            == f"{label}_origin_mismatch"
        )


@pytest.mark.parametrize("label", list(Label))
def test_leaf_taxid_without_lineage_cannot_disprove_an_ancestor_match(label):
    selectors = parse_origins(["taxid=2", "taxid=3"], label)
    assert origin_reason({"taxid": "3"}, selectors, label) is None
    assert origin_reason({"taxid": "4"}, selectors, label) == f"missing_{label}_origin"


@pytest.mark.parametrize("label", list(Label))
def test_rank_alternatives_and_missing_data_precedence(label):
    selectors = parse_origins(["phylum=Example", "genus=Alpha", "genus=Beta"], label)
    assert origin_reason({"phylum": "Example", "genus": "Beta"}, selectors, label) is None
    assert origin_reason({"genus": "Alpha"}, selectors, label) == f"missing_{label}_origin"
    assert origin_reason({"genus": "Gamma"}, selectors, label) == f"{label}_origin_mismatch"
    assert origin_reason({"phylum": "Other"}, selectors, label) == f"{label}_origin_mismatch"
    assert origin_reason({}, (), label) is None
