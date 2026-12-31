"""GTEx client contract: resolve exactly, or fail loudly."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from degradome_atlas import gtex
from degradome_atlas.http_client import UpstreamError
from degradome_atlas.tissues import GTEX_V8_TISSUES

FIXTURES = Path(__file__).parent / "fixtures"


def load(name: str):
    return json.loads((FIXTURES / name).read_text(encoding="utf-8"))


@pytest.fixture
def fake_api(monkeypatch):
    """Route request_json to fixtures keyed by endpoint."""
    responses: dict[str, object] = {}

    def fake_request_json(method, url, *, params=None, **kw):
        if url not in responses:
            raise AssertionError(f"unexpected call to {url}")
        value = responses[url]
        if isinstance(value, Exception):
            raise value
        return value

    monkeypatch.setattr(gtex, "request_json", fake_request_json)
    return responses


def test_resolves_exact_symbol_match(fake_api):
    fake_api[gtex.GTEX_GENE_URL] = load("gtex_gene_asgr1.json")
    assert gtex.resolve_gencode_id("ASGR1") == "ENSG00000141505.11"


def test_refuses_to_guess_when_no_symbol_matches(fake_api):
    """The old client fell back to hits[0] of an unfiltered search, which
    attached another gene's 54-tissue profile to the target."""
    fake_api[gtex.GTEX_GENE_URL] = load("gtex_gene_asgr1.json")
    with pytest.raises(gtex.GeneResolutionError) as excinfo:
        gtex.resolve_gencode_id("ASGR1P1")
    assert "no exact symbol match" in str(excinfo.value)


def test_fetches_a_full_54_tissue_profile(fake_api):
    fake_api[gtex.GTEX_GENE_URL] = load("gtex_gene_asgr1.json")
    fake_api[gtex.GTEX_EXPRESSION_URL] = load("gtex_expression_asgr1.json")
    profile = gtex.fetch_median_tpm("ASGR1")
    assert len(profile) == 54
    assert set(profile) == set(GTEX_V8_TISSUES)
    assert profile["Liver"] == pytest.approx(408.772)
    assert profile["Heart_Left_Ventricle"] == pytest.approx(0.179, abs=1e-3)
    assert gtex.profile_is_complete(profile)


def test_partial_profile_is_an_error_not_a_row_of_zeros(fake_api):
    """A truncated response must not be scored as 'not expressed' in the
    tissues it omits -- that is how the v3 target layer came out all zero."""
    fake_api[gtex.GTEX_GENE_URL] = load("gtex_gene_asgr1.json")
    fake_api[gtex.GTEX_EXPRESSION_URL] = {
        "data": [{"tissueSiteDetailId": "Pituitary", "median": 11.1}]
    }
    with pytest.raises(UpstreamError) as excinfo:
        gtex.fetch_median_tpm("ASGR1")
    assert "partial profile" in str(excinfo.value)
    assert not gtex.profile_is_complete({"Pituitary": 11.1})


def test_unknown_tissue_name_is_rejected(fake_api):
    fake_api[gtex.GTEX_GENE_URL] = load("gtex_gene_asgr1.json")
    rows = load("gtex_expression_asgr1.json")["data"]
    rows.append({"tissueSiteDetailId": "Spleen_v9_New", "median": 1.0})
    fake_api[gtex.GTEX_EXPRESSION_URL] = {"data": rows}
    with pytest.raises(UpstreamError) as excinfo:
        gtex.fetch_median_tpm("ASGR1")
    assert "v8 vocabulary" in str(excinfo.value)


def test_fetch_many_reports_failures_rather_than_zero_filling(fake_api):
    fake_api[gtex.GTEX_GENE_URL] = load("gtex_gene_asgr1.json")
    fake_api[gtex.GTEX_EXPRESSION_URL] = load("gtex_expression_asgr1.json")
    result = gtex.fetch_many(["ASGR1", "NOT_A_GENE"])
    assert "ASGR1" in result
    assert "NOT_A_GENE" not in result
    assert "NOT_A_GENE" in result["__failures__"]
