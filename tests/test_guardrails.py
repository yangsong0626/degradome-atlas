"""Guardrail contract: genes whose loss of function is the human disease."""

from __future__ import annotations

import pytest

from degradome_atlas import guardrails

# Found ranked in the v3 release despite a dominant LOF human phenotype.
V3_RANKED_CHANNELOPATHIES = ["KCNH2", "KCNJ2", "ATP1A2", "ATP1A3", "KCND3", "SLC6A3"]


@pytest.mark.parametrize("symbol", V3_RANKED_CHANNELOPATHIES)
def test_lof_channelopathies_are_excluded(symbol):
    reason = guardrails.exclusion_reason(symbol)
    assert reason, f"{symbol} must be excluded: degrading it phenocopies human LOF disease"
    assert len(reason) > 10, "every exclusion must name the phenotype it would cause"


def test_herg_is_excluded_by_name():
    assert "QT" in guardrails.exclusion_reason("KCNH2")


@pytest.mark.parametrize("symbol", ["SOS1", "ERBB3", "TYK2", "IRAK4", "SMARCA2", "PCSK9"])
def test_legitimate_degradation_targets_are_not_excluded(symbol):
    assert guardrails.exclusion_reason(symbol) is None


def test_tumour_suppressors_are_excluded():
    assert guardrails.is_excluded("TP53")
    assert guardrails.is_excluded("PTEN")


def test_every_exclusion_carries_a_stated_reason():
    for symbol, reason in guardrails.HARD_EXCLUDE.items():
        assert isinstance(reason, str) and reason.strip(), symbol


def test_gene_family_artefacts_are_excluded_by_prefix():
    assert guardrails.is_excluded("HLA-DRB1")
    assert guardrails.is_excluded("IGHV3-23")
    assert guardrails.is_excluded("RPL13")


@pytest.mark.parametrize(
    "symbol", ["ORAI1", "ORMDL3", "ORC1", "ORM1", "TRAF6", "TRAP1", "TRAK1",
               "RPS6KB1", "RPS6KA3", "RPTOR", "IGHMBP2", "KRAS"]
)
def test_artefact_rule_does_not_delete_druggable_targets(symbol):
    """A bare-prefix blocklist removed ORAI1, ORMDL3, TRAF6, TRAP1 and RPS6KB1
    before they could ever be scored. The anchored patterns must not."""
    assert not guardrails.is_excluded(symbol)


@pytest.mark.parametrize(
    "symbol", ["OR4F5", "HLA-DRB1", "IGHV3-23", "IGKC", "TRBV19", "KRT5",
               "KRTAP1-1", "RPL13", "RPL13A", "RPS4Y1", "MT-CO1"]
)
def test_artefact_rule_still_removes_annotation_artefacts(symbol):
    assert guardrails.is_excluded(symbol)


# --------------------------------------------------------------------------
# The gnomAD constraint rule flags, it does not veto
# --------------------------------------------------------------------------

def test_strong_lof_intolerance_is_flagged():
    assert guardrails.lof_constraint_flag(0.10, "Aligned (Inhibitor/Antagonist MOA Validated)")
    assert guardrails.lof_constraint_penalty(0.10) == pytest.approx(0.10)


def test_tolerant_genes_are_not_flagged():
    assert not guardrails.lof_constraint_flag(0.85)
    assert guardrails.lof_constraint_penalty(0.85) == 0.0


def test_validated_gain_of_function_targets_are_not_flagged():
    assert not guardrails.lof_constraint_flag(
        0.05, "Aligned (Validated GOF/Scaffold/Degradation)"
    )


def test_missing_constraint_data_is_not_a_flag():
    assert not guardrails.lof_constraint_flag(None)
    assert not guardrails.lof_constraint_flag("")
    assert guardrails.lof_constraint_penalty(None) == 0.0
