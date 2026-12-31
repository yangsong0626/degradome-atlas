"""The whitespace screen must gate honestly and rank on axes that vary."""

from __future__ import annotations

import pytest

import screen_open_targets as screen


def row(**kw) -> dict:
    base = {
        "symbol": "X", "ta_key": "Oncology", "recommended_modality": "UPS (PROTAC)",
        "pr_sm_binder": "True", "sm_ligand_or_pocket": "True",
        "pr_ubiquitination": "True", "pr_literature_ot": "False",
        "ot_known_drug_score": "0.5", "depmap_selectivity_class": "Niche/Context Dependency",
        "lof_constraint_flag": "False", "pairing_mode": "tissue-selective",
        "e3_window_log2fc": "2.0", "S_TW_v3": "0.8", "S_DoI_v3": "0.6",
        "ot_genetics_score": "0.7", "ot_overall_score": "0.6",
    }
    base.update(kw)
    return base


# --- degradability is a gate, never a ranking term -------------------------

def test_degradability_does_not_appear_in_the_ranking():
    """The pool is already selected on degradability, so S_Deg takes 11 values
    across 171 open rows with a median of 0.93. Ranking on a near-constant
    produces an ordering driven by rounding."""
    high = screen.priority(row(S_Deg="1.0"))
    low = screen.priority(row(S_Deg="0.0"))
    assert high == low


def test_a_target_with_no_handle_cannot_be_built_against():
    assert not screen.has_degradation_handle(
        row(pr_sm_binder="False", sm_ligand_or_pocket="False")
    )


def test_an_etpd_target_needs_only_a_binder():
    assert screen.has_degradation_handle(
        row(recommended_modality="eTPD (LYTAC)", pr_ubiquitination="False",
            sm_ligand_or_pocket="True")
    )


# --- gates report what they remove -----------------------------------------

def test_every_gate_is_counted():
    rows = [
        row(symbol="A", pr_sm_binder="False", sm_ligand_or_pocket="False"),
        row(symbol="B", depmap_selectivity_class=screen.PAN_ESSENTIAL),
        row(symbol="C", pairing_mode="none"),
        row(symbol="D", e3_window_log2fc="-1.0"),
        row(symbol="KEEPER"),
    ]
    kept, gates = screen.screen(rows)
    assert [r["symbol"] for r in kept] == ["KEEPER"]
    assert sum(gates.values()) == 4


def test_lof_constraint_is_a_caveat_not_a_gate():
    """It is already direction-aware and scoring already applies
    LOF_CONSTRAINT_PENALTY, so gating on it double-counts. It removed 40 of
    171 open rows when it was a gate."""
    kept, _ = screen.screen([row(symbol="LOFGENE", lof_constraint_flag="True")])
    assert [r["symbol"] for r in kept] == ["LOFGENE"]


# --- "no clinical asset" is not "nobody is working on it" -------------------

@pytest.mark.parametrize("symbol,papers", [("BCL2", 120), ("CDK12", 42), ("AKT1", 17), ("DNMT1", 12)])
def test_a_preclinically_crowded_target_is_not_whitespace(symbol, papers):
    """All four have no clinical-stage degrader and were ranked as whitespace
    by the first version of this screen."""
    assert screen.PRECLINICAL_DEGRADER_PAPERS[symbol] == papers
    assert papers > screen.PRECLINICAL_CROWDED
    kept, _ = screen.screen([row(symbol=symbol)])
    assert kept == []


def test_wrn_is_not_gated_out_as_crowded():
    """Three degrader papers, one of which is the tagged-protein proof of
    concept (doi:10.1038/s41598-024-71160-5). The inhibitor field is crowded;
    the degrader field is not."""
    assert screen.PRECLINICAL_DEGRADER_PAPERS["WRN"] <= screen.PRECLINICAL_CROWDED
    kept, _ = screen.screen([row(symbol="WRN")])
    assert [r["symbol"] for r in kept] == ["WRN"]


# --- a wide window can still be the wrong target ----------------------------

def test_tubb4a_is_excluded_despite_the_widest_window_in_the_atlas():
    """log2FC 4.78, the widest window measured, because TUBB4A is brain
    enriched -- and it is brain enriched because oligodendrocytes, cerebellar
    granule neurons and striatal neurons need it (doi:10.7554/eLife.52986)."""
    assert "TUBB4A" in screen.VERIFIED_EXCLUSIONS
    kept, gates = screen.screen([row(symbol="TUBB4A", e3_window_log2fc="4.78", S_TW_v3="0.979")])
    assert kept == []
    assert any("literature" in g for g in gates)


def test_an_already_written_target_is_not_a_candidate_for_a_dossier():
    for symbol in ("SOS1", "ERBB3", "TGFBR1", "CSF1R", "PCSK9", "TYK2"):
        assert symbol in screen.HAS_DOSSIER
