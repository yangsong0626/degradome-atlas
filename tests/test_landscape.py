"""The competitive tier must come from the curated table, not a text search."""

from __future__ import annotations

import pytest

from degradome_atlas import landscape


# The six targets the old free-text CT.gov count called "Benchmark (Clinical
# Degrader)" and that a direct search for "<name> degrader" returns zero trials
# for. TYR is the clearest: it collected 13 hits from the word "tyrosine".
TEXT_MATCH_FALSE_POSITIVES = ("AKT1", "ERBB2", "MET", "NRAS", "PIK3CA", "TYR")

# The seven that survived the same check.
CONFIRMED_CLINICAL = ("ALK", "AR", "BRAF", "EGFR", "ESR1", "KRAS", "STAT3")


@pytest.mark.parametrize("symbol", TEXT_MATCH_FALSE_POSITIVES)
def test_text_match_false_positives_are_not_called_crowded(symbol):
    assert not landscape.has_clinical_degrader(symbol)
    assert landscape.competitive_tier(symbol) != landscape.TIER_BENCHMARK
    assert landscape.whitespace_score(symbol) == 1.0


@pytest.mark.parametrize("symbol", CONFIRMED_CLINICAL)
def test_confirmed_clinical_targets_are_benchmarks(symbol):
    assert landscape.has_clinical_degrader(symbol)
    assert landscape.competitive_tier(symbol) == landscape.TIER_BENCHMARK


def test_crowding_is_graded_by_phase_not_by_trial_count():
    """Two Phase 1 assets do not close a field; one Phase 3 largely does."""
    assert landscape.clinical_phase("KRAS") == 3  # setidegrasib
    assert landscape.clinical_phase("EGFR") == 1  # CFT8919, HSK40118
    assert landscape.whitespace_score("KRAS") < landscape.whitespace_score("EGFR")
    assert landscape.whitespace_score("EGFR") < landscape.whitespace_score("SOS1")


def test_unlisted_target_is_whitespace():
    assert landscape.clinical_phase("SOS1") == 0
    assert landscape.whitespace_score("SOS1") == 1.0
    assert landscape.competitive_tier("SOS1") == landscape.TIER_WHITESPACE


def test_preclinical_reports_separate_emerging_from_whitespace():
    assert landscape.competitive_tier(
        "SOS1", preclinical_degrader_reported=True
    ) == landscape.TIER_EMERGING
    # A clinical programme outranks a preclinical report.
    assert landscape.competitive_tier(
        "KRAS", preclinical_degrader_reported=True
    ) == landscape.TIER_BENCHMARK


def test_blind_spots_are_in_the_table_even_though_the_atlas_lacks_them():
    """BTK has three Phase 3 degrader trials and is not an atlas target. The
    landscape table must still carry it, so compare_landscape.py can report it."""
    for symbol in ("BTK", "SMARCA2", "STAT6", "IRAK4", "GSPT1", "IKZF1"):
        assert landscape.has_clinical_degrader(symbol), symbol
    assert landscape.clinical_phase("BTK") == 3


def test_s_clin_whitespace_term_moves_with_the_landscape():
    kwargs = dict(
        ot_genetics_score=0.5,
        ot_overall_score=0.5,
        ct_inhibitor_failed=0,
        ct_inhibitor_total=0,
        sm_approved=False,
    )
    crowded = landscape.calc_s_clin("KRAS", **kwargs)
    clear = landscape.calc_s_clin("SOS1", **kwargs)
    # Only the whitespace term differs: 0.25 * (1.00 - 0.20) = 0.20
    assert clear - crowded == pytest.approx(0.20, abs=1e-4)


def test_every_listed_phase_has_a_whitespace_value():
    for symbol in landscape.targets_with_clinical_degrader():
        assert 0.20 <= landscape.whitespace_score(symbol) <= 0.55, symbol
