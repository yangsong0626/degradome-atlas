"""Scoring contract, including regression tests for the v3 window defects."""

from __future__ import annotations

import math

import pytest

from degradome_atlas import scoring
from degradome_atlas.tissues import GTEX_V8_TISSUES, TA_ORGAN_MAP


def flat(value: float) -> dict[str, float]:
    """A gene expressed at the same TPM in all 54 tissues."""
    return {t: value for t in GTEX_V8_TISSUES}


def profile(**tissues: float) -> dict[str, float]:
    """A gene expressed only in the named tissues."""
    base = flat(0.0)
    base.update(tissues)
    return base


# --------------------------------------------------------------------------
# Limiting-reagent capacity
# --------------------------------------------------------------------------

def test_capacity_is_limited_by_the_scarcer_partner():
    target = profile(Liver=100.0)
    e3 = profile(Liver=5.0)
    assert scoring.coexpression_capacity(target, e3, ["Liver"]) == 5.0
    assert scoring.coexpression_capacity(e3, target, ["Liver"]) == 5.0


def test_capacity_is_zero_where_either_partner_is_absent():
    target = profile(Heart_Left_Ventricle=200.0)
    e3 = profile(Liver=400.0)
    assert scoring.coexpression_capacity(target, e3, ["Liver"]) == 0.0
    assert scoring.coexpression_capacity(target, e3, ["Heart_Left_Ventricle"]) == 0.0


def test_window_sign_follows_the_disease_organ():
    e3 = flat(50.0)
    liver_target = profile(Liver=100.0)
    heart_target = profile(Heart_Left_Ventricle=100.0)
    liver_window, _, _ = scoring.coexpression_window(
        liver_target, e3, ["Liver"], ["Heart_Left_Ventricle"]
    )
    heart_window, _, _ = scoring.coexpression_window(
        heart_target, e3, ["Liver"], ["Heart_Left_Ventricle"]
    )
    assert liver_window > 0 > heart_window


# --------------------------------------------------------------------------
# Regression: the window must carry target-level information
#
# In the v3 release `e3_window_log2fc` took exactly two distinct values per
# therapeutic area across all 148 targets, because it was computed from the E3's
# own tissue ratio and ignored the target.
# --------------------------------------------------------------------------

def test_window_distinguishes_targets_within_one_therapeutic_area():
    e3s = {
        "CRBN": flat(20.0),
        "DCAF16": profile(Liver=40.0, Heart_Left_Ventricle=2.0, Whole_Blood=2.0, Brain_Cortex=2.0),
    }
    liver_target = profile(Liver=60.0)
    blood_target = profile(Whole_Blood=60.0)

    liver_pick, liver_l2fc, _ = scoring.recommend_best_e3(
        "MASH_Metabolic", "UPS (PROTAC / Molecular Glue)", liver_target, e3s
    )
    blood_pick, blood_l2fc, _ = scoring.recommend_best_e3(
        "MASH_Metabolic", "UPS (PROTAC / Molecular Glue)", blood_target, e3s
    )

    assert liver_pick == "DCAF16"
    assert liver_l2fc != blood_l2fc
    assert liver_l2fc > 0


# --------------------------------------------------------------------------
# Regression: hepatic uptake receptors must not be offered off-organ
#
# v3 handed every extracellular Cardiovascular target the ASGR1 liver/heart
# ratio (+8.31), the maximum window in the dataset, which lifted cardiac ion
# channels (KCNJ2, KCNH2, ATP1A2) into the Cardiovascular top 15.
# --------------------------------------------------------------------------

def test_asgr1_is_not_eligible_outside_a_hepatic_indication():
    assert "ASGR1" in scoring.eligible_partners("MASH_Metabolic", "eTPD (LYTAC / MoDE-A)")
    assert "ASGR1" not in scoring.eligible_partners("Cardiovascular", "eTPD (LYTAC / AbTAC)")
    assert "ASGR1" not in scoring.eligible_partners("CNS_Neurodegeneration", "eTPD (LYTAC / AbTAC)")


def test_cardiac_channel_gets_no_hepatic_window():
    receptors = {
        "ASGR1": profile(Liver=408.8, Heart_Left_Ventricle=0.18, Heart_Atrial_Appendage=0.41),
        "IGF2R": flat(12.0),
    }
    kcnj2_like = profile(
        Heart_Left_Ventricle=5.5, Heart_Atrial_Appendage=8.0, Liver=0.23, Whole_Blood=6.45
    )
    partner, l2fc, _ = scoring.recommend_best_e3(
        "Cardiovascular", "eTPD (LYTAC / AbTAC)", kcnj2_like, receptors
    )
    assert partner != "ASGR1"
    assert l2fc < 8.0


def test_liver_restricted_target_still_earns_the_hepatic_window():
    receptors = {"ASGR1": profile(Liver=408.8, Heart_Left_Ventricle=0.18), "IGF2R": flat(12.0)}
    pcsk9_like = profile(Liver=25.6, Heart_Left_Ventricle=0.01, Whole_Blood=0.25)
    partner, l2fc, _ = scoring.recommend_best_e3(
        "MASH_Metabolic", "eTPD (LYTAC / MoDE-A)", pcsk9_like, receptors
    )
    assert partner == "ASGR1"
    assert l2fc > 3.0


# --------------------------------------------------------------------------
# No viable pairing is reported, not papered over
# --------------------------------------------------------------------------

def test_unroutable_target_reports_no_pairing_instead_of_a_default_ligase():
    e3s = {"CRBN": profile(Liver=20.0)}
    target = profile(Testis=90.0)
    partner, l2fc, rationale = scoring.recommend_best_e3(
        "Oncology", "UPS (PROTAC / Molecular Glue)", target, e3s
    )
    assert partner == scoring.NO_VIABLE_PAIRING
    assert l2fc == 0.0
    assert "TPM" in rationale


def test_no_pairing_contributes_nothing_to_the_window_score():
    with_pairing = scoring.calc_s_tw_v3(0.8, 2.0, "Selective Dependency (Ideal)")
    without = scoring.calc_s_tw_v3(
        0.8, 0.0, "Selective Dependency (Ideal)", pairing=scoring.NO_VIABLE_PAIRING
    )
    assert without < with_pairing
    assert without == pytest.approx(round(0.55 * 0.8, 4))


def test_pan_essential_penalty_applies():
    selective = scoring.calc_s_tw_v3(0.8, 2.0, "Selective Dependency (Ideal)")
    pan = scoring.calc_s_tw_v3(0.8, 2.0, "Pan-Essential (High Tox Risk)")
    assert selective - pan == pytest.approx(0.25, abs=1e-4)


def test_window_score_stays_in_range():
    for base in (0.0, 0.5, 1.0):
        for l2fc in (-10.0, 0.0, 8.31, 50.0):
            for klass in ("Selective Dependency (Ideal)", "Pan-Essential (High Tox Risk)"):
                value = scoring.calc_s_tw_v3(base, l2fc, klass)
                assert 0.15 <= value <= 1.0


# --------------------------------------------------------------------------
# DPS
# --------------------------------------------------------------------------

def test_every_therapeutic_area_has_normalised_weights():
    for ta, weights in scoring.TA_WEIGHTS.items():
        assert sum(weights.values()) == pytest.approx(1.0), ta


def test_dps_is_the_weighted_sum():
    expected = 0.35 * 0.9 + 0.25 * 0.8 + 0.15 * 0.7 + 0.25 * 0.6
    assert scoring.calc_dps_v3("Oncology", 0.9, 0.8, 0.7, 0.6) == pytest.approx(
        round(expected, 4)
    )


def test_every_therapeutic_area_is_scorable():
    assert set(scoring.TA_WEIGHTS) == set(TA_ORGAN_MAP)


def test_window_bonus_is_monotonic_and_bounded():
    values = [scoring.e3_window_bonus(x) for x in (-5, -1, 0, 0.5, 1, 5, 20)]
    assert values == sorted(values)
    assert 0.0 < values[0] < values[-1] < 1.0
    assert scoring.e3_window_bonus(0.5) == pytest.approx(0.5)


def test_mean_tpm_counts_missing_tissues_as_zero():
    assert scoring.mean_tpm({"Liver": 10.0}, ["Liver", "Lung"]) == pytest.approx(5.0)
    assert scoring.mean_tpm({}, []) == 0.0


def test_tissue_profile_summary_is_ranked():
    summary = scoring.summarise_tissue_profile({"Liver": 1.0, "Lung": 30.0, "Ovary": 5.0})
    assert summary.startswith("Lung (30.0)")
    assert summary.count(";") == 2


def test_window_uses_a_pseudocount_so_it_never_diverges():
    silent = {t: 0.0 for t in GTEX_V8_TISSUES}
    l2fc, dis, tox = scoring.coexpression_window(silent, silent, ["Liver"], ["Lung"])
    assert math.isfinite(l2fc)
    assert (l2fc, dis, tox) == (0.0, 0.0, 0.0)


# --------------------------------------------------------------------------
# Secreted targets are degraded where they are made
# --------------------------------------------------------------------------

def test_production_organs_finds_the_dominant_source():
    pcsk9_like = profile(Liver=25.6, Pancreas=0.4, Whole_Blood=0.25)
    assert production_organs_of(pcsk9_like) == ("Liver",)


def production_organs_of(expr):
    return scoring.production_organs(expr)


def test_a_gene_expressed_everywhere_has_no_single_source_organ():
    assert scoring.production_organs(flat(10.0)) == ()


def test_hepatic_receptor_is_offered_to_a_liver_made_secreted_target():
    """PCSK9, ANGPTL3 and APOC3 are hepatically synthesised and act in plasma.
    Keying ASGR1 eligibility on the indication alone dropped them from the
    Cardiovascular ranking entirely."""
    pcsk9_like = profile(Liver=25.6, Whole_Blood=0.25)
    assert scoring.degradation_site_is_hepatic(
        "Cardiovascular", pcsk9_like, is_secreted=True
    )
    partners = scoring.eligible_partners(
        "Cardiovascular", "eTPD (LYTAC / MoDE-A)", pcsk9_like, is_secreted=True
    )
    assert "ASGR1" in partners


def test_a_cardiac_channel_is_still_refused_the_hepatic_receptor():
    kcnj2_like = profile(Heart_Left_Ventricle=5.5, Heart_Atrial_Appendage=8.0, Liver=0.23)
    assert not scoring.degradation_site_is_hepatic(
        "Cardiovascular", kcnj2_like, is_secreted=False
    )
    # Even mislabelled as secreted it fails, because the liver is not its source.
    assert not scoring.degradation_site_is_hepatic(
        "Cardiovascular", kcnj2_like, is_secreted=True
    )


def test_source_organ_is_not_also_scored_as_a_liability():
    pcsk9_like = profile(Liver=25.6, Whole_Blood=0.25)
    disease, tox, label = scoring.scoring_organs(
        "Cardiovascular", pcsk9_like, is_secreted=True
    )
    assert "Liver" in disease
    assert "Liver" not in tox
    assert "source organ" in label


def test_non_secreted_targets_keep_the_indication_organ_map():
    target = profile(Heart_Left_Ventricle=20.0)
    disease, tox, _ = scoring.scoring_organs("Cardiovascular", target, is_secreted=False)
    assert disease == tuple(TA_ORGAN_MAP["Cardiovascular"]["disease"])
    assert tox == tuple(TA_ORGAN_MAP["Cardiovascular"]["tox"])


def test_unroutable_reason_separates_absent_target_from_absent_ligase():
    e3s = {"CRBN": flat(30.0)}
    absent_target = profile(Testis=90.0)
    _, _, reason = scoring.recommend_best_e3(
        "Oncology", "UPS (PROTAC / Molecular Glue)", absent_target, e3s
    )
    assert "not the same as not degradable" in reason

    present_target = profile(Lung=50.0)
    silent_e3 = {"CRBN": profile(Testis=40.0)}
    _, _, reason2 = scoring.recommend_best_e3(
        "Oncology", "UPS (PROTAC / Molecular Glue)", present_target, silent_e3
    )
    assert "no E3 co-expresses" in reason2
